# Execução híbrida no Apple Silicon

O modo padrão usa CPU e Float64. A extensão opcional usa Metal.jl e
KernelAbstractions.jl para as projeções de pressão do volume 3D, inclusive
as correções de Coriolis. O protótipo 2D permanece na CPU. O código foi
testado com Julia 1.13.3 nativo arm64, Metal.jl 1.13.0, KernelAbstractions
0.10.9 e uma GPU Apple M5 Pro de 20 núcleos. Não foi testado com CUDA.

## Uso

A partir da raiz do projeto, o lançador `gpu/julia` seleciona o ambiente
isolado em gpu/ e o depósito local em simulations/depot. O ambiente já está
instalado neste computador. Para preparar outro Mac compatível, execute
`./gpu/julia -e 'using Pkg; Pkg.instantiate()'` com a mesma versão de Julia.
Consulte os [requisitos do Metal.jl](https://metal.juliagpu.org/stable/).

```sh
./gpu/julia gpu/test.jl
./gpu/julia gpu/run.jl simulations/novo-metal 64 120
./gpu/julia examples/view_volume.jl simulations/novo-metal
```

Os dois números representam resolução por eixo e passos. O programa recusa
uma pasta existente. A física é a do experimento de fusão, incluindo controle
condutivo, pressão hidrostática, rotação, aquecimento radiogênico e calor
latente. O histórico segue o mesmo formato do experimento CPU. Abra
`planeta.html` dentro da pasta criada. Não carregue snapshots não confiáveis.

Na API Julia, passe `backend=MetalBackend()` após carregar Metal e
PlanetGenesis. Um exemplo curto de uso da API de volume simplificada é

```julia
using PlanetGenesis, Metal
import KernelAbstractions
c = load_config("configurations/mobility.toml")
s = initialize_volume(c)
simulate!(s, c; steps=10, backend=MetalBackend())
```

A função simulate! acima usa o modelo básico de volume. No modelo completo
use `step_melting!(s,r,c,model,spin,laws; backend=MetalBackend(), initial_power, half_life)`
como em examples/melting.jl. Para comparar, inicie dois estados independentes
com a mesma semente e use `backend=PlanetGenesis.CPU()` em um deles.
A seleção também funciona em pressure_projection, step_rotating! e step_interior!.

## Implementação

O perfil inicial de um passo de 64³ mostrou 1.610 de 1.796 amostras ativas
na projeção de pressão, incluindo as correções do referencial em rotação.
A extensão resolve o problema de pressão por relaxação sucessiva com
sobrerrelaxação em duas cores. Células da mesma cor não compartilham
faces. Os pesos nas faces da máscara ou barreiras são zero. Os campos
auxiliares têm uma camada de proteção e permanecem na GPU entre varreduras.
As correções de Coriolis do passo reutilizam os pesos e os mesmos buffers.

O Metal executa a relaxação em Float32. A CPU conserva o estado principal
em Float64, recalcula o resíduo com os pesos originais depois de cada bloco
de varreduras e aplica refinamento iterativo. Se o resíduo estagnar ou ainda
exceder a tolerância após cinco blocos, gradientes conjugados na CPU resolvem
o resíduo. O programa verifica a divergência final em Float64 com o mesmo
limite de 10⁻⁹. A contagem de iterações inclui pares de varreduras e eventuais
iterações de gradientes conjugados, portanto não compara custo entre métodos.

A montagem das faces, a advecção conservativa, a segregação, os cálculos
de estrutura e entalpia e os diagnósticos ficam em Float64 na CPU. A estrutura
radial agora calcula inércia por casca durante a iteração de rotação, evitando
reconstruir o volume para cada estimativa de velocidade angular. A inversão
de entalpia usa a solução exata por trechos lineares. A validade dessa
inversão depende das curvas de fusão lineares atuais.

## Reprodução das medições

```sh
./gpu/julia gpu/benchmark.jl
julia --project=. examples/melting.jl simulations/novo-cpu
./gpu/julia gpu/compare.jl simulations/novo-cpu simulations/novo-metal
./gpu/julia gpu/dashboard.jl simulations/novo-cpu simulations/novo-metal
```

O benchmark aquece a compilação em 16³ e sincroniza a GPU. Mede três
passos de 64³ e um de 128³, sem renderização nem snapshots. Cada ensaio
completo registra em timing.toml o tempo do ciclo, incluindo a gravação
dos estados e métricas e eventual compilação tardia. Não inclui a partida
do processo, instalação ou visualização. O painel comparacao.html mostra
os cortes e o erro máximo em todo o volume. A comparação só é válida com
configurações iguais e não constitui uma calibração física.

## Tempo da simulação

O passo segue adimensional. A 64³ com diâmetro terrestre, Δx = 199.093,75 m.
Usando apenas o termo de difusão, α Δt/Δx² = 0,12. Para uma difusividade
hipotética α = 10⁻⁶ m²/s, Δt seria 150,7 milhões de anos. Esse valor de α é
usado, por exemplo, em [modelos de convecção no manto](https://academic.oup.com/gji/article/213/1/16/4733282).
Essa conversão isolada não fornece uma idade para a simulação acoplada.
Os tempos de advecção, segregação, rotação, resfriamento de borda e
decaimento precisam compartilhar uma escala física. Não usar a duração
computacional ou a meia-vida sintética de 1.200 passos como idade geológica.
