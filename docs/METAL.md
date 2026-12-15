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

## Modelo direto inteiramente na GPU

`device_run(MetalBackend(), s, c, cadeias...)` copia o estado para a GPU e mantém
tudo lá: condução, projeção de Darcy (empuxo térmico e composicional), advecção,
segregação, traçadores e decaimento. Só escalares voltam à CPU a cada passo:
produtos escalares do gradiente conjugado e o número de Courant da advecção.
`device_fetch(run)` traz o estado de volta como `VolumeState` em Float64.

```julia
using PlanetGenesis, Metal
import KernelAbstractions
run = device_run(MetalBackend(), s, c, cadeia; conduction=:implicit)
for _ in 1:240
    device_step!(run)
end
f = device_fetch(run)   # f.state, f.tracers, f.reference
```

A GPU da Apple não tem Float64, então o motor roda em **Float32**. O mesmo
código, em Float64 no backend de CPU do KernelAbstractions, reproduz a
implementação de referência com diferença de até ~10⁻¹⁰ (gpu/test.jl). Em Float32,
a diferença após 40 passos em 32³ foi de 5–7 × 10⁻⁵, e a massa de metal se
conserva em ~10⁻⁹ relativo.

**Pressão.** Gradiente conjugado pré-condicionado por multigrid de agregação
(blocos 2×2×2). O operador grosso é o Laplaciano de grafo com os pesos das faces
somados (Galerkin exato), o que trata regiões sólidas e ilhas desconectadas.
O V-ciclo é simétrico (Gauss–Seidel vermelho-preto) e a correção grossa usa
sobrecorreção de 1,9. Em 128³ são 4 iterações por passo, contra 100 do CG com Jacobi.

**Condução implícita** (`conduction=:implicit`). Euler implícito em entalpia com
2 iterações de Newton para o calor latente, cada uma resolvida pelo mesmo
multigrid. A atualização final é conservativa: as faces usam a temperatura
resolvida, então o balanço de energia é exato mesmo sem convergência total de
Newton. Isso remove o limite de estabilidade da difusão (passo ∝ Δx²). Contra
uma referência com passo 16× menor em 24³, o erro L2 da temperatura foi 0,48%
(explícito) e 0,54% (implícito) com o mesmo passo, e 2,1% com o implícito e passo
4× maior. A segregação é subdividida automaticamente quando excede o limite de 1/6.

| 240 unidades de tempo, coeficiente composicional 8 | ms/passo | Tempo total |
|---|---:|---:|
| 64³ CPU Float64 (antes) | 330 | 80 s |
| 64³ GPU, multigrid, implícito, dt = 1 | 13 | 3,1 s |
| 128³ GPU, Jacobi, explícito, dt = ¼ | 109 | 105 s |
| 128³ GPU, multigrid, implícito, dt = 1 | 49 | 12 s |
| 128³ GPU, multigrid, implícito, dt = ½ | 39 | 19 s |
| 256³ GPU, multigrid, implícito, dt = 1 | 452 | 109 s |

Medido nesta máquina (M5 Pro). Em 128³ o tempo restante divide-se entre os
solves de pressão e de condução e é limitado pela banda de memória. Lançar
kernels custa ~3 µs. Novos ganhos exigem fundir kernels ou reduzir as passagens
pela malha.

## Passo único na GPU

`device_run` cobre todos os modelos de CPU por opções; as funções `step_*!`
ficam como implementação de referência dos testes:

| modelo de CPU      | opções de `device_run`                                   |
|:-------------------|:---------------------------------------------------------|
| `step_decaying!`   | cadeias de decaimento                                    |
| `step_referenced!` | `reference=true`                                         |
| `step_radiogenic!` | `reference`, `radiogenic=(; initial_power, half_life)`   |
| `step_interior!`   | `reference`, `interior=InteriorModel()`                  |
| `step_rotating!`   | `reference`, `interior`, `rotation`                      |
| `step_melting!`    | `reference`, `interior`, `melting`, rotação opcional     |

Em Float64 no backend CPU do KernelAbstractions, os quatro modelos coincidem
com a CPU em ~1e-12 após 8 passos (16³). O perfil hidrostático 1D continua no
host: só somas por raio (≈ n²/… grupos) atravessam o barramento.

Custo por passo em 64³, Float32, M5 Pro (projeção multigrid, condução explícita):

| modo                       | ms/passo | observação                          |
|:---------------------------|---------:|:------------------------------------|
| direto com referência      |      8,6 |                                     |
| gravidade própria + calor  |      9,4 |                                     |
| rotação                    |       66 | 7 correções de Coriolis, ~39 it. CG |
| fusão por material + rotação |     79 | + ~10 iterações de equilíbrio       |

A rotação domina: cada termo da série de Neumann de Darcy–Coriolis exige uma
projeção. Também são novos: traçadores e decaimento no modo de fusão (calor na
energia de dois materiais; partição com a fração fundida do silicato) e
condução implícita no modo de fusão (Newton sobre H(T) de dois materiais).
