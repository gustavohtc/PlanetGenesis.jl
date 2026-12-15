# PlanetGenesis.jl

Gerador procedural experimental de planetas rochosos por regras físicas, químicas e estocásticas multiescala. **V0.1 inicial: protótipo didático, adimensional, 2D; não é um simulador geodinâmico validado.**

O plano integral está em [docs/PLANO.md](docs/PLANO.md).

## Aceleração por GPU no Mac

Para executar a simulação 3D com pressão acelerada via Metal, use uma pasta nova.

```sh
./gpu/julia gpu/run.jl simulations/novo-metal 64 120
./gpu/julia examples/view_volume.jl simulations/novo-metal
```

[Instalação, medições e validação](docs/METAL.md). O ambiente padrão continua
funcionando sem Metal. Para o comparativo desta máquina, abra
`simulations/metal64/comparacao.html` (gerado localmente; veja a nota abaixo).

## Desenvolvimento

O código segue o estilo definido em `.JuliaFormatter.toml` (JuliaFormatter 1.x, estilo
`blue`). Para formatar, use um ambiente à parte para não adicionar dependências ao pacote:

```sh
julia --project=@formatter -e 'using Pkg; Pkg.add(name="JuliaFormatter", version="1")'
julia --project=@formatter -e 'using JuliaFormatter; format(["src","ext","test","examples","gpu"])'
```

## Primeira execução (Julia 1.10+)

No diretório do projeto:

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.test()'
julia --project=. examples/run_prototype.jl
```

A execução cria `simulations/prototype/`, com configuração, snapshots e métricas CSV. Para repetir sem sobrescrever, informe outro diretório:

```sh
julia --project=. examples/run_prototype.jl configurations/prototype.toml simulations/seed42-b
```

## Vídeo com GLMakie

Instale as dependências gráficas em um ambiente separado, mantendo o núcleo leve:

```sh
julia --project=examples -e 'using Pkg; Pkg.develop(path=pwd()); Pkg.add("GLMakie")'
julia --project=examples examples/render_prototype.jl simulations/prototype
```

Gera `evolution.mp4` e `final.png`. Os três painéis exibem temperatura, fração metálica e fração líquida em **falsas cores**, não a aparência óptica do planeta.

## O que já está implementado

- Malha circular 2D, inicialização reprodutível por seed e perturbações locais.
- Difusão térmica explícita, resfriamento de fronteira e fração líquida aproximada.
- Troca conservativa de duas fases composicionais idealizadas (metal e silicato), favorecendo a migração do metal para o centro quando móvel.
- Snapshots Julia-native e métricas; script separado para renderizar o histórico; testes automatizados.

Não estão implementados convecção real, pressão dinâmica, Navier–Stokes/Stokes, reações estequiométricas, tectônica, relevo, água, atmosfera, AMR ou habitabilidade. Nenhuma iteração representa ainda um número de anos. Os snapshots usam o formato portátil `.pgs` descrito em [Formato dos resultados](#formato-dos-resultados).

## Primeiros diagnósticos da fase 2

`hydrostatic_fields(s; surface_gravity=1.0, density=1.0)` calcula um corte de uma esfera
homogênea de raio unitário. A aceleração é −g vezes o vetor posição e a pressão
relativa à superfície é ρg(1−r²)/2. Os campos são diagnósticos e ainda não
alteram a segregação. Ignore as células fora de `s.mask`.

`step_with_balance!(s,c)` substitui uma chamada a `step!` e retorna o conteúdo
térmico antes e depois, a perda líquida pelas faces externas (negativa para
aquecimento) e o resíduo após somar essa perda à variação interna. Cada célula
ativa tem capacidade térmica unitária. Não há calor latente ou energia gravitacional.

Para comparar 12 execuções de 600 passos em malha 128², use
`julia --project=. examples/compare_prototype.jl`. A saída CSV inclui a fração
líquida média na faixa r ≥ 0,9, a variação de massa metálica e o resíduo
térmico acumulado. Com segregação zero, a mistura local permanece ativa.

## Convecção térmica 2D

```sh
julia --project=. examples/run_prototype.jl configurations/convection.toml simulations/convection-b
julia --project=. examples/compare_convection.jl
```

O segundo comando imprime uma comparação CSV com a mesma condição inicial
e empuxo desligado no controle. O protótipo original mantém `buoyancy = 0`.

Cada passo aplica difusão, convecção e segregação relativa, nessa ordem.
Na aproximação de Darcy–Boussinesq, a velocidade resulta de arrasto linear,
gradiente de pressão e empuxo térmico radial. A densidade varia linearmente
com a temperatura apenas no termo de empuxo. O coeficiente adimensional
`buoyancy` reúne expansão térmica, gravidade superficial e mobilidade.
O campo radial usa a mesma geometria de `hydrostatic_fields`. A pressão
hidrostática de referência não precisa ser somada ao fluxo.

Em 2D resolvemos −Δψ = rot(empuxo) por relaxação sucessiva. Fixamos ψ em
zero nos vértices que tocam o exterior ou uma célula com T ≤ solidus.
Isso bloqueia fluxo normal e restringe a circulação em torno de ilhas
sólidas. Toda célula acima do solidus tem a mesma mobilidade convectiva.
`convection_fluxes(s,c)` retorna fluxos nas faces +x e +y em células por
passo. A advecção a montante de primeira ordem usa os mesmos fluxos para
temperatura e metal, com subpassos de saída máxima 0,8 por célula.
O método introduz difusão numérica. O parâmetro 12 do exemplo explora
um regime de circulação forte e não possui calibração geológica.

O transporte e o cálculo dos subpassos aceitam uma matriz por eixo em N
dimensões. Para 3D ainda precisamos generalizar estado, malha, difusão e
segregação e substituir a função de corrente por um solver de pressão.
O modelo de Darcy não inclui tensões viscosas de Stokes nem inércia.

## Esfera 3D experimental

Execute na raiz do projeto com Julia. Use uma pasta de saída nova a cada simulação.

```sh
julia --project=. test/runtests.jl
julia --project=. examples/run_volume.jl configurations/enthalpy.toml simulations/esfera
julia --project=. examples/view_volume.jl simulations/esfera
```

Abra `simulations/esfera/planeta.html` no navegador. A esfera em corte e a seção
plana usam os mesmos snapshots. A esfera tem sombreamento ilustrativo. A seção
plana usa as cores da legenda. Os campos são quantizados em 255 níveis na
visualização. Os snapshots preservam Float64. Para o controle sem calor latente,
use `configurations/volume.toml` em outra pasta.

Consulte [os testes e limites físicos](docs/PROGRESSO.md). A seção inicial
deste README descreve o protótipo 2D, preservado como referência.

## Formato dos resultados

> **Os resultados não fazem parte do repositório.** A pasta `simulations/` é ignorada pelo git
> e ocupa alguns GB. Todo caminho `simulations/...` citado neste README só existe depois de
> executar localmente os comandos de reprodução correspondentes.

Snapshots e checkpoints são gravados em `.pgs`, um contêiner binário autodescritivo
(cabeçalho TOML legível, arrays Float64 brutos em little-endian e soma CRC32c no fim).
A leitura não executa código, valida o checksum e não depende da versão do Julia.
Use `snapshot_name(i)` e `snapshot_files(pasta)` para nomear e listar os estados.

Resultados antigos em `.jls` (serialização nativa do Julia) não são mais lidos diretamente.
Se foram gerados por você nesta máquina, converta-os uma vez; os originais são mantidos:

```sh
julia --project=. examples/migrate_snapshots.jl simulations/esfera
```

Nunca converta `.jls` de origem desconhecida: desserializar pode executar código arbitrário.

## Resultados locais de 15/12/2026

Abra [o painel de cortes](simulations/index.html) ou [a comparação de aquecimento](simulations/calor.html) após executar os experimentos (ou após migrar resultados antigos).

### Reprodução da comparação térmica

Os comandos abaixo usam um diretório novo. A execução de referência inclui o controle simétrico e três sementes com ruído e pode demorar. O tempo de execução depende da máquina.

```sh
julia --project=. examples/reference.jl simulations/repro/reference64
julia --project=. examples/radiogenic.jl simulations/repro/radiogenic64
julia --project=. examples/view_volume.jl simulations/repro/radiogenic64
julia --project=. examples/thermal_comparison.jl simulations/repro
```

Abra `simulations/repro/calor.html`. O link para outros experimentos requer também a montagem do painel completo. Para gerar os demais arquivos no mesmo diretório, execute os comandos seguintes.

```sh
julia --project=. examples/run_volume.jl configurations/cooling.toml simulations/repro/cooling64
julia --project=. examples/view_volume.jl simulations/repro/reference64/seed_42_noise_0.02
julia --project=. examples/flow.jl simulations/repro/reference64/seed_42_noise_0.02
julia --project=. examples/traces.jl simulations/repro/traces64
julia --project=. examples/traces.jl simulations/repro/reference_traces simulations/repro/reference64/seed_42_noise_0.02
julia --project=. examples/compare_sections.jl simulations/repro
node test/sections.cjs simulations/repro/index.html simulations/repro/calor.html
```

O Node é opcional e serve somente ao teste dos visualizadores. O motor e os exemplos 3D usam Julia e bibliotecas padrão. Para retomar um cálculo com referência, guarde tanto o estado principal quanto o estado de referência no mesmo passo. Em experimentos com traçadores, use save_checkpoint para o estado principal e save_snapshot para a referência. Preserve a configuração radiogênica em separado quando aplicável.

## Interior com gravidade própria

Abra `simulations/interior64/estrutura.html` para inspecionar a execução local.
Para reproduzir em uma pasta nova, use na raiz do projeto

```sh
julia --project=. examples/interior.jl simulations/interior-b
julia --project=. examples/view_interior.jl simulations/interior-b
```

O experimento executa 120 passos com fonte radioativa e referência condutiva.
O visualizador de correntes usa os parâmetros de interior e rotação quando presentes.

## Rotação e convecção

Abra `simulations/rotation64/rotacao.html` para comparar o controle com uma
esfera em rotação. Os cortes mostram os fluxos relativos ao planeta. A
velocidade angular é adimensional. Não há movimento orbital neste modelo.

Para reproduzir, use pastas novas. Os parâmetros dos dois experimentos
devem coincidir, exceto pela rotação.

```sh
julia --project=. examples/interior.jl simulations/controle-novo
julia --project=. examples/rotation.jl simulations/giro-novo
julia --project=. examples/view_interior.jl simulations/giro-novo
julia --project=. examples/compare_rotation.jl simulations/controle-novo simulations/giro-novo
julia --project=. examples/check_rotation.jl simulations/giro-novo
node test/rotation_view.cjs simulations/giro-novo/rotacao.html
```

Para retomar, preserve spin.toml com o momento angular original e o tempo
de arrasto, os dois snapshots sincronizados e todas as configurações.
Reinicializar o giro no meio do experimento mudaria o momento angular.
Os limites físicos e as aproximações estão em docs/PROGRESSO.md.

## Fusão por material

Abra `simulations/melting64/fusao.html` para comparar o controle de rotação
com as curvas independentes em 13 cortes. O link no fim da comparação abre
o volume 3D. A escala representa a fração da massa fundida, de 0 a 100%.

Para reproduzir, utilize pastas novas. Se já tiver o controle correspondente,
use a pasta existente como primeiro argumento de compare_melting.jl.

```sh
julia --project=. examples/rotation.jl simulations/controle-fusao
julia --project=. examples/melting.jl simulations/fusao-nova
julia --project=. examples/view_volume.jl simulations/fusao-nova
julia --project=. examples/compare_melting.jl simulations/controle-fusao simulations/fusao-nova
node test/melting_view.cjs simulations/fusao-nova/fusao.html
```

A configuração de cada material está em configurations/melting.toml.
A retomada usa step_melting! com os dois snapshots sincronizados, spin.toml,
as curvas salvas e a mesma configuração radiogênica. O balanço térmico deste
modo usa phase_energy nos pontos ativos. thermal_content(s,c) continua
calculando a referência antiga com uma única curva.

## Decaimento radioativo, empuxo composicional e heterogeneidade

`DecayChain(pai, filho; half_life, heat)` liga uma fonte de calor a um par de
traçadores. O pai decai exatamente por `exp(−λ dt)` em cada célula. O inventário
decaído passa ao filho, conservando os átomos, e o calor entra na entalpia da
**mesma célula**. Como os traçadores têm afinidade metal/silicato, o calor segue
a química: um emissor siderófilo aquece a região rica em metal e um litófilo
aquece o silicato. Os emissores são hipotéticos, não K, U ou Th calibrados.
`step_decaying!(s, c, cadeias...)` executa `step_traced!` seguido de `decay!`.

`compositional_buoyancy` (padrão 0) acrescenta o peso do metal ao empuxo de
Darcy. A força usa o desvio do metal em relação à média das células com
**exatamente o mesmo raio**. Na malha, n²r² é inteiro, então qualquer
estratificação radial fica em equilíbrio discreto e só anomalias laterais
movem o material. Com o coeficiente em 0, os resultados são idênticos bit a bit
aos anteriores.

`heterogeneity(s, campo)` separa a variabilidade de um campo em uma parte
radial e uma lateral (dentro de cada casca). `field_correlation(s, a, b)`
mede a correlação entre dois campos nas células ativas.

```sh
julia --project=. examples/decay.jl simulations/decay64 240        # sem empuxo composicional
julia --project=. examples/decay.jl simulations/decay64_cb8 240 8  # coeficiente 8
```

Resultados e limites em [docs/PROGRESSO.md](docs/PROGRESSO.md#decaimento-ligado-à-química).
