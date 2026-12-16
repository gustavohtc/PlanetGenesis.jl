# PlanetGenesis.jl — Plano de arquitetura e implantação

**Versão:** 0.1 · 15/12/2026  
**Status:** proposta de arquitetura e protótipo inicial; projeto experimental, não validado cientificamente.  
**Objetivo:** gerar histórias geológicas plausíveis de planetas rochosos fictícios, com geografia e heterogeneidade química emergentes, em Julia.

## 1. Visão e escopo

A proposta não é reconstruir a Terra, prever jazidas reais ou desenvolver uma teoria física nova. Pretende-se testar se um conjunto relativamente pequeno de regras físicas, químicas e probabilísticas, aplicadas iterativamente, consegue produzir planetas com complexidade espacial e química semelhante à de mundos rochosos potencialmente habitáveis.

O simulador deverá partir de uma distribuição inicialmente quase homogênea de elementos, um campo térmico, pressão, condições de contorno e pequenas perturbações aleatórias. Continentes, oceanos, montanhas, falhas e concentrações minerais deverão resultar dos processos simulados, não de mapas geográficos pré-desenhados. A geração de múltiplas histórias por diferentes seeds e parâmetros permite avaliar a robustez das propriedades emergentes.

**Habitabilidade não implica vida.** O primeiro objetivo é um planeta abiótico com condições compatíveis com água líquida superficial e ambiente relativamente estável; não se presume que vida, fotossíntese, vegetação ou atmosfera respirável surjam espontaneamente. O projeto não precisa produzir a Terra atual. Critérios de habitabilidade são indicadores aproximados, não comprovação.

### Princípios

- Física suficiente para produzir consequências coerentes, não necessariamente fidelidade quantitativa a todos os fenômenos reais.
- Conservação de elementos, massa e balanço energético; fluxos de faces iguais e opostos; inventário explícito de fontes e perdas.
- Separação entre regras físicas, heurísticas, parâmetros calibráveis e escolhas de renderização.
- Nenhuma geometria continental predefinida; perturbações iniciais podem ser estocásticas, sem esconder mapas de terreno.
- Reprodutibilidade por configuração, seed, versão de código e ambiente; reprodutibilidade bit a bit entre backends não é garantida.
- Orçamento limitado de memória e computação, com refinamento espacial e temporal adaptativo e seleção probabilística.
- Histórico navegável, independente da execução; vídeos derivados do mesmo histórico.

## 2. Arquitetura geral

```mermaid
flowchart TD
    A[Configuração, seed, unidades] --> B[Estado inicial]
    B --> C[Motor de simulação]
    C <--> D[Gestor de malhas e atenção]
    C --> E[Diagnósticos e invariantes]
    C --> F[Histórico e checkpoints]
    F --> G[Explorador Makie]
    F --> H[Exportação e renderização]
    G --> I[Vídeos científicos]
    H --> J[Blender / ParaView]
```

O núcleo matemático não importa Makie e não depende do armazenamento de vídeos. A visualização usa snapshots imutáveis ou cópias consistentes. O I/O deve ser desacoplado, com filas limitadas para não consumir todo o orçamento. A execução poderá ocorrer sem interface gráfica. Cada experimento deverá guardar sua própria configuração e resultados.

## 3. Representação espacial e estado

### 3.1 Malha volumétrica

Começar com disco 2D em malha cartesiana 128²–512². Evoluir para esfera inscrita em cubo 64³, depois 128³ e 256³. Inicialmente tratar o exterior por máscara de ocupação; na evolução para fronteira livre, armazenar volume ocupado e campos de interface. Uma região fora da esfera pode permanecer inativa, economizando memória em uma implementação por blocos.

Adotar `Structure of Arrays` (SoA) e blocos de 8³ ou 16³ com halos. Em Julia, percorrer a primeira dimensão com maior frequência para respeitar armazenamento column-major. Cada campo terá unidade, tipo, localização (centro ou face), domínio e regra de agregação. Usar Float64 no protótipo e considerar Float32 no volume grande; acumular balanços globais em Float64.

| Estado fundamental | Interpretação |
|---|---|
| Massa de cada espécie por fase | Metal, silicatos sólidos/líquidos, água, gases e traços |
| Energia/entalpia | Inclui calor sensível e latente nas fases avançadas |
| Momento ou velocidade | Depende do solver escolhido; não duplicar estados inconsistentes |
| Tensão, deformação, dano | Memória mecânica e fraturas |
| Ocupação, porosidade e conectividade | Volume material, transporte e permeabilidade |
| Estrutura submalha | Orientações, variâncias, coeficientes efetivos, incerteza |
| Relógio e identificadores | Tempo físico, nível, seed/contador aleatório, versão |

Temperatura, pressão, densidade, frações de fase e viscosidade devem preferencialmente ser propriedades derivadas de estados fundamentais. Algumas poderão ser mantidas em cache, com invalidação após alterações. No MVP a temperatura é adimensional e armazenada diretamente.

Não confundir massa de elemento com massa de mineral: a representação por espécies/fases deve permitir reconstruir os totais elementares sem contagem dupla. A composição do elemento não determina sua espécie química sem informação adicional.

### 3.2 Malha superficial

Uma malha volumétrica 256³ tem células de ~49,8 km para diâmetro de 12.742 km; não resolve relevo terrestre típico. Criar uma malha superficial acoplada, inicialmente latitude–longitude 1024×512 ou 2048×1024 (tratamento explícito dos polos), posteriormente cubed sphere de seis faces para evitar singularidades polares.

Cada célula superficial registra altitude contínua (em metros), espessura crustal, sedimentos, lâmina d'água, gelo, temperatura, litologia, reflectância, umidade e velocidades superficiais. O acoplamento com o interior deve conservar a massa transferida e não gerar relevo duas vezes. Uplift, subsidência, deposição e erosão modificam altitude e inventários. A malha 2,5D não representa cavernas, sobreposições ou falésias complexas; estas podem requerer refinamento volumétrico.

### 3.3 Condições iniciais

Parâmetros: raio, massa, composição global, estado térmico, rotação (posterior), conteúdo de voláteis, pressão externa, órbita e fluxo estelar. Pressão radial aproximada via integração hidrostática; gravidade radial prescrita no início, depois calculada a partir da distribuição de massa. Introduzir ruído espacial controlado, com escala de correlação e amplitude documentadas. Não impor núcleo, placas ou continentes no experimento que busca sua emergência; cenários com essas estruturas prescritas podem servir como controles de validação.

## 4. Modelo matemático e regras locais

### 4.1 Transição de estado

O sistema global pode ser formalizado como `S(t+dt) = Phi(S(t), xi(t))`. A propriedade de Markov vale no estado ampliado que contém as variáveis de memória relevantes, inclusive dano, fases, coeficientes efetivos e relógios. Células não são independentes.

Aplicar separação de operadores (*operator splitting*), em etapas condicionadas aos resultados anteriores. Sequência inicial: calor → reação química → mudanças de fase → propriedades derivadas → transporte → mecânica → superfície e ambiente → diagnóstico. Recalcular propriedades sempre que a etapa seguinte exigir. Testar sensibilidade à ordem e a `dt`; para subsistemas adequados, considerar splitting simétrico de Strang.

### 4.2 Transporte conservativo

Para espécie i, célula a e vizinho b, definir `P_i[a,b] >= 0` e soma por linha igual a 1, incluindo a permanência. A atualização `m_i(t+dt) = P_i(S)^T m_i(t)` pode utilizar valores esperados em vez de sortear átomos. Não armazenar a matriz inteira: computar fluxos locais por face. O material transferido deve ser debitado de uma célula e creditado à outra.

Espécies na mesma fase fluida compartilham a velocidade de advecção. Difusão e segregação relativa são mecanismos adicionais, não velocidades arbitrariamente independentes por elemento. Aplicar limitadores de positividade e evitar remoção de massa além da disponível. Incorporar posteriormente momento e solver de pressão para evitar fluxos espúrios no equilíbrio hidrostático.

### 4.3 Calor, gravidade e dinâmica de fluidos

- Equação de calor: `∂T/∂t = div(alpha grad T)` na versão de coeficiente simplificado; com propriedades variáveis, evoluir entalpia e usar fluxos de condutividade nas interfaces. Adicionar advecção, calor radioativo, calor latente e perda superficial.
- Stencil de Laplaciano 3D: seis vizinhos de peso 1 e centro -6 em malha uniforme. Para difusão explícita isotrópica, `alpha dt / dx² <= 1/6` (3D) ou `<= 1/4` (2D). Coeficientes variáveis exigem condição de estabilidade local.
- Propriedades como `rho(T,P,composição,fases)` e `eta(T,P,composição,fases,dano)` são locais; médias em faces e stencils adaptativos calculam fluxos. A viscosidade não deve ser obtida apenas por média espacial da temperatura.
- Evoluir de troca heurística conservativa para convecção com aproximação de Stokes/Boussinesq apropriada ao regime; não chamar o MVP de solução de Navier–Stokes. Para regiões compressíveis/magmáticas avaliar modelos distintos.
- Gravidade: campo radial simples, posteriormente `∇²Φ = 4πGρ`, se o custo justificar; pressão aproximada não equivale à pressão dinâmica.

### 4.4 Composição, reações e partição

O protótipo usa apenas duas famílias: metal e silicato. A próxima versão pode introduzir Fe, Ni, O, Si, Mg, Al, Ca, Na, S e H, representados por espécies/fases balanceadas. Adicionar K, U, Th, C, N, Au, Cu e outros componentes conforme o mecanismo exigir. Elementos-traço podem utilizar representação esparsa por bloco ou menor precisão apenas após testar erro.

Catálogo de espécies: fórmula, massa molar, densidade, capacidade térmica, condutividade, estado de referência, parâmetros de fusão, partição, afinidade e propriedades ópticas. Catálogo de reações: reagentes/produtos, estequiometria, janela de T/P/composição, taxa, reversibilidade e entalpia.

`n(t+dt) = n(t) + A * extent`, onde `A` é a matriz estequiométrica. Com matriz de composição elemental `B`, reações químicas devem satisfazer `B*A = 0`. Limitar extensões pela disponibilidade de reagentes; reações competindo pelos mesmos reagentes não são independentes. Usar funções de taxa de Arrhenius, equilíbrio simplificado ou janelas logísticas empíricas conforme o módulo. Não transformar curvas de afinidade em leis físicas sem calibração.

Para mudança de fase, representar solidus/liquidus dependentes de P e composição, e contabilizar calor latente. A partição em equilíbrio pode ser aproximada por `C_liq/C_0 = 1/(D + F(1-D))`, com `F` fração de fusão e `D = C_solid/C_liq`; quando F ou fases mudarem, D poderá mudar. Transporte em diferentes fases e repetição de separações seletivas podem produzir concentração mineral.

Precipitação/dissolução: taxas em função de supersaturação, cinética, superfície de contato e condições locais. Cimentação, crescimento de cristais e maturação de Ostwald podem entrar como regras de evolução de frações e tamanhos característicos, sem resolver átomos. Decaimento radioativo: `N(t+dt) = N(t) exp(-lambda dt)` e contabilização de filhas e energia. Usar inventário de isótopos separado quando necessário.

### 4.5 Mecânica e tectônica

O resfriamento superficial pode formar litosfera rígida, mas placas móveis não são garantidas. Introduzir comportamento viscoelástico/viscoplástico, tensão acumulada, limiar de ruptura dependente de P/T/composição, dano com enfraquecimento e eventual recuperação, e propagação de fraturas. Um esquema de risco `lambda = lambda0 * max(0,sigma/sigma_c-1)^beta` e `p = 1-exp(-lambda dt)` é uma parametrização experimental de eventos, não uma lei de terremotos.

Detectar domínios coerentes de movimento e fronteiras a partir do campo mecânico. Convergência pode promover espessamento, uplift ou subducção; divergência pode expor material quente e permitir nova crosta. Tectônica pode não emergir, produzindo um regime de tampa estagnada; isso deve ser considerado um resultado válido. Erupções exigem magma disponível, pressão excedente, conectividade de fraturas e destino para a massa e energia. Terremotos podem ser eventos agregados que redistribuem tensão; não é necessário resolver ondas sísmicas em tempo real.

### 4.6 Superfície, água, atmosfera e clima

Relevo: altura evolui por uplift, subsidência, erosão e sedimentação. Erosão difusiva inicial `∂h/∂t = div(D grad h)`; posteriormente, transporte por declividade, água e limiar de mobilidade, respeitando massas, porosidade e volumes. Transporte de sedimentos deve depositar matéria a jusante ou registrar saída; o modelo não pode simplesmente apagar montanhas.

Água: inventário global, degaseificação, precipitação, escoamento, evaporação, infiltração, gelo e oceanos. Balanço hídrico com conservação, salvo perdas explicitamente modeladas. Calcular bacias e nível oceânico por volume e topografia. Atmosfera simplificada: reservatórios de gases, pressão superficial, radiação estelar, albedo, emissão térmica e efeito estufa parametrizado. Começar por clima de balanço de energia, não circulação atmosférica completa. Acrescentar ciclos água/carbono e interação rocha-atmosfera como módulos posteriores. Avaliar estabilidade de água líquida com temperatura e pressão, não apenas presença de água.

## 5. Refinamento adaptativo e atenção probabilística

### 5.1 Hierarquia espacial e orçamento

A malha de base permanece ativa (objetivo 256³). Cada bloco pode ser subdividido em oito filhos; níveis locais equivalentes a 512³, 1024³, 2048³, 4096³, 8192³. Usar AMR por blocos/octree, halo, diferença de no máximo um nível entre vizinhos inicialmente, pools de memória reutilizáveis e metadados esparsos. Não materializar arrays densos de resolução máxima. Prolongamento (refinar), restrição (agregar) e correção de fluxos nas faces coarse–fine (*refluxing*) devem conservar massa/energia.

Com K=40 campos Float32 e um buffer, `M(N)=4*K*N³` em bytes. Para malha-base retida e fração f do cubo refinada, limite idealizado `M ≈ 4*K*(256³+f*N³)`. Em orçamento de 20 GB decimais:

| Resolução | Célula (diâmetro terrestre) | Malha densa | Fração máxima adicional idealizada |
|---|---:|---:|---:|
| 256³ | 49,8 km | 2,68 GB | base |
| 512³ | 24,9 km | 21,47 GB | 80,63% |
| 1024³ | 12,4 km | 171,80 GB | 10,08% |
| 2048³ | 6,2 km | 1,37 TB | 1,26% |
| 4096³ | 3,1 km | 11,0 TB | 0,158% |
| 8192³ | 1,56 km | 88,0 TB | 0,0197% |

Esses números não incluem buffers, halos, campos adicionais, malha superficial, sistema operacional, GPU ou metadados. São frações do cubo envolvente, não necessariamente do volume físico da esfera. Com dois buffers de todos os campos, a base sobe a 5,37 GB e o orçamento para detalhes cai. Não confundir resolução máxima local com resolução global efetiva. A resolução do relevo usa uma malha superficial própria.

### 5.2 Criticidade e escolha de blocos

Definir escore normalizado `c_b = w1|grad T| + w2|grad C| + w3 stress + w4 phase_uncertainty + w5 estimated_error + w6 coefficient_staleness`. Não usar apenas gradiente de pressão hidrostática: ele existe mesmo em equilíbrio. Incluir fronteiras, conectividade e erro estimado em fluxos.

Distribuição de escolha: `q_b = (1-eps)*softmax(c_b/tau) + eps/N`, calculada de modo numericamente estável. Prioridade pode incorporar ganho esperado por byte e por operação. Amostrar sem reposição até atingir orçamento, reservando espaço para níveis de transição, vizinhos e halos. Refinamentos obrigatórios de segurança numérica ou fronteiras críticas têm precedência sobre sorteio. Começar com exploração uniforme de 10%, ajustar por experimentos. Histerese e residência mínima evitam alocações/oscilação excessivas. Registrar escolhas e seeds para auditoria.

### 5.3 Fechamento multiescala — a hipótese central

Distinguir AMR (resolver regiões com maior precisão) de aprendizagem de propriedades efetivas (usar amostras locais para melhorar regiões grosseiras). O segundo problema aproxima-se de *equation-free multiscale computation*, *patch dynamics* e modelagem de fechamento submalha. A contribuição do projeto é experimentar sua combinação, não alegar novidade científica.

1. Selecionar um bloco por criticidade e exploração.
2. Reconstruir distribuição fina condicionada à massa, energia, estrutura e incerteza herdadas, sem inventar novas quantidades de elementos.
3. Simular por n subiterações, com halos e condições de fronteira fornecidas pelo estado global.
4. Medir fluxos efetivos e parâmetros de permeabilidade, viscosidade, reação, condutividade e resistência; estimar intervalo de confiança, dependência do ambiente e validade temporal.
5. Agregar de forma conservativa, devolver resultados e corrigir fluxos coarse–fine; não avançar artificialmente o relógio do bloco em relação aos vizinhos.
6. Comprimir/armazenar estrutura fina quando necessário; liberar os buffers; agendar nova avaliação quando erro/incerteza crescer.

O estado de fechamento deve armazenar médias, variâncias, correlações selecionadas, orientação, conectividade, histórico de dano, idade, parâmetros efetivos e incerteza. Covariâncias completas para muitos campos podem custar mais que o esperado; usar versões diagonais/baixa ordem ou campos comprimidos. Estruturas persistentes (falhas, canais, jazidas) podem exigir detalhes exatos em disco ou retenção em malha fina. Reamostragem aleatória sem memória destrói história; não assumir que uma nova realização reconstrói o passado.

### 5.4 Multiescala temporal

Usar passo global compatível com o solver e subcycling por nível/processo. Difusão explícita exige passo proporcional a dx²; advecção, ao limite CFL. Eventos rápidos podem ser parametrizados por taxas agregadas, não simulados segundo a segundo. Sincronizar relógios e balanços entre níveis. Avaliar esquemas implícitos ou operadores de relaxação quando o tempo explícito ficar proibitivo. Memória e operações devem ter orçamentos separados; AMR não elimina custo temporal.

## 6. Histórico, armazenamento e reprodução

### 6.1 Camadas de dados

| Tipo | Conteúdo | Formato planejado |
|---|---|---|
| Configuração e manifesto | seed, unidades, versão, parâmetros, hash de código e ambiente | TOML/JSON |
| Checkpoint | estado completo, RNG, árvore, submalha, relógios e caches indispensáveis | JLD2 ou HDF5 versionado |
| Snapshot de volume | campos selecionados, resolução e tempo | HDF5 chunked; Zarr como alternativa |
| Snapshot de superfície | altitude, água, gelo, T, material, reflectância, eventos | HDF5 chunked |
| Eventos e métricas | séries tabulares e localização | Parquet; CSV no MVP |
| Renders | vídeo, PNG e metadados de renderização | MP4/PNG |

No protótipo inicial usar Serialization (`.jls`) somente para arquivos confiáveis do mesmo ambiente, e CSV. O formato não é um arquivo científico portátil; migrar antes de grandes experimentos. Cada execução deve ser imutável ou versionada. Checkpoints completos podem ser rotacionados, mas preservar marcos e evidências de retomada.

### 6.2 Esquema de histórico definitivo

```
simulations/planet_<id>/
  configuration.toml
  metadata.json
  checkpoints/state_<step>.jld2
  history/surface.h5
  history/volume.h5
  history/adaptive_blocks.h5
  events/events.parquet
  metrics/evolution.parquet
  renders/evolution.mp4
```

Gravar nos datasets e metadados: schema_version, tempo físico, unidades, origem/coordenadas, geometria, nível AMR, precisão, escala de cor científica e checksums quando apropriado. Histórico superficial, exemplo: `altitude[lon,lat,time]`; em cubed sphere, adicionar face. Volumes: `temperature[x,y,z,time]`; blocos finos em grupos por nível/tempo e identificador. A visualização deve ler apenas recortes necessários. Escrever snapshots em arquivos temporários e confirmar atomicamente; para HDF5, escritor único e política de flush/fechamento bem definida.

### 6.3 Política temporal

A gravação não precisa acompanhar cada iteração. Usar snapshots uniformes mínimos + gatilhos por variação de relevo, composição, mudanças de fase e eventos. Limitar intervalo máximo sem snapshot. Guardar snapshots imediatamente antes/depois de eventos relevantes quando viável. Manter lista de tempos reais, sem supor espaçamento uniforme. Histórico científico não precisa ser o mesmo que checkpoint.

### 6.4 Dimensionamento (GB decimais, sem compressão)

- 20 checkpoints globais de 256³×40 Float32: 53,69 GB.
- 200 snapshots volumétricos de 128³×6 Float32: 10,07 GB.
- 600 snapshots superficiais de 1024×512×6 Float32: 7,55 GB.
- Total aproximado: 71,31 GB, sem refinamentos e eventos.
- 1000 snapshots 4096×2048×8 Float32: 268,44 GB. Usar compressão/chunks, redução de campos, precisão validada e frequência adaptativa.

Git para código, configurações e testes; DVC opcional para dados e experimentos. Não versionar arquivos grandes diretamente no Git. Testar compressão e tamanho reais antes de decidir retenção. Guardar vídeo como produto derivado; não substituir histórico científico por vídeo.

## 7. Visualização e geração de vídeos

### 7.1 Explorador científico em Makie

GLMakie para 2D/3D interativo; `Observable` para idade, campo, câmera e cortes. Separar `SimulationEngine`, `HistoryReader`, `Viewer` e `Renderer`. CairoMakie para figuras estáticas quando útil; exportar VTK/coleções PVD para ParaView como alternativa de inspeção científica.

Modos: (i) planeta 3D, (ii) corte de interior com temperatura/composição/velocidade, (iii) mapas de recursos e litologia, (iv) cartografia e hidrologia, (v) atenção/AMR com níveis e incerteza, (vi) métricas e eventos. Linha do tempo com idade, navegação e inspeção de coordenada. Usar escalas de cores científicas fixas por vídeo, unidades, legenda e indicação de resolução. Em dados grandes, carregar somente o frame/corte necessário e reutilizar buffers.

### 7.2 Geometria e aparência física

Malha esférica com raio `r=R+h(theta,phi)` para relevo; exagero `r=R+s*h` permitido no modo científico desde que indicado. Marching Cubes/isosuperfície para volumes com fronteira livre. Exportar malhas e texturas por frame para renderização externa, sem criar geografia artificial no renderizador.

**Cor emergente, sem vegetação fictícia.** Para aparência natural, catalogar propriedades ópticas de minerais/fases: basalto escuro, rochas graníticas claras, olivina esverdeada, hematita avermelhada, gelo, água, etc. A mistura RGB ponderada por frações expostas é um primeiro atalho, não um modelo óptico fiel; combinar em espaço de cor linear, não diretamente em sRGB codificado. Posteriormente, usar reflectância espectral dependente da mineralogia, granulometria, rugosidade, água e iluminação. Magma quente deve ter emissão térmica separada da reflectância. Água e atmosfera requerem absorção, espalhamento, profundidade e iluminação simplificados. Não colorir continentes de verde por altitude: minerais verdes podem ocorrer, mas grandes florestas não devem aparecer sem biologia.

Separar sempre dois modos: **falsas cores** (diagnóstico de T, composição e fases) e **cor natural aproximada** (aparência). Nuvens ou gelo devem derivar dos campos ambientais; texturas artísticas opcionais precisam ser declaradas e não alterar os dados físicos.

### 7.3 Vídeos

Vídeo científico com `Makie.record(fig, path, frames; framerate=30) do frame ... end`, lendo snapshots e atualizando Observables. Exportar PNGs para renderização retomável ou MP4 direto. Vídeo cinematográfico opcional: Blender para câmera, iluminação, atmosfera, sombras e materiais; Julia fornece a geometria, as texturas e a evolução calculadas. Não esconder interpolação e exagero visual.

Exemplo: 3 min × 30 fps = 5400 frames. Com 600 snapshots científicos, interpolar visualmente campos contínuos entre tempos reais e usar snapshots de eventos para mudanças abruptas. Não interpolar diretamente identificadores de placa, litologia categórica ou rupturas; utilizar transporte, transições categóricas ou amostragem mais frequente. Permitir compressão variável do tempo geológico e marcar idade na tela. Renderização nunca retroalimenta a simulação física.

## 8. Tecnologias e organização do código

| Tecnologia | Uso |
|---|---|
| Julia 1.10+ e Pkg | núcleo, ambientes, testes |
| KernelAbstractions.jl | kernels portáveis CPU/GPU |
| CUDA.jl / Metal.jl | backends NVIDIA / Apple Silicon, sujeitos a teste de compatibilidade |
| StaticArrays.jl | vetores e tensores pequenos, quando beneficiam o kernel |
| OrdinaryDiffEq.jl | integração de subsistemas de reação, se necessário |
| GLMakie.jl / GeometryBasics.jl / Meshing.jl | viewer, malhas, isosuperfícies, record |
| HDF5.jl / JLD2.jl / Zarr.jl | persistência e leitura parcial |
| WriteVTK.jl / ParaView | exportação científica opcional |
| FFMPEG.jl / Blender | vídeo e renderização externa |
| Parquet2.jl | eventos e métricas tabulares |
| BenchmarkTools.jl / Test | desempenho e invariantes |

Não instalar todas as dependências na primeira versão. Manter núcleo leve; ambientes de visualização/experimentos separados. Começar com CPU e somente então portar kernels estáveis para GPU. Para GPUs, preferir atualizações gather ou fluxos por faces separados, evitando races em scatter. Medir banda de memória, latência de transferências e capacidade real disponível. Não supor que todas as funções Julia são compiláveis em Metal ou CUDA.

Estrutura futura: `src/Core`, `Physics`, `Chemistry`, `Geology`, `Environment`, `Adaptive`, `Simulation`, `Storage`, `Visualization`; `configurations`, `examples`, `experiments`, `test`, `benchmarks`, `docs`. A estrutura inicial entregue contém apenas os módulos efetivamente usados; criar submódulos quando houver implementação concreta.

## 9. Roadmap e critérios de aceite

Os prazos são estimativas de planejamento anteriores, não compromisso ou cronograma validado. Ordem pode mudar após medições; visualização básica e armazenamento começam na etapa 1.

| Fase | Escopo | Critério de saída | Estimativa |
|---|---|---|---:|
| 1 — Fundação | Estado, seed, configuração, snapshots, testes e vídeo 2D | execução local, retomada e balanço de massa | 2 semanas |
| 2 — Térmica e dinâmica | resfriamento, gravidade, convecção com solver coerente | benchmarks analíticos de difusão/fluxo, diferenciação sem mapa prescrito | 3 |
| 3 — Química | fases, partição, reações, traços e decaimento | estequiometria, equilíbrio simplificado e formação de heterogeneidade | 4 |
| 4 — Mecânica | tensão, dano, deformação, placas e vulcanismo | identificar regime móvel ou tampa estagnada, testes de fratura e balanço | 5 |
| 5 — Superfície | relevo, água, erosão, deposição e oceanos | bacias e relevo emergentes, conservação de sedimento e água | 4 |
| 6 — Multiescala | AMR, atenção e fechamento submalha | comparar com solução fina de referência em pequenos domínios, respeitar orçamento | 5 |
| 7 — Ambiente | atmosfera/clima e ciclos geoquímicos | indicadores de água líquida e balanço de energia | 4 |
| 8 — Viewer e render | linha do tempo, cortes, mapas, cor natural e vídeos | playback sem simular novamente, exportação com metadados | 3 |
| 9 — Experimentos | multisseed, sensibilidade, métricas e documentação | ensembles reproduzíveis e análise de plausibilidade | 4 |

Total indicativo: 34 semanas sequenciais, altamente incerto. A transição 2D→3D deve ocorrer gradualmente, preferencialmente antes de tornar a mecânica muito dependente do plano; 2D não demonstra tectônica planetária 3D. Validar malha 64³ antes de ampliar para 128³/256³. O primeiro protótipo entregue implementa parte da fase 1 e uma heurística de segregação, não convecção física.

### 9.1 Ordem de execução após as etapas A–E (16/12/2026)

Esta ordem orienta as próximas entregas e prevalece sobre a sequência estimada
na tabela anterior. Cada caixa corresponde a uma issue. P0 trata da validade
dos resultados, P1 do custo computacional, P2 da dinâmica regional e P3 da
integração do visualizador. Registrar o progresso em [PROGRESSO.md](PROGRESSO.md).

A referência inicial é o commit `6a66ddc`. Aos 4,5 bilhões de anos, com
semente 42, a passagem de 32³ para 64³ mudou a terra emersa de 26% para 72%
e a crosta média de 11 para 53 km. O tempo registrado passou de 105 para
3.326 segundos. São resultados de referência para investigação, sem obrigação
de reproduzir a geografia terrestre. Reavaliar após as mudanças locais de
convecção e denudação, isolando o efeito de cada uma.

Em toda entrega, registrar versão, parâmetros, semente, hardware e tempo
simulado. Rodar os testes afetados e as suítes CPU e GPU quando aplicáveis.
Comparar com um caso de controle e salvar, desde F, mapas ou cortes com a
mesma escala e idade. Justificar tolerâncias antes de avaliar cada mudança.

#### F · P0 · Tornar os resultados comparáveis entre malhas

A produção de crosta afeta o relevo, a água e o calor. Validar esse acoplamento
antes de introduzir células de tamanhos diferentes no mesmo planeta.

- [ ] **F1 — Automatizar a comparação entre resoluções.** Executar 32³, 48³ e
  64³ com semente 42 e pelo menos duas outras sementes, parâmetros físicos
  idênticos e saídas nas mesmas idades até 4,5 bilhões de anos. Repetir um
  caso com passo máximo reduzido à metade. Entregar curvas de fluxo térmico,
  fusão, núcleo líquido, crosta, área emersa e água, separando a variação por
  semente, malha e passo. Medir tempo por milhão de anos e memória de pico.
- [ ] **F2 — Auditar os balanços e o limite da crosta.** Usar F1 para
  localizar em qual operação a espessura ultrapassa 70 km (72,905 km no
  último registro de 64³). Medir antes e depois de colapso, erosão e deposição.
  Adicionar regressão longa e um caso mínimo. Se o teto for rígido, redistribuir
  o excesso conservando volume e composição. Se for um limiar físico, documentar
  a relaxação e adequar o teste. Verificar resíduos acumulados de massa,
  energia, água e carbono, incluindo fontes, perdas e transferências internas.
- [ ] **F3 — Calcular fusão rasa pela estrutura térmica da litosfera.**
  Após F1 e F2, estimar a base da placa fria pelo perfil de temperatura e
  pressão. Integrar a fusão na coluna por profundidade física. Testar uma
  coluna fria e outra ascendente em várias malhas. Aprovar quando o erro
  frente à coluna fina diminuir com refinamento e os balanços fecharem.
  Repetir F1 e documentar qualquer divergência global remanescente.

#### G · P1 · Acelerar a evolução com resolução adaptativa

Depende da validação em F. O indicador principal é o tempo de execução para
a mesma idade e qualidade física. Contar também transferências CPU–GPU,
sincronização, redistribuição de blocos e gravação de resultados.

- [ ] **G1 — Medir o custo por processo e testar passos locais.** Manter
  um relógio comum e sincronizar os fluxos nas fronteiras de cada intervalo.
  Subdividir o passo onde a estabilidade exigir. Comparar com passo uniforme
  fino e demonstrar ganho líquido sem deriva dos balanços ou da idade final.
- [ ] **G2 — Implementar um nível de refinamento por blocos.** Após G1,
  seguir a seção 5. Começar com uma interface fixa e testar difusão e
  transporte através dela nos dois sentidos. Comparar massa, energia e erro
  com uma malha fina uniforme antes de mover os blocos.
- [ ] **G3 — Direcionar detalhe para regiões ativas.** Após G2, priorizar
  litosfera, gradientes, frentes de fusão e limites de placas. Permitir
  refinamento profundo quando necessário. Medir o custo de refinar e agregar.
  Só ativar por padrão se superar a referência uniforme em tempo total com
  erro dentro das tolerâncias de F e memória dentro do orçamento da seção 5.

#### H · P2 · Fazer a ruptura das placas responder às tensões

Depende de F e da validação das interfaces em G2. Usar os movimentos atuais
como controle para distinguir fratura física de artefatos da malha.

- [ ] **H1 — Modelar resistência, tensão e dano na litosfera.** Testar
  compressão, extensão e cisalhamento, incluindo um caso abaixo do limiar de
  ruptura. Verificar se o resultado persiste ao girar a malha e variar o passo.
- [ ] **H2 — Registrar falhas, eventos sísmicos e vulcanismo.** Após H1,
  associar eventos à queda de tensão e à disponibilidade de magma. Registrar
  posição, idade e energia liberada. Verificar o orçamento de energia e volume
  de magma e comparar mapas de eventos com os de deformação. Distinguir
  eventos parametrizados de ondas sísmicas resolvidas.

#### I · P2 · Ligar clima, água e transformação do relevo

Usar a erosão e a denudação existentes como controle. Iniciar I1 após F2
com relevo fixo. Integrar o relevo dinâmico após H1.

- [ ] **I1 — Resolver drenagem, bacias e transporte de sedimentos.**
  Encaminhar escoamento e sedimentos até lagos ou oceanos. Testar bacia
  fechada, saída ao mar e travessia da longitude zero. Conferir água e volume
  de rocha entre origem e depósito, sem duplicar a denudação existente.
- [ ] **I2 — Acoplar precipitação, oceanos e gelo regional.** Após I1,
  distribuir umidade e calor, testar congelamento e degelo e comparar médias
  com o clima global. Fechar água e energia durante um ciclo completo.
- [ ] **I3 — Rastrear concentração mineral.** Após I1 e H2, acompanhar um
  elemento traçador da fonte magmática à deposição. Conferir o inventário
  total e mostrar a concentração em mapa antes de ampliar a química.

#### J · P3 · Integrar a exploração visual e a comparação de execuções

Os diagnósticos visuais acompanham todas as etapas. Integrar a interface
progressivamente quando os campos de cada módulo estiverem disponíveis.

- [ ] **J1 — Sincronizar globo, cortes e séries temporais.** Usar os dados
  de F1. Selecionar uma idade e inspecionar temperatura, composição, relevo
  e água na mesma posição. Conferir os valores contra o snapshot salvo e
  navegar sem recalcular a simulação.
- [ ] **J2 — Comparar planetas e inspecionar refinamento e eventos.**
  Após J1, G3 e H2, exibir duas execuções na mesma idade, com unidades,
  escalas comuns, níveis de malha e eventos. Exportar imagem ou vídeo com
  configuração e semente. Testar idades ausentes sem apresentar um quadro
  aproximado como se fosse exato.

## 10. Verificação, validação e avaliação da emergência

### 10.1 Invariantes e testes

- Massa/elementos: soma global por espécie e por elemento, tolerância escalada ao erro numérico; contabilizar reações nucleares e perdas.
- Energia: comparar inventário inicial, fontes e fluxos externos; não confundir temperatura média com energia conservada.
- Positividade e consistência: massas >=0, frações somam 1 quando aplicável; ausência de NaN/Inf internos.
- Fluxos por face, refluxing coarse–fine e equilíbrio hidrostático sem movimento espúrio.
- Teste de difusão com solução conhecida, transporte com perfil conservado, partição e reação em célula fechada.
- Comparar CPU/GPU com tolerância; verificar determinismo da mesma configuração no backend suportado.
- Checkpoint e retomada, integridade de snapshots, estabilidade de renderização, histórico sem duplicação.
- Sensibilidade à ordem dos operadores, resolução, timestep, tamanho de bloco, seed e orçamento de atenção.

### 10.2 Complexidade e plausibilidade

Não usar aparência visual como único critério. Métricas: diferenciação radial, distribuição de altitudes (hipsometria), áreas de continentes/oceanos, espectro espacial/topografia, autocorrelação/variogramas químicos, associação entre elementos, informação mútua, distribuição de tamanhos de concentrações, rede de drenagem, placas e velocidades, fluxos térmicos e condições climáticas. Comparar qualitativamente e, onde possível, quantitativamente com referências terrestres/planetárias, considerando viés observacional. Entropia sozinha não distingue estrutura de ruído.

Executar múltiplas seeds, perturbações iniciais e combinações de parâmetros; registrar também resultados sem continentes/placas/água. Não calibrar somente contra os planetas visualmente bem-sucedidos. Comparar o método adaptativo com malhas uniformes de referência em domínios menores e diferentes estratégias (uniforme, criticidade determinística, criticidade probabilística, com/sem fechamento). Avaliar erro, memória, tempo e persistência de estruturas. Posteriormente usar análise de sensibilidade, inferência por simulação ou ABC para buscar famílias de parâmetros plausíveis; o problema inverso pode ser não identificável.

## 11. Riscos e decisões abertas

| Risco | Mitigação |
|---|---|
| Regras produzem ruído ou padrões artificiais de grade | variar resolução, orientação, stencils e seeds |
| Tectônica não emerge | registrar tampa estagnada, testar enfraquecimento e solver mecânico |
| Afinidades arbitrárias geram mineralização irreal | usar dados de equilíbrio/partição e testar conservação |
| História fina perdida ao agregar | memória comprimida, persistência de estruturas e avaliação de incerteza |
| AMR economiza RAM mas custa tempo excessivo | subcycling, solver adequado, orçamento de operações e benchmarks |
| Superfície desconectada da geodinâmica | fluxos conservativos e interfaces explícitas |
| Vídeo bonito sem validade | separação de cor natural/falsas cores e métricas físicas |
| Habitabilidade aparente sem clima consistente | limitar afirmações e testar balanços água/energia/atmosfera |

Decisões a validar antes de produção: solver de pressão/momento, esquema de entalpia, conjunto mínimo de minerais, parâmetros de reologia, geometria da superfície, intervalos temporais reais, estratégia de fechamento, persistência fina, compressão e backend GPU. O orçamento de 20 GB é uma meta de trabalho, não alocação garantida. Não converter iterações adimensionais para bilhões de anos sem calibração.

## 12. MVP entregue com este plano

`PlanetGenesis.jl` versão inicial tem malha circular 2D, composição metal/silicato, inicialização por seed, resfriamento por difusão, fração líquida baseada em dois limiares e troca conservativa que favorece migração metálica radial em regiões móveis. Não calcula gravidade/pressão/momento, temperatura absoluta, calor latente, convecção real, química completa ou superfície geográfica. O raio normalizado e a preferência inward são heurísticas. O transporte troca metal por silicato em células de capacidade fixa; não representa mudança de volume. A aleatoriedade atua na inicialização. Os passos são adimensionais. O balanço térmico do MVP é uma aproximação, não um balanço energético termodinâmico.

O código contém testes de reprodução, limites, conservação, tendência de resfriamento e segregação e retomada por snapshot. O script Makie renderiza os estados em três mapas científicos de falsas cores. Nenhum vídeo é incluído como resultado executado: Julia não estava instalada no ambiente de criação e os testes/renderer precisam ser executados localmente. Consultar README para comandos.

Primeiro experimento: comparar seeds e taxas de resfriamento/segregação; verificar se o centro enriquece e se a borda perde mobilidade sem prescrever uma região central. Em seguida acrescentar solver de convecção e balanço de energia antes de ampliar o catálogo químico. Manter o protótipo como teste de regressão mesmo depois de substituí-lo por física mais sofisticada.

## 13. Referências técnicas iniciais

- Makie, animações e `record`: https://docs.makie.org/stable/documentation/animation/
- GLMakie: https://docs.makie.org/stable/documentation/backends/glmakie/
- KernelAbstractions: https://juliagpu.github.io/KernelAbstractions.jl/
- HDF5.jl (datasets, chunks e compressão): https://juliaio.github.io/HDF5.jl/stable/
- ASPECT, código de referência em geodinâmica e AMR: https://aspect.geodynamics.org/
- ASPECT, critérios de refinamento: https://aspect.geodynamics.org/doc/doxygen/group__MeshRefinement.html
- Kevrekidis et al., *Equation-Free, Coarse-Grained Multiscale Computation* — linha de pesquisa para estudar fechamento e patch dynamics (referência conceitual; aprofundar antes de implementar).

As referências são pontos de partida para implementação; não validam por si mesmas as heurísticas ou a capacidade de gerar planetas habitáveis.

### Adendo de 15/12/2026 — rotação na fase 2

Antecipar a rotação antes da química de volume. Evoluir o giro global sem
torque externo pela redistribuição da massa, medir a redução equatorial da
gravidade e verificar o desvio de Coriolis no escoamento relativo. Critérios
de aceite iniciais: recuperar exatamente o modelo anterior com giro zero,
inverter o desvio lateral com a rotação, preservar o repouso em condições
simétricas e conferir os balanços de massa, calor e momento angular axial
do giro rígido. Comparar com o mesmo estado sob força centrífuga isolada.

Posteriormente, avaliar a forma de equilíbrio com superfície livre, transporte
de momento angular pelo fluido e escalas físicas de rotação e arrasto.
Translação, obliquidade, fluxo estelar e dissipação de marés ficam para os
módulos orbital e ambiental. Não atribuir aquecimento ao efeito de Coriolis.
