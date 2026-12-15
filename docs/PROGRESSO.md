# Validação do volume planetário — 15/12/2026

## Fase 2 em andamento

- Esfera cartesiana de raio unitário. O limite explícito de difusão e das trocas é 1/6. A máscara aproxima a fronteira por degraus. A troca metal/silicato usa capacidade unitária e gravidade linear com a distância ao centro, compatível com a aproximação de densidade média constante. A densidade real de um núcleo metálico não está representada.
- Darcy–Boussinesq. O empuxo térmico radial é projetado no espaço de fluxos sem divergência, em faces entre células acima do solidus. A pressão dinâmica é determinada até uma constante em cada região conectada. A pressão hidrostática é diagnóstica. A permeabilidade uniforme da região móvel e o bloqueio no solidus simplificam a reologia. Darcy descreve arrasto em meio poroso e não resolve as tensões viscosas do manto. [Equações de referência](https://doi.org/10.1007/s11242-020-01536-4).
- Energia térmica adimensional por célula H = T + L f(T). A condução calcula fluxos pela diferença de T e atualiza H. A advecção transporta H e metal com o mesmo fluxo. Não há fontes radioativas, dissipação da energia de diferenciação ou calor de reação. A perda externa é medida por face.
- Teste radial com T = sinc(r) exp(−π²t), raio unitário, difusividade unitária e t = 1/256. Erro relativo L2 de 2,659%, 1,653% e 0,856% em 16³, 32³ e 64³. Essa convergência vale para difusão isolada. A fronteira numérica impõe temperatura externa nos vizinhos da máscara.
- Os testes cobrem repouso, aquecimento localizado em três direções, conservação, fronteira sólida, inversão de entalpia e retomada. A validação da convecção em 3D permanece parcial.
- Em 64³ com 60 passos e L = 0, temperatura média final 0,76954 e raio médio metálico 0,69083. A segregação é uma regra de transporte prescrita. Uma redução do raio por si só não valida a formação de um núcleo real.

## Protocolo de comparação

O script examples/validate_volume.jl recebe uma pasta nova e o limite de tempo em segundos Unix. A configuração base é copiada para essa pasta. Cada linha em results.csv substitui seed, steps, buoyancy, latent_heat e segregation da base. Cada caso completa 240 passos. Erros de calor e metal são máximos relativos ao inventário inicial ao longo da execução. Comparar somente grupos completos de cinco execuções com a mesma seed. Valores de parâmetros são experimentais. O histórico não equivale a tempo geológico calibrado.

## Comparação numérica e efeito da malha

Em uma esfera de raio unitário com empuxo b = z(x,y,z), a solução de Darcy
é p = z(2r²−1)/5 e u = b − ∇p. Ela satisfaz Δp = 4z e fluxo normal nulo.
O erro relativo L2 de velocidade caiu de 22,55% em 16³ para 14,42% em
32³, 9,48% em 64³ e 6,41% em 128³. Para r < 0,9, o erro em 64³ foi
3,30%. Na borda foi 14,33%. Em 128³ foram 1,57% e 9,72%, respectivamente.
Em 128³ também foram testados difusão e oito passos acoplados, sem evolução longa.

A redução do passo por fator quatro em 64³, mantendo o intervalo total,
mudou a temperatura média de 0,52503 para 0,51881 e o raio médio do metal
de 0,69154 para 0,69208. Estes valores usam a configuração de entalpia,
com mobilidade uniforme e sem correção do estado de referência.

### Controle sem ruído

A velocidade RMS no passo 240 foi 0,02360 no controle sem ruído e 0,02375 com
ruído de amplitude 0,02 (mobilidade variável, seed 42). A borda em degraus
produz variações de temperatura que quebram a simetria esférica, mesmo
partindo de um campo uniforme. A instabilidade convectiva pode amplificar
essas variações. A semelhança dos módulos não mede a fração espúria do
vetor velocidade. Não usar a intensidade do caso direto como medida isolada
de convecção física.

Para a condição inicial homogênea com pequenas perturbações, o experimento
`step_referenced!` evolui uma segunda esfera sem ruído, apenas com condução e
calor latente. Calcula o empuxo pela diferença entre a temperatura e esse
fundo, em vez de tratar o resfriamento discretizado como força motriz.
O controle sem perturbações ficou em repouso exato nos 1.200 passos. Essa
subtração elimina também qualquer contribuição não radial do próprio fundo.
Não aplicar a uma fronteira fisicamente heterogênea ou a uma distribuição
inicial arbitrária sem formular outra referência. O custo inclui a segunda
esfera. Um método geométrico de fronteira continua necessário para produção.

### Mobilidade e calor latente

O parâmetro mobility_floor define a razão de mobilidade logo acima do solidus
em relação à fase líquida. A interpolação é exponencial em 1−f e a média nas
faces é harmônica. Abaixo do solidus o fluxo é bloqueado. O valor 0,1 é um
ensaio de sensibilidade e não uma viscosidade medida. Esta escolha afeta
a convecção do material como um todo. A troca metal/silicato continua
dependente da fração líquida segundo a regra do protótipo.

## Primeiros testes da fase 3

Partição em equilíbrio de um traçador diluído entre metal, silicato sólido e
silicato líquido. Sem metal, a concentração no líquido segue C0/(D+F(1−D))
para F positivo, conforme a [formulação de fusão em equilíbrio](https://courses.washington.edu/ess212/Lecture_files/Chapter07.pdf).
A função retorna inventários. Os experimentos usam razões hipotéticas,
sem atribuir um traçador sintético a um minério real.

Os traçadores passivos acompanham a advecção e as trocas metal/silicato.
As fases sólida e líquida do silicato não têm transporte independente.
O teste com afinidade metálica 20, neutra 1 e afinidade metálica 0,01
produziu raios médios 0,614, 0,750 e 0,818 no passo 240 do modelo direto.
A configuração de referência ainda não é usada nesse experimento.

A rede estequiométrica em célula fechada verifica B A = 0 em aritmética
inteira e limita reações concorrentes pelos reagentes disponíveis.
Os exemplos com MgO e SiO2 testam contabilidade química. Não determinam
a estabilidade mineral, a velocidade da reação nem o calor de reação.
Nenhuma reação é aplicada automaticamente ao volume.

## Controle de referência e tempo

Na execução corrigida de 64³, a fração líquida média no passo equivalente a
240 foi 0,620612, 0,620900 e 0,621049 para passos relativos 1, 1/2 e 1/4.
Os arquivos de referência incluem três sementes perturbadas e um controle
sem ruído. No passo 1.200 as frações líquidas das sementes 42, 43 e 44 foram
14,09%, 13,99% e 14,14%. O controle simétrico teve 14,83%. A correção
é experimental. Uma malha cartesiana ainda pode orientar estruturas.

Repetimos a semente 42 com três traçadores passivos. Nos 21 estados salvos,
os campos de temperatura e metal foram idênticos aos do controle perturbado
sem traçadores. No passo 1.200 os raios médios foram 0,5715 (afinidade
metálica), 0,7502 (neutro) e 0,8390 (afinidade por silicato).

## Aquecimento radiogênico opcional

A configuração radiogenic.toml especifica uma potência inicial por unidade de
massa de silicato e uma meia-vida efetiva em passos. A contribuição integrada
no passo i é P0 exp(−λi) (1−exp(−λ))/λ, com λ = ln(2)/meia-vida.
A hipótese de trabalho é um emissor homogêneo por massa de silicato, sem
partição química adicional. O metal não é aquecido diretamente pela fonte.
A referência segue a segregação de fundo para manter repouso no caso sem
perturbações. A potência 0,0001 e a meia-vida de 1.200 passos foram escolhidas
para medir sensibilidade. Não representam um isótopo específico nem uma
idade. A referência física para as fontes é a [síntese do USGS](https://www.usgs.gov/observatories/yvo/news/hydrothermal-systems-heated-byradioactivity).

| Medida no passo 1.200, semente 42 | Sem fonte | Com fonte |
|---|---:|---:|
| Temperatura média | 0,27343 | 0,28639 |
| Temperatura em r ≤ 0,1 | 0,64458 | 0,64732 |
| Fração líquida global | 14,09% | 15,71% |
| Fração líquida em r ≤ 0,1 | 98,19% | 99,11% |
| Parcela do metal em r > 0,5 | 59,16% | 59,62% |

A mesma curva de fusão serve a todas as células. A fração líquida é um
diagnóstico aproximado. Não é uma medida de volume de núcleo líquido.
A [dependência da fusão em relação à pressão](https://scienceline.ucsb.edu/getkey.php?key=3659)
ainda precisa ser incorporada junto com a composição. A pressão estática
não fornece energia continuamente. A variação de energia potencial da
segregação foi explorada apenas em heat_study.jl, sem convecção, com uma
redistribuição aproximada por massa de metal. Não foi ativada no cálculo
radiogênico nem no protótipo.

O próximo passo do plano é relacionar escalas térmicas, pressão, propriedades
de fusão e composição antes de atribuir duração geológica aos passos.
Ajustar o resultado para parecer a Terra ocultaria erros de calibração.

## Séries completas em 64³

As séries abaixo usam 240 passos do cálculo direto, antes da subtração da
referência condutiva. São controles numéricos para comparação futura.
Não misturar suas médias com o experimento de 1.200 passos.

| Variação em relação ao caso base | Sementes | T média | Raio médio do metal | Fração líquida |
|---|---:|---:|---:|---:|
| Empuxo 2, calor latente 0,3 e segregação 0,08 | 30 | 0,52525 | 0,69126 | 0,58717 |
| Sem empuxo | 30 | 0,59755 | 0,57835 | 0,62042 |
| Sem calor latente | 30 | 0,52790 | 0,66386 | 0,54907 |
| Sem segregação dirigida | 30 | 0,52525 | 0,75022 | 0,58717 |
| Sem empuxo e sem calor latente | 30 | 0,55841 | 0,58398 | 0,55555 |

Uma segunda série repetiu as sementes 42 a 51 com quatro mobilidades mínimas.
Para 1, 0,5, 0,25 e 0,1, as médias de temperatura foram 0,52525, 0,56440,
0,58538 e 0,59335. O máximo relativo de erro térmico nas duas séries foi
5,02 × 10⁻¹⁴ e o de massa metálica 3,54 × 10⁻¹⁶. Dados gerados em
simulations/paired64/results.csv e simulations/mobility_study/results.csv.
Os limites medem conservação numérica. Não asseguram que a lei de mobilidade
ou a taxa de segregação sejam apropriadas para um planeta real.

## Verificações finais da fonte

Em 64³, o cubo contém 262.144 células e a máscara esférica ativa 137.376.
Os cortes no plano XY têm resolução 64 × 64. Se a esfera tivesse o diâmetro
terrestre de 12.742 km usado no plano, a largura de célula seria de cerca
de 199 km. Não é possível resolver a espessura de crostas finas nesse volume.

Em check_radiogenic.jl, os 1.200 passos sem ruído mantiveram velocidade
exatamente zero e erro relativo máximo de balanço térmico de 2,27 × 10⁻¹².
A fonte acumulada coincidiu com a integral analítica a 6,67 × 10⁻¹⁶ de erro
relativo. Em radio_dt.jl, dobrar o número de passos no mesmo intervalo de
120 passos originais, também ajustando a potência e a meia-vida, alterou
a temperatura média em 0,000131, o raio médio metálico em 0,000177 e a fração
líquida em 0,000358. Esse ensaio não estabelece convergência espacial.

Para reproduzir os testes específicos, execute na raiz com o ambiente do projeto.

```sh
julia --project=. examples/check_radiogenic.jl
julia --project=. examples/radio_dt.jl simulations/radiogenic64
```

## Custo de resolução

| Grade | Células ativas | Largura se o diâmetro for 12.742 km | Erro L2 da difusão | Erro L2 da velocidade | Tempo médio por passo acoplado |
|---|---:|---:|---:|---:|---:|
| 64³ | 137.376 | 199,09 km | 0,856% | 9,48% | 0,358 s |
| 128³ | 1.099.136 | 99,55 km | 0,457% | 6,41% | 4,676 s |

Médias dos oito primeiros passos com referência condutiva, sem fonte
radioativa, nesta máquina. Todos passaram nas verificações de conservação.
A razão de tempo foi 13,05 por passo. O custo por intervalo físico pode
crescer mais, pois a difusão explícita exige passos menores em malhas finas.
Os tempos não incluem renderização. Os bytes em cost.csv representam
alocações acumuladas por passo, não pico de memória. Scripts grid_check.jl
e volume_cost.jl em examples. A série completa permanece em 64³.

## Acoplamento radial experimental

InteriorModel parametriza a densidade pela mistura de volumes específicos
e por um fator exponencial em temperatura e pressão. A razão metal/silicato
2, expansão 0,03 e compressibilidade 0,1 são valores exploratórios.
O modelo mantém massa e raio globais fixos. Normaliza a densidade média
ponderada pelo volume das cascas para 1. O transporte mantém capacidade
unitária por célula. A densidade efetiva não substitui os inventários.

A cada passo, interior_fields agrupa a esfera em N/2 cascas. Integra a massa
do centro para fora, g = M(r)/r² e dP/dr = −ρg a partir da superfície com
P(1)=0. A iteração atualiza a compressão até a variação máxima de pressão
ficar abaixo de 1e−11. A gravidade radial resultante escala o empuxo e a
segregação. A pressão de projeção continua distinta da pressão hidrostática.
O método ignora componentes não radiais do campo e não modela contração
ou calor de compressão. A fusão ainda usa os limiares originais.

Na semente 42 em 64³, a pressão central foi de 0,51036 para 0,58433 em 120
passos. Com a mesma fonte, a temperatura final média passou de 0,71216 no
controle para 0,71212 e o raio médio metálico de 0,64067 para 0,63452.
A gravidade superficial permaneceu unitária por construção. A suíte inclui
esfera uniforme, solução de duas camadas, repouso e balanços.

## Rotação axial experimental

O eixo é Z, o raio, a massa e a gravidade na superfície sem rotação são
unitários. O parâmetro omega é dado em unidades de √(GM/R³). O tempo de
arrasto é medido na unidade inversa. Os valores 0,15 e 0,5 são experimentais.
O período não é calibrado em horas. Não identificar o tempo de arrasto
com o passo térmico.

Em cada etapa, calcula-se I pela soma de ρ(x²+y²) dividida pela soma de ρ.
O momento angular inicial L fica em spin.toml. A iteração entre Ω = L/I e
a estrutura radial permite que a concentração de massa acelere o giro. A
aceleração centrífuga Ω²(x,y,0) reduz a gravidade horizontal na segregação
e no empuxo. Na pressão de fundo usa-se sua componente radial média
2Ω²r/3. Não há achatamento, marés ou torque externo. Conserva-se L do giro
rígido. Não se calcula o transporte do momento angular relativo do fluido
nem a conversão da energia de rotação em calor.

No referencial girante, o termo de Coriolis acrescenta 2Ωτ(u_y,−u_x,0)
à força motriz antes de aplicar a mobilidade. Cada correção é projetada
para ter divergência nula. A interpolação de velocidades transversais usa
pares de operadores transpostos. A série exige |2Ωτ| < 0,8 nesta implementação.
O critério de parada é uma correção menor que 10⁻⁶ do pico inicial, com piso
de 10⁻¹¹. O regime de rotação forte requer outro método de solução.
Referência para a [lei de Darcy em referencial girante](https://onlinelibrary.wiley.com/doi/full/10.1002/mma.70807).

A comparação em rotacao.html usa o mesmo passo e a mesma escala em cada
par. Os vetores são recalculados nos snapshots, com o fluxo de giro rígido
excluído. O desvio térmico é relativo à esfera de condução de cada ensaio.
A faixa do desvio e a escala vetorial variam no tempo. O teste check_rotation.jl
mantém o estado e a centrífuga fixos e compara o fluxo com e sem Coriolis.

Em 120 passos de 64³, semente 42, a velocidade angular foi de 0,15 para
0,15714, e I de 0,39794 para 0,37986, com L = 0,05969115. A pressão
central final foi 0,57418 contra 0,58433 no controle. O raio médio metálico
foi 0,63606 contra 0,63452. No último estado, isolar o termo de Coriolis
mudou o campo vetorial em 8,50% na norma L2 relativa. A magnitude RMS
caiu somente 0,34%. O teste de retomada do passo 60 reproduziu exatamente
a temperatura e o metal no passo 70 em ambas as esferas.

## Fusão por material e pressão

A etapa opcional step_melting! emprega duas famílias com intervalos lineares
de fusão. Para cada material j, a temperatura inicial de fusão vale
Sⱼ(P,x) = Sⱼ₀ + kⱼ P − dⱼ x. A temperatura final recebe o mesmo deslocamento,
mantendo a largura constante. Entre os limites, a fração fundida cresce
linearmente. A pressão é a estimativa hidrostática média das cascas, incluindo
o efeito médio da rotação. Não usar a pressão de projeção da velocidade.

A proporção metálica m evolui em cada célula. A fração líquida em massa
é m fₘ + (1−m) fₛ. Os solutos experimentais têm frações fixas dentro de cada
família (0,05 no metal e 0,005 no silicato). São parâmetros de sensibilidade.
Não há balanço independente de S ou H₂O no volume. As tendências qualitativas
têm como referências [experimentos em Fe–S](https://doi.org/10.1088/1361-648X/ac8263)
e [fusão de manto hidratado](https://doi.org/10.1029/2002GC000433).
Os coeficientes adimensionais não são ajustes a esses dados. A aproximação
linear não representa eutéticos, transições de alta pressão ou todas as
composições possíveis.

Com capacidade térmica unitária e calor latente comum L preservado do controle,
H = T + L [m fₘ + (1−m) fₛ]. A condução atualiza H pelos fluxos de temperatura.
A inversão usa os trechos lineares de H e repete o cálculo hidrostático
até que a variação local máxima de T fique abaixo de 10⁻¹². A advecção
transporta H e metal. A mobilidade da mistura usa a fração líquida total.
A troca relativa com o silicato é limitada pelo metal fundido disponível
na célula doadora. O fluxo de energia carrega a entalpia do metal líquido
e desconta a entalpia do silicato que retorna. As duas parcelas são
debitadas e creditadas em faces compartilhadas.

O controle anterior mantém uma curva e a regra original de transporte.
A comparação mede o efeito conjunto da nova fusão, mobilidade e transferência
de entalpia. Não isola uma única propriedade. Os resultados representam
um ensaio curto de 120 passos, sem duração calibrada em anos.

Em 64³, semente 42, passo 120, a fração líquida em massa da esfera foi
74,31% no controle e 74,07% com as novas curvas. Do inventário de metal,
92,09% estava fundido. Do inventário de silicato, 66,35%. A temperatura
média passou de 0,71214 para 0,71094. O teste de retomada em 12³ reproduziu
exatamente as temperaturas e a composição das duas esferas.
