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

## Decaimento ligado à química

`DecayChain` liga uma fonte de calor a um par de traçadores pai → filho. Em cada
célula, o pai decai por exp(−λ dt) com λ = ln 2 / meia-vida. O inventário decaído
vai para o filho, e o calor `heat × decaído` entra na entalpia da própria célula.
Os testes verificam o decaimento exato, a soma pai + filho constante, a
equivalência entre dividir ou não o intervalo e o fechamento do balanço térmico
em passos acoplados com convecção. Os emissores são hipotéticos. A afinidade usa
a partição de equilíbrio dos traçadores passivos. Sólido e líquido do silicato
ainda não se movem um em relação ao outro, por isso a incompatibilidade (preferência
pelo líquido) não altera o transporte.

Experimento em examples/decay.jl: 64³, semente 42, configuração mobility.toml e
240 passos do modelo direto. O inventário inicial do pai é igual nos três
emissores, com potência inicial 7 × 10⁻⁴ por célula e passo e meia-vida de 240
passos. Valores no passo 240:

| Empuxo composicional | Caso | T média | T em r ≤ 0,3 | Raio médio do metal | Raio médio do pai | Metal: radial / lateral |
|---|---|---:|---:|---:|---:|---:|
| 0 | sem fonte | 0,59336 | 0,99519 | 0,59027 | — | 0,906 / 0,365 |
| 0 | siderófilo (20) | 0,66523 | 1,16806 | 0,62951 | 0,6475 | 0,646 / 0,511 |
| 0 | neutro (1) | 0,65796 | 1,11271 | 0,61324 | 0,7502 | 0,740 / 0,497 |
| 0 | litófilo (0,01) | 0,65346 | 1,08261 | 0,60509 | 0,8115 | 0,793 / 0,474 |
| 8 | sem fonte | 0,59632 | 0,99588 | 0,57885 | — | 1,025 / 0,087 |
| 8 | siderófilo (20) | 0,68279 | 1,18129 | 0,57800 | 0,6039 | 1,029 / 0,088 |
| 8 | neutro (1) | 0,66810 | 1,11687 | 0,57776 | 0,7502 | 1,030 / 0,088 |
| 8 | litófilo (0,01) | 0,66077 | 1,08485 | 0,57764 | 0,8231 | 1,031 / 0,088 |

A coluna radial/lateral é `heterogeneity(s, s.metal)` em relação à média global.
Na partida, o ruído dá 0,0005 / 0,039.

**Artefato identificado sem empuxo composicional.** Com empuxo só térmico, a fonte
siderófila afastou o metal do centro (0,630 contra 0,590). Sem convecção
(buoyancy = 0), os três casos terminaram com raio 0,578, iguais entre si. A causa é
que o metal aquecido ganhava empuxo positivo, porque o modelo não representava
o peso do próprio metal. Com `compositional_buoyancy = 8`, a diferença desaparece:
raios entre 0,5776 e 0,5789. A heterogeneidade lateral do metal cai para 0,088 e a
radial aumenta, ou seja, o metal se organiza em camadas. Resultados térmicos com
empuxo composicional 0 continuam idênticos bit a bit aos das versões anteriores.

O calor segue a química, como esperado. O emissor siderófilo concentra-se no
metal (correlação pai–metal 0,99998) e aquece o centro, com T = 1,181 em r ≤ 0,3.
O litófilo fica no silicato externo (correlação −0,99994; raio médio do pai 0,823)
e aquece menos o centro, com T = 1,085. O neutro permanece uniforme: o raio
médio do pai é 0,7502 em todos os passos, um teste de que o transporte não cria
concentração espúria.

**Limites.** O coeficiente 8 é um ensaio de sensibilidade. Com os parâmetros
exploratórios do InteriorModel (razão de densidade 2, expansão 0,03), a razão
física entre os empuxos composicional e térmico seria da ordem de 0,69 / 0,03 ≈ 23,
o que daria um coeficiente de cerca de 46. Em 32³ esse valor gerou fluxos fortes e
mais mistura numérica do esquema upwind: o raio do metal subiu para 0,587. O
efeito do artefato também depende da resolução: em 32³ a diferença entre siderófilo
e sem fonte foi de apenas 0,0002. Antes de calibrar o coeficiente, é preciso um esquema de advecção
menos difusivo e uma comparação 64³ × 128³.

A subtração do empuxo composicional usa a média sobre as células com o mesmo
n²r², que é um inteiro. Qualquer estratificação radial, estável ou invertida, fica
em equilíbrio discreto. Uma instabilidade de Rayleigh–Taylor só cresce a partir de
perturbações laterais, que o ruído inicial fornece. Em grupos pequenos (8 a 48
células perto do centro), parte do ruído é absorvida pela média. A temperatura
continua usando a esfera de referência condutiva, e não essa subtração.

## Calibração do empuxo composicional (GPU, 64³ e 128³)

`gpu/calibration.jl` repete o experimento de decaimento (sem fonte × emissor
siderófilo) para coeficientes 0, 8, 23 e 46, advecção upwind e limitada (van Leer),
em 64³ (240 passos) e 128³ (960 passos com dt = ¼, mesmo intervalo de modelo).
Tudo roda na GPU em Float32. O artefato é r_metal(siderófilo) − r_metal(sem fonte).

| Malha | Advecção | cb = 0 | cb = 8 | cb = 23 | cb = 46 |
|---|---|---:|---:|---:|---:|
| 64³ | upwind | +0,0393 | −0,0009 | −0,0011 | +0,0006 |
| 64³ | limitada | +0,0495 | −0,0008 | −0,0007 | +0,0010 |
| 128³ | upwind | +0,0215 | −0,0005 | −0,0006 | −0,0006 |
| 128³ | limitada | +0,0310 | −0,0005 | −0,0006 | −0,0006 |

Raio médio do metal sem fonte, passo final:

| Malha | Advecção | cb = 0 | cb = 8 | cb = 23 | cb = 46 |
|---|---|---:|---:|---:|---:|
| 64³ | upwind | 0,5902 | 0,5789 | 0,5801 | 0,5922 |
| 64³ | limitada | 0,5889 | 0,5784 | 0,5804 | 0,5915 |
| 128³ | upwind | 0,5773 | 0,5756 | 0,5757 | 0,5757 |
| 128³ | limitada | 0,5781 | 0,5754 | 0,5754 | 0,5754 |

Conclusões:
- Qualquer coeficiente ≥ 8 elimina o artefato nas duas malhas e nos dois esquemas.
- Em 128³ o resultado fica **insensível ao coeficiente entre 8 e 46** (variação de
  0,0001 no raio) e ao esquema de advecção (≤ 0,0003). Em 64³, o coeficiente 46
  ainda desloca o raio em +0,013: esse valor exige 128³. O valor físico estimado
  (~46) pode ser usado em 128³. Em 64³, use 8–23.
- Sem empuxo composicional, o artefato diminui com a malha (0,039 → 0,021), mas
  persiste e piora com o esquema menos difusivo. É um defeito físico do modelo
  só térmico, não um efeito numérico.
- O calor central do siderófilo é robusto: T(r ≤ 0,3) = 1,18 em todos os casos
  com cb ≥ 8.

**Precisão em Float32.** A massa de metal se conserva em 10⁻⁸. Com o CG/Jacobi
original, o traçador neutro desviou até 3% em 128³, porque a tolerância
pré-condicionada deixava divergência residual. Com o multigrid (tolerância no
resíduo verdadeiro, 4 iterações), o desvio após 60 passos caiu para 6 × 10⁻⁵.
A varredura de 128³ acima ainda usou o solver antigo. Seus raios concordam com o
novo caminho implícito a 4 × 10⁻⁴: com cb = 8, 0,57556/0,57502 (explícito, dt = ¼)
contra 0,57516/0,57460 (implícito, dt = ½) e 0,57512/0,57457 (implícito, dt = 1).

## Etapa A — modo físico calibrado (tempo em anos)

`PhysicalPlanet` (src/Physical.jl) reúne propriedades SI de um planeta tipo
Terra e as converte para o modelo: temperatura em unidades de 1000 K, pressão
em ρ̄ g R (≈ 345 GPa), tempo em anos. `device_run(...; physical=p)` ativa na GPU:

- condução implícita com condutividade por material (silicato 4, metal 40 W/m/K);
- convecção parametrizada pela teoria do comprimento de mistura (limites viscoso e
  inercial) sobre a temperatura potencial θ = T − Γ(P), calculada do perfil
  radial médio por camada; o comprimento de mistura é a distância à borda da
  camada (superfície ou limite núcleo–manto), que vira camada-limite condutiva;
- viscosidade do silicato por temperatura homóloga, η = η_s exp(A (T_sol(P)/T − 1)),
  com transição reológica em 40% de fundido;
- curvas de fusão com quebra de inclinação (`MeltCurve(...; knee, upper)`);
- metal afundando à velocidade de Stokes (gotas no magma, diápiros de 50 km no
  sólido), limitada a meia célula por passo, liberando a energia potencial como calor;
- perda de calor pela superfície limitada por radiação cinza com emissividade
  efetiva 3×10⁻⁴ (substituta da atmosfera até a etapa C);
- calor radiogênico de U-238, U-235, Th-232 e K-40 com abundâncias da Terra silicatada;
- passo adaptativo (20 K e 5% de metal por passo).

Testes: conservação de energia (fechado, com fonte e com perda) e de metal, em
Float64 no backend CPU; formação do núcleo também em Float32 no Metal.

Resultado em 64³ (`gpu/earth.jl`, 3746 passos, 80 s no M5 Pro):

| | modelo | Terra |
|:--|--:|--:|
| aquecimento pela formação do núcleo | ~2500 K | 1500–2300 K |
| solidificação do oceano de magma | ~1 milhão de anos | 1–100 milhões de anos |
| pressão central / no limite núcleo–manto | 360 / 133 GPa | 364 / 136 GPa |
| fluxo de calor atual | 38 TW | 47 TW |
| manto a 61 GPa | 1930 K | ~2100 K |
| topo do núcleo | ~4000 K | ~4000 K |
| núcleo externo | líquido | líquido |
| raio do núcleo interno | 0,47 R | 0,19 R |

O núcleo interno sai grande demais: a capacidade térmica volumétrica é
uniforme (o ferro tem ~1,6× a do manto) e o metal usa o mesmo calor latente do
silicato, então o núcleo esfria rápido demais nos últimos 2 bilhões de anos.
Em 32³ (camadas-limite de 400 km), o núcleo interno fica em 0,21 R: as
camadas-limite são de uma célula, então o resultado depende da resolução.

## Etapa B — voláteis, desgaseificação e crosta primária

`PhysicalPlanet.volatiles` traz H₂O (1000 ppm, ~3 oceanos) e CO₂ (200 ppm) na
Terra silicatada, com coeficiente de partição sólido/fundido e solubilidade no
fundido x = c·p^e (H₂O: 6,8×10⁻⁸ p^0,7; CO₂: 4,4×10⁻¹² p; Lebrun et al. 2013).
As massas viajam como traçadores, então acompanham a contracorrente de silicato
quando o metal afunda (conservação em ~1e-7 em Float32, 1e-8 em Float64).

- Enquanto o oceano de magma (camadas, do topo para baixo, com fundido médio do
  silicato acima de 40%) chega à superfície, o fundido dele e a atmosfera ficam
  em equilíbrio de solubilidade (`degassed_mass`).
- Fora do oceano de magma, o fundido acima de 1% de porosidade é extraído no
  ritmo da percolação de Kozeny–Carman até a superfície, só onde P < 15 GPa
  (abaixo disso o fundido é mais denso que o resíduo). Abaixo de um oceano de
  magma ele se junta a ele; sem oceano, forma crosta, leva consigo o calor
  latente e sensível (heat pipe) e libera metade dos voláteis.
- A crosta é um mapa latitude × longitude (2n × 4n), projetado radialmente e
  reescalado para conservar exatamente o volume extraído.

Resultado em 64³ (`gpu/earth.jl`, 100 s): oceano de magma por ~1,5 milhão de
anos; atmosfera final de 234 bar de H₂O (~0,9 oceano atual) e 136 bar de CO₂;
crosta primária média de 90 km (37 km após o esgotamento da fonte, Etapa C). Ela é espessa (a crosta hadeana provavelmente
foi reciclada por delaminação, ainda ausente). Sem clima, a temperatura de
superfície ainda é a da célula do topo (200 km de espessura).

## Etapa C — clima, oceano de água e ciclo carbonato-silicato

`PhysicalPlanet.climate` (`Climate`, em `src/Climate.jl`) substitui a superfície
fixa a 300 K por um balanço global (0D):

- Sol jovem fraco (Gough 1981): 70% do fluxo atual na formação.
- Atmosfera cinza de H₂O e CO₂, τ = ((κ_w m_w^0,38)² + (κ_c m_c^0,45)²)^½. Ela foi
  calibrada para dar 288 K na Terra atual, um limite de estufa descontrolada de
  ~290 W/m² e ~600 K sob 100 bar de CO₂ com o Sol jovem. É uma parametrização,
  não transferência radiativa.
- Vapor em equilíbrio com o oceano (Clausius–Clapeyron, umidade 0,77). Acima do
  ponto crítico (647 K), toda a água fica na atmosfera.
- Intemperismo de Walker et al. (1981), só com água líquida, implícito no
  tempo. Os carbonatos voltam à atmosfera em ~1 bilhão de anos, mais rápido com
  maior fluxo de calor.
- O topo do interior perde calor pela camada-limite convectiva,
  q = 0,089·k·ΔT·(ρgαΔT/κη)^⅓, o que domina num oceano de magma. Esse fluxo
  entra em série com a resposta radiativa dOLR/dT, linearizada no passo
  implícito: é estável mesmo com condutâncias enormes.
- A extração de fundido esgota a fonte. Cada célula fornece até 20% de
  componente basáltico (`fertility`), o que limita a crosta primária.

Resultado em 64³ (`gpu/earth.jl`, 130 s):

- o oceano de magma dura ~10 mil anos;
- a superfície passa de ~830 K (atmosfera de vapor) a 339 K em 0,9 milhão de
  anos, quando a água condensa num oceano global de 1,5 km;
- o intemperismo prende ~134 bar de CO₂ como carbonatos;
- de 80 milhões de anos até hoje, a superfície fica entre 280 e 290 K, com
  água líquida e o CO₂ caindo à medida que o Sol aquece (termostato);
- crosta primária média de 37 km.

A célula de 200 km no topo encurta o oceano de magma em relação à literatura
(~1 milhão de anos).

## Etapa D — convecção do manto, placas, relevo e bacias oceânicas

A difusividade turbulenta das etapas anteriores transporta calor, mas deixa o
manto quase esférico: a variação lateral era de 4 a 13 K e seguia os eixos da
grade cúbica. O relevo precisa de convecção resolvida.

**Convecção** (`ext/device/tectonics.jl`). É fluxo de Darcy com a viscosidade
física, u = (ℓ²/η)(Δρg − ∇p), usado como substituto de Stokes. ℓ = 400 km
(`convection_length`) dá placas de 2–5 cm/ano.

- O empuxo é a anomalia lateral de temperatura potencial em relação à média da
  casca.
- A viscosidade tem piso de 1e20 Pa·s (astenosfera). Regiões mais fluidas
  continuam misturando pela difusividade turbulenta.
- O núcleo (célula com mais de 50% de metal) não participa.
- A energia é transportada como H − Γ, então o material que sobe esfria
  adiabaticamente.
- A projeção usa o multigrid já existente.

**Tampa móvel.** Onde há água líquida, a litosfera (150 km) é enfraquecida para
1e22 Pa·s. Sem água, a viscosidade de 1e25 deixa uma tampa estagnada. Esse
vínculo entre água e tectônica de placas é uma hipótese da literatura, imposta
aqui como regra.

**Superfície** (`src/Tectonics.jl`, testável no host). A velocidade tangencial
das células do topo transporta o mapa de crosta.

- O transporte é semi-Lagrangiano em grandes círculos, mais o espessamento
  −h∇·v, com volume conservado exatamente.
- A crosta engrossa sobre as descidas (cinturões de montanhas) e afina sobre
  as subidas.
- Crosta mais espessa que 70 km vira eclogito e delamina, voltando ao manto.
  Isso recicla a crosta e limita a altura das montanhas.
- Crosta continental: onde a crosta passa de 40 km, a crosta máfica refunde e
  vira félsica (5e-9/ano do excesso). A crosta félsica é mais leve (2700 kg/m³)
  e não delamina, então os continentes se acumulam ao longo do tempo.
- Colapso gravitacional: a crosta acima de 70 km escoa para os vizinhos.
- A crosta delaminada devolve fertilidade ao manto raso, então a produção de
  crosta não para quando a fonte original se esgota.
- A erosão difunde o relevo: 100 m²/ano em terra, 10 m²/ano no fundo do mar.
- A elevação vem da isostasia de Airy (crosta máfica 2900, félsica 2700, manto
  3300 kg/m³) mais a
  flutuação térmica do manto logo abaixo.
- O oceano (Etapa C) enche as terras mais baixas até o nível que contém seu
  volume.

O visualizador `examples/view_surface.jl` gera `superficie.html`, com globo
girando, mapa, linha do tempo e métricas.

Sem crosta continental e sem refertilização, toda a crosta acabava reciclada e
o planeta terminava como um mundo-oceano.

## Etapa E — nitrogênio desgaseificado e escape atmosférico

- O N₂ deixa de ser um fundo fixo de 1 bar e vira o terceiro volátil:
  - 2 ppm no silicato;
  - lei de Henry em fundidos oxidados, 1,1×10⁻¹²/Pa (Libourel et al. 2003);
  - partição sólido/fundido de 0,01 (amônio retido nos minerais).
- Escape de hidrogênio da água: o menor entre dois limites.
  - O limite de difusão. A fração de vapor acima da armadilha fria é 3×10⁻⁶
    a 288 K e cresce e-vezes a cada 7,5 K, o que dá a estufa úmida perto de
    340 K. Já o fluxo de difusão vale 2,5×10¹⁷ átomos de H/m²/s por unidade
    dessa fração.
  - O limite de energia do XUV do Sol jovem (Ribas et al. 2005), com
    eficiência 0,15.
- O oxigênio que sobra é contabilizado como oxidando a crosta. A água perdida
  entra no balanço de massa (`escaped`).

### Resultado em 64³ (`gpu/earth.jl`, 24 min, 11 967 passos)

| | 4,5 bilhões de anos | Terra hoje |
|---|---|---|
| Temperatura de superfície | 287 K | 288 K |
| Oceano (lâmina global) | 3,9 km | 2,7 km |
| Terra emersa | 41% | 29% |
| Ponto mais alto / fossa mais funda | +6,4 / −12,8 km | +8,8 / −11 km |
| Velocidade das placas | 2,5 cm/ano | 2–10 cm/ano |
| N₂ | 1,47 bar | 0,78 bar |
| CO₂ | 10 Pa | 40 Pa |
| Núcleo líquido (fração do raio do núcleo) | 0,45 | ~0,8 (externo) |
| Água perdida para o espaço | 80 m (quase toda no primeiro milhão de anos) | — |

- O oceano de magma dura alguns milhares de anos.
- A água condensa em cerca de 1–3 milhões de anos.
- O intemperismo prende ~135 bar de CO₂ em carbonatos.
- O oceano cresce com a desgaseificação contínua e os continentes se acumulam.

`julia --project=examples examples/view_surface.jl simulations/earth64` gera
`superficie.html`, com globo e mapa ao longo do tempo.

Limitações:
- a resolução é de 100 km por célula;
- Darcy é só um substituto de Stokes, sem placas rígidas nem falhas;
- o clima é global (0D);
- a capacidade térmica é uniforme (o núcleo interno sai grande demais);
- a fertilidade devolvida pela crosta delaminada é espalhada uniformemente no
  manto raso.

## Sorteio e quebra da simetria da grade

O relevo das Etapas D e E era simétrico. O mapa tinha correlação 1,00 consigo
mesmo espelhado ou girado em 90°, ainda 0,96 aos 147 milhões de anos, e duas
sementes geravam o mesmo planeta. O modo físico não tinha sorteio efetivo: o
ruído inicial era apagado no oceano de magma, e o padrão vinha da geometria da
grade cúbica. Correções:

- **Heterogeneidade de acreção** (`accretion_field`). É um campo aleatório 3D
  multiescala, sorteado pela semente da configuração: ondas de 500 a 13 000 km,
  com espectro vermelho. Ele varia em ±20% os elementos radioativos, a
  fertilidade e os voláteis, e em ±100 K a temperatura inicial. O inventário
  total é exato.
- **Empuxo composicional.** O basalto (eclogito) é 3% mais denso que o
  peridotito e o resíduo esgotado é mais leve. Essa composição não é apagada
  pela mistura térmica do oceano de magma, então leva o sorteio até a
  convecção.
- **Resfriamento pela área real da esfera** (`surface_weights`). Antes contava
  faces de voxel expostas, cujo total era 1,5 vez a área da esfera e seguia os
  degraus do cubo.
- **Crosta nova relativa às células do mesmo raio**, com a fração média por
  coluna e o corte de densidade suavizado. O perfil radial de fusão, resolvido
  por poucos voxels, deixa de imprimir a grade no mapa.
- **Suavização na escala de uma célula** (difusão conservativa com filtro
  polar) da crosta nova, das velocidades e das anomalias térmicas sob a
  superfície.

Em 32³, aos 300 milhões de anos, a simetria caiu para 0,2–0,35. Duas sementes
agora geram planetas diferentes (correlação de 0,42 entre os mapas). Para
outro planeta: `./gpu/julia gpu/earth.jl SAÍDA 64 40 SEMENTE`.

Semente 42 em 32³, até 4,5 bilhões de anos (330 s na GPU):

| Idade | Terra | Relevo (km) | Simetria N-S / 90° / L-O |
|---|---|---|---|
| 10 Ma | 41% | −5,1 a 4,2 | 0,79 / 0,75 / 0,76 |
| 100 Ma | 44% | −4,3 a 8,7 | 0,44 / 0,47 / 0,42 |
| 1 Ga | 40% | −4,2 a 10,6 | 0,26 / 0,29 / 0,29 |
| 4,5 Ga | 50% | −5,6 a 9,7 | 0,49 / 0,45 / 0,48 |

Ajustes de estabilidade necessários para o planeta mais irregular:

- Células com metal (a fronteira núcleo-manto) saem da convecção do manto
  aos poucos (`metal_fade`, nenhuma acima de 10% de metal). Uma única célula
  mista, fundida e convectando, encolhia o passo de tempo de 100 mil para
  algumas centenas de anos.
- A divergência do mapa passou para volumes finitos, sem singularidade nos
  polos. O transporte da crosta usa subpassos que limitam a variação de
  espessura a 20% por subpasso. O colapso faz até 2000 passagens.
- O nível do mar é calculado exatamente: o terreno é ordenado e o volume é
  linear por partes. Antes era uma bisseção de 60 iterações.
- O `gpu/earth.jl` registra a cada 1000 passos qual critério limitou o passo
  de tempo e em que célula.

## Subducção, arcos e regaseificação

Com o planeta irregular, a simulação de 64³ afogava: com 1,4 bilhão de anos não
havia terra. Faltavam dois retornos que a Terra tem:

- **Subducção** (`subduct`). Onde a superfície converge (∇·v < 0), a crosta
  máfica afunda em vez de engrossar, e 15% dela volta como crosta félsica de
  arco vulcânico. Abaixo do nível do mar, a crosta félsica é sedimento erodido
  e desce com a placa. Nas montanhas ela fica.
- **Regaseificação** (`regassing_rate`). O fundo do mar consumido leva 7 km de
  crosta hidratada (2% de água), e 25% dessa água passa do arco e volta ao manto
  raso. A convergência sob terra firme não leva água, então o oceano se
  autorregula pela terra que deixa exposta.

**Desempenho.** O colapso orogênico consumia ~80% de cada passo tardio, e os
pixels polares forçavam ~100 subpassos no transporte da crosta. Com o laço sem
alocação e o filtro polar na divergência, o passo ficou 2× mais rápido. Os
4,5 bilhões de anos de 64³ levam 55 min na GPU; os de 32³, 105 s.

Resultado aos 4,5 bilhões de anos, semente 42:

| | 32³ | 64³ | Terra |
|---|---|---|---|
| Terra emersa | 26% | 72% | 29% |
| Crosta média | 11 km | 53 km | ~19 km |
| Relevo | −3,0 a 12,6 km | −11,1 a 3,5 km | −11 a 8,8 km |
| Oceano (camada global) | 1,0 km | 2,5 km | 2,7 km |
| Superfície | 287 K | 287 K | 288 K |
| Simetria do relevo | 0,45–0,49 | 0,46–0,57 | — |

**Limitação: a produção de crosta depende da resolução.** Em 64³, a célula
mais rasa do manto fica a ~100 km de profundidade (200 km em 32³). Ali o
solidus é mais baixo e a fusão por descompressão é maior: o tubo de calor é
~100× mais forte e a água degaseificada é o dobro. A reciclagem acompanha
até ~1 bilhão de anos (crosta de 25 km, 27% de terra). Depois, a crosta
continental se acumula em planaltos no teto de 70 km. O próximo passo é ligar a
fusão rasa à espessura da litosfera (a placa fria não funde), em vez de à
profundidade da célula.

## F1 — Comparação curta entre resoluções (issue #1, primeiro PR)

`gpu/resolutions.jl` roda o mesmo planeta (parâmetros e semente) em várias
malhas, com saídas exatamente nas idades 10³, 10⁵, 10⁶, 10⁷ e 10⁸ anos. O
último passo antes de cada idade é encurtado para cair nela. Cada caso grava
uma linha por idade em `comparison.csv`, com as métricas, as chaves, o passo e
o que o limitou, o tempo por Ma e a memória de pico. Também grava um mapa de
elevação com escala comum (−8 a +8 km em relação ao nível do mar).
`summary.csv` traz a média e o desvio entre sementes em cada malha, e a
mudança da malha mais grossa para a mais fina comparada a dois erros-padrão
dessa diferença. Com 3 sementes, essa marca é exploratória, não um teste de
significância.

```
./gpu/julia gpu/resolutions.jl OUT 24,32 42,7,1234 control,convection,collapse,denudation,all
./gpu/julia gpu/resolutions.jl --summary OUT
```

**Chaves das mudanças posteriores a `6a66ddc`.** O padrão reproduz `6a66ddc`:

| Variante | Chave | Controle |
|---|---|---|
| `convection` | `PhysicalPlanet.eddy_where_resolved = false`: sem difusão turbulenta onde o fluxo do manto é resolvido | `true` |
| `collapse` | `Surface.collapse_method = :sweep`: colapso em uma passada | `:relax` |
| `denudation` | `Surface.denudation_time = 1e9` anos | `Inf` (desligada) |
| `all` | as três juntas | — |

**Conservação nas variantes** (revisão do PR #14):

- **`collapse_sweep`**: quando nenhum terreno ao alcance tem espaço (mapa
  saturado), o excedente volta ao planalto como camada uniforme e é informado
  em `stranded` (também em `device_fetch(...).surface.stranded`). Antes ele
  desaparecia: com malha 2×3 e 71 km, perdia 6000 m³.
- **`denude`**: o sedimento mantém a mistura de origem, então o volume félsico
  também se conserva. Antes, a crosta máfica erodida virava félsica.

Os testes "Collapse without room" e "Denudation" cobrem saturação total e
capacidade parcial, nos métodos `:sweep` e `:relax`, e origem máfica e mista.

**Reprodução.** O teste "Resolution comparison at 16³" em `gpu/test.jl`
compara o controle com `gpu/reference/control16_6a66ddc.csv`, gerado no commit
`6a66ddc` com o mesmo script (sementes 42 e 7). Hoje a reprodução é idêntica
bit a bit, e a mesma execução repetida no mesmo processo também. A tolerância
é relativa de 1e-5 (~100 ulps em Float32). Ela permite que reduções sejam
reordenadas e fica três ordens abaixo da diferença entre sementes (crosta de
58,7 contra 60,1 km em 16³). O teste também confere que não falta nenhuma
idade, que todas as séries são finitas e que o número de passos fica a 1%.
Com a variante `all`, confere que as idades e as séries são finitas. Também
confere que cada intervalo tem no máximo um passo cortado, que todo passo é
contado sob um limitador e que o colapso não retém volume. O teste "Output
ages cut the step, not the adaptive sequence" força uma saída curta (0,3 do
passo candidato). Ele confere que o tempo cai exatamente na idade, que o
candidato não muda e que a sequência adaptativa continua. São 206
verificações em ~56 s.

**Resultado** (Apple M5 Pro, Metal Float32, Julia 1.13.3, commit `75cd535`;
10⁸ anos; média ± desvio de 3 sementes). O fluxo médio é a média ponderada
por dt no intervalo de 10⁷ a 10⁸ anos. O instantâneo é o do último passo.

| Variante | Malha | Crosta média | Terra emersa | Oceano | Fluxo médio | Fluxo instantâneo | s/Ma |
|---|---|---|---|---|---|---|---|
| controle | 24³ | 36,4 ± 1,0 km | 35,0 ± 1,8% | 1,07 km | 469 ± 1 TW | 197 ± 2 TW | 0,053 |
| controle | 32³ | 20,1 ± 0,6 km | 32,0 ± 0,9% | 1,19 km | 429 ± 2 TW | 188 ± 0,4 TW | 0,084 |
| convecção | 24³ | 52,9 ± 0,3 km | 18,3 ± 0,4% | 2,76 km | 397 ± 1 TW | 112 ± 19 TW | 0,12 |
| convecção | 32³ | 35,4 ± 0,4 km | 32,3 ± 0,7% | 2,50 km | 367 ± 1 TW | 95 ± 12 TW | 0,19 |
| todas | 24³ | 53,2 ± 0,3 km | 13,1 ± 0,6% | 2,76 km | 397 ± 1 TW | 109 ± 13 TW | 0,11 |
| todas | 32³ | 35,6 ± 0,4 km | 33,5 ± 0,6% | 2,50 km | 367 ± 1 TW | 109 ± 13 TW | 0,18 |

`collapse` e `denudation` coincidem com o controle até 10⁸ anos: a crosta e
a terra diferem em menos de 0,1 km e 0,1%. Os dois métodos de colapso dão
o mesmo mapa, e a denudação, com tempo de 10⁹ anos, ainda não age.

Conclusões até 10⁸ anos:

- **A malha domina a semente.** Na crosta, a mudança de 24³ para 32³ é de
  16 a 17 km, contra um desvio entre sementes de 0,2 a 1 km. Na terra e no
  oceano também passa de dois erros-padrão em todas as variantes (indicação
  exploratória, com 3 sementes). A dependência de malha já existe com 10⁸
  anos e no controle, então não é efeito das mudanças locais.
- **A chave de convecção é a mudança física relevante.** Sem a difusão
  turbulenta dupla, o fluxo médio cai ~15% (469 → 397 TW em 24³), a crosta
  engrossa 15 a 17 km e o oceano passa de ~1,1 para ~2,6 km. O fluxo
  instantâneo varia 10 a 20% entre sementes, e a média ponderada por dt
  reduz esse desvio a menos de 0,5%. A versão anterior desta seção dizia
  "fluxo quase à metade". Essa leitura vinha do valor instantâneo e foi
  corrigida.
- **A fração de núcleo líquido depende da malha** (0,982 em 24³ contra 0,946 em
  32³ no controle), pela discretização das células do núcleo.
- **Passo.** O passo executado é `min(run.dt, limit)`. Quando a idade pedida
  corta o passo (`truncated`), o candidato adaptativo (`candidate_dt`) não
  muda. O limitador descreve o candidato seguinte e só é contado em passos
  não cortados. Nos 56.233 passos das 30 execuções:
  - a temperatura limitou 49.545 passos (88%);
  - o teto de crescimento ×1,3 limitou 2.608;
  - o `dt_min` = 1 ano limitou 3.930, todos antes de 10⁵ anos, no oceano de
    magma, onde o alvo de variação de temperatura não é respeitado;
  - os 150 passos cortados são exatamente o último de cada saída;
  - metal, fluxo e `dt_max` não limitaram nenhum passo.

  A versão anterior desta seção dizia que "todas as 150 saídas tiveram o
  passo limitado pela temperatura". Estava errada: o rótulo vinha do passo
  cortado e não incluía o teto de crescimento. Como o `dt_max` nunca limita,
  reduzir o passo na campanha longa exige reduzir `target_T` e `target_M`.
  O passo efetivo do intervalo é registrado em `mean_dt`.
- **Custo**: 32³ custa 1,6 a 1,8× mais por Ma que 24³. A variante de convecção
  custa ~2× mais, porque dá mais passos. As 30 execuções levaram ~18 min.
- **Colapso**: `:sweep` termina sem volume retido em todos os casos. `:relax`
  (controle) deixa até 5 km³ acima do teto ao esgotar as 2000 passadas
  (`collapse_stranded_km3`), uma fração de ~2·10⁻¹⁰ do volume da crosta.
- **Teto da crosta**: só a variante `all` em 24³ passa de `max_crust`, com até
  70,0006 km. Ela é a única com colapso e denudação juntos, e a denudação
  deposita sedimento depois do colapso. Isso entra na auditoria da F2.

**Memória.** `device_peak_MB` é o `currentAllocatedSize` do Metal, de 9 a
23 MB. `host_peak_MB` é o `maxrss` do processo, ~1,4 a 1,5 GB, a maior parte
do Julia e da compilação. Como os casos rodam no mesmo processo, os dois picos
são cumulativos, não por caso. Para medir por caso na campanha longa, rodar
cada caso em um processo separado.

## F1 — Campanha longa entre resoluções (issue #1, entrega final)

**Execução.** `--campaign` roda cada caso num processo Julia próprio, então
memória e tempo são por caso. `--merge` junta os casos e refaz os resumos:

```
./gpu/julia gpu/resolutions.jl --campaign OUT 32 42,7,1234 control,short_step long
./gpu/julia gpu/resolutions.jl --campaign OUT 32,48,64 42,7,1234 control,convection,collapse,convection_denudation long
./gpu/julia gpu/resolutions.jl --merge OUT   # comparison, summary, step_effect, effect_sizes
```

Idades: 10³, 10⁵, 10⁶, 10⁷, 10⁸, 3·10⁸, 10⁹, 2·10⁹, 3·10⁹ e 4,5·10⁹ anos.

**Registros e retomada** (revisão do PR #16):

- Cada caso grava `cases/NOME.toml` junto do CSV. O registro traz malha,
  semente, chaves da variante, idades, commit, `dirty`, Julia, hardware,
  dispositivo, tempo de parede e hora de término. O CSV é escrito por
  último, então só um caso com os dois arquivos conta como concluído.
- Cada chamada de `--campaign` é um lote e fica em `[[batches]]` no
  `parameters.toml`, com malhas, sementes, variantes e ambiente.
- Retomar ou estender recusa configuração divergente:
  - as idades precisam ser as do início;
  - uma variante já registrada precisa manter as mesmas chaves;
  - um caso concluído só é reaproveitado se o registro dele coincidir.

  Casos sem registro, anteriores a esta mudança, são reaproveitados e
  listados como legado.
- Ao fim, a campanha lista os casos que falharam e sai com código 1 se
  houver algum. Um processo que termina sem gravar o CSV também conta como
  falha.
- O teste "Campaign records, resume, extension and failures" cobre criação,
  retomada sem nova execução, extensão com nova malha e nova variante,
  recusa de idades, chaves e registro divergentes, caso legado e falha
  sinalizada com continuação.

**Proveniência dos lotes já executados.** Os 39 casos rodaram antes dos
registros. Eles foram reconstruídos sem repetir a campanha
(`cases/*.toml`, com `recorded = "retroativo"`) a partir do log, da hora de
término de cada CSV e do histórico do git:

- **Lote 1** (16/12, 21:01): 32³ × `control` e `short_step`, commit
  `4159b14`.
- **Lote 2** (16/12, 21:18 a 17/12, 14:35): 32³, 48³ e 64³ × `control`,
  `convection`, `collapse` e `convection_denudation`.
  - Até 16/12 23:02, os casos rodaram com `4159b14`.
  - Depois, cada processo novo carregou `gpu/resolutions.jl` de `63e831f`,
    que só acrescentou a análise `step_effect`.
- `src/` e `ext/` são idênticos de `4159b14` a `90bc876`, então a física de
  todos os casos é a mesma. A árvore estava limpa. Depois do rebase sobre a
  `main`, `4159b14` e `63e831f` correspondem a `696f2d6` e `79a006c`.
- Hardware: Apple M5 Pro, Metal Float32, Julia 1.13.3.
- Total: 17,5 h de parede, com 390 mapas de elevação em escala comum.
- Os 39 registros passam pela validação nova: retomar os dois lotes não
  roda nenhum caso.
- `64_7_convection_denudation` e `64_1234_convection_denudation` dividiram
  a GPU com os testes da G1 (`shared_gpu = true`). O tempo de parede desses
  dois casos não é comparável; os resultados físicos não são afetados.

Arquivos gerados em `OUT`:

- `summary.csv`: média, dp e número de sementes por malha. Traz também as
  diferenças pareadas por semente entre malhas consecutivas, com 2SE.
  - `change_shrinks`: a última diferença é menor que a anterior.
  - `same_direction`: as duas diferenças têm o mesmo sinal.
  - `converging`: as duas condições juntas. Antes era só a primeira, e um
    48³ anômalo fazia parecer convergência.
  - `last_relative`, `last_within_target` (≤ 5%) e `last_within_two_se`.
- `step_effect.csv`: `short_step` (alvos ÷2, `dt_max` 5·10⁶) contra o
  controle, pareados por malha, semente e idade. Traz a diferença absoluta
  e relativa, se passa da meta de 5% e se o intervalo teve passos no piso
  `dt_min`.
- `effect_sizes.csv`: por idade e métrica, relativos à média do controle
  em 32³. São a dispersão entre sementes (dp), o efeito do passo
  (|Δ| médio) e cada refinamento de malha (|Δ| pareado médio).

**Custo por caso** (mediana de 3 sementes, minutos):

| malha | controle | colapso | convecção | convecção+denudação | passo curto |
|---|---|---|---|---|---|
| 32³ | 2 | 2 | 3 | 3 | 4 |
| 48³ | 13 | 10 | 14 | 14 | — |
| 64³ | 35 | 17 | 146 (115–297) | 63\* | — |

\* Só a semente 42. As outras duas dividiram a GPU com os testes da G1.

Memória do dispositivo (`device_peak_MB`, o máximo de `currentAllocatedSize`
amostrado a cada passo): 13 MB em 32³, 36 MB em 48³ e 80 MB em 64³. O `maxrss` do processo fica em 1,3 a
1,6 GB, quase todo do Julia e da compilação. O perfil da G1 (`docs/g1`)
mostra que, em 64³, o colapso `:relax` no host chega a 50% do tempo do
controle e cresce quando a crosta encosta no teto.

**Resultado aos 4,5 Ga** (média ± dp de 3 sementes):

| variante | malha | crosta | terra | oceano | fluxo médio | núcleo líquido |
|---|---|---|---|---|---|---|
| controle | 32³ | 12,0 ± 1,2 km | 29 ± 2% | 0,95 km | 44,4 TW | 0,944 |
| controle | 48³ | 18,5 ± 2,2 km | 29 ± 3% | 1,64 km | 25,9 TW | 0,000 |
| controle | 64³ | 53,5 ± 0,3 km | 73 ± 0,4% | 2,43 km | 46,5 TW | 0,471 |
| convecção | 32³ | 45,4 ± 1,2 km | 59 ± 1% | 3,32 km | 42,4 TW | 1,000 |
| convecção | 48³ | 8,7 ± 1,6 km | 17 ± 4% | 1,34 km | 30,4 TW | 0,17 |
| convecção | 64³ | 25,6 ± 5,5 km | 38 ± 7% | 1,43 km | 48,2 TW | 0,945 |

Conclusões:

- **Não há convergência entre 32³, 48³ e 64³.** No controle, a última
  diferença (48 → 64) fica dentro de 5% em só 26 de 90 combinações de idade
  e métrica, e `converging` vale em 23. Nenhuma métrica aos 4,5 Ga
  converge. Até 10⁸ anos as malhas ainda divergem: o fluxo médio vai de 429
  para 463 e 531 TW, e a terra emersa de 32% para 22% e 14%.
- **48³ tem um evento próprio.** Entre 10⁸ e 3·10⁸ anos, o núcleo solidifica
  de uma vez (de 0,998 para 0), com fluxo médio de ~1255 TW e ~10 700 passos
  no intervalo, contra ~1 500 no anterior. Isso acontece em todas as
  sementes e variantes, exceto em duas das três sementes da convecção pura.
  Não acontece em 32³ nem em 64³. Em 64³ o núcleo solidifica devagar, só
  depois de 2 Ga. A hipótese é um defeito numérico dependente da malha, a
  verificar na F2 com o balanço de energia e o fluxo na fronteira
  núcleo–manto.
- **O peso relativo de cada efeito.** Com `effect_sizes.csv`, no controle e
  relativo à média de 32³:
  - **dispersão entre sementes**: 0,01–0,8% no fluxo e no núcleo; 3–10% na
    crosta e na terra;
  - **passo de tempo**: da mesma ordem que a dispersão (0,05–2% e 2–10%);
  - **malha**: 3–290%.

  A malha domina por uma a duas ordens de grandeza. A dispersão entre
  sementes não serve de barra de erro do modelo.
- **O passo de tempo atende a meta só em parte.** Nos 270 pares do
  `step_effect` (32³, 3 sementes, 10 idades, 9 métricas), 31 passam de 5%.
  - **Fluxo médio, núcleo líquido e fusão**: sempre abaixo de 2,1%. O fluxo
    instantâneo passa uma vez (5,7%), num intervalo com piso.
  - **Crosta e terra emersa** (12 casos cada, até 14% e 43%) e **oceano e
    H₂O** (3 casos cada, até 8%): passam de 5%, com sinal variando por semente.
  - **Fora do piso `dt_min`**: 28 dos 31 casos.

  O `step_effect` mede a sensibilidade a reduzir os alvos à metade, não o
  erro real de discretização no tempo, que exigiria uma sequência de passos.
  A hipótese, a verificar na F2, é que as métricas de superfície dependem
  da trajetória (limiares de colapso, erosão e nível do mar). O piso
  `dt_min` só age até 10⁶ anos (81 pares marcados).
- **Chave de convecção (`eddy_where_resolved=false`).** O efeito troca de
  sinal entre malhas. Em 32³ a crosta engrossa (12 → 45 km), e em 48³ e
  64³ afina (18,5 → 8,7 e 53,5 → 25,6 km). Em 64³ o núcleo fica líquido
  por mais tempo (0,945 contra 0,471). Sem convergência, a F1 não sustenta
  trocar o padrão. Recomendação: manter o controle e reavaliar depois da
  F2, com o balanço de energia auditado e, se o custo permitir, 96³.
- **Colapso `:sweep`.** Coincide com o controle em 32³ e 48³, e muda pouco
  em 64³ (crosta 50,6 contra 53,5 km, terra 67 contra 73%). Custa metade do
  tempo em 64³, onde o `:relax` domina o custo. A troca de padrão fica para
  depois da F2.
- **Denudação** com convecção: em 64³, crosta de 7,0 contra 25,6 km e
  terra de 24 contra 38%. O efeito cresce com a idade e aparece depois de
  10⁹ anos.
- **Terra emersa de 26% → 72% entre 32³ e 64³** (critério da #1). Vem do
  crescimento tardio da crosta em 64³ (semente 42: 29 km em 10⁹, 43 km em
  2·10⁹ e 54 km em 3·10⁹ anos), enquanto em 32³ ela fica em ~11 km. Em 10⁸
  anos, 64³ tem menos terra (11% contra 31%). A terra acompanha a espessura
  média pela isostasia. A fração fundida do manto é menor em 64³, mas ela
  não mede a taxa de produção de crosta. A causa, no balanço entre
  produção e destruição (diferenciação, subducção, delaminação, colapso,
  erosão), fica como hipótese para o inventário por operação da F2.

## F2 — Diagnóstico dos balanços (issue #2, primeiro PR)

Somente medição: nenhuma equação física muda, e os estados são idênticos bit
a bit com o razão ligado e desligado. Detalhes, tabelas, gráficos e dados
estão em [`docs/f2/README.md`](f2/README.md).

- **Razão.** `device_balance!(run) -> Ledger` usa os ganchos da G1. Por
  operação, registra:
  - energia (núcleo e manto) e metal;
  - H2O, CO2 e N2 por reservatório;
  - crosta (mapa, produzida, afundada) e basalto fértil.

  Cada registro traz variação, parte explicada (perda na superfície, tubo de
  calor, radiogênico, crosta afundada) e resíduo. A segregação é um saldo
  conjunto. Os totais somam só operações de nível 1; as etapas `surface.*`
  somam exatamente a operação `surface`.
- **Fronteira núcleo–manto.** A transferência é calculada pelos dois lados,
  com sinais opostos, e também separada em condução molecular e difusividade
  turbulenta.
- **Casos.** Semente 42, commit `981bb94`, Apple M5 Pro com Metal Float32:
  24³ e 32³ (controle e all) de 0 a 1e8 anos, e 48³ controle de 1e8 a 3e8
  anos. Execução: `./gpu/julia gpu/balances.jl DIR n semente variante início
  fim`. Custo do razão: 26–32 ms por passo em 24³ e 32³; 77 ms por passo em
  48³ (44 sem razão).
- **Medido:**
  - Energia, água, carbono e o inventário da crosta fecham com resíduos de
    1e-6 a 1e-4, com a segregação contada como saldo medido. Atribuir esses
    resíduos ao Float32 é hipótese.
  - A segregação em Float32 perde até 0,16% do metal na janela de 48³ (em
    Float64 conserva em 1e-12).
  - Congelamento do núcleo de 48³ (1,23e8–1,48e8 anos):
    - A transferência foi medida e contabilizada; isso não é validação
      física. Pelas faces o núcleo cede 6,90049e30 J, e o manto recebe
      6,90052e30 J. A variação do núcleo na condução é ≈ −6,9003e30 J.
    - Os picos chegam a 3,7e6 TW, depois que a difusividade turbulenta do
      núcleo sai do piso. A condução molecular é no máximo 2,8% desses
      picos.
    - O resíduo de energia é pequeno demais para explicar o congelamento.
  - A crosta passa de 70 km dentro do passo (produção e advecção, até
    231 km), mas o colapso a devolve a 70 km no mesmo passo em 24³–48³.
  - O basalto fértil não se conserva. A refertilização devolve 1,05–2,27× o
    volume afundado, e a extração durante o oceano de magma consome
    fertilidade sem formar crosta.
- **Hipóteses** (a testar em outro PR):
  - média aritmética da difusividade turbulenta nas faces da fronteira e
    bordas de camada dependentes da malha;
  - colapso `:relax` sem passagens em 64³;
  - resíduos e perda de metal por arredondamento em Float32.

## F2 — Difusividade turbulenta na interface núcleo–manto (issue #2, PR parcial)

Somente medição: nenhuma equação física muda. Detalhes em
[`docs/f2/interface/README.md`](f2/interface/README.md).

- **`interface_log!(run)`** registra, só lendo o estado:
  - o perfil de cascas do comprimento de mistura, idêntico ao do passo;
  - estimativas **instantâneas** do fluxo nas faces núcleo–manto para as
    regras aritmética (a do modelo), harmônica e zerada, com a condução
    molecular e a parcela adiabática separadas;
  - as cascas das células de núcleo nas faces.
- **Duas camadas** (16³, difusividade imposta no núcleo):
  - o coeficiente aritmético da face é E_c/2 com o manto no piso, e o fluxo
    efetivo cresce com ele, saturando acima de ~100 m²/s pela solução
    implícita;
  - as regras harmônica e zerada ficam na condução molecular;
  - Float32 e Float64 concordam.
- **Grades de 16³ a 48³:** a borda é detectada em todas. Com borda difusa,
  só 48³ liga a difusividade dentro do núcleo.
- **Campanha, semente 42, controle, 1e8–1,35e8 anos** (trajetória de 48³
  idêntica à do #17):
  - a borda é estável nas três malhas;
  - em 48³, 26% das faces têm a célula de núcleo uma casca abaixo da casca
    da borda (0% em 32³ e 64³), e é por elas que a difusividade do núcleo
    passa à face;
  - os passos em que isso ocorre levam 99,4% da energia que sai do núcleo;
  - a difusividade do núcleo liga com diferenças de θ de ~1e-5 entre cascas
    (limite inercial ∝ √gradiente).
- **Separação:**
  - a regra de face é a via de saída;
  - a dependência da grade está na geometria casca × célula, não na
    detecção da borda;
  - a correção estrutural fica para outro PR.

## F2 — Barreira núcleo–manto (issue #2, opção, PR separado)

Detalhes em [`docs/f2/barreira/README.md`](f2/barreira/README.md).

- **A opção.** `PhysicalPlanet(eddy_across_core=false)`, variante
  `core_barrier`: sem difusividade turbulenta nas faces entre células de
  núcleo e de manto, onde passa só a condução molecular. O padrão continua o
  controle (bit a bit).
- **Semente 42, 32³/48³/64³, até 4,5e9 anos.**
  - 48³ deixa de congelar.
  - A dispersão térmica entre as malhas diminui para a semente 42, mas a
    convergência segue em aberto. Com a barreira, a amplitude da temperatura
    média passa de 8 K em 1e9 anos para ~140 K em 4,5e9 anos (controle: 907 e
    464 K). A amplitude do fluxo na superfície em 4,5e9 anos cai de 15,3 para
    1,2 TW.
  - Crosta, terra e oceano continuam dependentes da malha, nas duas
    variantes.
- **Janela 100–300 Ma em 48³ com o razão.**
  - O núcleo cede 2,78e29 J com a barreira contra 6,90e30 J no controle.
  - Com a barreira, o fluxo pela fronteira é ≈ 100% molecular, e o
    cancelamento entre os lados é de 5e-6.
  - O fluxo médio na superfície é 150,5 TW contra 1.255,9 TW, e o pico por
    passo é 200 TW contra 19.619 TW.
- **Pendente.**
  - Mais sementes.
  - O núcleo de 32³ e 48³ não solidifica em 4,5e9 anos com a barreira.
  - Escolher entre a barreira e a média harmônica, e decidir se vira o
    padrão.

## F2 — Crosta acima do teto em 64³ (issue #2, PR parcial)

Detalhes em [`docs/f2/crosta/README.md`](f2/crosta/README.md). Só
diagnóstico: o passo padrão segue igual bit a bit.

- **Instrumentos.**
  - `crust_log!`: excesso acima do teto e volumes por operação de superfície.
  - O colapso informa o motivo da parada e as passagens usadas.
  - Quando o colapso deixa excesso, ele é refeito no mesmo mapa com `:relax`
    sem limite e com `:sweep`.
  - Casos mínimos na CPU separam passagens esgotadas de falta de espaço e
    mostram que a erosão não cria excesso.
- **64³, semente 42, 1e9–3e9 anos, controle e barreira.**
  - Todo excesso que sobra é de passagens esgotadas: o colapso parou nas
    2000 passagens em 1110 e 780 passos.
  - Nos 378 replays o `:relax` sem limite converge (com até 22 mil
    passagens) e o `:sweep` zera o excesso.
  - O espaço livre abaixo do teto é pelo menos 14 vezes o excesso.
  - A erosão só espalha o excesso que o colapso deixou.
  - O gancho custa ~3% sem os replays; o caminho padrão não faz varreduras novas do mapa.
- **Pendente.**
  - Verificar se 24³–48³ escapam por precisarem de menos passagens.
  - Escolher entre teto rígido (mais passagens, `:sweep`) e relaxação física.

## F2 — Excesso acima do teto: 48³ × 64³ (issue #2, PR parcial)

Os detalhes estão em [`docs/f2/crosta48/README.md`](f2/crosta48/README.md).
É só medida: o passo padrão não muda.

- **Novas medidas.**
  - `crust_distance`: distância em células e em km do excesso até o espaço
    livre, registrada no colapso.
  - `snapshot_ages`: mapas guardados em idades fixas, para comparar malhas
    que não têm eventos.
- **48³, semente 42, 1–3 Ga, controle e barreira.**
  - Todos os colapsos convergiram: no máximo 1597 e 874 passagens.
  - Não houve eventos, e por isso nenhum replay.
  - O excesso acima da tolerância ficou em 0 o tempo todo.
- **Distância e passagens.**
  - A distância máxima fica entre 4 e 8 células em 48³. Em 64³ ela fica entre
    9 e 15 na maior parte da janela.
  - As passagens necessárias crescem com a distância elevada a ~1,9
    (R² 0,63). O volume de excesso acrescenta pouco (R² 0,66).
  - Na mesma distância, as duas malhas precisam de quantidades parecidas de
    passagens.
- **Por que a distância cresce em 64³.**
  - A malha é mais fina.
  - O planalto no teto cobre 72–73% da área do planeta a 3 Ga, contra 23–24% em 48³
    (frações de área por `crust_coverage`, não contagens de pixels).
  - O volume de crosta vai a ~27e9 km³ em 64³ e fica em ~11e9 km³ em 48³.
    Essa divergência entre resoluções fica para discussão.
- **Balanços.** O volume se conserva com erro relativo de até 4,4e-16 e o
  félsico com até 4,8e-14. A erosão nunca aumenta o excesso.
- **Pendente.** Decidir entre o teto rígido, com passagens escalando com a
  malha ou com o `:sweep`, e a relaxação física. Investigar a produção de
  crosta entre malhas.
