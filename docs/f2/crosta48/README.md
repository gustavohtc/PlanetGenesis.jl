# F2 — Excesso acima do teto: 48³ × 64³ (issue #2, PR parcial)

Este PR só mede: a física padrão não muda. O passo padrão segue igual bit a
bit, com e sem o registro. Ele continua o
[diagnóstico de 64³](../crosta/README.md) (#20, integrado em 4d95e7c).

## Hipótese testada

Em 64³ o colapso `:relax` esgota as 2000 passagens em 1110 (controle) e 780
(barreira) passos da janela 1–3 Ga, mesmo com espaço livre de sobra. A
hipótese é que **a distância em células entre o excesso e o espaço livre**
explica por que 64³ precisa de mais passagens que 48³. Cada passagem do
`:relax` só move material para os vizinhos, então o excesso a d células do
espaço livre precisa de pelo menos d passagens. Se a acomodação for difusiva,
precisa de algo como d².

## Medida acrescentada

- **`crust_distance(h, limit, area)`** (`src/Tectonics.jl`).
  - Parte dos pixels com espaço livre (h < teto·(1 − 1e-9)).
  - Calcula a distância até cada pixel com excesso (h > teto·(1 + 1e-9)) em
    dois sentidos:
    - em células: busca em largura;
    - em km: Dijkstra com o comprimento real de cada aresta.
  - A vizinhança é a mesma do colapso: 4 vizinhos, com volta leste–oeste e sem
    atravessar o polo. Leste–oeste vale R·cos(lat)·2π/nlon e norte–sul R·π/nlat,
    com R tirado da área total.
  - Devolve o máximo e a média ponderada pelo excesso, em células e em km. Sem
    espaço livre devolve Inf; sem excesso, 0.
- **`crust_log!`** grava a distância na linha do colapso sempre que a entrada
  tem excesso acima da tolerância. O tempo dela é registrado à parte
  (`distance_seconds`).
- **`crust_log!(...; snapshot_ages)`** guarda os mapas do primeiro passo que
  alcança cada idade pedida.
  - `crust_window` usa 1,5; 2; 2,5 e 3 Ga.
  - Isso permite comparar malhas na mesma idade mesmo quando uma delas não tem
    eventos: os mapas de evento de #20 só existem quando há excesso.
- **`crust_coverage(h, limit, area)`** (`src/Tectonics.jl`): pixels no teto e
  com excesso, com as mesmas tolerâncias do colapso. Devolve as contagens e as
  frações da área do planeta, ponderadas pela área de cada pixel.
  `crust_age_coverage` (`gpu/crust.jl`) aplica a função aos mapas por idade e
  grava a idade efetiva de cada mapa.
- **Figuras** (`gpu/crust.jl`):
  - `crust_compare_svg`: séries no tempo e passagens × distância;
  - `crust_age_maps_svg`: várias malhas na mesma idade, na mesma escala de cor
    e com a mesma largura na figura (96×192 e 128×256 ocupam o mesmo espaço).

## Janelas: semente 42, 1e9–3e9 anos, controle e barreira (Metal)

Comando, igual para as quatro janelas (`replay_every = 5`, como em #20):

```
./gpu/julia gpu/crust.jl simulations/f2_crosta48b N 42 VARIANTE 1e9 3e9 5
```

As janelas foram rodadas duas vezes:

- em 88e61d2, sem mapas por idade;
- em ce8856e, com os mapas por idade.

As duas rodadas deram colunas iguais bit a bit em todos os passos, fora os
tempos. As de 64³ repetem também, coluna a coluna, as janelas de #20. Os dados
estão em [`data/`](data). O `dirty = true` dos `.toml` vem só de
`gpu/crust.jl`: eram as figuras deste PR, ainda não commitadas. Nada em `src/`
ou `ext/` mudou depois de ce8856e.

### 48³ não teve eventos nem replays

Nas duas janelas de 48³ (824 e 3286 passos) **todos os colapsos
convergiram**, por isso não houve eventos e **nenhum replay foi executado**.

- **Passagens usadas:**
  - controle: mediana 1072, máximo 1597;
  - barreira: mediana 738, máximo 874.
- **Excesso depois do colapso:**
  - acima da tolerância: 0 em todos os passos;
  - bruto: no máximo 6,96 km³ (controle) e 5,11 km³ (barreira).
- **No fim da janela:**
  - o excesso bruto é 3,95 km³ e 4,0 km³;
  - o máximo da crosta é 70,00 km.

Nas colunas de replay de 48³, NaN quer dizer "não executado". Não é um valor
medido.

### Comparação

Valores medianos ao longo da janela; o intervalo entre parênteses vai do
mínimo ao máximo.

| | 48³ controle | 48³ barreira | 64³ controle | 64³ barreira |
|---|---|---|---|---|
| passos | 824 | 3286 | 1894 | 1224 |
| colapsos que esgotaram 2000 passagens | 0 | 0 | 1110 | 780 |
| eventos (excesso acima da tolerância) | 0 | 0 | 1109 | 780 |
| replays (1 a cada 5 eventos) | 0 | 0 | 222 | 156 |
| passagens usadas quando converge | 1072 (máx 1597) | 738 (máx 874) | 1340 (máx 1998) | 1492 (máx 1998) |
| passagens nos replays sem limite | — | — | até 22 mil | até 22 mil |
| excesso na entrada do colapso, acima da tolerância (km³) | 4,0e7 (máx 3,2e8) | 2,3e7 (máx 1,1e8) | 2,7e8 (máx 6,7e8) | 5,9e8 (máx 1,0e9) |
| excesso após o colapso, bruto, máximo (km³) | 6,96 | 5,11 | 6,7e6 | 1,4e7 |
| excesso após o colapso, acima da tolerância, máximo (km³) | 0 | 0 | 6,7e6 | 1,4e7 |
| excesso no fim, bruto / acima da tolerância (km³) | 3,95 / 0 | 4,0 / 0 | 1,66e6 / 1,66e6 | 1,02e7 / 1,02e7 |
| espaço livre abaixo do teto (km³) | 2,3e10 | 2,6e10 | 1,6e10 | 1,7e10 |
| menor razão espaço livre / excesso de entrada | 67 | 229 | 14,1 | 15,1 |
| distância máxima até o espaço livre (células) | 7 (6–8) | 6 (4–8) | 11 (5–13) | 12 (11–15) |
| idem, média ponderada pelo excesso (células) | 2,13 | 1,92 | 3,72 | 4,04 |
| distância máxima (km) | 1459 (máx 1618) | 1251 (máx 1663) | 1558 (máx 1876) | 1871 (máx 2338) |
| idem, média ponderada (km) | 425 | 385 | 509 | 561 |
| aquecimento até 1 Ga (s) | 669 | 236 | 764 | 1015 |
| janela 1–3 Ga, total (s) | 154 | 513 | 1510 | 1163 |
| gancho da crosta, dentro do total (s) | 49,3 | 166,6 | 518,1 | 473,0 |
| … dos quais distância (s) | 41,8 | 138,2 | 226,2 | 148,6 |
| … dos quais replays (s) | 0 | 0 | 261,3 | 304,3 |
| total sem o gancho, por passo (s) | 0,127 | 0,105 | 0,524 | 0,564 |

Notas sobre a tabela:

- **Tempos:** são da segunda rodada. Os da primeira diferem em menos de 3%.
- **Eventos:** um dos 1110 colapsos esgotados do controle de 64³ terminou
  com excesso dentro da tolerância, por isso não virou evento.
- **Custo da distância:** nas janelas de 64³ ela custa 15% (controle) e 13%
  (barreira) do total. Ela só roda dentro do gancho, que é opcional.

### Passagens necessárias × distância

"Passagens necessárias" são as passagens usadas quando o colapso converge.
Quando ele esgota, são as do replay sem limite no mesmo mapa. Os eventos sem
replay (4 de cada 5) ficam de fora porque não sabemos de quantas passagens
precisariam. Esse viés de seleção tira de 64³ justamente casos acima de 2000.
Sobram 5716 amostras: 4110 de 48³ e 1606 de 64³.

| distância máxima (células) | n (48³ / 64³) | passagens, mediana | p90 |
|---|---|---|---|
| 4 | 25 / 0 | 228 | 235 |
| 5 | 494 / 19 | 417 | 759 |
| 6 | 2428 / 42 | 757 | 813 |
| 7 | 744 / 126 | 906 | 1486 |
| 8 | 419 / 210 | 862 | 1360 |
| 9 | 0 / 178 | 1425 | 1921 |
| 10 | 0 / 210 | 1734 | 1985 |
| 11 | 0 / 174 | 1996 | 17342 |
| 12 | 0 / 475 | 1700 | 9493 |
| 13 | 0 / 92 | 4258 | 5604 |
| 14 | 0 / 45 | 5917 | 16075 |
| 15 | 0 / 35 | 5523 | 13107 |

Na mesma distância, as duas malhas precisam de quantidades parecidas de
passagens (medianas, 48³ / 64³):

| distância (células) | 48³ | 64³ |
|---|---|---|
| 5 | 415 | 882 |
| 6 | 755 | 880 |
| 7 | 861 | 953 |
| 8 | 816 | 960 |

Nas distâncias 5 e 6, 64³ tem poucas amostras (19 e 42).

Ajustes em log–log nas 5716 amostras:

| modelo | R² | expoente da distância |
|---|---|---|
| log passagens ~ log distância (células) | 0,633 | 1,93 |
| + log volume de entrada | 0,660 | 1,44 (volume: 0,14) |
| log distância (km) + log volume | 0,612 | 1,44 (volume: 0,27) |

A correlação entre log passagens e log distância é 0,69 em 48³ e 0,57 em 64³.

![passagens × distância](passagens_distancia.svg)

![séries no tempo](comparacao.svg)

### Mapas na mesma idade e escala

Os mapas mostram a espessura e o excesso logo após o colapso. As quatro malhas
usam uma só escala de cor em todas as idades: espessura 0–78,34 km e excesso
0–8,34 km. Cinza quer dizer sem excesso acima de 70 km·(1 + 1e-9).

- [1,5 Ga](mapa_age_1500000000.svg)
- [2,0 Ga](mapa_age_2000000000.svg)
- [2,5 Ga](mapa_age_2500000000.svg)
- [3,0 Ga](mapa_age_3000000000.svg)

Cada mapa é o do primeiro passo que alcança a idade pedida. Por isso a idade
efetiva pode passar um pouco da pedida:

| idade pedida | 48³ controle | 48³ barreira | 64³ controle | 64³ barreira |
|---|---|---|---|---|
| 1,5 Ga | +3,29 Ma (passo 86) | +0,34 Ma (789) | +0,29 Ma (748) | +1,56 Ma (425) |
| 2,0 Ga | 0 (177) | 0 (1753) | 0 (1208) | 0 (711) |
| 2,5 Ga | +2,41 Ma (493) | +0,85 Ma (2628) | +0,99 Ma (1582) | +0,44 Ma (956) |
| 3,0 Ga | 0 (824) | 0 (3286) | 0 (1894) | 0 (1224) |

Em 2 e 3 Ga o desvio é zero porque essas idades são de saída da campanha e o
passo é cortado nelas. O maior desvio é 3,29 Ma em 1,5 Ga, 0,2% da idade.

**Fração da área do planeta** no teto (h ≥ 70 km·(1 − 1e-9)) e com excesso
(h > 70 km·(1 + 1e-9)):

- O cálculo usa `crust_coverage`, ponderado por `map_areas`. Numa grade
  latitude–longitude os pixels encolhem em direção aos polos, então as
  contagens não medem área.
- As contagens de pixels ficam como diagnóstico da malha. São 18432 pixels
  em 48³ e 32768 em 64³.
- Para reproduzir, rode `crust_age_coverage` (`gpu/crust.jl`). O resultado
  está em [`data/cobertura_idades.csv`](data/cobertura_idades.csv), com
  passo, idade efetiva, desvio, contagens e frações.

Área no teto / área com excesso (pixels entre parênteses):

| idade | 48³ controle | 48³ barreira | 64³ controle | 64³ barreira |
|---|---|---|---|---|
| 1,5 Ga | 30,48% (5523) / 0 | 15,66% (2776) / 0 | 40,35% (10673) / 0 | 40,46% (11701) / 0 |
| 2,0 Ga | 28,21% (4892) / 0 | 18,72% (3204) / 0 | 54,15% (15772) / 48,37% (14285) | 51,76% (15478) / 42,21% (12462) |
| 2,5 Ga | 26,57% (4481) / 0 | 21,93% (3603) / 0 | 66,06% (20108) / 65,59% (19641) | 60,95% (20797) / 60,14% (19944) |
| 3,0 Ga | 24,40% (4085) / 0 | 23,41% (3863) / 0 | 73,36% (22319) / 73,16% (22047) | 71,54% (24184) / 71,14% (23689) |

A 3 Ga, a barreira de 64³ tem mais pixels que o controle, tanto no teto
quanto com excesso. Em área a ordem se inverte: o controle cobre mais.

- **Contagem:** 24184 contra 22319 pixels no teto e 23689 contra 22047 com
  excesso.
- **Área:** 71,54% contra 73,36% no teto e 71,14% contra 73,16% com excesso.

O motivo é que os pixels a mais da barreira ficam em latitudes altas, onde
cada pixel cobre menos área. Com excesso acima de 60° de latitude são 7249
pixels na barreira e 4952 no controle; abaixo de 30° são 6445 e 6618. A primeira versão desta tabela dava percentuais
de contagem como se fossem de área. A revisão do #21 apontou o erro.

Em 64³ o excesso cobre quase todo o planalto no teto, mas é fino: a mediana
é de 1,6 m (controle) e 5,8 m (barreira) a 3 Ga. O máximo é 1,9 km e 8,3 km.

![mapas a 3 Ga](mapa_age_3000000000.svg)

### Diagnóstico

- **A distância em células explica boa parte da diferença no número de
  passagens.**
  - As passagens necessárias crescem com a distância com expoente ~1,9, perto
    do d² de uma acomodação difusiva. Isso explica 63% da variância.
  - O volume de entrada acrescenta pouco: o R² vai de 0,63 a 0,66.
  - A distância em km explica menos (0,61) que em células, como esperado se o
    custo for por passagem entre vizinhos.
  - Na mesma distância (7–8 células), 48³ e 64³ precisam de 800–960
    passagens.
  - 48³ nunca passou de 8 células. 64³ passa de 9 células na maior parte da
    janela, e a partir daí a mediana se aproxima de 2000 ou passa dele.
- **A distância cresce em 64³ por dois motivos.**
  1. *A malha é mais fina.* A mesma distância em km vale 4/3 mais células. No
     controle, a distância máxima em km fica perto nas duas malhas (medianas
     1459 e 1558 km), mas em células vai de 7 para 11.
  2. *O planalto no teto cresce.* Em 64³ a área no teto passa de ~40% para
     72–73% do planeta entre 1,5 e 3 Ga; em 48³ fica entre 16% e 30%. O excesso
     no meio de um planalto maior fica mais longe da borda, também em km: a
     barreira de 64³ chega a 2338 km.
- **O volume de crosta diverge entre as malhas.** É uma observação fora do
  escopo desta comparação.
  - Volume no controle: 48³ vai de 14,4e9 a 11,6e9 km³; 64³ vai de 14,7e9 a
    27,6e9 km³.
  - Volume na barreira: 48³ vai de 7,7e9 a 10,6e9 km³; 64³ vai de 13,0e9 a
    27,0e9 km³.
  - Volume removido pela subducção: 3,9e9 e 23e9 km³ em 48³; 83e9 e 77e9 km³
    em 64³.
  - Volume criado fora das operações de superfície registradas
    (variação − subducção): ~1e9 e ~26e9 km³ em 48³; ~96e9 e ~91e9 km³ em 64³.
  - Por isso 64³ tem mais área no teto e mais excesso na entrada do colapso.
- **Espaço livre não é o limite em nenhuma malha.** Ele é pelo menos 14 vezes
  o excesso de entrada.

Limites desta análise:

- é uma semente só;
- os eventos sem replay ficam de fora;
- a distância usada é a máxima, decidida por um único pixel, e por isso a
  variância é grande em 11–15 células (p90 de até 17 mil passagens).

## Balanços e tolerâncias

Máximos relativos ao longo da janela, nas quatro janelas (CPU Float64 sobre
os mapas baixados do Metal):

| | 48³ controle | 48³ barreira | 64³ controle | 64³ barreira | tolerância |
|---|---|---|---|---|---|
| volume no colapso | 3,5e-16 | 4,4e-16 | 4,0e-16 | 4,2e-16 | 1e-12 |
| félsico no colapso | 2,3e-14 | 1,6e-14 | 4,8e-14 | 4,0e-14 | 1e-12 |
| volume na erosão | 3,5e-16 | 4,4e-16 | 4,2e-16 | 4,2e-16 | 1e-12 |
| excesso bruto após / antes da erosão (máx) | 0,8027 | 0,8032 | 0,9983 | 0,9987 | ≤ (1 + 1e-12) + 1e-3 m³ |
| `stranded` do razão × registro | 6,0e-15 | 4,9e-15 | 1,6e-14 | 1,6e-14 | igualdade no teste de 16³ |

- A erosão nunca aumenta o excesso em nenhuma janela.
- O resíduo de energia acumulado já existia antes deste PR e vem do
  `energy.conduct` em Float32 (ver a seção F2 de [PROGRESSO](../../PROGRESSO.md)). Nada
  aqui o altera. Valores: −5,7e23 J e −5,4e26 J em 48³; −1,04e26 J e
  −6,95e25 J em 64³.

## Testes

- **CPU** (`julia --project=. test/runtests.jl`), testset novo "F2 (#2):
  distance from the excess to room", com 11 testes:
  - um pixel;
  - faixa de 2r+1 colunas;
  - volta leste–oeste;
  - polo;
  - sem espaço;
  - sem excesso;
  - médias.
- **CPU**, testset "F2 (#2): crust coverage by area, not by pixel count", com
  9 testes:
  - uma linha no equador e outra no polo, com a mesma contagem e áreas
    diferentes;
  - a troca das duas mantém as contagens e inverte as áreas;
  - as tolerâncias de 1e-9 abaixo e acima do teto;
  - um mapa sem pixels no teto.
- **Metal** (`gpu/test.jl`, "Crust log"):
  - a distância existe se e só se a entrada tem excesso acima da tolerância,
    e então vale pelo menos 1;
  - o mapa por idade é o do primeiro passo que alcança a idade e tem os
    estágios `:collapse` e `:erode`.

Resultados no commit dc6404e, depois da revisão (o commit seguinte só
atualiza este texto):

- **CPU:** 49 testsets, todos passam. Entre eles:
  - "F2 (#2): crust coverage by area, not by pixel count": 9/9;
  - "F2 (#2): distance from the excess to room": 11/11;
  - "F2 (#2): collapse stop reasons, replay and room": 36/36;
  - "F2 (#2): erosion does not create excess above the crust limit": 18/18.
- **Metal:** 21 testsets, todos passam. Entre eles:
  - "Crust log: same physics, consistent per-stage budgets": 11595/11595;
  - "Core barrier": 40/40;
  - "Resolution comparison at 16³": 179/179;
  - "Probe and hottest on demand leave the physics unchanged": 1184/1184.
- **Antes da revisão:** em 6226995 também passaram as duas suítes, com 48
  testsets na CPU.

## Próximo passo (para discussão, fora deste PR)

O padrão continua o mesmo. Para discutir:

1. **Teto rígido.**
   - O número de passagens poderia escalar com a malha (≈ d², ou com
     (nlat/96)² sobre o atual).
   - Outra opção é trocar o `:relax` pelo `:sweep` quando ele esgota.
2. **Relaxação física.** Escolher entre ela e o teto rígido.
3. **Volume de crosta entre malhas.** Antes de mudar o colapso, decompor a
   divergência de volume entre 48³ e 64³ em produção, subducção, delaminação
   e estoque inicial. A sugestão veio da revisão do #21. É uma questão de convergência entre resoluções (F1/F2), à parte do
   teto.
