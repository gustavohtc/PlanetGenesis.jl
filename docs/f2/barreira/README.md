# F2 — Barreira núcleo–manto (issue #2, PR separado)

Correção estrutural proposta a partir do diagnóstico de
[`../interface/README.md`](../interface/README.md), entregue **como opção**:
o padrão continua sendo o controle de 6a66ddc. Se a barreira vira o padrão é
uma decisão posterior a estes resultados.

## O que muda

A opção nova `PhysicalPlanet(eddy_across_core=false)` corresponde à variante
`core_barrier` da campanha:

- Faces entre uma célula de núcleo (metal > 1/2) e uma de manto não recebem
  difusividade turbulenta: nem no termo de temperatura (`physical_faces!`)
  nem na parcela adiabática (`adiabatic_source!`). Nessas faces o calor passa
  só por condução molecular. As demais faces não mudam.
- A barreira é definida **por célula**, a mesma regra que classifica as faces
  no diagnóstico. Com isso some a dependência da posição das células em
  relação às cascas, que em 48³ deixava 26% das faces com a célula de núcleo
  numa casca onde a difusividade podia ligar.
- A mistura dentro do núcleo e dentro do manto continua como antes (limites
  viscoso e inercial, relaxação por casca).

Com `eddy_across_core=true` (padrão) o passo é aritmeticamente o mesmo de
antes. A comparação de 16³ com 6a66ddc continua passando, e os controles
desta campanha reproduzem os CSVs da F1 (`simulations/f1_longa`) em todas as
colunas físicas, nas três malhas.

## Testes (`gpu/test.jl`, bloco `# ---- F2 (#2): barreira`)

Montagem: planeta fechado de duas camadas, 16³, CPU Float64, difusividade do
núcleo imposta em {piso, 1, 1e3, 1e5} m²/s.

- **Regra registrada.** `interface_log!` registra a regra que o passo usou
  (`model_rule = "zero"`).
- **Cancelamento núcleo × manto.**
  - Tolerância absoluta: 1e-12 da estimativa da regra aritmética, a escala do
    fluxo turbulento que as células do núcleo trocam entre si.
  - Medido: diferença de até 7 MW, contra trocas internas de até ~3e22 W.
- **Fluxo pela fronteira.**
  - Fica entre 0,8 e 1 + 1e-6 vezes a condução molecular instantânea.
  - Medido: 0,55–0,67 TW com a barreira, contra até 3e9 TW sem ela.
  - Por que até 15% abaixo: a mistura forte deixa o topo do núcleo adiabático
    e mais frio durante o passo, e a solução implícita leva isso em conta.
- **Energia.** No planeta fechado ela se conserva a 1e-9 do total em 5 passos
  com 1e3 m²/s, nos resíduos do razão.
- **Campanha 16³.** A variante `core_barrier` chega a todas as idades de
  comparação com saídas finitas, e o padrão continua o controle.

## Campanha: semente 42, 32³/48³/64³, até 4,5e9 anos

Rodada em `07700c0`, sem alterações locais, Metal Float32, com controle e
barreira no mesmo commit. Os dados estão em `data/`.

![controle × barreira](barreira.svg)

| idade | grandeza | controle 32/48/64 | amplitude entre malhas | barreira 32/48/64 | amplitude entre malhas |
|---|---|---|---|---|---|
| 1e9 | fração líquida do núcleo | 0,95 / **0** / 0,99 | 0,99 | 1 / 1 / 1 | 0 |
| 1e9 | T limite núcleo–manto (K) | 4468 / 2403 / 4158 | 2065 | 4854 / 5189 / 4889 | 335 |
| 1e9 | T média (K) | 2747 / 1841 / 2679 | 907 | 2840 / 2843 / 2848 | **8** |
| 1e9 | fluxo na superfície (TW) | 96,0 / 58,9 / 75,9 | 37,1 | 89,3 / 90,9 / 98,9 | 9,6 |
| 4,5e9 | fração líquida do núcleo | 0,94 / **0** / 0,47 | 0,94 | 1 / 1 / 0,94 | 0,06 |
| 4,5e9 | T limite núcleo–manto (K) | 3369 / 2414 / 3037 | 954 | 3741 / 3772 / 3438 | 335 |
| 4,5e9 | T média (K) | 2234 / 1770 / 2106 | 464 | 2375 / 2317 / 2234 | 140 |
| 4,5e9 | fluxo na superfície (TW) | 37,6 / 22,3 / 36,8 | 15,3 | 37,6 / 38,1 / 38,8 | **1,2** |
| 4,5e9 | crosta média (km) | 11,0 / 20,3 / 53,1 | 42,1 | 4,8 / 22,6 / 52,6 | 47,8 |
| 4,5e9 | fração de terra | 0,27 / 0,32 / 0,72 | 0,45 | 0,19 / 0,45 / 0,70 | 0,52 |
| 4,5e9 | oceano (km) | 0,95 / 1,67 / 2,47 | 1,53 | 0,67 / 0,80 / 2,59 | 1,92 |
| 4,5e9 | passos | 4301 / 18613 / 17274 | — | 4050 / 11247 / 24030 | — |

Medido:
- **48³ não congela.** Com a barreira o núcleo de 48³ fica líquido até
  4,5e9 anos; no controle ele congela entre 1e8 e 3e8 anos.
- **A dispersão térmica entre as malhas diminui para a semente 42.** A
  convergência térmica **segue em aberto**: é uma semente só, e a dispersão
  da temperatura média volta a crescer depois de 1e9 anos.
  - Temperatura média: com a barreira, a amplitude vai de 8 K em 1e9 anos
    para ~140 K em 4,5e9 anos; no controle era 907 e 464 K.
  - Fluxo na superfície em 4,5e9 anos: de 15,3 para 1,2 TW.
  - Temperatura no limite núcleo–manto: de ~950–2070 K para 335 K.
- **A crosta segue sensível à grade.**
- **64³** também muda: no controle o núcleo cai para 47% de líquido em
  4,5e9 anos; com a barreira, para 94%. É a única malha em que a barreira
  ainda deixa o núcleo começar a solidificar.
- **Superfície.** Crosta, terra e oceano **não** convergem entre as malhas em
  nenhuma das duas variantes. Em 4,5e9 anos a amplitude da crosta é de 42 km
  no controle e 48 km com a barreira. A barreira não é a causa: a crosta de
  64³ já era a mais espessa no controle, e a dependência vem da superfície
  (questão do #17).
- **Custo.** Em 64³ a barreira dá 24.030 passos contra 17.274 do controle.
  Os passos extras se concentram entre 1e5 e 1e6 anos (8.222 contra 3.357 até
  1e6), quando o núcleo, mais quente, fica perto do solidus. O tempo de
  parede foi praticamente o mesmo (2117 contra 2106 s); em 48³ caiu de 808
  para 547 s.

## Janela 100–300 Ma em 48³ (semente 42): controle × barreira, razão por passo

`balance_case(dir, 48, 42, v; start=1e8, until=3e8)` (razão do #17, Metal
Float32), com os mesmos cortes de idade da campanha.

- **Controle.** É o do #17: a reexecução neste branch é idêntica, linha a
  linha, ao `48_42_control_100000000_300000000_steps.csv` de `981bb94` (sem
  alterações locais). Os dados ficam em `docs/f2/data/` e não são repetidos
  aqui.
- **Barreira.** Rodada em `fdbae32` sem alterações locais; os dados ficam em
  `data/janela_48/`, com o resumo em `window_summary.csv`.

Integrais ponderadas por dt (W × dt somados nos passos), de 1e8 a 3e8 anos:

| grandeza | controle | barreira |
|---|---|---|
| passos | 10.741 | 549 |
| fração líquida do núcleo, 100 → 300 Ma | 0,998 → **0** | 1,000 → 1 |
| núcleo → manto, lado do núcleo (J) | 6,90049e30 | 2,77779e29 |
| núcleo → manto, lado do manto (J) | 6,90052e30 | 2,77780e29 |
| cancelamento (núcleo − manto) / núcleo | −3,2e-6 | −5,1e-6 |
| parte molecular (J) | 3,78e28 (0,55%) | 2,77780e29 (≈ 100%) |
| núcleo → manto médio / pico por passo | 1.093 / 3,7e6 TW | 44,0 / 45,7 TW |
| fluxo na superfície médio (condutivo + heat pipe) | 1.255,9 TW | 150,5 TW |
| fluxo na superfície, pico por passo | 19.619 TW | 200 TW |
| heat pipe (J) | 1,31e30 | 1,12e29 |
| resíduo de energia acumulado final (J) | 6,5e26 | −2,6e26 |
| maior resíduo acumulado / calor perdido | 8,2e-5 | 2,7e-4 |

![janela 48³](janela_48.svg)

Medido:
- **Fluxo pela fronteira.** Com a barreira, o fluxo núcleo → manto é a
  condução molecular: as duas integrais diferem em 5e-6, a mesma ordem do
  cancelamento entre os lados.
- **Pico.** O pico de energia do controle (até 3,7e6 TW na fronteira e
  1,96e4 TW na superfície, por passo) não aparece com a barreira. O gráfico
  anterior, só com o fluxo superficial nas idades de saída, escondia esse
  pico.
- **Cancelamento.** Fica em ~1e-6–1e-5 em Metal Float32 nas duas variantes.
- **Resíduo acumulado relativo.** É maior com a barreira (2,7e-4 contra
  8,2e-5) porque o denominador é ~8 vezes menor. Em joules o resíduo final é
  menor (2,6e26 contra 6,5e26 J).
- **Tempo.** A barreira levou 43 s de parede contra 847 s do controle, com
  122 e 168 s de aquecimento até 1e8 anos (a parte sem o razão).

## Hipóteses e limitações

- **Uma semente só (42).** A convergência do estado térmico entre malhas
  precisa de mais sementes (7 e 1234, como na F1) antes de servir de
  conclusão.
- **Núcleo sem solidificar em 32³ e 48³.** Com a barreira, o núcleo dessas
  malhas não solidifica nada em 4,5e9 anos (T no limite núcleo–manto ≈
  3740–3770 K); em 64³ começa a solidificar no fim. Para um planeta como a
  Terra se esperaria um núcleo interno crescendo. Isso pode refletir:
  - o núcleo ainda quente demais por ter conduzido só molecularmente na
    fronteira;
  - o critério de solidificação;
  - a falta de outro mecanismo de transporte na camada limite.

  Não foi investigado aqui.
- **Abrupta por construção.** A barreira é um corte em metal = 1/2. Uma
  alternativa mais suave seria a média harmônica nas faces núcleo–manto. Pelo
  diagnóstico, a harmônica difere da regra zerada só por alguns TW em 64³.
- **A barreira é uma escolha de modelo.** A condução molecular na fronteira
  representa uma camada limite térmica não resolvida, e a grade não resolve a
  camada limite real do topo do núcleo. Num modelo de parâmetros, o fluxo
  núcleo–manto seria controlado pela camada limite do manto.
