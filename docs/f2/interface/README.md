# F2 — Difusividade turbulenta na interface núcleo–manto e dependência da grade (issue #2, PR parcial)

Este PR só mede: nenhuma equação física muda. `shell_eddy!` foi dividida em
`shell_means` e `shell_interfaces`, com a mesma aritmética. A comparação de
16³ com o controle de 6a66ddc e os testes bit a bit confirmam que nada mudou.

## Ferramenta

`interface_log!(run)` é um registro só de leitura, preso aos ganchos da G1.
Por passo, ele guarda:

- **Perfil das cascas.** É o que o comprimento de mistura usa: médias de θ,
  log η, fator de gravidade e metal por casca; as bordas de camada (onde a
  média de metal cruza 1/2); e, por interface, comprimento de mistura,
  limites viscoso e inercial, marca de "fluxo resolvido" e difusividade. O
  cálculo é exatamente o do passo. O teste confirma que o valor por casca que
  o passo guarda é a relaxação dessas interfaces, igual em todos os bits.
- **Faces núcleo–manto** (células com metal > 1/2 contra células com metal ≤ 1/2):
  - a condução molecular `k ΔT dx`;
  - para três regras do coeficiente turbulento da face (**aritmética**, a do
    modelo; **harmônica**; **zerada** na borda), o coeficiente médio, o
    coeficiente após o limite por passo e o fluxo turbulento separado em
    parcela de temperatura e **parcela adiabática**.

  Todas as regras preservam a mesma condução molecular.
- **Cascas das células de núcleo nas faces.** Contagem e difusividade
  turbulenta por casca, e a fração de faces cuja célula de núcleo fica abaixo
  da casca da borda (`deep_boundary_fraction`).

As três regras dão **estimativas instantâneas**: fluxo explícito a partir das
temperaturas com que a etapa de condução começa. O fluxo **efetivo** é o
`core_out_W` do razão do #17. Ele vem da solução implícita, em que o gradiente
muda durante o passo, e por isso difere da estimativa quando o coeficiente é
grande.

Reprodução:
- `./gpu/julia gpu/interface.jl DIR`: os três experimentos;
- `./gpu/julia gpu/interface.jl DIR shells`: janelas até 1,25e8 anos com as
  cascas das faces.

Os dados estão em `data/` e os gráficos são os `*.svg` desta pasta.

**Proveniência.** Commits `5da615f` (experimentos) e `e44e7fa` (janelas com as
cascas), ambos sem alterações locais, no Apple M5 Pro (Metal Float32, e CPU
Float64 no experimento 1). Os tempos de parede gravados nos `record_*.toml`
**não medem custo**: a máquina ficou ociosa ou estrangulada durante as
rodadas noturnas (CPU usada a 6–7%; o aquecimento de 64³ levou 6.442 s).

### Tolerâncias dos testes

- **Lados núcleo e manto:** concordam em 1e-9 (CPU Float64), como nos testes
  do razão.
- **Coeficientes de face:** 1e-12 relativo; são aritmética exata sobre os
  valores impostos.
- **Linearidade do fluxo turbulento** no valor imposto, no mesmo estado
  inicial: 1e-9.
- **Regra harmônica contra a condução molecular:** 1e-5 do fluxo molecular. A
  face guarda cerca de duas vezes o piso de 1e-12 m²/s, e as parcelas de
  temperatura e adiabática medem ~2e-6 do molecular.

## Experimento 1 — Planeta fechado de duas camadas, difusividade imposta no núcleo

Montagem: 16³, sem perdas, fontes nem segregação; metal = 1 em r < 1/2 e
núcleo 0,1 mais quente. O valor E_c é imposto no núcleo logo depois de
`shell_eddy!`; o manto fica no piso. Valores do primeiro passo (dt = 1 ano):

| E_c (m²/s) | coef. aritmético | coef. harmônico | efetivo (implícito) | instantâneo aritmético | parcela adiabática | molecular (= zerada ≈ harmônica) | efetivo / instantâneo |
|---|---|---|---|---|---|---|---|
| 1e-12 | 1e-12 | 1e-12 | 0,666 TW | 0,666 TW | ~0 | 0,666 TW | 1,000 |
| 1e-6 | 5e-7 | 2e-12 | 0,95 TW | 0,95 TW | 0,035 TW | 0,666 TW | 1,000 |
| 1e-3 | 5e-4 | 2e-12 | 289 TW | 289 TW | 35 TW | 0,666 TW | 1,000 |
| 1 | 0,5 | 2e-12 | 2,88e5 TW | 2,88e5 TW | 3,5e4 TW | 0,666 TW | 1,000 |
| 100 | 50 | 2e-12 | 2,85e7 TW | 2,88e7 TW | 3,5e6 TW | 0,666 TW | 0,988 |
| 1e3 | 500 | 2e-12 | 2,58e8 TW | 2,88e8 TW | 3,5e7 TW | 0,666 TW | 0,897 |
| 1e4 | 5e3 | 2e-12 | 1,45e9 TW | 2,88e9 TW | 3,5e8 TW | 0,666 TW | 0,503 |
| 1e5 | 5e4 | 2e-12 | 3,19e9 TW | 2,88e10 TW | 3,5e9 TW | 0,666 TW | 0,111 |

![duas camadas](two_layer.svg)

Medido:
- **Coeficiente.** O aritmético é exatamente (E_c + piso)/2 ≈ E_c/2, embora o
  manto esteja no piso.
- **Fluxo efetivo.** Cresce linearmente com E_c, igual à estimativa
  instantânea até ~100 m²/s. Acima disso a solução implícita equaliza θ entre
  os lados durante o passo e satura: 50% da estimativa em 1e4 e 11% em 1e5.
- **Cancelamento.** O núcleo cede o que o manto recebe, com concordância de
  1e-9 entre os dois lados.
- **Regras harmônica e zerada.** Ficam na condução molecular (0,666 TW).
- **Parcela adiabática.** É ~12% do fluxo turbulento da regra aritmética.
- **Float32 (Metal)** reproduz o Float64 nos dígitos mostrados.

## Experimento 2 — O mesmo planeta de duas camadas em 16³, 24³, 32³ e 48³

Montagem: mesmo raio do núcleo, borda nítida e borda difusa (rampa tanh de
largura 0,05). Três passos com a física do modelo; nada é imposto.

- **Borda.** É detectada uma única vez, em r = 0,5, em todas as malhas e nas
  duas larguras.
- **Borda nítida.** Todas as interfaces internas ao núcleo valem zero (sem
  gradiente superadiabático), e as células do núcleo ficam no piso.
- **Borda difusa.** As interfaces dentro do núcleo têm valores altos em todas
  as malhas: 1,4e7 m²/s em 16³ e 6,2e6 m²/s em 48³. Mas a célula fica com o
  menor valor das duas interfaces da sua casca, e só em 48³ duas interfaces
  vizinhas não nulas coincidem.
  - Em 48³ a média do núcleo sobe para 4e3 m²/s no terceiro passo; em 16³ a
    32³ fica no piso.
  - Mesmo em 48³, as células de núcleo junto às faces ficam no piso, e o
    fluxo é o molecular nas três regras.

## Experimento 3 — O caso da campanha (semente 42, controle) entre 1e8 e 1,35e8 anos

As malhas 32³, 48³ e 64³ seguem a campanha (mesmos cortes de idade) sem os
ganchos até 1e8 anos, e com eles até 1,35e8 anos. A trajetória de 48³ é
**idêntica bit a bit** à do #17 nos 9.036 passos da janela, e as janelas
curtas reproduzem as longas nas três malhas.

| malha | intervalo | passos | fração líquida | difusividade média no núcleo | nas células do núcleo nas faces | efetivo | instantâneo aritmético | molecular (= zerada) | harmônica |
|---|---|---|---|---|---|---|---|---|---|
| 32³ | 1e8–1,35e8 | 60 | 0,946 | 1e-12 | 1e-12 | 39 TW | 39 TW | 21 TW | 21 TW |
| 48³ | 1e8–1,23e8 | 109 | 0,998–0,999 | 1e-12 | 1e-12 | 45 TW | 45 TW | 40 TW | 40 TW |
| 48³ | 1,23e8–1,33e8 | 7284 | 0,999 → 0,986 | 4,4e3 (máx. 3,8e5) | 2,3e3 | 11.726 TW | 4,6e6 TW | 24 TW | 24 TW |
| 48³ | 1,33e8–1,35e8 | 1642 | 0,986 → 0,717 | 5,5e4 | 3,6e4 | 18.423 TW | 1,0e7 TW | 3,9 TW | 3,9 TW |
| 64³ | 1e8–1,35e8 | 251 | 0,989–0,992 | 1e5 → 150 | 1,6e-6 | 81–82 TW | 81–82 TW | 41 TW | 46 TW |

![48³](event_48.svg)

Medido:
- **Bordas de camada.** Uma única borda interna, estável em toda a janela:
  r = 0,5625 em 32³ e 64³ (casca 9 de 16 e casca 18 de 32) e r = 0,5833 em
  48³ (casca 14 de 24). A detecção não oscila e não falha.
- **Onde ficam as células de núcleo nas faces** (janelas até 1,25e8 anos):

  | malha | faces por casca da célula de núcleo | abaixo da casca da borda |
  |---|---|---|
  | 32³ | casca 9: 1272, casca 10: 456 | 0% |
  | 48³ | casca 13: 1008, casca 14: ~2500, casca 15: ~330 | **26%** |
  | 64³ | casca 18: 4512, casca 19: 2064, casca 20: 312 | 0% |

  Uma casca é a camada radial pela qual o passo agrupa as células. A casca de
  uma célula pode ficar abaixo da borda.
  - A difusividade de uma casca é o menor valor das duas interfaces dela. Por
    isso a casca da borda fica sempre no piso (comprimento de mistura nulo na
    borda), e só as cascas abaixo dela podem ligar.
  - Em 48³ a casca da borda tem metal médio 0,505, e 26% das faces têm a
    célula de núcleo na casca 13. Em 32³ e 64³ (metal médio 0,83 e 0,88 na
    casca da borda) nenhuma face tem.
- **Quando a difusividade passa para as faces.** Em 48³, nas janelas curtas,
  a difusividade das células de núcleo nas faces sai do piso só na casca 13.
  Na janela longa, a partir de 1,23e8 anos, os 2.151 passos em que isso
  acontece levam **99,4%** da energia que sai do núcleo (4,86e30 de
  4,89e30 J).
- **64³.** A difusividade média do núcleo está alta já em 1e8 anos
  (1e5 m²/s), mas as células de núcleo nas faces seguem no piso. O fluxo é o
  molecular mais o termo do lado do manto (~4e-6 a 4e-5 m²/s nas cascas 19 e
  20), e o núcleo não congela.
- **32³ e 64³.** O controle passa da condução molecular (39 contra 21 TW e
  82 contra 41 TW). O excesso vem do lado do manto (média aritmética) e
  desaparece nas regras harmônica e zerada.
- **O que liga a difusividade no núcleo.** No início do evento de 48³, θ das
  cascas 10 a 13 difere em ~1e-5 (5,97632; 5,97633; 5,97631; 5,97631). O
  limite inercial `l² √(α g Δθ Ts / (16 Δr))` cresce com a raiz do gradiente:
  Δθ ~ 1e-5 com l ~ 2,6e5 m já dá ~4e4 m²/s. O sinal dessas diferenças
  alterna entre passos, e a difusividade liga e desliga de forma
  intermitente.
- **Instantâneo × efetivo.** Com coeficientes de 1e3–1e5 m²/s, a estimativa
  instantânea aritmética (4,6e6 a 1,0e7 TW) é 400 a 550 vezes o efetivo. A
  solução implícita satura como no experimento 1. A comparação entre regras
  é feita no mesmo estado; o valor absoluto da estimativa não prevê o fluxo
  do passo.

## Separação dos efeitos (medido)

1. **Regra de face.** É a via pela qual o calor sai.
   - **Zerada:** o fluxo instantâneo é a condução molecular nas três malhas e
     em todos os passos da janela, inclusive no evento de 48³.
   - **Harmônica:** dá o mesmo em 32³ e 48³. Em 64³ soma ~5 TW (46 contra
     41 TW), porque os dois lados da face têm valores pequenos, mas acima do
     piso.
2. **Detecção das camadas.** A borda é detectada corretamente e de forma
   estável. O que depende da grade é a **geometria**: a borda vem das médias
   de metal por casca, e as faces vêm do metal de cada célula. Só em 48³ um
   quarto das células de núcleo nas faces cai numa casca em que a
   difusividade pode ligar.
3. **Ativação no núcleo.** Gradientes no nível do arredondamento ativam a
   difusividade num núcleo bem misturado. Isso acontece em 48³ e também em
   64³, mas só vaza onde os itens 1 e 2 coincidem.

## Hipóteses e limitações

- **Estimativas instantâneas.** Elas comparam regras no mesmo estado, mas não
  dizem qual seria a trajetória com outra regra. Só um PR que mude a física
  mostra isso.
- **Física do limite inercial.** Um núcleo líquido quase adiabático convecta
  vigorosamente, então uma difusividade alta dentro dele pode ser física. O
  que este diagnóstico aponta como artefato é a passagem dessa difusividade
  pela face (média aritmética) e a dependência da posição das células em
  relação às cascas.
- **Ruído de Float32.** A sensibilidade ao arredondamento, com diferenças de
  θ entre cascas perto de 1e-5, pode depender da precisão. Não foi testada em
  Float64 no caso completo.
- **Por que 64³ não congela.** Em 64³ os itens 1 e 2 não coincidem nesta
  janela, o que é compatível com o fato de não congelar. Uma janela maior
  confirmaria.
