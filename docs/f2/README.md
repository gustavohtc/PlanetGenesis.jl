# F2 — Diagnóstico dos balanços (issue #2, primeiro PR)

Este PR só mede: nenhuma equação física muda. A operação `energy` ganhou as
etapas `energy.enthalpy` e `energy.conduct`, com a mesma aritmética. O teste
"Ledger leaves the physics unchanged" confirma, bit a bit, que os passos e os
campos são idênticos com o razão ligado e desligado (Metal Float32 e CPU
Float64).

## O que foi feito

- **`device_balance!(run) -> Ledger`.** O razão usa os ganchos da sonda da
  G1. Antes e depois de cada operação (`parent.child` nas etapas), ele mede no
  host, em Float64:
  - energia de duas fases, separada entre núcleo (células com metal > 1/2 no
    início da operação) e manto;
  - volume de metal e de silicato;
  - por espécie (H2O, CO2, N2): manto, atmosfera (inclui o oceano), crosta e
    escape;
  - mapa da crosta, crosta produzida acumulada, crosta afundada acumulada, o
    inventário `crosta + afundada − produzida` e o basalto fértil do manto.
- **Variações.** Energia e metal somam as variações célula a célula, porque a
  diferença entre dois totais de ~1e31 J perderia passos pequenos no
  arredondamento.
- **Fontes e perdas explicadas:**
  - perda na superfície (`energy.conduct`);
  - tubo de calor (`volatiles`);
  - calor radiogênico (`radiogenic`);
  - crosta subductada e delaminada (`surface.subduct`, a partir dos mapas
    devolvidos pela etapa).

  O resíduo de cada operação é `variação − explicado`.
- **Segregação.** Agrupa a liberação gravitacional e a troca de entalpia na
  mesma etapa, então é reportada como **saldo conjunto** (`explained = NaN`).
  No resíduo do passo, ela entra como fonte medida.
- **Sem dupla contagem.** Os totais do passo somam só as operações de nível 1.
  O teste confirma que as etapas `surface.*` somam exatamente a operação
  `surface` para crosta, água, energia e metal.
- **Transferência núcleo–manto.** Na etapa de condução, ela é calculada a
  partir dos pesos de face e das temperaturas resolvidas, duas vezes: somando
  o laplaciano e a fonte adiabática sobre as células do núcleo (o que o núcleo
  perde) e, separadamente, sobre as do manto (o que o manto ganha). As faces
  internas se cancelam em cada região. Cada passo registra:
  - `core_out_W` e `mantle_in_W`, com sinais opostos nas variações de energia
    `conduct_core_W` e `conduct_mantle_W`;
  - `core_conductive_W`, a condução molecular sozinha (`k ΔT dx` por face,
    com k harmônico);
  - `core_eddy_m2s`, a difusividade turbulenta média no núcleo.
- **Teto da crosta.** Para cada operação ficam o pico do mapa (`peak_km`) e
  quantas vezes ela levou o mapa de ≤ 70 km para > 70 km (`exceed`).

### Tolerâncias dos testes (CPU Float64, 16³)

- Uma operação conservativa muda um total de ~1e31 J (ou ~1e21 m³) pelo
  arredondamento das atualizações por célula. Isso dá ~1e-16 por célula e
  ~1e-13 do total em centenas de passos. A tolerância de 1e-9 deixa folga,
  enquanto um termo ausente (perda de ~1e-5 da energia por passo, crosta
  afundada) é ordens de grandeza maior.
- Voláteis: 1e-8, a tolerância da bissecção do equilíbrio.
- Transferência núcleo–manto: cada célula guarda H ~ 1 com precisão de
  ~1e-16. Por isso as comparações são feitas em joules contra 1e-13 da
  energia total, e não em relação ao fluxo, que em passos curtos é da ordem
  do próprio arredondamento.

## Casos

Todos no commit `981bb94` (`dirty = false`), com semente 42, no Apple M5 Pro
(Metal, Float32). Eles seguem a campanha longa da F1: passo inicial de 1 ano,
cortes nas idades `LONG_AGES` e o mesmo adaptador. O caso de 48³ roda sem o
razão até 1e8 anos e reproduz a trajetória da campanha.

| caso | intervalo (anos) | passos | parede (s) | ms/passo com razão |
|---|---|---|---|---|
| 24³ all | 0–1e8 | 1639 | 43 | 26 |
| 24³ controle | 0–1e8 | 1301 | 34 | 26 |
| 32³ controle | 0–1e8 | 2254 | 71 | 31 |
| 32³ all | 0–1e8 | 2700 | 86 | 32 |
| 48³ controle | 1e8–3e8 | 10741 | 828 | 77 (44 sem razão na G1) |

Reprodução: `./gpu/julia gpu/balances.jl DIR 48 42 control 1e8 3e8`. Os
arquivos ficam em `data/`:
- `*.toml`: proveniência;
- `*_operations.csv`: variação, explicado e resíduo por operação e grandeza;
- `*_crust.csv`: picos e ultrapassagens do teto, crosta subductada e
  delaminada;
- `*_steps.csv.gz`: uma linha por passo.

Os gráficos `*.svg` são gerados por `balance_timeline`. `summary.csv` reúne
os números abaixo.

## Medido

### 1. Os balanços fecham (exceto o basalto fértil)

| caso | resíduo de energia / perda acumulada | pior metal (por operação) | pior H2O | pior CO2 | inventário da crosta |
|---|---|---|---|---|---|
| 24³ all | −3,7e-6 | 1,1e-4 (segregação) | 1,4e-6 | 2,5e-7 | −1,3e-9 |
| 24³ controle | −3,7e-6 | 6,1e-5 | 1,4e-6 | 2,5e-7 | −7,8e-9 |
| 32³ all | −3,3e-6 | 1,6e-4 | 1,7e-6 | 3,2e-7 | −2,6e-7 |
| 32³ controle | −3,1e-6 | 8,6e-5 | 1,7e-6 | 3,3e-7 | −1,0e-6 |
| 48³ controle | 9,8e-5 | 1,6e-3 | 8,8e-6 | 1,1e-6 | 6,3e-7 |

- **Energia.** Sobra ~1e-6 a 1e-4 da perda acumulada. É o nível do Float32:
  no 48³ passaram 6,9e30 J pela fronteira do núcleo. A etapa
  `energy.enthalpy` (recalcular H a partir de T, o resíduo da equilibração
  anterior) contribui com 2e26 J no 48³ (3e-5 da perda).
- **Metal.** A segregação em Float32 perde de 6e-5 a 1,6e-3 do volume de
  metal. Em Float64 (teste em 16³) a mesma operação conserva o metal em
  1e-12.
- **Voláteis e crosta.** Fecham no nível do Float32. O inventário da crosta
  só varia no envio do mapa para o dispositivo (`surface.upload`, Float64 →
  Float32).

### 2. O congelamento do núcleo em 48³ vem da difusividade turbulenta, não de um erro de balanço

![48³](48_42_control_1e8_3e8.svg)

| intervalo (anos) | passos | núcleo → manto (média) | condução molecular | difusividade turbulenta média no núcleo | perda na superfície | fração líquida |
|---|---|---|---|---|---|---|
| 1,00e8–1,23e8 | 109 | 45 TW | 40 TW | 1e-12 m²/s (piso) | 175 TW | 0,998 → 0,999 |
| 1,23e8–1,33e8 | 7284 | 11.726 TW | 24 TW | 4,4e3 m²/s (máx. 3,8e5) | 3.563 TW | 0,999 → 0,986 |
| 1,33e8–1,48e8 | 2634 | 5.356 TW | 1,8 TW | 2,1e4 m²/s | 8.244 TW | 0,986 → 0,000 |
| 1,48e8–3e8 | 713 | 127 TW | 0,1 TW | 0,07 m²/s | 305 TW | 0 |

- **Perda do núcleo.** Na janela, o núcleo perde 6,9e30 J (68% da sua
  energia). A perda está toda na etapa de condução: `conduct_core_W` =
  −`core_out_W`, e o lado do manto confere.
- **Picos.** 2.819 passos têm mais de 1.000 TW e levam 6,2e30 J. Nesses
  passos, a condução molecular é no máximo 2,8% da transferência; o resto
  passa pela difusividade turbulenta e pela sua fonte adiabática.
- **Liga e desliga.** A difusividade turbulenta do núcleo sai do piso
  (1e-12 m²/s) em ~1,23e8 anos e liga e desliga de forma intermitente até o
  núcleo solidificar. Os passos caem para 100–2000 anos, limitados pela
  temperatura.
- **Resíduo.** O resíduo de energia acumulado sobe durante o evento até ~5e-4
  da perda e volta a ~1e-4. Isso é arredondamento em Float32 de
  transferências de até 3,7e6 TW, não uma fonte ausente.
- **24³ e 32³ até 1e8.** A difusividade turbulenta do núcleo fica no piso
  depois de 1e6 anos, e o núcleo segue líquido (0,95–0,99).
  - Na variante `all` (sem difusividade turbulenta onde o fluxo é resolvido),
    o fluxo núcleo → manto em 1e8 é igual à condução molecular (20–22 TW).
  - No controle, o total passa da condução: 21,3 contra 19,9 TW em 24³ e
    39,3 contra 21,4 TW em 32³.

### 3. Teto da crosta (70 km)

| caso | quem leva o mapa acima de 70 km (vezes : pico) | máximo no fim do passo |
|---|---|---|
| 24³ all | volatiles 311 : 231 km; denude 529 : 70,0 km | 70,0005 km |
| 24³ controle | volatiles 391 : 71,6 km | 70,0 km |
| 32³ all | advect 1081 : 128 km; volatiles 604 : 128 km; denude 418 : 70,0 km | 70,0 km |
| 32³ controle | advect 1359 : 128 km; volatiles 298 : 128 km | 70,0 km |
| 48³ controle | volatiles 10741 : 118 km | 70,0 km |

- **Dentro do passo.** A produção (`volatiles`) e a advecção do mapa passam
  do teto. O colapso devolve o mapa a 70 km no mesmo passo. A denudação só
  ultrapassa por arredondamento (≤ 0,001 km).
- **Fim do passo.** Nessas malhas o mapa nunca termina um passo acima do teto
  além de ~0,5 m (Float32). `stranded`, o volume que o colapso não conseguiu
  acomodar, fica abaixo de 6e9 m³ (milímetros por pixel).
- **64³.** Os 72,9 km da campanha de 64³ não se reproduzem em 24³–48³.

### 4. Produção e destruição da crosta (m³)

| caso | produzida | subductada | delaminada | refertilizada (manto) | refertilizada / afundada |
|---|---|---|---|---|---|
| 24³ all | 1,14e20 | 3,43e19 | 5,24e19 | 1,14e20 | 1,31 |
| 24³ controle | 2,42e19 | 6,12e18 | 7,4e16 | 1,28e19 | 2,06 |
| 32³ all | 9,34e19 | 4,37e19 | 3,17e19 | 1,02e20 | 1,35 |
| 32³ controle | 2,40e19 | 1,32e19 | 4,4e17 | 3,10e19 | 2,27 |
| 48³ controle (1e8–3e8) | 1,36e20 | 7,97e19 | 4,86e19 | 1,34e20 | 1,05 |

### 5. O basalto fértil não se conserva

`basalto = fértil no manto + mapa da crosta`. Medido:

- **Refertilização** (operação `surface`, fora das etapas): devolve ao manto
  de 1,05 a 2,27 vezes o volume afundado. O código aplica o volume
  `afundado / volume da camada rasa` como fração **a todas as células** e
  trava a depleção em zero, o que também apaga a fertilidade extra das
  heterogeneidades (depleção negativa).
- **Extração durante o oceano de magma** (`volatiles`): consome fertilidade
  sem formar crosta, −2,6e18 m³ em 24³ e −9,5e18 m³ em 32³ até 1e8 anos. Em
  48³ depois de 1e8, sem oceano de magma, é ~0.
- **Segregação e convecção:** de −7e17 a +6e16 m³. As depleções e o metal são
  transportados separadamente, e o produto `(1 − M)(f − D)` não se conserva.

## Hipóteses (não testadas neste PR)

1. **Difusividade turbulenta na fronteira núcleo–manto.**
   - A face usa a média aritmética `(E_I + E_J)/2`. Quando um lado tem
     difusividade turbulenta alta, a face a transmite mesmo que o outro lado
     esteja no piso. Isso explicaria:
     - o excesso do controle sobre a condução em 24³ e 32³ (vindo do lado do
       manto);
     - a transferência de 1e4–1e6 TW em 48³ (vindo do lado do núcleo).
   - O comprimento de mistura (`shell_eddy!`) usa como bordas de camada os
     raios em que o metal médio da casca cruza 1/2. Como a casca depende da
     malha, isso pode explicar por que só 48³ liga a difusividade turbulenta
     do núcleo.
   - Testes possíveis: média harmônica, ou difusividade turbulenta zerada nas
     faces que cruzam uma borda de camada.
2. **Teto da crosta em 64³.** Os 72,9 km podem vir do colapso `:relax`
   esgotando as 2000 passagens. A G1 mediu até 565 ms por passo no colapso de
   64³. Basta rodar o razão em 64³ e ver se `stranded` > 0 coincide com os
   picos.
3. **Metal em Float32.** A perda de até 0,16% na segregação pode ser um viés
   de arredondamento perto de M = 0 ou 1 nas subetapas.
4. **Terra 26 → 72% em 64³.** A refertilização acima do afundado e a extração
   sem crosta mudam o basalto disponível por malha. Isso pode contribuir para
   a diferença de crosta e de terras emersas entre malhas, mas não foi medido
   em 64³.

As correções estruturais (média na face, refertilização conservativa,
extração sob o oceano de magma) ficam para um PR separado, depois da revisão
destes resultados.
