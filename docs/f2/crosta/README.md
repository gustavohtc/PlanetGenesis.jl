# F2 — Crosta acima do teto em 64³ (issue #2, PR parcial)

Este PR só faz diagnóstico, sem mudar a física: o passo padrão segue igual bit
a bit (Metal Float32 e CPU Float64), com e sem os registros. A escolha entre
teto rígido e relaxação física fica para depois destes resultados.

## Pergunta

Na campanha de 64³ (semente 42) o volume acima do teto de 70 km
(`stranded`) passa de poucos km³ até 1e9 anos para ~1e6 km³ (controle) e
~1e7 km³ (barreira) em 3e9 anos. Há três explicações possíveis:

1. **Passagens esgotadas.** O `:relax` para nas 2000 passagens antes de
   acomodar o excesso, mas haveria espaço.
2. **Falta de espaço.** Não há volume livre abaixo do teto,
   Σ max(teto − h, 0) × área, para receber o excesso.
3. **Erosão.** A difusão de espessura depois do colapso recria excesso.

`E_c > 0` sozinho não decide entre elas: o `:relax` ignora excessos até
teto × 1e-9, mas `stranded` soma todo resíduo positivo.

## O que foi acrescentado

- **`src/Tectonics.jl`**
  - O colapso devolve o motivo da parada: `:converged`, `:passes` ou
    `:stagnated` (este só se `stagnation > 0`).
  - Devolve também as passagens executadas. A varredura final, que não move
    nada, conta. A passagem interrompida pela verificação de estagnação não
    conta.
  - Com `diagnostics=true` devolve também a capacidade livre e o excesso. Sem
    essa opção (padrão) as duas varreduras extras do mapa não rodam: o
    resultado traz `capacity = NaN` e `excess = nothing`.
  - Com `stagnation = 0` (padrão), a aritmética é a mesma de antes.
  - A estagnação é verificada antes das passagens 1, 1 + s, 1 + 2s… Ela
    para o colapso só se o excesso bruto não caiu desde a verificação
    anterior **e** o espaço livre abaixo do teto é no máximo 1e-6 desse
    excesso.
    - Na revisão, o critério antigo (excesso acima da tolerância sem queda)
      parava cedo demais com intervalos 1 e 2 em mapas que convergem.
    - Medido nos casos mínimos: enquanto o colapso converge, tanto o excesso
      bruto quanto o acima da tolerância podem ficar parados ou subir por
      uma passagem, porque pixels cruzam a tolerância. No planalto de raio
      20, o bruto não caiu em 368 de 36 181 passagens; o acima da
      tolerância, em 2115.
    - Com o critério novo, intervalos 1, 2, 5 e 1000 dão o mesmo resultado:
      - os casos convergentes têm as mesmas passagens sem verificação;
      - o caso sem espaço para com o mesmo excesso do `:sweep`;
      - o mapa saturado para depois de exatamente s passagens.
    - Nas janelas de 64³ (intervalo 1000, critério antigo) nenhum replay
      estagnou: todos convergiram, e o critério novo só é mais restritivo.
      Os resultados não mudam.
  - Funções novas:
    - `crust_excess(h, teto, área)`: excesso bruto, acima da tolerância,
      máximo e número de células;
    - `crust_capacity`: espaço livre abaixo do teto;
    - `collapse_replay`: repete o colapso no mesmo mapa com `:relax` sem o
      limite de 2000 passagens (teto de segurança de 1e5 e detecção de
      estagnação a cada 1000 passagens) e com `:sweep`.
- **`crust_log!(run; replay_every, safety, stagnation)`**
  (`ext/device/crust.jl`)
  - Recusa `replay_every ≤ 0`, `safety ≤ 0` e `stagnation < 0` antes de
    instalar o gancho.
  - Gancho G1 em cada operação de superfície: avanço do mapa, subducção,
    colapso, erosão e denudação.
  - Por operação registra:
    - espessura máxima antes e depois;
    - excesso bruto e acima da tolerância, antes e depois;
    - excesso acrescentado e removido, pixel a pixel;
    - volume e félsico, antes e depois;
    - capacidade livre.
  - Quando o colapso deixa excesso acima da tolerância, a cada
    `replay_every` eventos refaz o colapso sobre o mapa de entrada.
  - Guarda mapas de todas as etapas no primeiro e no maior evento de colapso
    e de erosão.
- **`gpu/crust.jl`**
  - Janela de uma variante: aquecimento sem registro até `start`, depois o
    razão (`device_balance!`) e o registro da crosta até `until`.
  - Gera CSVs, TOML, a série temporal e os mapas na mesma escala.

## Casos mínimos (CPU Float64, `test/physical.jl`)

**Colapso.** Mapa 64 × 128 com um planalto de espessura e raio dados, teto de
70 km. Volume e félsico se conservam a 1e-12.

| planalto | `:relax` padrão (2000) | replay sem limite | `:sweep` | conclusão |
|---|---|---|---|---|
| 75 km, raio 5 | converge; bruto 0,61 km³ abaixo da tolerância | — | — | `E_c > 0` sem esgotamento |
| 100 km, raio 15/20 | `:passes` | converge em 4668 / 36 181 passagens | zera o excesso | passagens esgotadas |
| 120 km, raio 25 / mapa saturado | `:stagnated` | estagna | sobra entrada − capacidade | falta de espaço |

**Erosão.** Passos de 1e6, 1e7 e 1e8 anos, linha polar incluída.

- A partir de um mapa no teto ou abaixo dele, a erosão não cria excesso.
- Um excesso que já existe ela espalha para os vizinhos: há excesso
  acrescentado pixel a pixel, mas o excesso total não aumenta (tolerância
  relativa de 1e-12) e o máximo não sobe.

## Regressão longa: 64³, semente 42, janela 1e9–3e9 anos (Metal)

Comando: `./gpu/julia gpu/crust.jl simulations/f2_crosta 64 42 VARIANTE 1e9 3e9 5`.
Commit 0fd62b9, árvore limpa, Apple M5 Pro.

- O aquecimento até 1e9 anos roda sem registro.
- O replay é feito em 1 de cada 5 eventos para limitar o custo. Foram 222 e
  156 replays.

| | controle | barreira |
|---|---|---|
| passos na janela | 1894 | 1224 |
| colapso `:converged` / `:passes` | 784 / 1110 | 444 / 780 |
| passos com excesso acima da tolerância após o colapso | 1109 | 780 |
| replays: relax sem limite converge | 222 / 222 | 156 / 156 |
| replays: excesso deixado pelo `:sweep` | 0 em todos | 0 em todos |
| menor razão capacidade livre / excesso de entrada | 14,1 | 15,1 |
| passagens necessárias no replay, mediana (máx.): 1–2 Ga | 2429 (4576) | 2257 (3891) |
| idem 2–2,5 Ga | 5669 (10 816) | 8319 (15 528) |
| idem 2,5–3 Ga | 10 992 (17 601) | 17 996 (21 954) |
| excesso após o colapso em 3e9 anos | 1,66e6 km³ (máx. 71,9 km) | 1,02e7 km³ (máx. 78,3 km) |

### Diagnóstico

- **Passagens esgotadas: é a causa.**
  - Todo passo com excesso acima da tolerância depois do colapso parou por
    `:passes`. Nenhum passo `:converged` deixou excesso acima da tolerância.
  - Em todos os 378 replays o `:relax` sem limite convergiu e o `:sweep`
    zerou o excesso.
  - As passagens necessárias crescem com o tempo, de ~2400 para ~11 000
    (controle) e ~18 000 (barreira), muito acima das 2000 disponíveis.
- **Falta de espaço: descartada nesta janela.** O espaço livre abaixo do
  teto é pelo menos 14 vezes o excesso de entrada do colapso.
- **Erosão: não é a fonte.**
  - O excesso no fim do passo é idêntico ao que sai do colapso (a
    denudação está desligada no controle).
  - O excesso depois da erosão nunca supera o de saída do colapso (razão
    máxima de 0,9998 e 0,9987).
  - O excesso que a erosão acrescenta pixel a pixel é espalhamento do que
    já existe: 2e4 km³ (controle) e 1e5 km³ (barreira) somados na janela,
    contra 2,6e6 e 3,8e6 km³ removidos.
- **De onde vem o excesso que entra no colapso.**
  - O avanço do mapa (convergência) põe 5,9e11 km³ (controle) e 7,2e11 km³
    (barreira) acima do teto na janela, somados por passo.
  - A subducção remove 4e10 km³ e o colapso redistribui 5,5e11 e 6,8e11 km³.
  - Antes do colapso há picos de até 296 km (controle) e 554 km (barreira).
- **Onde fica o resíduo.**
  - No maior evento sobra uma camada fina sobre quase todo o continente
    saturado: 22 mil de 32 mil células, máximo de 80 km.
  - Na barreira, as linhas polares concentram 6% do excesso.
  - O excesso precisa atravessar o continente, já no teto, célula a célula,
    até achar espaço no oceano. Por isso as passagens necessárias crescem
    com o tamanho do planalto saturado.

**Hipótese não testada neste PR.** Em 24³–48³ o mesmo continente tem menos
células a atravessar, e as 2000 passagens bastariam. Isso explicaria por que
o excesso só aparece em 64³. Testá-la exige a mesma janela nessas malhas.

### Figuras

- **Séries temporais:** [`linha_control.svg`](linha_control.svg) e
  [`linha_core_barrier.svg`](linha_core_barrier.svg), regeneradas dos CSVs
  existentes. As séries dos replays mostram só os passos com replay, como
  pontos. O título dá a amostragem (1 a cada 5 eventos), o limite de
  segurança (100 000 passagens) e o intervalo de estagnação (1000). Um
  excesso medido igual a zero aparece no piso de 1e-6 km³. Painéis:
  - espessura máxima;
  - excesso na entrada e na saída do colapso e no fim do passo;
  - excesso acrescentado pela erosão;
  - passagens usadas × necessárias × limite;
  - razão capacidade / excesso;
  - excesso deixado pelos replays.
- **Mapas.** Mesma escala de cor, 0–82,1 km, em todos os mapas. Linha de
  cima: espessura depois da subducção, do colapso e da erosão. Linha de
  baixo: excesso acima de 70 km.
  - primeiro evento: [`mapa_control_first_collapse.svg`](mapa_control_first_collapse.svg),
    [`mapa_core_barrier_first_collapse.svg`](mapa_core_barrier_first_collapse.svg);
  - maior evento: [`mapa_control_largest_collapse.svg`](mapa_control_largest_collapse.svg),
    [`mapa_core_barrier_largest_collapse.svg`](mapa_core_barrier_largest_collapse.svg).

### Balanços e tolerâncias

Os dados estão em `data/`.

- **Por passo:** `*_crust_steps.csv`.
- **Por operação de superfície:** `*_crust_operations.csv.gz`.
- **Razão:** `*_steps.csv.gz` (por passo) e `*_operations.csv` (acumulado
  por operação).

| verificação | tolerância | medido (controle / barreira) |
|---|---|---|
| volume no colapso, por passo | 1e-12 relativo | 4,0e-16 / 4,2e-16 |
| félsico no colapso, por passo | 1e-12 relativo | 4,9e-14 / 4,0e-14 |
| volume na erosão, por passo | 1e-12 relativo | 4,2e-16 / 4,2e-16 |
| volume no avanço do mapa, por passo | — | 4,2e-16 / 4,4e-16 |
| `stranded_m3` do razão × bruto após o colapso no registro | igualdade em 16³ (teste); relativo em 64³ | 1,6e-14 / 1,6e-14 |
| excesso após a erosão ≤ antes | (1 + 1e-12) × antes + 1e-3 m³ | razão máx. 0,9998 / 0,9987 |

Acumulados do razão na janela do controle, por operação:

- `surface.collapse`: crosta −5,5e6 m³ (−2e-14 do inventário);
- `surface.erode`: crosta +6,2e6 m³ (2e-14);
- `surface.upload`: −2,7e13 m³ (−1,1e-7), arredondamento Float32 ao voltar ao
  dispositivo, como antes deste PR;
- energia: resíduo acumulado −1,0e26 J contra 8,3e30 J no manto (−1,3e-5),
  vindo de `energy.conduct`, como na F2 anterior.

A barreira dá valores da mesma ordem (`data/*_operations.csv`). O félsico não
se conserva no avanço do mapa (até 6e-4) nem na subducção, que remove
crosta. Isso já era assim e está fora do escopo deste PR.

### Custo do gancho

`crust_log_seconds` mede o tempo dentro do gancho, replays incluídos. Não
inclui o custo das varreduras extras, descrito no fim desta seção.

| | janela (s) | gancho (s) | só replays (s) | gancho sem replay |
|---|---|---|---|---|
| controle | 1270,5 | 290,6 | 260,1 | 30,5 s (3,1% do passo sem gancho) |
| barreira | 1003,4 | 318,7 | 299,1 | 19,6 s (2,9%) |

Em 16³ na CPU o gancho custa ~5% (1 s de 19,6 s).

**Varreduras extras no colapso.** Em 72b1a04 o colapso calculava sempre,
mesmo sem registro, a capacidade (`crust_capacity`) e o excesso de saída
(`crust_excess`). São duas varreduras do mapa, fora do cronômetro do gancho.

- No mapa de 64³ (128 × 256) elas custam 0,041 ms por passo, ~0,08 s nos
  1894 passos da janela do controle.
- O colapso com 2000 passagens leva 0,53 s por passo, sem diferença
  mensurável com e sem as duas varreduras.
- Agora elas só rodam com `diagnostics=true`, nos replays e nos testes.
- Sem `crust_log!`, o caminho padrão não faz nenhuma varredura nova do mapa: o que resta são testes de opção (`diagnostics`, `stagnation`).

As janelas desta página rodaram em 72b1a04, com as varreduras. Como elas não
mudam os mapas, os resultados valem igualmente para o código atual.

## Testes

- **`test/physical.jl`** (CPU, executado com `julia --project=. test/runtests.jl`):
  - "F2 (#2): collapse stop reasons, replay and room": motivos de parada,
    replay e espaço. Também cobre:
    - estagnação com intervalos 1, 2 e 5 num mapa saturado, que para após
      exatamente esse número de passagens;
    - dois casos convergentes com intervalos 1 e 2, com as mesmas passagens
      e os mesmos mapas que sem verificação;
    - o caso sem espaço com intervalos 1 e 2, que para com o excesso do
      `:sweep`;
    - o limite de passagens;
    - o caminho padrão sem as varreduras extras;
  - "F2 (#2): erosion does not create excess above the crust limit": 18
    testes.
- **`gpu/test.jl`**, bloco `# ---- F2 (#2): crosta acima do teto`:
  - configurações inválidas de `crust_log!` são recusadas antes de instalar
    o gancho;
  - Metal Float32 e CPU Float64 em 16³ até 1e7 anos são idênticos bit a bit
    com e sem os registros;
  - `collapse_out_raw` é igual a `stranded_m3` do razão;
  - conservação por operação a 1e-12;
  - a erosão não aumenta o excesso;
  - tolerante ≤ bruto.
- **Regressão de 16³ contra 6a66ddc:** o `compare_case` da suíte continua
  passando.

## Próximo passo (para discussão, fora deste PR)

O diagnóstico aponta passagens esgotadas, não falta de espaço. Há três
caminhos:

- **Teto rígido.** Aumentar ou adaptar o limite de passagens, ou trocar o
  `:relax` por um método não local como o `:sweep`, em que o excesso não
  precisa atravessar o continente célula a célula.
- **Relaxação física.** Um fluxo lateral da crosta inferior com escala de
  tempo própria. O excesso acima de 70 km passa a ser estado físico
  transitório, não erro numérico.

Os dois mudam a física padrão e precisam de aprovação.
