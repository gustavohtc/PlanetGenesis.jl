# G1: custo por operação do passo físico (issue #4, primeiro PR parcial)

Medido em b42eb2a (sonda, `hottest` sob demanda e `gpu/profile.jl`, sem mudança de física), em 17/12/2026:
Apple M5 Pro, Metal Float32, Julia 1.13.3, com a GPU livre (nenhum outro caso rodando).
Planeta padrão, semente 42, variante `control`, até 4,5 Ga.

```
./gpu/julia gpu/profile.jl OUT n 42 control 1e3,1e5,1e6,1e7,1e8,3e8,1e9,2e9,3e9,4.5e9
./gpu/julia gpu/profile.jl --overhead OUT 32 42 control 1e7 5
./gpu/julia gpu/profile.jl --overhead OUT 64 42 control 1e5 3
```

Arquivos: `profile_N_operations.csv` (intervalo × operação), `profile_N_intervals.csv` (por intervalo),
`overhead_N_overhead.csv` (modos `plain`, `probe` e `on_demand`, com a ordem girando entre repetições).

## Leitura das colunas

- `host_seconds`: tempo até a operação retornar. Inclui os lançamentos, o trabalho no host e as esperas implícitas das reduções e cópias (`sum`, `maximum`, `Array`). Por isso `energy`, com reduções, aparece quase toda como host.
- `sync_wait_seconds`: a espera na sincronização depois da operação, ou seja, o trabalho de GPU que ainda estava na fila. **Não** é o tempo total de GPU, porque o trabalho do dispositivo se sobrepõe ao host.
- `warmup_seconds`: aquecimento total do processo (estado, compilação, 3 passos e uma saída).
- `device_allocated_MB_end`: `currentAllocatedSize` amostrado ao fim do intervalo. É uma amostra, não um pico.

## Resultado

| malha | passos | tempo de passos | ms/passo | superfície no host | só `collapse` (`:relax`) | transferências* | não instrumentado |
|---|---|---|---|---|---|---|---|
| 32³ | 4 301 | 112 s | 26 | 22 s (20%) | 1,5 s (1,4%) | 0,5 s | 0,10 s |
| 48³ | 18 613 | 818 s | 44 | 314 s (38%) | 171 s (21%) | 7,4 s | 0,58 s |
| 64³ | 17 274 | 2 124 s | 123 | 1 470 s (69%) | 1 059 s (50%) | 15,4 s | 0,72 s |

\* `hottest` + `surface.download` + `surface.upload`.

Operações mais caras (fração do tempo de passos):

- **32³**: `surface` 24% (sobretudo `advect`, 12%), `energy` 16%, `convection_faces` 13%, `segregation` 11%, `convection` 10%, `equilibrate` 9%, `volatiles` 8%.
- **48³**: `surface` 41% (`collapse` 21%, `advect` 10%), `energy` 11%, `convection_faces` 11%, `segregation` 9%.
- **64³**: `surface` 71% (`collapse` 50%, `advect` 14%), `energy` 6%, `convection_faces` 5%.

O custo do colapso `:relax` cresce no fim da história, quando a crosta se aproxima do teto (em 64³ aos 4,5 Ga a média é 53 km e a terra emersa 73%). Em 64³:

| intervalo | passos | ms/passo | `collapse` | `advect` |
|---|---|---|---|---|
| 3e8–1e9 | 2 867 | 87 | 20,5 ms (24%) | 16,4 ms |
| 1e9–2e9 | 1 208 | 319 | 202 ms (63%) | 45 ms |
| 2e9–3e9 | 686 | 653 | 504 ms (77%) | 69 ms |
| 3e9–4,5e9 | 681 | 733 | 565 ms (77%) | 92 ms |

Isso é compatível com a variação de 0,19 a 2,9 s/passo vista em `64_1234_convection` na campanha da #1. Esse caso não foi perfilado aqui.

**48³ entre 1e8 e 3e8 anos** (a anomalia térmica da #2): 10 741 passos contra 1 534 no intervalo anterior, com 42,9 contra 31,6 ms/passo. O custo do intervalo (461 s, 56% do caso) vem sobretudo do número de passos. O custo por passo sobe 1,4×, puxado por `collapse` (8,6 ms/passo, 20%). A tabela registra a coincidência, sem atribuir causa.

**Memória do dispositivo** ao fim: 12 MB (32³), 35 MB (48³) e 78 MB (64³). Aquecimento total: 3,3 a 3,8 s.

## Sobrecarga e `hottest`

Mesmo estado e caso aquecido, campos finais **idênticos** em todas as repetições e modos.

| caso | modo | média ± dp | mediana | Δ mediana vs `plain` |
|---|---|---|---|---|
| 32³ até 1e7 (1 878 passos, 5 rep.) | `plain` | 36,25 ± 1,04 s | 35,78 | — |
| | `probe` | 38,25 ± 0,02 s | 38,23 | +6,8% |
| | `on_demand` | 35,59 ± 0,08 s | 35,61 | −0,5% |
| 64³ até 1e5 (1 668 passos, 3 rep.) | `plain` | 62,14 ± 1,08 s | 61,59 | — |
| | `probe` | 63,83 ± 0,27 s | 63,88 | +3,7% |
| | `on_demand` | 60,56 ± 0,05 s | 60,58 | −1,6% |

O desvio de `plain` vem da primeira repetição, que roda primeiro na ordem (38,1 s e 63,4 s). As medianas são mais representativas.
A sonda custa ~4–7% (duas sincronizações por operação), por isso fica desligada por padrão.
O `hottest` sob demanda economiza ~0,5–1,6%, compatível com os 0,5% de `hottest` no perfil de 64³.

## Consequência para os próximos passos da #4

Em 64³ o tempo é dominado pelo colapso no host. Ele vem antes de qualquer trabalho de GPU, como multigrid ou passos locais.
- `collapse_method=:sweep`: o colapso alternativo levou 17 min por caso contra ~35 min do controle na campanha.
- Trazer `advect_crust` e o colapso para a GPU.

As duas são mudanças de física ou padrão, e dependem da fase F.
