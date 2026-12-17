# Decisión de alcance: solo ILSMGWO frente a GWO, con la prueba original (2026-12-16)

## Decisión de los usuarios
1. El artículo estudia **solo la comparación entre ILSMGWO y GWO**.
   - Sin variantes de ILSMGWO.
   - Sin ablación ni contrastes entre componentes.
   - Sin Friedman de seis algoritmos ni post hoc.
2. ILSMGWO es **el de la corrida original v4** (commit 2145c99). No se usa ningún dato de la corrida v5 (commit d69111f), tampoco sus trazas internas.
3. **La prueba es la original del sweep:**
   - Wilcoxon de suma de rangos (Mann-Whitney U), bilateral, α = 0.05, sobre el valor final de las 30 corridas de cada algoritmo.
   - Holm por bloque (suite, D, perfil) y por dimensión del problema; en ingeniería mezcla dimensiones.
   - La tabla la recalculó la sesión cmenlab-development desde `runs.csv` de v4, sin corridas nuevas: `results/raw/ilsmgwo_vs_gwo_v4/ILSMGWO_vs_GWO.xlsx`, sha256 649aed7e…, script `ilsmgwo_vs_gwo_v4.py`, commit 05b89de.
   - El mismo código reproduce sin diferencias las pruebas que el sweep guardó.
   - Sustituye a la prueba pareada por semilla de `docs/analysis/2026-12-15-ilsmgwo/tests.csv`.
4. El artículo **no menciona** que exista un estudio de componentes. Solo dice que no atribuye la diferencia a ningún componente.
5. Alcance del recorte: solo el artículo canelita y su documentación. `docs/manuscript/` (manuscrito anterior) no se toca.

## Qué queda y de dónde sale
| Análisis | Fuente | Ids |
|---|---|---|
| W/T/L por suite × D × perfil | xlsx, hoja Wilcoxon (`Outcome_Holm`) → `results/generated/rs_tests.csv` | `rs:<suite>:<D>:<ExP>`, `rs:d:<suite>:<D>`, `rs:p:<suite>:<ExP>`, `rs:sum:<suite>` (suma = conteo, no prueba) |
| Math por grupo de óptimo | rs_tests + `docs/analysis/2026-12-07-sweep/optima.csv` | `rs:d:origin:<D>`, `rs:d:off-origin:<D>`, `rs:d:unverified:<D>` |
| Conteo sin Holm | xlsx `Outcome` | `rs:sum-raw:<suite>` |
| \|r\| mediano de las pruebas significativas | xlsx `Effect_Size_r` | `rs:r-med-sig:<suite>` |
| Rango de Friedman con 2 algoritmos (descriptivo, de la tabla original) | hoja Summary_suite | `rs:frank:<suite>:<alg>` |
| E2, la misma función sin desplazar y desplazada | rs_tests | `rs:e2:*` |
| Funciones en que gana GWO con E = 5000 | rs_tests | `rs:L5000:shifted:<D>` |
| Paneles de la figura de convergencia | rs_tests | `rs:conv-panels` |
| Forma analítica de $a$ | fórmula del código v4 | `sched-*` (canelita), `sched-last20:*` (rs) |
| Nivel suite P3 (unidad = problema, medianas, Holm por suite) | v4, sin cambios | `sl-*` |
| ECDF/AUC P1 (solo ILSMGWO y GWO) | v4, sin cambios; ECDF por algoritmo con objetivos fijos | `auc-*` sin variantes, `ecdf-final` |
| Diseño | versions_v4.json | `design:*` salvo `design:ablation-variants` y `design:commit-v5` |

**Fuera de alcance:**
- ids `wtl*`, `a12:*`, `ceiling:*`, `check:*`, `trace:*`, `fr-*`, `ph-*`, `e2:*` (pareados), `negl-*`, `unp-*`, `count:tests:*`, `count:problems:eng`, `eng-duplicate`, `count:commit:v5`, `auc-best:*` (máximo sobre seis algoritmos), `auc-diff-abl:*`, `w-count:*`;
- cualquier id con `ILSM-`.

`qa/check_ledger.py` falla si aparece alguno de ellos, o los textos ILSM-, noMem, noUpd, ablación, v5, A12, Iman-Davenport, "post hoc de Holm" o "pareada por semilla".

## Contrato para los redactores (se suma a `contrato_redactores.md`; gana este)
- **Ledgers.** Usa `ledger/claims_ledger_rs.json` además de los dos ledgers del contrato común. Toda cifra de W/T/L sale de ids `rs:`.
- **Claims.**
  - Fuera de alcance: C-10–12, C-17–22, C-30–33, C-47, C-51, C-52, C-56–59.
  - Reemplazados: C-05, C-06, C-15, C-23–26, C-48–50, C-53–55.
  - En vigor: C-01, C-04, C-13, C-14, C-27–29, C-34–36, C-42 y los nuevos C-60–C-71.
- **Prueba.** Descríbela así: "prueba de suma de rangos de Wilcoxon (Mann-Whitney U), bilateral, sobre el valor final de las 30 corridas de cada algoritmo; Holm dentro de cada bloque suite × D × perfil (en ingeniería, dentro de cada dimensión del problema); α = 0.05".
  - Las corridas comparten semillas (1000–1029), pero la prueba no las empareja. Esto va en amenazas a la validez como decisión de mantener la prueba original del sweep.
  - Como tamaño de efecto, usa $r$ (`Effect_Size_r`) solo con ids `rs:r-med-sig:*`. No uses A12.
- **Ingeniería.**
  - 21 problemas (`rs:problems:eng`), incluido RobotGripperProblem.
  - La prueba compara el valor final (objetivo penalizado por violación), sin regla de factibilidad primero.
  - En amenazas, di que RobotGripperProblem y SCPP pueden ser el mismo problema, sin número.
- **Hipótesis y mecanismos.**
  - H2 y H3 son motivaciones de diseño **no probadas** en este artículo. M1–M3 se describen sin atribuirles efecto.
  - La diferencia con GWO se atribuye a ILSMGWO completo, no a un componente.
  - No menciones que exista otro estudio de componentes.
- **Énfasis.**
  - El techo no sube por quitar la ablación. El resultado a nivel suite (2/50 en CEC2014, 0 en desplazadas y math) se mantiene visible en el resumen, en la introducción y en las conclusiones.
  - No hay comparación con el estado del arte. El estudio es exploratorio y *post hoc*.
- **Tablas disponibles** (`results/generated/tablas/`): T_wtl_shifted, T_wtl_cec, T_wtl_math, T_wtl_eng, T_wtl_grupos, T_suite_nivel_{shifted,cec,math}, T_auc_{shifted,cec,math}, T_e2.
- **Figuras disponibles:** fig_schedule, fig_wtl_heatmap, fig_convergence_ilsm, fig_ecdf_{shifted,cec,math}.
- **Título:** "ILSMGWO frente a GWO: estudio exploratorio bajo distintas particiones de un presupuesto fijo de evaluaciones".
- **Prohibido:** LNGWO, Clypto, Mealpy, ILSM-*, "ablación", la corrida v5 y la palabra "variante" referida a versiones de ILSMGWO. "Variantes de GWO" de la literatura sí se permite.
