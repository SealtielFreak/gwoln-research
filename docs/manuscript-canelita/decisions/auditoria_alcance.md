# Auditoría de alcance: solo ILSMGWO frente a GWO con la prueba original (2026-12-16)

La decisión y el contrato están en `alcance_ilsmgwo_vs_gwo.md`. Este archivo registra qué se encontró, qué se hizo y cómo se verificó.

## 1. Qué había fuera de alcance antes de la auditoría
| Lugar | Hallazgo | Acción |
|---|---|---|
| Tesis, título y resumen | La tesis central era C-51 (ILSM-noMem frente a GWO), con la ablación en el título. | Tesis, título y resumen reescritos: solo ILSMGWO frente a GWO. |
| §4.4.3, §5.4 (siete subsecciones), Apéndices B y C | Ablación con cinco variantes y siete contrastes (corrida v5). | Eliminados. |
| §5.2.2–5.2.3, tablas de Friedman y post hoc | Friedman de seis algoritmos (P2). | Eliminados. |
| §5.5, `fig_memory`, `fig_success_phase` | Trazas internas de ILSM-full en la corrida v5, no en la original. | Eliminados. C-15 (valor medio de $a$, tomado de trazas v5) se sustituye por el cálculo analítico C-71. |
| Prueba de la comparación principal | Wilcoxon pareado por semilla con Holm por contraste, A12 y, en ingeniería, factibilidad primero (`docs/analysis/2026-12-15-ilsmgwo/tests.csv`). | Sustituida por la prueba original del barrido: suma de rangos con Holm por bloque. Fuente: el xlsx de cmenlab-development. |
| ECDF y tablas de AUC | Seis curvas por panel; columna de ILSM-noMem. | Recalculados solo con ILSMGWO y GWO (ver §3). |
| A3 (antes E2) | Usaba los resultados de la prueba pareada y A12. | Recalculado con la prueba original. |
| Validez | — | El revisor detectó el grupo *noisy*, que no existe en v4, y la frase falsa «no corrimos otra prueba». Ambos se corrigieron (§4). |
| Documentación | README, `make_all.sh`, ADAPTACION y memorias describían la ablación como parte del artículo. | Actualizados. |

## 2. Cifras antes y después
| | Antes | Después |
|---|---|---|
| Tablas del cuerpo (definiciones) | 32 + 3 del Apéndice C | 20 |
| Figuras | 9 | 6 |
| Tablas del Apéndice A | 180 (prueba pareada, 4430 pruebas) | 180 (prueba original, 4440 pruebas) |
| Tablas del Apéndice B | 126 | 0 |
| Claims distintos etiquetados en 00–07 | 39 | 22 |
| Palabras en 00–07, sin comentarios | 32,392 | 22,406 |
| Páginas del Word | 280 | 222 |
| Referencias | 29 | 24 |

**Registro de claims:**
- 20 `out_of_scope`: C-10–12, C-17–22, C-30–33, C-47, C-51, C-52, C-56–59.
- 13 `superseded`: C-05, C-06, C-15, C-23–26, C-48–50, C-53–55.
- 12 nuevos: C-60–C-71.
- Sin cambios: los 4 `retracted` y los `pending`.

`pending.csv`: 10 pendientes cerrados por quedar fuera de alcance.

## 3. Verificaciones
- **Tabla original:** hashes del zip (6db563d4…) y del xlsx (649aed7e…) comprobados contra MANIFEST.json. `make_all.sh` vuelve a comprobar el del xlsx.
- **Conteos de `rs_tests.csv`:** los totales por suite (437/80/143, 675/534/291, 687/477/906, 115/44/51) son iguales a la hoja Summary_suite del xlsx.
- **ECDF/AUC recalculados solo con ILSMGWO y GWO:** iguales a las filas de ILSMGWO y GWO del cálculo anterior en los 170 bloques (AUC: diferencia máxima 0.0; ECDF: 0 bloques distintos). `anytime_ecdf.py` calcula cada algoritmo por separado con objetivos fijos.
- **Nivel suite (A2):** `run_suite_level.py` reproduce exactamente `suite_level_signed_rank.csv` (170 celdas). Significativas: CEC2014 2, desplazadas 0, math 0.
- **Ledger de canelita:** regenerado sin los bloques fuera de alcance. Los 1,461 ids conservados tienen el mismo valor que antes. Se quitaron 7,929 ids (variantes, Friedman, post hoc, pruebas pareadas y conteos no pareados). Copia previa: `ledger/claims_ledger_canelita_before_alcance.json`.
- **`qa/check_ledger.py` con guardia de alcance:**
  - Falla con ids fuera de alcance (`wtl*`, `a12`, `fr-`, `ph-`, `e2:`, `negl-`, `trace:`, `auc-best`, `auc-diff-abl`, `ILSM-`…).
  - Falla también con los textos ILSM-, noMem, noUpd, ablación, v5, A12, Iman-Davenport, «post hoc de Holm» y «pareada por semilla».
  - Resultado final: PASS, 0 hits del guardia, 145 etiquetas de claim y 471 citas de ledger comprobadas.
- **`build/manuscrito.md`:** 0 apariciones de ILSM-, noMem, ablación, LNGWO, v5, Iman o «pareada por semilla».
- **Word renderizado con LibreOffice:** 222 páginas; portada y página de resultados revisadas.

## 4. Revisión adversarial (Opus, Gate 6) y correcciones
Veredicto inicial: «todavía no cumple el alcance». Hallazgos:
- **Bloqueantes:**
  - «gana en los seis D» en desplazadas, cuando con D = 120 el resultado es 49/11/50;
  - el grupo *noisy* descrito sin existir en v4;
  - la frase falsa «no corrimos otra prueba».
- **Importantes:**
  - fugas indirectas: P1/P3 sin P2, E2 sin E1, H2/H3 sin H1, y «reencuadre»;
  - $r$ sin definir;
  - dirección de W y L descrita por la media en lugar de la suma de rangos;
  - familias de Holm en ingeniería mal descritas (son por perfil y dimensión del problema, de 1 a 3 problemas);
  - A2 sin decir que es pareada por problema;
  - resumen selectivo (faltaba la suma de math);
  - lista de funciones desplazadas rota.

Un redactor Sonnet aplicó los 28 ítems:
- Análisis renombrados AP1 (ECDF/AUC), AP2 (nivel suite) y AP3 (misma función sin desplazar y desplazada); «AP» evita la confusión con las tablas A1–A180 del apéndice.
- Hipótesis renombradas H1 y H2.
- El signo de $r$ quedó verificado por el orquestador sobre `rs_tests.csv`: en las 3,305 pruebas significativas tras Holm, $r > 0$ cuando el resultado es + y $r < 0$ cuando es − (3,305 de 3,305).

## 5. Decisiones de los usuarios aplicadas
- Solo canelita. `docs/manuscript/` no se toca.
- Prueba original (suma de rangos).
- No se menciona que exista un estudio de componentes.

## 6. Pendiente para los usuarios
- Los PENDIENTES del texto, 17 visibles: URL, DOI y licencia, declaración de IA, prueba unitaria de equivarianza, origen de la implementación de CEC2014, Tsai y Shi.
- **Ingeniería:** confirmar si RobotGripperProblem duplica a SCPP. Tienen resultados resumidos idénticos y la tabla original los cuenta a los dos.
