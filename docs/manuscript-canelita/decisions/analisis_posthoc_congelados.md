# Análisis post hoc congelados antes de calcularse (adaptación A8)

Fecha: 2026-12-15. Escrito **antes** de ejecutar cualquiera de estos análisis. Los datos v4/v5 ya se habían inspeccionado con el flujo anterior (W/T/L pareados), así que todo lo que sigue se declara *post hoc* en el manuscrito.

## P1. Desempeño en el tiempo (ECDF / AUC / ERT): `anytime_ecdf.py` de la skill, sin modificar
- **Suites:** cec, shifted y math. Se excluye eng (restricciones; no hay f* común).
- **Error:** f − f*.
  - cec: f* = 100·k para F_k (CEC2014).
  - shifted y math: f_global de `docs/analysis/2026-12-07-sweep/optima.csv`. Para shifted se toma la función base.
  - Se **excluyen** las funciones del grupo `unverified` (41 en math y sus homólogas desplazadas).
  - Errores negativos por redondeo se recortan a 0.
- **Algoritmos y datos:**
  - ILSMGWO y GWO vienen de v4.
  - ILSM-noUpd, ILSM-noMem, ILSM-lin e ILSM-lin-noMem vienen de v5.
  - ILSM-full de v5 es idéntico a ILSMGWO de v4 (verificado en 133,200/133,200 corridas), así que no se duplica.
- **Resolución temporal:** un punto por época (trajectories.csv.gz), más el punto inicial (Init_Best de runs.csv) en NFE = P.
  - Los perfiles con pocas épocas dan ECDF gruesos; se declara.
- **Objetivos:** 51, log-espaciados de 1e2 a 1e-8 (valores por defecto del script).
- **Agregación:** por bloque suite × D × perfil. Nunca se agrega sobre D.
- **Figuras principales:** ECDF de los perfiles 10×5000, 200×250 y 5000×10, por suite y D.
- **Tabla:** AUC de todos los bloques.
- **Lectura:** la AUC se reporta de forma descriptiva y sin prueba. Diferencias de AUC < 0.02 se leen como empate práctico. El umbral se fija aquí, antes de ver los valores.

## P2. Friedman + Iman-Davenport + post-hoc Holm frente a ILSMGWO como control: `compare_final.py` de la skill, sin modificar
- **Algoritmos:** GWO más las 5 variantes de ablación. ILSM-full = ILSMGWO.
- **Unidad:** mediana por problema (`--aggregate median`).
- **Bloques:** suite × D × perfil, en cec, shifted y math. Se excluye eng.
- **Nivel:** α = 0.05.
- **Lo que no se usa como evidencia:** los W/T/L del script (rank-sum **no pareado**). Solo entran en el informe de evaluación de la skill, como contraste con la prueba pareada.

## P3. Nivel suite (unidad = problema)
- **Prueba:** rangos con signo de Wilcoxon, ILSMGWO vs GWO, sobre las medianas por problema.
- **Bloques:** suite × D × perfil.
- **Familia Holm:** todas las celdas D × perfil de cada suite.
- **Lo que se reporta:** el número de problemas con mediana menor, p crudo y p ajustado.
- **Ingeniería:** sin esta prueba. Allí la comparación es de factibilidad primero, y eso ya está en el ledger.

## Lo que no se hará
- No se cambian umbrales, objetivos, perfiles de figura ni familias de corrección después de ver los resultados.
- Si algún análisis contradice al ledger anterior, se reportan los dos, sin elegir el más favorable.

## Enmiendas antes del cálculo completo
- **E1 (2026-12-15):** se descubrieron en la prueba de humo sobre 2 bloques, sin mirar resultados de comparación.
  - Sphere, Rastrigin y Rosenbrock son clases propias de cmenlab con f_global = 0 y no aparecen en optima.csv; se usa f* = 0.
  - La función del grupo `noisy` también se excluye, porque su f(x) es ruidosa y el error no está definido.
- **E2 (2026-12-15), congelada antes de calcularse:** comparación de la misma función sin desplazar y desplazada (pendiente P-C2 del asesor metodológico).
  - **Funciones:** las 8 que están en math y en shifted (Ackley01, Alpine01, ChungReynolds, Csendes, DixonPrice, Griewank, Salomon, Zacharov), en todas las D y perfiles que tengan ambas.
  - **Unidad:** la celda función × D × perfil.
  - **Datos:** los resultados ya calculados del contraste `main` en `docs/analysis/2026-12-15-ilsmgwo/tests.csv`, con la prueba pareada y Holm. No se hace ninguna prueba nueva.
  - **Estadístico:** tabla cruzada de resultados (W/T/L de ILSMGWO) sin desplazar × desplazada, y A12 medio de ILSMGWO en cada versión.
  - **Lectura (descriptiva, sin prueba):** se cuentan las celdas en las que el resultado mejora para ILSMGWO al desplazar (L→T, L→W o T→W), las que no cambian y las que empeoran.
  - Se reporta con la etiqueta *post hoc*.
