# Asesor metodológico: Gate 2 (canelita, adaptación F56-GWOLN)

- **Fecha:** 2026-12-15.
- **Rol:** asesor metodológico (`references/subagent-roles.md`).
- **Entradas leídas:**
  - `SKILL.md` y `ADAPTACION.md` (A4–A8, A11).
  - `benchmarking-checklist.md` y `statistics-checklist.md`.
  - `README.md` del paquete y `decisions/analisis_posthoc_congelados.md`.
  - El código: `proposal/*.py` y `base/*.py`.
  - `results/raw/versions_v4.json` y `versions_v5.json`.
  - `docs/analysis/2026-12-15-ilsmgwo/analyze.py`.
  - `tools/run_final_stats.py`, `tools/run_anytime.py`, `tools/make_figures_es.py` y `tools/make_apendices_es.py`.
  - Solo lectura, en cmenpylab: `examples/gwo_v4.py`, `gwo_v3.py` y `gwo_v5_ablation.py`, más `src/cmenlab/{collections/common.py, benchmarking/{stop,trial,evaluator}.py, problems/{opfunu_suite,enoppy_suite}.py}` y `cmenpy` (`MaxEvaluation`, `solve`, `Bounds.clip`).

**Qué hice y qué no:**
- No ejecuté experimentos.
- Las verificaciones del §2 son de dos tipos: lectura de código, y lectura de los CSV crudos ya existentes o recálculo de los vectores de desplazamiento. Los comandos y sus salidas están en el Apéndice V.
- Las cifras de este archivo que **no** tienen ID de ledger son resultados de esas verificaciones. No entran al manuscrito sin un ID nuevo (ver P-L1).

**Contexto que no se reabre:**
- Sin comparador del estado del arte (A11).
- Sin ajuste de parámetros.
- Sin prerregistro (A8).

---

## 1. Checklists

Formato de cada ítem: **hecho (dónde)**, **no aplica, porque…** o **PENDIENTE: qué | quién**.

### 1.1 Benchmarking checklist

#### Objetivos e hipótesis
| Ítem | Estado |
|---|---|
| Una hipótesis por contribución, fijada antes de los experimentos finales | **No aplica, porque** el diseño no se prerregistró (A8): v4 y v5 se inspeccionaron antes de escribir este plan. Las hipótesis del artículo se formulan *post hoc* y así se declaran en el §4. Los únicos análisis congelados antes de calcularse son P1–P3 (`decisions/analisis_posthoc_congelados.md`). **PENDIENTE:** escribir en §1/§4 una hipótesis por contribución (operador invariante, programa log, memoria) con su contraste de ablación asociado, etiquetada *post hoc* \| redactor técnico §4, con validación del asesor científico. |
| El objetivo del benchmark es explícito | **Hecho** (plan congelado, §5 de este archivo). El estudio es exploratorio, de dos brazos, ILSMGWO vs GWO más la ablación. Mide calidad final por función y celda, desempeño en el tiempo (P1) y mecanismo (ablación y trazas). No hay afirmaciones de estado del arte (A11). |

#### Suites y protocolos
| Ítem | Estado |
|---|---|
| Suites estándar con su protocolo oficial y su reporte técnico citado | **PENDIENTE:** verificar el protocolo oficial de CEC2014, citar los reportes y declarar la desviación \| curador de literatura y redactor §4. Detalle: CEC2014 es una suite estándar, pero aquí **no** se usa su protocolo. Se corren 30 <!-- L:count:trials --> corridas y 50,000 <!-- L:count:nfe --> NFE fijos en todas las D, en D = 10, 20, 30, 50 y 100 (`gwo_budget_sweep_2145c99.py`, `CEC_DIMS`). El protocolo oficial (MaxFEs, corridas, D) tiene que verificarse en el reporte técnico de CEC2014 siguiendo `citation-verification-protocol.md`, no de memoria, y la desviación tiene que declararse. \| curador de literatura (verificación y cita) y redactor §4 (declaración). math y shifted son funciones de opfunu sin protocolo oficial: se declaran como suites del proyecto. eng (enoppy) también: **PENDIENTE:** cita verificada de enoppy y de los problemas \| curador de literatura. |
| Preferir instancias desplazadas y rotadas | **Hecho** (cec y shifted; math se deja sin desplazar a propósito, §2.6). CEC2014 está desplazada y rotada por construcción. shifted aplica f(x − o) con o aleatorio (§2.5). math se deja sin desplazar a propósito y se lee por grupo de ubicación del óptimo (§2.6). Las reglas del proyecto (A10) ponen las desplazadas primero. |
| Protocolos usados por la literatura, verificados contra el reporte | Igual que el primer ítem: **PENDIENTE** \| curador de literatura. |
| Ediciones CEC recientes (2024 en adelante) | **No aplica, porque** no se usa ninguna edición CEC reciente. La elección de CEC2014 se declara como limitación del alcance, junto con la falta de estado del arte. |
| Familia SHADE/LSHADE: CEC2017, CEC2022 o BBOB | **No aplica, porque** la propuesta no es de la familia SHADE. Solo toma de L-SHADE la memoria de parámetros. |

#### Presupuesto, paro y límites
| Ítem | Estado |
|---|---|
| Presupuesto en evaluaciones, idéntico para todos | **Hecho** (§2.1). 50,000 <!-- L:count:nfe --> NFE es un tope exacto de `cmenpy.MaxEvaluation`, idéntico en los 7 algoritmos. Todas las corridas de v4 (GWO e ILSMGWO) y de v5 (5 variantes) terminan en NFE = 50,000 (Apéndice V1 y V4). |
| Toda evaluación cuenta, incluida la inicialización | **Hecho** (§2.1). La población inicial cuesta P evaluaciones dentro del presupuesto, y por eso evolve corre T_eff = E − 1 épocas (`horizon()`). No hay reinicios, archivos, reparaciones evaluadas ni búsqueda local. |
| Mismo criterio de paro; si hay umbral de error, aplica a todos | **Hecho** (§2.2). El único criterio es `Stop(max_fe=50_000)`. No hay paro por umbral de error, por tiempo ni por estancamiento. Una corrida que alcanza f\* sigue hasta agotar el presupuesto. |
| Manejo de límites declarado e idéntico | **Hecho** (§2.3). En los 7 algoritmos es recorte a la caja (`ctx.bounds.clip` = `np.clip`) seguido de selección codiciosa. **PENDIENTE:** declararlo en §4 \| redactor §4. |
| Corridas fallidas y atípicas: regla previa; nada se descarta tras ver resultados | **Hecho** (Apéndice V1 y §2.7). No se descartó ninguna corrida: 30 por celda en todos los bloques (Apéndice V1). Las exclusiones son de **problemas**, no de corridas, y se separan así (§2.7): **a priori, en el código**: `NO_FEASIBLE_POINT` (3 problemas eng), `UNUSABLE_FROM` (Deb03, OddSquare desde 30D, Katsuura desde 80D, Mishra07 en 120D) y LennardJones en 80D/120D. **Post hoc**: RobotGripper (duplicado de SCPP; <!-- S:eng-duplicate -->), y las funciones `unverified` y `noisy` en P1 (E1). En el evaluador, NaN se puntúa como +∞ en ambos brazos. **PENDIENTE:** declarar las dos listas en §4 \| redactor §4. |

#### Sesgo al centro
| Ítem | Estado |
|---|---|
| Ningún operador atrae al centro, al origen o a un punto derivado de los límites | **Hecho** (§2.6, por inspección del operador). El movimiento de ILSMGWO, `Y_j = X_j − A·C·|X_j − x|`, solo usa diferencias entre posiciones, así que no tiene atractor en el origen. El de GWO, `|C·X_j − x|`, sí depende del origen. El recorte a la caja actúa igual en todos (atracción a la frontera, no al centro). |
| Verificación: misma función con el óptimo alejado del centro | **Hecho** para (a) y (b), abajo. **PENDIENTE:** la comparación pareada E2 \| orquestador, analista de datos. Ya existen dos evidencias: (a) la suite shifted, 11 funciones base × 6 D con el óptimo desplazado (§2.5); (b) la tabla math por ubicación del óptimo (`results.md`, "main: math by optimum location"; A12 medio de ILSMGWO 0.284 <!-- L:a12-mean:main:origin:all --> frente a 0.674 <!-- L:a12-mean:main:off-origin:all -->). La comparación pareada "misma función sin desplazar vs desplazada" **no se ha calculado**. Es posible para 8 de las 11 funciones base, que están en math y en shifted (Ackley01, Alpine01, ChungReynolds, Csendes, DixonPrice, Griewank, Salomon, Zacharov). **PENDIENTE:** congelarla como enmienda **E2** en `analisis_posthoc_congelados.md` **antes** de calcularla, con unidad, estadístico y lectura fijados, y etiquetarla *post hoc* \| orquestador (redacta E2), analista de datos (calcula después). Si no se hace, el §3.6 se apoya solo en (a) y (b). |
| Declarar la verificación y su resultado en §3.6 | **PENDIENTE:** §3.6 con el texto del §2.6 de este archivo \| redactor técnico §3. |

#### Ajuste de parámetros
| Ítem | Estado |
|---|---|
| Origen declarado de cada parámetro | **PENDIENTE:** tabla de parámetros en §3/§4 con su origen \| especialista del algoritmo. Lo que dice el código: H = 6 ranuras de memoria inicializadas en 0.5 y la media de Lehmer ponderada vienen de L-SHADE; la escala 0.1 de la Cauchy truncada, el programa `a = 2(1 − (t/T)^ln(t+1))` y los factores 2·fA y 4·fC (que con fA = fC = 0.5 devuelven el A y el C de GWO) son elecciones de diseño fijas; a decae de 2 a 0 como en GWO. GWO no tiene parámetros aparte de su programa lineal. Nada se ajustó. |
| Si la propuesta se ajusta, los competidores reciben el mismo ajuste | **No aplica, porque** no hay ajuste. Ningún algoritmo se ajustó (contexto fijado). Se declara en amenazas. |
| Instancias de ajuste separadas de las de evaluación | **No aplica, porque** no hay ajuste. |
| Proceso de ajuste reproducible | **No aplica, porque** no hay ajuste. |
| Competidores sin ajuste con los parámetros de sus autores | **Hecho** (§2.8): GWO no tiene parámetros que ajustar y conserva A = a(2r1 − 1) y C = 2r2. **PENDIENTE:** declarar que el GWO comparado no es el original (selección codiciosa frente a Mirjalili; T_eff = E − 1 frente a la colección) \| especialista del algoritmo (P-A1). |

#### Competidores
| Ítem | Estado |
|---|---|
| El algoritmo base sin modificar | **Hecho** (§2.8: está presente como brazo de comparación). **PENDIENTE** (abajo): no está sin modificar. El comparador es el GWO de la colección cmenlab, con selección codiciosa (padre/hijo), cambiado solo en `a = 2 − 2t/T_eff`. Es una reimplementación que se aparta del GWO de Mirjalili et al. (2014) por la selección codiciosa. **PENDIENTE:** declararlo como reimplementación, y validarlo contra código de referencia o justificar la decisión \| especialista del algoritmo (texto), orquestador (decidir si se valida o solo se declara). |
| En híbridos, cada componente por separado | **Hecho** como ablación. Los componentes son el operador invariante, el programa log, el muestreo Cauchy y la actualización de la memoria, con 5 variantes y 7 contrastes de ablación, más `main` (`analyze.py`, `CONTRASTS`). |
| Variantes cercanas de la misma familia | **No aplica, porque** los usuarios decidieron no correr nada nuevo (A11). Es una limitación declarada. Los datos de v3 que contienen otra variante de GWO **no** sirven: su diseño es incompatible (semillas, número de corridas, semilla de desplazamiento y reparación de límites distintos). No se usan ni se citan como evidencia. |
| Estado del arte reciente de la familia | **No aplica, porque** fue decisión de los usuarios (A11). Es una limitación declarada en el resumen, los alcances y las amenazas (§4 de este archivo). |
| Baselines clásicos solo como contexto | **No aplica, porque** el estudio tiene dos brazos más la ablación, sin baselines clásicos. |
| Implementaciones: código original o biblioteca conocida, con versiones; declarar reimplementaciones | **Hecho** (versiones) en `versions_v4.json`/`versions_v5.json` (commits 2145c99 <!-- S:count:commit:v4 --> y d69111f <!-- S:count:commit:v5 -->, Python, cmenpy, cmenlab, opfunu-core, enoppy-core, numpy, numba, pandas). **PENDIENTE:** declarar GWO como reimplementación (ítem anterior) \| especialista del algoritmo. |

#### Ablación y comportamiento
| Ítem | Estado |
|---|---|
| Una variante por mecanismo apagado, más la propuesta completa | **Hecho.** ILSM-noUpd, ILSM-noMem, ILSM-lin, ILSM-lin-noMem e ILSM-full (`gwo_v5_ablation_d69111f.py`). ILSM-full reproduce exactamente a ILSMGWO de v4 (<!-- S:check:full-vs-main -->). |
| Mismo presupuesto, corridas y estadística que la comparación principal | **Hecho.** El diseño de v5 es el de v4: mismas semillas, mismos perfiles y el mismo NFE (Apéndice V4). La prueba es la misma (`analyze.py`), con Holm por contraste. Los contrastes que mezclan v5 con el GWO de v4 (`invariant`, `schedule_only`, `full_check`) son válidos por tres razones: entre 2145c99 y d69111f el código de `src/` solo cambia en dos líneas de registro de series por época, que no tocan los algoritmos (Apéndice V5); las poblaciones iniciales coinciden (V1); y ILSM-full = ILSMGWO. |
| Una afirmación de mecanismo solo con ablación o comportamiento | **Hecho** (las trazas de a, tasa de éxito, f_A, f_C y M_f están en `2026-12-14-ilsm-ablation/trace_summary.*`). **Regla para los redactores:** ninguna afirmación causal sobre la memoria o el programa sin el contraste de ablación que la respalde. |
| Registrar la dinámica de los mecanismos adaptativos | **Hecho** para ILSM-full, ILSM-noUpd e ILSM-lin (`traces.csv.gz`, ≤100 épocas por corrida). |

#### Costo y escalabilidad
| Ítem | Estado |
|---|---|
| Tiempo de reloj por evaluación y total, con hardware y carga declarados | **Hecho** (`Runtime_s` por corrida; ledger v3 `runtime:*`). **PENDIENTE** (abajo): la salvedad de carga. Hay `Runtime_s` por corrida e IDs `runtime:<alg>:<suite>:<perfil>` en el ledger v3, y el hardware está declarado (<!-- S:count:hardware -->). Pero se midió con `n_jobs=-1` (16 procesos simultáneos) y con compilación JIT de numba. **No** es una medida limpia de costo. **PENDIENTE:** reportarlo solo como orden de magnitud, con esa salvedad \| redactor §4/§5. |
| Complejidad por iteración frente al algoritmo base | **PENDIENTE:** derivarla en §3 \| especialista del algoritmo. Del código: ambos hacen O(N·3·D) por época más N evaluaciones; ILSMGWO suma O(N) por el muestreo Cauchy y la actualización de la memoria, y O(H) de memoria. |
| Comportamiento al crecer la dimensión | **Hecho.** Hay resultados por D sin agregar sobre D (A10): 10–120 en math y shifted, 10–100 en cec. |

#### Manifiesto de reproducibilidad
| Ítem | Estado |
|---|---|
| Repositorio con código, configuraciones y semillas | **PENDIENTE:** el código que fija el diseño ejecutado \| orquestador (detalle abajo). El paquete solo trae `gwo_budget_sweep_2145c99.py`, cuyos valores por defecto (`N_TRIALS = 15`, `SEED_BASE = 42`, `SHIFT_SEED = 2014`) **no** son los de la ejecución. Los valores reales (30 corridas, semillas 1000–1029, semilla de desplazamiento 2027) los fija `examples/gwo_v4.py`, que reutiliza `gwo_v3.run_block`. **PENDIENTE:** copiar `gwo_v4.py` y `gwo_v3.py` (o al menos `run_block`) a `proposal/` con su hash de commit y citarlos en "Disponibilidad de código" \| orquestador. |
| Versiones de software, SO y hardware | **Hecho** en `versions_v*.json` y en el README. **PENDIENTE:** falta el sistema operativo en los `versions_*.json` \| orquestador. |
| Datos crudos abiertos: una fila por corrida y una por evaluación registrada | **Hecho.** Hay `trial_results.csv`/`runs.csv` por corrida y `trajectories.csv.gz` por época (no por evaluación; se declara en P1). Las manifestaciones sha256 por suite (`MANIFEST.sha256`) y los conteos están en `ROWCOUNTS.csv`. **PENDIENTE:** decidir dónde se publican (v5 pesa unos 6.5 GB) \| usuarios. |
| Un comando que regenera todas las tablas y figuras | **PENDIENTE:** el README cita `make_all.sh`, pero ese archivo **no existe** en `docs/manuscript-canelita/` ni en el proyecto \| orquestador. |

### 1.2 Statistics checklist

#### Unidad de análisis y tamaño de muestra
| Ítem | Estado |
|---|---|
| Para afirmaciones sobre una suite, el n efectivo es el número de instancias | **Hecho** con P3 (unidad = problema, medianas por problema; `tools/run_final_stats.py`) y P2 (Friedman sobre medianas por problema). Los conteos W/T/L sumados son **resúmenes descriptivos**, no pruebas (§3). |
| Corridas por instancia según el protocolo de la suite | **No aplica, porque** no se sigue el protocolo de ninguna suite: hay 30 <!-- L:count:trials --> corridas en todas, por decisión del proyecto. **PENDIENTE:** declararlo junto con la desviación de CEC2014 \| redactor §4. |
| Afirmación por función con sus corridas; afirmación de suite con las instancias | **Hecho.** Es la regla de niveles del §3. |

#### Árbol de decisión de pruebas
| Ítem | Estado |
|---|---|
| 1. Dos algoritmos, un problema; si las semillas están pareadas, rangos con signo pareada | **Hecho** (A4, `analyze.py`). El pareo por semilla se justifica porque la misma semilla da la **misma población inicial** (verificado, §2.4). **No** son números aleatorios comunes en todos los contrastes (§2.4). |
| 2. Dos algoritmos sobre muchos problemas: rangos con signo sobre resúmenes por problema | **Hecho** (P3). |
| 3. Varios algoritmos: Friedman con rangos promedio | **Hecho** (P2: Friedman + Iman-Davenport sobre GWO + 5 variantes por celda). Se reportan rangos promedio (`fr-rank:*`). |
| 4. Post-hoc todos contra uno, con Holm | **Hecho** (P2, control ILSMGWO, Holm sobre 5 comparaciones por celda). |
| Nivel de significancia declarado antes de correr | **No aplica, porque** no hubo prerregistro (A8). α = 0.05 se fijó en `analyze.py` y en P1–P3 antes de calcular estos últimos (hecho: `analisis_posthoc_congelados.md`); se declara y no cambia (§5). |

#### Tamaño del efecto
| Ítem | Estado |
|---|---|
| A12 junto a cada p por pares | **PENDIENTE:** añadir una columna A12 a las tablas por problema de los apéndices (`make_apendices_es.py` solo trae Mejor/Med./Media/DE, p_Holm y Resultado) \| analista de datos. A12 ya está calculado en `tests.csv`. Hay que declarar que A12 se calcula **sin parear** (los 30 × 30 pares), mientras que la prueba es pareada: describe las distribuciones marginales, no las diferencias pareadas. |
| Etiquetas de magnitud | **Hecho** como regla de reporte (§5). Son descriptivas: no cambian W/T/L. |
| Una sola medida, de forma consistente | **Hecho** (A12; no se usa Cliff's delta). |
| Significativo con efecto despreciable no es una victoria con sentido | **Hecho** como regla de lectura (§5). El W de la tabla se mantiene, porque cambiarlo ahora sería cambiar el criterio tras ver resultados. El texto no puede presentar como ventaja práctica un W con \|A12 − 0.5\| < 0.06. **PENDIENTE:** que el analista de resultados marque esos casos al redactar \| analista de resultados. |

#### Comparaciones múltiples
| Ítem | Estado |
|---|---|
| Familia definida antes de probar | **No aplica, porque** no hubo prerregistro (A8). P1–P3 sí se congelaron antes de calcularse (hecho: `analisis_posthoc_congelados.md`). Las familias de `analyze.py` (contraste × suite × D × perfil) se definieron antes de este Gate pero después de ver datos de v4 (A8). Las de P1–P3 se congelaron antes de calcularse. |
| p crudo y ajustado | **Hecho** (`tests.csv`: p y p_holm; P3: p_raw y p_holm; P2: el post-hoc trae los dos). |
| No elegir la corrección después de ver significancia | **Hecho:** se usa Holm en todo y no se cambia (§5). **Declarar:** no hay corrección entre contrastes (8) ni entre celdas (por contraste, 4,430 <!-- L:count:tests:main --> pruebas repartidas en 180 familias suite × D × perfil, eng incluida; P2 y P3 en 170 celdas sin eng). Toda afirmación que junte celdas es descriptiva. |

#### Análisis en el tiempo
| Ítem | Estado |
|---|---|
| Vista de objetivo fijo, de presupuesto fijo, ECDF, AUC y ERT | **Hecho** (P1, `results/generated/anytime/`). La resolución es por época, no por evaluación; se declara. |
| Objetivos declarados | **Hecho** (P1: 51 objetivos log-espaciados de 1e2 a 1e-8). |
| ECDF como figura principal | **PENDIENTE:** confirmar que las ECDF de P1 (10×5000, 200×250 y 5000×10) entren como figura principal de §5 \| orquestador, analista de resultados. |

#### Análisis opcionales
| Ítem | Estado |
|---|---|
| Bayesiano / DSC, como complemento | **No aplica, porque** no se congelaron y añadirlos ahora sería elegir análisis después de ver resultados. |

#### Formato de reporte
| Ítem | Estado |
|---|---|
| Tabla por problema con tendencia central y dispersión de forma consistente, marcador +/=/− y A12 | **PENDIENTE:** dispersión consistente y A12 (detalle abajo) \| orquestador, analista de datos. Los apéndices (`make_apendices_es.py`) reportan mejor, mediana, media y DE del error. Hay dispersión (DE junto a la media), pero la mediana va **sin IQR**. La skill pide un par consistente. **PENDIENTE:** elegir una de dos: (a) añadir IQR junto a la mediana; (b) declarar en el pie que la dispersión reportada es la DE de la media \| orquestador. En eng, la "Med. fact." no lleva dispersión \| igual. La columna `Resultado` (W/T/L) es el marcador. **PENDIENTE:** añadir A12 a las tablas por problema \| analista de datos. |
| Fila resumen W/T/L contra cada competidor | **Hecho** (`results.md`, `wtl-sum:*`). |
| Tabla de Friedman con rangos promedio, estadístico, p y post-hoc ajustado | **Hecho** (`friedman_all.csv`, `posthoc_all.csv`). Falta renderizarla \| analista de resultados. |
| Curvas de convergencia: mediana con banda IQR | **PENDIENTE:** `fig_convergence_ilsm` usa medianas por corrida de `trajectories.csv.gz` (bien), pero **sin banda IQR** \| analista de datos (añadir la banda Q1–Q3 desde los mismos datos; no es un experimento nuevo). |
| Prueba, corrección, α y efecto en cada pie | **PENDIENTE:** al redactar, usar el texto del §5.6 \| redactores §5. |

#### Errores que los revisores rechazan (autocomprobación)
| Error | Estado |
|---|---|
| Ganador por medias sin prueba | **Evitado** (§5). |
| Medias sin dispersión | **PENDIENTE** (ver formato de reporte). |
| Corridas × problemas como n | **Evitado** con P3. Las sumas de W/T/L se declaran descriptivas. |
| Post-hoc todos contra todos con Bonferroni | **Evitado** (todos contra el control, Holm). |
| Elegir pruebas o subconjuntos después de ver resultados | **Riesgo declarado** (A8). Hay dos mitigaciones: P1–P3 se congelaron antes de calcularse, y el plan del §5 no se cambia. |
| Propuesta ajustada contra competidores sin ajustar | **No aplica** (nadie se ajustó). |
| Solo calidad final, sin vista en el tiempo | **Evitado** (P1). |
| p sin tamaño de efecto | **Evitado** (A12). |

---

## 2. Verificaciones en el código

### 2.1 Igualdad de presupuesto: **verificada**
- **Tope exacto en todos los brazos.** `cml.run(..., stop=cml.Stop(max_fe=MAX_NFE))` en `gwo_v3.run_block` (v4) y en `gwo_v5_ablation.run_block` (v5), con `MAX_NFE = 50_000`. `cmenpy.MaxEvaluation` es un tope duro: ningún llamado de evaluación se pasa del límite.
- **La inicialización cuenta.** `solve` llama a `initialize` (uniforme en la caja, P evaluaciones) y luego a `evolve` por época. Como E·P = 50,000, el tope cae justo después de E − 1 generaciones. `horizon()` = E − 1 alinea los programas de a para que lleguen a 0 en la última actualización, en GWO y en todas las variantes.
- **Evidencia en los datos.** NFE = 50,000 en todas las corridas: GWO e ILSMGWO en los 180 bloques de v4, y las 666,000 filas de v5 en sus 180 bloques (Apéndice V1, V4).
- **No hay evaluaciones fuera del contador:** ni reparación evaluada, ni búsqueda local, ni reinicio.

### 2.2 Criterio de paro: **idéntico**
- El único criterio es `max_fe`: sin `max_epoch` explícito, sin `max_time` y sin `max_early_stop`.
- No hay paro por umbral de error. El éxito (|f − f\*| ≤ 1e-8) se cuenta después y no detiene la corrida.

### 2.3 Manejo de límites e inicialización: **idéntico**
- **Inicialización:** `uniform_init` (muestreo uniforme en la caja) en los 7 algoritmos.
- **Límites:** `ctx.bounds.clip` (= `np.clip` por coordenada) sobre los hijos, y después `greedy` (el hijo reemplaza al padre solo si mejora estrictamente). El mismo par recorte → codicioso está en GWO, ILSMGWO y las 5 variantes.
- **Evaluador común:** NaN → +∞ en todos los brazos.
- **Ingeniería:** **los dos brazos optimizan la misma función penalizada de enoppy** (`evaluate` → `f_penalty(objs, cons)`), pero la evaluación del artículo ordena la solución final con factibilidad primero (Deb: infactible < factible; por violación si es infactible; por objetivo si es factible). Es justo, porque es idéntico para ambos, pero el criterio de búsqueda y el de evaluación no coinciden. **Declararlo.**

### 2.4 Semillas: **misma población inicial; números aleatorios comunes solo en algunos contrastes**
- **Semillas y corridas.** Semilla = `seed_base + índice de corrida`, con `seed_base = 1000`, para todos los algoritmos y en v4 y v5. Hay 30 corridas por celda en todos los bloques (Apéndice V1).
- **Misma población inicial (verificado en los datos).** El `Init_Best` de GWO es igual bit a bit al de ILSMGWO en 133,200/133,200 pares (problema, semilla) de v4. Las 5 variantes de v5 coinciden con el GWO de v4 en 666,000/666,000 (Apéndice V1). La inicialización consume el generador igual en todos.
- **Después de la inicialización depende del contraste (por lectura del código):**
  - **GWO, ILSM-noMem e ILSM-lin-noMem** hacen exactamente las mismas llamadas al generador por época: dos `rng.random((N, 3, D))`. Ni `greedy` ni `clip` consumen números aleatorios. En los contrastes `invariant` (ILSM-lin-noMem vs GWO), `schedule_only` (ILSM-noMem vs GWO) y `schedule_nomem` (ILSM-noMem vs ILSM-lin-noMem), los dos brazos reciben **los mismos números aleatorios en cada llamada**. Las trayectorias divergen solo porque el movimiento o el programa son distintos.
  - **ILSMGWO / ILSM-full, ILSM-noUpd e ILSM-lin** sacan primero `rng.integers(0, H, N)` y dos Cauchy truncadas con bucle de rechazo, de longitud variable. Su flujo se desfasa del de GWO desde la primera época. En `main`, `full_check`, `adaptation`, `cauchy`, `schedule_mem` y `memory_total`, el pareo comparte **solo la población inicial**.
- **Consecuencia:**
  - La prueba pareada es válida en todos los contrastes: el pareo por población inicial es un bloqueo legítimo.
  - El texto debe decir "pareado por semilla (misma población inicial)" y **no** "números aleatorios comunes", salvo en los tres contrastes sin memoria.
  - En los contrastes con desfase, la correlación entre brazos puede ser débil en presupuestos largos. Eso cuesta potencia, no validez.

### 2.5 Semilla de desplazamiento efectiva: **2027** — verificada

- **Las dos semillas en el código:**
  - `gwo_budget_sweep_2145c99.py` define `SHIFT_SEED = 2014` y construye, al importarse, una suite desplazada con 2014.
  - `gwo_v4.suite_problems()` **reemplaza** `benches["shifted"]` por `shifted_problem(n, d, i, seed=2027)`.
  - v5 llama a la misma `gwo_v4.suite_problems()`.
- **Verificación:**
  - Recalculé o con `default_rng([2027, D, índice])` para los 66 problemas: coincide con `shift_vectors.csv` de v4 en 66/66 (tolerancia 1e-12).
  - Los `shift_vectors.csv` de v4 y v5 son idénticos (md5).
  - 0 de 3,410 coordenadas coinciden con el archivo de la corrida de 2014 (Apéndice V2, V3).
- **Riesgo para los redactores:**
  - Los nombres de problema (`Shifted_Opfunu_<f>_<D>D`) no codifican la semilla.
  - El archivo del paquete muestra 2014, 15 corridas y semillas 42+, que son los valores por defecto y no los ejecutados.
  - El artículo debe citar 2027 y el script que la fija (ver PENDIENTE de reproducibilidad). **PENDIENTE:** ID de ledger para la semilla de desplazamiento y el diseño de shifted \| orquestador (`build_ledger_canelita.py`).

### 2.6 Qué mide la suite desplazada y el chequeo de sesgo al centro

**Construcción** (`shifted_problem` + `ShiftedOpfunuFunction`):
- La función es f_s(x) = f(x − o), con o_d ~ U(0.8·lb_d, 0.8·ub_d).
- Las coordenadas se vuelven a sortear hasta que x\* + o queda dentro de la caja. En los 66 problemas no hizo falta ningún resorteo: las 3,410 coordenadas vienen del primer sorteo.
- **La caja no se mueve:** se conservan lb y ub de la función base, como confirma `ShiftedOpfunuFunction.__init__`.
- Son 11 funciones base × 6 D (66 <!-- L:count:problems:shifted -->).

**Qué mide:**
- **Mide** la sensibilidad a la **ubicación del óptimo** respecto del origen y del centro de la caja, es decir, el sesgo al origen o al centro. De las 66 funciones base, 54 tienen el óptimo en el origen y 60 tienen caja simétrica. El desplazamiento aleja el óptimo de ese punto: la distancia del óptimo desplazado al centro, normalizada por la semidiagonal, va de 0.267 a 0.586, con mediana 0.464 (cifras de esta verificación, sin ID de ledger).
- **No mide** la invarianza a traslaciones. La invarianza que se atribuye a ILSMGWO ("f(x) y f(x − o) con límites desplazados dan la misma trayectoria") exige trasladar **juntas** la función y la caja, porque la inicialización y el recorte dependen de la caja. Aquí la caja queda fija, así que la suite no puede comprobarla.
- **Cómo se puede afirmar la invarianza en el artículo:** solo **analíticamente** y **en aritmética exacta**, como propiedad del operador. La inicialización es `rng.uniform(lows, ups)` (= lb + (ub − lb)·U, por `cmenpy.Bounds.sample`), así que con la caja trasladada se traslada junto con ella. `Y = X − A·C·|X − x|` es equivariante a traslaciones, y con la caja trasladada también lo son `uniform_init` y `clip`. Vale en aritmética exacta, con la salvedad del redondeo de punto flotante. La suite desplazada no es evidencia empírica de invarianza.

**Sesgo al centro, estado del chequeo:**
1. **ILSMGWO (por inspección):** su operador no tiene ningún término que dependa del origen ni del centro. El de GWO, `|C·X_j − x|` con C ~ U(0, 2), sí: el término C·X_j escala la posición del líder respecto del origen.
2. **Evidencia que ya existe:**
   - La tabla math por ubicación del óptimo (`results.md`) muestra que la ventaja de GWO se concentra en el grupo `origin` (A12 medio de ILSMGWO 0.284 <!-- L:a12-mean:main:origin:all --> frente a 0.674 <!-- L:a12-mean:main:off-origin:all -->).
   - **Lectura obligatoria:** los resultados math del grupo `origin` reflejan el sesgo al origen de GWO. No son evidencia de calidad de ninguno de los dos, y no deben sumarse sin separar por grupo.
3. **Pendiente:** la comparación pareada misma función sin desplazar/desplazada (8 funciones). Va a la enmienda E2 antes de calcularse (ver checklist). Yo **no** la calculé.

### 2.7 Exclusiones (a priori frente a *post hoc*)
- **A priori, en el código de la corrida:**
  - `NO_FEASIBLE_POINT` = PDP_5D, PFSP_3D y TRP_8D en eng.
  - `UNUSABLE_FROM`: Deb03 en todas las D, OddSquare desde 30D, Katsuura desde 80D y Mishra07 en 120D.
  - LennardJones en 80D/120D, porque opfunu no lo tiene.
  - CEC2014 solo en D ≤ 100.
  - Por eso el número de funciones math varía con D.
- **Post hoc:**
  - RobotGripper, duplicado de SCPP, fuera de las pruebas (<!-- S:eng-duplicate -->).
  - En P1, las funciones `unverified` (sin f\* fiable) y la `noisy` (enmienda E1).
- **Inconsistencias menores que hay que declarar:**
  1. P2 y P3 usan el `Final` crudo de `runs.csv` sin el ajuste |f − f\*| ≤ 1e-8 → f\* que sí hace `analyze.py`.
  2. P2 y P3 incluyen las funciones `unverified`/`noisy` de math, que P1 excluye. Los tres análisis no tienen exactamente el mismo conjunto de problemas en math.
  3. En la función `noisy`, el valor final es una evaluación ruidosa.

### 2.8 El GWO comparado
- Es la clase `GWO` de `gwo_budget_sweep_2145c99.py`: el núcleo `hunt` de la colección, es decir `L − a(2r1 − 1)|2r2·L − x|` promediado sobre los 3 líderes, con r1 y r2 por (lobo, líder, dimensión).
- **Una diferencia por cada referencia:**
  1. **Frente al GWO de la colección** (`base/gwo_cmenlab_2145c99.py`, que ya usa selección codiciosa y `a = 2 − 2(e+1)/ctx.epochs`): solo el horizonte, `a = 2 − 2t/T_eff` con T_eff = E − 1, que llega a 0 en la última actualización.
  2. **Frente a Mirjalili et al. (2014):** la selección **codiciosa** padre/hijo, heredada de la colección. Los líderes son los 3 mejores de la población actual; con selección codiciosa, la población guarda el mejor punto encontrado por cada lobo.
- **Se declara** como reimplementación con selección codiciosa, compartida con ILSMGWO, de modo que la diferencia entre brazos no viene de la selección.

---

## 3. Validación del plan estadístico y niveles de afirmación

**El plan existente es válido para un estudio exploratorio de dos brazos con ablación, con las declaraciones del §2. No lo cambio. Sus componentes:**
- **Por función:** Wilcoxon de rangos con signo pareada por semilla, de dos colas, que descarta las diferencias cero (por defecto de scipy) y da p = 1 si todas lo son. Antes, los valores a ≤ 1e-8 de f\* se igualan a f\*.
- **Holm** dentro de cada familia contraste × suite × D × perfil.
- **A12** descriptivo.
- **Ingeniería:** rangos de factibilidad primero sobre las 60 corridas de los dos brazos, con la prueba aplicada a los rangos pareados.
- **Los análisis P1–P3.**

| Nivel | Prueba y familia | Qué permite afirmar | Qué **no** permite |
|---|---|---|---|
| **Por función** (función × D × perfil × contraste) | Rangos con signo pareada (n = 30), Holm dentro de (contraste, suite, D, perfil), α = 0.05; A12 sin parear como efecto | "En F (D, perfil), el primer brazo obtiene valores finales distintos (p_Holm < 0.05) y A12 = …". El sentido sale de la suma de rangos firmada. Si \|A12 − 0.5\| < 0.06, el texto dice "diferencia significativa de efecto despreciable". | Generalizar a otras funciones; hablar de ventaja práctica con efecto despreciable; leer un T como equivalencia. |
| **Por celda** (suite × D × perfil) | (a) W/T/L, **conteo descriptivo** de las pruebas por función de la celda, cada una con FWER ≤ 0.05 dentro de la celda. (b) **P3 por celda**: rangos con signo sobre medianas por problema; p_raw por celda y p_Holm dentro de la suite. (c) **P2**: Friedman + Iman-Davenport por celda (α = 0.05) y post-hoc Holm sobre las 5 comparaciones contra el control **dentro de la celda** | (a) "En la celda X, ILSMGWO gana en w de n funciones, empata en t y pierde en l (Holm en la celda)". (b) Una afirmación inferencial sobre la celda **solo** con P3: "sobre los n problemas de la celda, las medianas de ILSMGWO son menores en k (p_Holm = …)". (c) Ranking de las variantes en la celda y qué variantes difieren del control en esa celda. | Tratar W/T/L como prueba de superioridad en la celda; sumar W/T/L de celdas como si fuera una prueba; usar P2 para afirmar algo entre celdas (no hay corrección entre las 170 celdas). |
| **Por suite** (todas las D × perfiles de una suite) | **P3**: Holm sobre todas las celdas D × perfil de la suite, con unidad = problema. No hay una prueba agregada sobre D (A10). | En cec y math: "en c de las celdas de la suite la diferencia es significativa tras Holm" (2 <!-- L:sl-sig:cec -->/50 <!-- L:sl-cells:cec -->, 0 <!-- L:sl-sig:math -->/60 <!-- L:sl-cells:math -->). Las sumas W/T/L por suite (`wtl-sum:*:all`) solo como **resumen descriptivo**. | **shifted: ninguna afirmación de significancia a nivel suite.** Con n = 11 <!-- L:sl-nmin:shifted --> problemas por celda y Holm sobre 60 <!-- L:sl-cells:shifted --> celdas, el menor p ajustado posible es 0.0586 <!-- L:sl-floor:shifted --> > 0.05: es imposible por construcción. Un resultado no significativo en shifted a nivel suite **no** es evidencia de equivalencia ni de ausencia de efecto. Ahí la evidencia está en el nivel por función y por celda. Tampoco se agrega sobre D. |
| **Entre contrastes** (ablación) | Sin corrección entre los 8 contrastes; cada uno es su propia familia | La lectura de cada contraste por separado, como en las filas anteriores. | Juntar contrastes para afirmar "el mecanismo M explica X" sin declarar que no hay corrección. |
| **En el tiempo** (P1) | AUC de la ECDF por bloque, **descriptivo, sin prueba**. Una diferencia < 0.02 es empate práctico. | "En el bloque X, la AUC de A supera a la de B por d", solo si d ≥ 0.02. | Afirmaciones inferenciales; agregar sobre D. Leer ECDF de perfiles con pocas épocas como curvas finas. |

**Ingeniería:**
- Se compara con factibilidad primero, con las pruebas al nivel por función y por celda. P3 no se aplica.
- Las afirmaciones son sobre el **orden de factibilidad-objetivo** de la solución final, no sobre el valor penalizado que se optimizó (§2.3).
- Hay problemas sin ninguna corrida factible (<!-- S:eng-never:tested -->). En ellos la comparación es solo por violación.

---

## 4. Párrafo de desviaciones (para amenazas a la validez)

> **Desviaciones del protocolo y limitaciones del diseño.**
>
> - **Sin prerregistro.** El diseño experimental no se prerregistró. Las corridas de ILSMGWO frente a GWO y de la ablación ya se habían inspeccionado cuando se fijó este análisis. Por eso todas las hipótesis y todas las pruebas que se reportan son *post hoc*. Los únicos análisis cuyos criterios se congelaron por escrito antes de calcularse son el desempeño en el tiempo (ECDF, AUC y ERT), la prueba de Friedman con post-hoc frente a ILSMGWO y la prueba a nivel de suite. También son *post hoc* y se etiquetan así.
> - **Sin estado del arte ni ajuste.** El estudio es exploratorio y compara ILSMGWO con GWO, más cinco variantes de ablación. No incluye algoritmos del estado del arte ni variantes cercanas de GWO, así que no permite conclusiones frente a ellos. Ningún algoritmo se ajustó: los parámetros de ILSMGWO son fijos (la memoria de L-SHADE y elecciones de diseño), y GWO no tiene parámetros aparte de su programa lineal.
> - **El GWO comparado.** Es una reimplementación con selección codiciosa padre-hijo, la misma que usa ILSMGWO, y con el parámetro *a* llevado a cero en la última actualización. Puede comportarse distinto del GWO original.
> - **Condiciones comunes.** Ambos brazos comparten presupuesto (50,000 <!-- L:count:nfe --> evaluaciones, contando la población inicial), criterio de paro (solo el presupuesto), inicialización uniforme y recorte a la caja.
> - **Pareo por semilla.** El pareo significa que las dos corridas parten de la misma población inicial. Solo en los contrastes sin memoria de parámetros los dos brazos consumen además los mismos números aleatorios. En los demás, los flujos se separan desde la primera generación.
> - **CEC2014.** No se usó su protocolo oficial: se corrieron 30 <!-- L:count:trials --> corridas y el mismo presupuesto en todas las dimensiones.
> - **Suite desplazada.** Se construyó con la semilla de desplazamiento 2027 (PENDIENTE: ID de ledger), fijada por el script de ejecución de la corrida y no por los valores por defecto del script del barrido publicado (ver Disponibilidad de código). Conserva los límites de la función base. Mide la sensibilidad a la ubicación del óptimo (el sesgo al origen o al centro), no la invarianza a traslaciones. Esa invarianza es una propiedad analítica del operador de ILSMGWO: se cumple en aritmética exacta y solo si la función y la caja se trasladan juntas.
> - **Funciones con óptimo en el origen.** Ahí los resultados favorecen a GWO, lo que es coherente con el término dependiente del origen de su movimiento; no se probó como causa. Esos resultados no se leen como evidencia de calidad de ninguno de los dos algoritmos.
> - **Ingeniería.** Ambos algoritmos optimizan la función penalizada de enoppy, pero la evaluación ordena la solución final con factibilidad primero.
> - **Exclusiones.** Algunas se fijaron antes de la corrida: los problemas sin punto factible y las funciones numéricamente inutilizables en ciertas dimensiones. Otras son *post hoc*: un problema de ingeniería duplicado y, en el análisis en el tiempo, las funciones sin óptimo verificado o con ruido. Por eso los conjuntos de funciones de math difieren ligeramente entre análisis. Además, la prueba por función iguala a f\* los valores a menos de 1e-8 de él, mientras que la prueba de Friedman y la de nivel suite usan el valor final sin ese ajuste.
> - **Comparaciones múltiples y efecto.** La corrección de Holm se aplica dentro de cada familia función × celda. No hay corrección entre celdas ni entre contrastes de ablación, así que los conteos agregados son descriptivos. El tamaño de efecto A12 se calcula sin parear y describe las distribuciones, no las diferencias pareadas.
> - **Potencia a nivel suite.** En la suite desplazada, con 11 <!-- L:sl-nmin:shifted --> problemas por celda, la prueba a nivel suite no puede alcanzar significancia tras la corrección (p ajustado mínimo 0.0586 <!-- L:sl-floor:shifted -->). Su resultado no se interpreta como equivalencia.
> - **Tiempos de cómputo.** Se midieron con ejecución paralela y compilación JIT. Solo indican un orden de magnitud.

(Antes de pasar el párrafo al manuscrito, `qa/check_ledger.py` tiene que validar todas las etiquetas. "2027", "cinco variantes" y la tolerancia "1e-8" necesitan un ID o se reformulan sin número: P-L1.)

---

## 5. Plan congelado (lo copian los redactores a §4)

Este plan describe lo que ya se calculó. No se añade, quita ni cambia ninguna prueba, familia, α ni umbral. Si un análisis contradice al ledger anterior, se reportan los dos (regla de `analisis_posthoc_congelados.md`).

### 5.1 Diseño (fijo)
| Elemento | Valor |
|---|---|
| Brazos | ILSMGWO y GWO (v4, commit 2145c99 <!-- S:count:commit:v4 -->). Ablación: ILSM-noUpd, ILSM-noMem, ILSM-lin, ILSM-lin-noMem e ILSM-full ≡ ILSMGWO (v5, commit d69111f <!-- S:count:commit:v5 -->). |
| Suites | shifted (11 funciones base × 6 D, semilla 2027), cec (CEC2014, 30 funciones × 5 D), math (opfunu sin desplazar, por grupo de ubicación del óptimo) y eng (enoppy, 20 <!-- L:count:problems:eng --> problemas probados). |
| Presupuesto | 50,000 <!-- L:count:nfe --> NFE, inicialización incluida, como tope exacto. Paro solo por presupuesto. |
| Perfiles E × P | 10 <!-- L:count:profiles --> perfiles con E·P = 50,000; T_eff = E − 1 generaciones. |
| Corridas y semillas | 30 <!-- L:count:trials --> por celda, semillas 1000-1029 <!-- L:count:seeds --> compartidas (misma población inicial). |
| Límites | Recorte a la caja y selección codiciosa, iguales en todos. |
| Ajuste | Ninguno. |

### 5.2 Prueba principal por función (`docs/analysis/2026-12-15-ilsmgwo/analyze.py`)
- **Prueba:** Wilcoxon de rangos con signo, de dos colas, pareada por semilla, sobre el valor final (o el rango de Deb en eng). Las diferencias cero se descartan; si todas son cero, el resultado es T con p = 1. Antes de la prueba, los valores a ≤ 1e-8 de f\* se igualan a f\*.
- **Familia de corrección:** Holm dentro de (contraste, suite, D, perfil). No hay corrección entre contrastes ni entre celdas.
- **α = 0.05** sobre p_Holm.
- **Resultado:** W si p_Holm < 0.05 y la suma de rangos firmada favorece al primer brazo; L si favorece al segundo; T en otro caso. Se cuenta desde el lado del primer brazo.
- **Contrastes (8; `full_check` aparte):** `main`, `adaptation`, `cauchy`, `schedule_mem`, `schedule_nomem`, `memory_total`, `invariant` y `schedule_only`. `full_check` es un chequeo de reproducibilidad, no un contraste.
- **Ingeniería:** rangos de factibilidad primero (Deb) sobre las 60 corridas de los dos brazos, con promedio de rangos en empates. RobotGripper se excluye.

### 5.3 Tamaño del efecto
- A12 de Vargha-Delaney sin parear, = P(primero mejor) + 0.5·P(empate), sobre los mismos valores que la prueba.
- **Etiquetas:** \|A12 − 0.5\| < 0.06 despreciable; < 0.14 pequeño; < 0.21 mediano; si no, grande. Son descriptivas y no cambian W/T/L.
- **Regla de lectura:** un W con efecto despreciable se informa como "significativo, efecto despreciable" y no se presenta como ventaja práctica.

### 5.4 Análisis *post hoc* congelados (`decisions/analisis_posthoc_congelados.md`)
- **P1 (en el tiempo):**
  - Datos: ECDF, AUC y ERT con `anytime_ecdf.py` sin modificar, sobre el error f − f\* en cec, shifted y math, excluyendo eng, `unverified` y `noisy`.
  - Objetivos: 51, log-espaciados de 1e2 a 1e-8. Hay un punto por época más el inicial.
  - Agregación: por bloque suite × D × perfil.
  - Lectura: la AUC es descriptiva y sin prueba. Una diferencia < 0.02 es empate práctico.
- **P2 (ablación conjunta):**
  - Datos: Friedman + Iman-Davenport sobre medianas por problema de GWO y las 5 variantes, por suite × D × perfil (cec, shifted, math), con α = 0.05.
  - Post-hoc: Holm sobre las 5 comparaciones contra ILSMGWO, **dentro de cada celda**.
  - Los W/T/L no pareados de `compare_final.py` **no** son evidencia del artículo.
- **P3 (nivel suite):**
  - Prueba: rangos con signo ILSMGWO vs GWO sobre medianas por problema, por celda.
  - Corrección: Holm **por suite sobre todas sus celdas D × perfil**, con α = 0.05.
  - Se reportan n, el número de problemas con mediana menor para cada brazo, los empates, p_raw y p_Holm.
  - No se aplica en eng.

### 5.5 Niveles de afirmación
Aplicar la tabla del §3 sin excepciones:
- Por función: prueba más A12.
- Por celda: W/T/L descriptivo, P3 inferencial y P2 para la ablación.
- Por suite: solo P3 en cec y math. **En shifted no hay ninguna afirmación de significancia a nivel suite** (0.0586 <!-- L:sl-floor:shifted -->).
- Nada se agrega sobre D.
- En math se separa siempre el grupo de ubicación del óptimo (`origin`, `off-origin`, `unverified`, `noisy`).

### 5.6 Texto para pies de tabla y figura
- **Tabla por función:** "Prueba de rangos con signo de Wilcoxon de dos colas, pareada por semilla (n = 30); corrección de Holm dentro de cada suite × D × perfil; α = 0.05; W/T/L desde ILSMGWO; A12 de Vargha-Delaney sin parear. Negrita: diferencia significativa tras Holm."
- **Tabla de Friedman:** "Friedman e Iman-Davenport sobre medianas por problema; post-hoc de Holm contra ILSMGWO dentro de la celda; α = 0.05; análisis *post hoc*."
- **Tabla de nivel suite:** "Rangos con signo sobre medianas por problema; Holm sobre las celdas D × perfil de la suite; α = 0.05; análisis *post hoc*."
- **ECDF/AUC:** "ECDF sobre 51 objetivos log-espaciados de 1e2 a 1e-8; AUC descriptiva, sin prueba; diferencias < 0.02 se consideran empate práctico; análisis *post hoc*."

---

## 6. Lista de PENDIENTES (resumen)

| ID | Qué | Quién |
|---|---|---|
| P-R1 | Copiar `gwo_v4.py` y `gwo_v3.py` (con `run_block`) a `proposal/` con su hash. El archivo actual muestra 15 corridas, semilla 42 y semilla de desplazamiento 2014, que no son los valores ejecutados. | orquestador |
| P-R2 | Crear `make_all.sh`, que el README cita y no existe. | orquestador |
| P-R3 | Añadir el SO a `versions_*.json` o al manifiesto. Decidir dónde se publican los datos crudos. | orquestador / usuarios |
| P-L1 | IDs de ledger para la semilla de desplazamiento (2027), la construcción de shifted (11 funciones base, caja fija), el número de variantes de ablación, la tolerancia 1e-8 de igualación a f\* y, si se citan, las cifras de verificación de este archivo. | orquestador (`build_ledger_canelita.py`) |
| P-C1 | Verificar el protocolo oficial de CEC2014 en su reporte técnico y declarar la desviación. Citas verificadas de opfunu, enoppy y GWO (Mirjalili 2014) y L-SHADE. | curador de literatura |
| P-C2 | Enmienda E2 (misma función sin desplazar/desplazada, 8 funciones), congelada antes de calcularse; si no, §3.6 sin ella. | orquestador → analista de datos |
| P-A1 | Declarar el GWO como reimplementación con selección codiciosa; decidir si se valida contra código de referencia. | especialista del algoritmo / orquestador |
| P-A2 | Tabla de parámetros con su origen y complejidad por iteración (§3). | especialista del algoritmo |
| P-H1 | Hipótesis por contribución, etiquetadas *post hoc*. | redactor §4 + asesor científico |
| P-S1 | Banda IQR en `fig_convergence_ilsm`. Elegir IQR junto a la mediana o declarar DE/media en los apéndices. Dispersión en "Med. fact." de eng. añadir A12 a las tablas por problema. | analista de datos / orquestador |
| P-S2 | Marcar los W con A12 despreciable al redactar §5. | analista de resultados |
| P-S3 | ECDF de P1 como figura principal; renderizar la tabla de Friedman. | analista de resultados |
| P-T1 | Tiempos solo como orden de magnitud, con la salvedad de paralelismo y JIT. | redactor §4/§5 |
| P-D1 | §4 y §3.6 con lo declarado en §2 (límites, paro, exclusiones a priori/post hoc, pareo, ingeniería penalizada/Deb). | redactores §3/§4 |

---

## Apéndice V. Verificaciones ejecutadas (solo lectura, sin experimentos)

**Herramientas:**
- Intérprete: `/home/deal/Development/LTSIM/cmenpylab/.venv/bin/python -I`.
- Scripts temporales: en `/tmp/metcheck/`. Su lógica se resume abajo.
- Datos: `examples_output/gwo_budget_sweep_v4` y `..._v5_ilsm`.

**V1. Presupuesto, semillas y poblaciones iniciales en v4.**
- Para cada bloque `*/*/E*xP*` de v4 se leyó `trial_results.csv`, filtrado a GWO e ILSMGWO: NFE únicos, semillas y corridas por (problema, algoritmo).
- Se leyó también `runs.csv`: `Init_Best` pivotado por (problema, semilla), comparando GWO con ILSMGWO por igualdad exacta. Además se cruzó el `runs.csv` de v5 con el `Init_Best` de GWO de v4.
- Salida:
  ```
  blocks 180 NFE {50000} seeds 1000 1029 30 trials {30}
  Init_Best GWO==ILSMGWO [133200, 133200]
  Init_Best v5 variants == v4 GWO [666000, 666000]
  ```

**V2. El archivo de desplazamientos de v4 frente al de la corrida de 2014.**
- Se comparó `gwo_budget_sweep_v4/shift_vectors.csv` con `gwo_budget_sweep/shift_vectors.csv` por (problema, dim, coordenada).
- Salida: `v4 rows 3410 v2 rows 3410; shared rows 3410 identical shift 0`. Hay 66 problemas: Ackley01, Alpine01, ChungReynolds, Csendes, DixonPrice, Griewank, Rastrigin, Rosenbrock, Salomon, Sphere y Zacharov, en 6 D.
- md5 de v4 y v5 `shift_vectors.csv`: ambos `ae0e1c0ef5ad35b64f0f2106fc85707d`.
- Problemas por suite en E10xP5000:
  - shifted: 11 por D.
  - math: 36/36/35/35/33/32 (10/20/30/50/80/120D).
  - cec: 30 por D.
  - eng: 21 (incluye RobotGripper).

**V3. Recálculo de o con la semilla 2027.**
- Para cada D ∈ {10, 20, 30, 50, 80, 120} y cada función i de `OPFUNU_STANDARD_FUNCS` sin ShiftedAckley, se aplicó `default_rng([2027, D, i])` con el mismo bucle de `shifted_problem`. Los límites vienen de `get_shifted_opfunu_problem(n, D, shift_vector=0)`.
- Salida:
  ```
  match 2027 recompute 66 mismatch 0
  coords kept from first draw 3410 of 3410
  symmetric boxes 60 /66; base optimum at origin 54 /66
  dist(opt,center)/half-diagonal: min 0.267 median 0.464 max 0.586
  ```

**V4. Presupuesto en v5.**
- Se leyó `trial_results.csv` de los 180 bloques de v5.
- Salida: `v5 blocks 180 rows 666000 NFE {50000}`.

**V5. Cambios de `src/` entre 2145c99 y d69111f.**
- Comando: `git diff 2145c99 d69111f -- src`.
- Resultado: solo una línea en `benchmarking/metrics.py` y otra en `measures/base.py`, ambas para añadir `trials_epoch_series`, el registro de series por época. No toca los algoritmos, el evaluador, el paro ni los límites.
- Las copias del paquete coinciden con el repositorio:
  - `proposal/gwo_budget_sweep_2145c99.py` = `git show 2145c99:examples/gwo_budget_sweep.py`.
  - `proposal/gwo_v5_ablation_d69111f.py` = `examples/gwo_v5_ablation.py`.
  - `examples/gwo_v4.py` y `gwo_v3.py` no cambiaron desde 2145c99.

**V6. Lectura de código (sin ejecución).**
- `cmenpy` `MaxEvaluation`: tope duro.
- `TemplateOptimizerModel.solve`: `initialize` y luego `evolve` por época.
- `cmenlab.collections.common`: `uniform_init` y `greedy`, sin consumo de generador en `greedy`.
- `Bounds.clip` = `np.clip`.
- `Evaluator`: NaN → +∞.
- `ShiftedOpfunuFunction`: conserva lb/ub de la base.
- enoppy `evaluate` → `f_penalty`.
- `make_figures_es.convergence`: mediana desde `trajectories.csv.gz`, sin banda.
- `make_apendices_es`: mejor, mediana, media y DE.
- `make_all.sh`: no existe.

**V7. Etiquetas de ledger de este archivo.**
- Se aplicó la lógica de `qa/check_ledger.py` a este archivo, con los mismos dos ledgers y la misma comparación de valores. El script oficial solo recorre `secciones/`, así que la lógica se copió a un script temporal.
- Salida: `36 checked`, `PASS`.
- Las etiquetas `S:` (paráfrasis: commits, hardware, duplicado de RobotGripper, problemas eng nunca factibles, chequeo ILSM-full = ILSMGWO) solo se comprueban por existencia.
