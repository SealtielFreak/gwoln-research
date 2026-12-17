# Gate 3: lecturas de tablas y figuras (analista de resultados)

Fecha: 2026-12-15. Rol: analista de resultados (`references/subagent-roles.md`). Este documento no es texto del artículo. No edita `claims-register.csv`.

## 0. Convenciones y avisos transversales

**Fuentes.** Solo las tablas `results/generated/tablas/*.md`, las figuras `figures/*.png`, `docs/analysis/2026-12-15-ilsmgwo/results.md`, `docs/analysis/2026-12-14-ilsm-ablation/trace_summary.md` y los dos ledgers. Notación de ids: `[v3: …]` = `claims_ledger_v3.json`; `[can: …]` = `claims_ledger_canelita.json`. Un id con `<D>` o `<perfil>` indica que se leyó celda por celda. Perfil = E × P (épocas × población), presupuesto fijo de 50,000 NFE (`[can: design:nfe]`), 30 corridas (`[can: design:trials]`).

**Escala de énfasis** (la de `claims-register.csv`, columna `max_emphasis`): 5 = resultado por prueba o por celda con prueba; 4 = sugerido, con "es consistente con"; 3 = ilustrativo; 2 = contexto; 0 = sin claim.

**Hallazgos transversales (el redactor debe saberlos antes de usar cualquier tabla).**

1. **`a12:<contraste>:<suite>:<D>:<perfil>` es la MEDIANA de A12 sobre los problemas de la celda, no la media.** Lo dice `ledger/build_ledger_v3.py` (línea de `cell.A12.median()`). `scientific.md` (Convenciones) escribe "media de la celda": es un error de redacción. Las medias son los ids `a12-mean:*`, que agregan sobre D. Consecuencia: en `math-all` la mediana vale exactamente 0.5 en muchas celdas (por ejemplo `[v3: a12:main:math-all:30D:100x500]` = 0.500 con W/T/L 10/14/11) porque domina el empate; y en 120D la mediana de `math-all` es 0.000 con 7/5/20 (`[v3: a12:main:math-all:120D:200x250]`). Esa cifra no es una "A12 media". El redactor no debe leerla como magnitud de efecto de la celda.
2. **No hay id de A12 por prueba ni de "W con efecto despreciable".** La regla |A12 − 0.5| < 0.06 solo se puede aplicar por prueba, y por celda la mediana oculta los casos. Hasta que existan los ids (lista final, M-1) **ningún W de este documento se declara "relevante"**: todos van como "significativo; efecto por prueba no verificado". Con la mediana por celda sí se ve que ninguna celda de desplazadas ni de CEC está cerca de 0.5 salvo las marcadas como (N) en 1.1 y 1.2.
3. **Tres productos generados agregan sobre D**, lo que el proyecto prohíbe como prueba: `T_ablacion_*` (suma D y grupos de E), `fig_ablation` (fracciones de `wtl-sum:*:all`) y `T_e2` (suma las 480 celdas función × D × perfil). Aquí se leen como **resúmenes de conteo** y se piden versiones por D (M-2, M-4).
4. **No existe tabla del post hoc de Holm por celda.** El registro (C-32, C-33) cita "tabla post hoc"; en `tablas/` no hay `T_posthoc_*`. `T_friedman_*` muestra rangos medios y p de Iman-Davenport, no el post hoc. Los ids `ph-sig:*` y `ph-sig-worse:*` son recuentos por suite y competidor, no por celda (M-6).
5. **`T_friedman_*` y `T_auc_*` muestran 3 de 10 perfiles** (10×5000, 200×250, 5000×10). Los ids existen para los 10.
6. **Conjuntos de problemas en math.** `T_wtl_math`, `T_suite_nivel_math` y `T_friedman_math` incluyen los grupos `unverified` y `noisy`; `T_auc_math` y `fig_ecdf_math` los excluyen (P1, E1). Además `math` mezcla origen y fuera de origen, y las tablas generadas no separan el grupo (ver `wtl-d:main:origin:<D>` y `wtl-d:main:off-origin:<D>`). Un "0 de 60" a nivel suite en math es un promedio sobre grupos con signo opuesto.
7. **Dos efectos de piso/techo.** (i) `T` en CEC es no-detección, no paridad en el óptimo: `[v3: ceiling:main:cec:all]` = 0 of 532. (ii) `T` en math es en parte "ambos llegan a f*": `[v3: ceiling:main:math-all:all]` = 246 of 726 y `[v3: ceiling:main:origin:all]` = 228 of 443 (ids que suman sobre D; solo descriptivos). En shifted `[v3: ceiling:main:shifted:all]` = 1 of 90.
8. **Pareo.** Los contrastes `main`, `adaptation`, `cauchy`, `schedule_mem`, `memory_total` comparten solo la población inicial; `invariant`, `schedule_only` y `schedule_nomem` comparten también los números aleatorios (`methodological.md` §2.4). Ninguna tabla debe decir "números aleatorios comunes" en los primeros.

---

## 1. Tablas (desplazadas primero)

### 1.1 `T_wtl_shifted`

**(a) Descripción.** W/T/L de ILSMGWO frente a GWO por prueba (11 funciones base desplazadas, `[v3: count:problems:shifted:10D]` = 11; semilla de desplazamiento `[can: design:shift-seed]` = 2027) en cada celda D × perfil. Filas: D ∈ {10, 20, 30, 50, 80, 120}. Columnas: 10 perfiles E×P. Wilcoxon de rangos con signo pareado por semilla (n = 30), Holm dentro de contraste × suite × D × perfil, α = 0.05, desde ILSMGWO. Es el contraste `main`; coincide celda a celda con `full_check` (`[v3: check:full-vs-main]` = 4430 of 4430).

**(b) Lectura cuantificada (por D, sumando perfiles; resumen de conteo, no prueba).**
- D = 10: 91/14/5 `[v3: wtl-d:main:shifted:10D]`; D = 20: 89/17/4 `[v3: wtl-d:main:shifted:20D]`; D = 30: 76/23/11; D = 50: 67/12/31; D = 80: 58/14/38; D = 120: 50/10/50 (`wtl-d:main:shifted:<D>`).
- Perfiles E = 25 a 500, D = 10 y 20: 10 a 11 de 11 victorias, por ejemplo `[v3: wtl:main:shifted:10D:100x500]` = 11/0/0 y `:20D:200x250` = 11/0/0; A12 mediano de celda 0.987 en D = 10, E = 200 (`[v3: a12:main:shifted:10D:200x250]`) y 0.842 con E = 2000 (`a12:main:shifted:10D:2000x25`).
- E = 10: D = 20 empata casi todo (4/7/0, `[v3: wtl:main:shifted:20D:10x5000]`); D = 50, 80, 120 pierde 8, 8 y 9 de 11 (`wtl:main:shifted:50D:10x5000` = 1/2/8; `:80D:` = 2/1/8; `:120D:` = 1/1/9; A12 mediano 0.168 en 120D, `[v3: a12:main:shifted:120D:10x5000]`).
- E = 25 y 50 con D alto: `:80D:25x2000` = 0/6/5; `:120D:25x2000` = 0/2/9; `:120D:50x1000` = 0/6/5.
- E ≥ 100 con D = 120: 7/0/4 o 7/1/3 en los siete perfiles de E = 100 a 5000 (`wtl:main:shifted:120D:<perfil>`).
- (N) `[v3: a12:main:shifted:30D:10x5000]` = 0.466 con W/T/L 1/8/2: ahí el único W no se lee como relevante sin M-1.
- E = 5000: 7/0/4 en D = 10, 50, 80 y 120; 7/2/2 en D = 20; 8/0/3 en D = 30 (`wtl:main:shifted:<D>:5000x10`).

**(c) Interpretación.** *Mecanismo y debilidad.* Es el contraste de la combinación completa, sin W propia (zona C, caída del arco). Se lee junto con la ablación: la ventaja con D bajo y E medio es consistente con H2 (planificación, `schedule_nomem`); la caída con E corto y D alto es consistente con que la memoria cueste más de lo que aporta cuando hay pocas épocas (C-18). La mitad inferior izquierda de la tabla (E ≤ 50, D ≥ 50) no se explica con la evidencia generada. Énfasis 5 con el alcance "por prueba, por D y perfil"; estado: demonstrated para el conteo. Ningún enunciado a nivel suite (ver 1.9).

**(d) Contraejemplos.**
- E = 10, D ≥ 50: 8, 8 y 9 derrotas de 11. Posible causa: 9 actualizaciones y memoria de 6 ranuras casi sin arrancar; no es un artefacto técnico conocido. La explicación es una hipótesis, no está probada (falta la traza por suite × D × perfil, P-09).
- E = 5000: pierde 4 de 11 en cuatro D. Las funciones que pierden son las mismas: Ackley01, Rastrigin, Salomon y Zacharov en D = 50 y 120 (`[v3: outcome:main:Shifted_Opfunu_Ackley01_120D:5000x10]`, `…Rastrigin_120D…`, `…Salomon_120D…`, `…Zacharov_120D…` = L; en D = 10 son Ackley01, Csendes, Rastrigin y Salomon). Esto apunta a un patrón por función, no a ruido. Causa no identificada; no es técnica (el pareo es válido, §0.8).
- Casi todas las celdas con T con E = 10 (D = 20, 30) indican no-detección con 9 actualizaciones.
- Ninguna de las cifras de esta tabla es significativa a nivel suite (1.9).

**(e) Respalda / NO respalda.** Respalda: C-23 (demonstrated), C-22 (parte `wtl:main:shifted:<D>:5000x10`, suggested). NO respalda: "ILSMGWO mejora a GWO" (C-43, retirada); cualquier frase a nivel suite (C-27); "efecto relevante" de un W concreto (M-1); atribuir la ventaja a la invarianza (C-10: `invariant` pierde con D ≥ 50).

### 1.2 `T_wtl_cec`

**(a) Descripción.** Igual que 1.1 con CEC2014 (30 funciones por D, `[v3: count:problems:cec:10D]` = 30), D ∈ {10, 20, 30, 50, 100}. No se usó el protocolo oficial de CEC2014 (30 corridas, mismo presupuesto en todas las D; `methodological.md` §4).

**(b) Lectura.**
- D = 10: 114/155/31 `[v3: wtl-d:main:cec:10D]`; D = 20: 143/111/46; D = 30: 143/102/55; D = 50: 141/92/67; D = 100: 135/72/93.
- D = 100, E = 10: 2/14/14 `[v3: wtl:main:cec:100D:10x5000]`, A12 mediano 0.327 `[v3: a12:main:cec:100D:10x5000]`; E = 25: 5/14/11. Con E ≥ 200 y D = 100: 17/4/9 a 18/4/8 (`wtl:main:cec:100D:<perfil>`).
- D = 10 con E = 5000: 8/14/8, A12 mediano 0.408 `[v3: a12:main:cec:10D:5000x10]`; D = 20, 5000×10: 14/7/9.
- (N) Celdas con A12 mediano cerca de 0.5: `[v3: a12:main:cec:30D:10x5000]` = 0.539 y `a12:main:cec:50D:25x2000` = 0.549. Con W/T/L 10/17/3 y 12/11/7, los W de esas celdas no se leen como relevantes sin el id por prueba.

**(c) Interpretación.** Más pruebas ganadas que perdidas en las cinco D (C-24), con empates dominantes en D = 10 (155 de 300). Con D alto y E corto la combinación pierde (consistente con C-18, no probado). Énfasis 5 por celda; demonstrated para el conteo; sin W concreta.

**(d) Contraejemplos.** D = 100 con E ≤ 25 (2/14/14 y 5/14/11); E = 5000 en D = 10 y 20 (8/14/8 y 14/7/9); `T` no es paridad (`ceiling:main:cec:all` = 0 of 532). Ejemplos por función en 100D: pierden F11, F13, F14, F15 y otras con E = 10 (`[v3: outcome:main:CEC14_F11…_100D:10x5000]` etc.; lista completa por id). Técnico: ninguno conocido.

**(e) Respalda / NO respalda.** C-24 (demonstrated). NO respalda: significancia a nivel suite (C-27: solo 2 de 50 celdas).

### 1.3 `T_wtl_math`

**(a) Descripción.** Igual que 1.1 sobre funciones math sin desplazar (32 a 36 por D, `[v3: count:problems:math:10D]` = 36, `:120D` = 32), D ∈ {10, 20, 30, 50, 80, 120}. Incluye los grupos origen, fuera de origen, `unverified` y `noisy` (§0.6). El grupo no se ve en la tabla.

**(b) Lectura.**
- `math-all`, por D: 89/230/41 (D = 10), 107/159/94, 110/131/109, 95/100/155 (D = 50), 90/62/178 (D = 80), 83/44/193 (D = 120) (`[v3: wtl-d:main:math-all:<D>]`).
- Por grupo, D = 120: origen 8/26/146 `[v3: wtl-d:main:origin:120D]`; fuera de origen 40/3/47 `[v3: wtl-d:main:off-origin:120D]`. D = 50: origen 15/50/125 y fuera de origen 53/10/27. D = 20: fuera de origen 64/18/8.
- Con D = 10 muchas celdas son T: 33 de 36 en 10×5000 `[v3: wtl:main:math-all:10D:10x5000]` = 3/33/0.

**(c) Interpretación.** *W1 (sesgo al origen del término |C·L − x|).* El patrón (GWO gana donde el óptimo está en el origen; ILSMGWO gana fuera de él con D ≤ 50) es **consistente con W1**, pero esa comparación incluye a la propuesta y no es soporte independiente de W1 (`scientific.md` §5). El soporte por cita (R2, `kudela2022bias`) sigue PENDIENTE. Énfasis 5 solo para el conteo por grupo y por D; la lectura causal queda en 4 (suggested), con "es consistente con". Los resultados del grupo origen **no son evidencia de calidad** de ninguno (`methodological.md` §2.6).

**(d) Contraejemplos.** Aquí es ILSMGWO el que pierde: D ≥ 50 en `math-all` (C-25) y casi todo el grupo origen (C-05). Fuera de origen también pierde en D = 120 (40/3/47). Las T del grupo origen son en parte techo (228 de 443, `[v3: ceiling:main:origin:all]`, suma sobre D): ambos llegan a f*, así que perder "por poco" es perder por un desempate en el piso numérico. Técnico: ninguno; es un sesgo del benchmark combinado con un sesgo del operador de GWO.

**(e) Respalda / NO respalda.** C-25, C-05, C-06 (demonstrated, por D y grupo). C-02/C-07 siguen pending (necesitan P-03). NO respalda: que GWO sea "mejor" en math (es un artefacto de ubicación), ni que ILSMGWO sea invariante (la suite no mide equivarianza, `methodological.md` §2.6).

### 1.4 `T_wtl_eng`

**(a) Descripción.** W/T/L de ILSMGWO frente a GWO en 20 problemas de ingeniería de D fija (`[v3: count:problems:eng]` = 20; RobotGripper excluido por duplicar SCPP, `[v3: eng-duplicate]`). Una fila "propia". Rangos de factibilidad primero (Deb) sobre las 60 corridas; Holm por contraste × perfil. Es comparación del orden factibilidad-objetivo de la solución final, no del valor penalizado que se optimizó.

**(b) Lectura.** E = 10: 9/7/4 `[v3: wtl:main:eng:fixed:10x5000]`, A12 0.608 `[v3: a12:main:eng:fixed:10x5000]`; E = 5000: 3/5/12 `[v3: wtl:main:eng:fixed:5000x10]`, A12 0.161 `[v3: a12:main:eng:fixed:5000x10]`; suma de perfiles 70/67/63 `[v3: wtl-d:main:eng:fixed]`. Cinco problemas probados nunca son factibles (`[v3: count:eng-never-tested]` = 5): ahí solo se compara violación.

**(c) Interpretación.** Cambia de signo con el perfil: gana con E corto y pierde con E largo. No se atribuye a ninguna W (no hay mecanismo medido). Énfasis 5 acotado a "20 problemas, D fija, orden de factibilidad"; demonstrated. La cita de Deb está pending (`deb2000constraint`, P-24).

**(d) Contraejemplos.** E ≥ 1000 (7/5/8 a 3/5/12). Técnico posible: la búsqueda optimiza la función penalizada de enoppy y la evaluación ordena con factibilidad primero (`methodological.md` §2.3): los criterios no coinciden.

**(e) Respalda / NO respalda.** C-26. NO respalda: ninguna afirmación general sobre restricciones; n = 20 problemas y 5 de ellos sin punto factible.

### 1.5 `T_ablacion_shifted`

**(a) Descripción.** W/T/L por contraste de ablación (primer brazo − segundo) en desplazadas, **sumando las D y los perfiles de cada grupo**: cortos (E = 10, 25, 50), intermedios (E = 100, 200, 250, 500) y largos (E = 1000, 2000, 5000). Contrastes: `schedule_only` (noMem − GWO), `memory_total` (full − noMem), `adaptation` (full − noUpd), `cauchy` (noUpd − noMem), `schedule_mem` (full − lin), `schedule_nomem` (noMem − lin-noMem), `invariant` (lin-noMem − GWO). Pareo y familia de Holm como §0.8.

**(b) Lectura (resumen de conteo, agrega sobre D; no es prueba).** noMem − GWO: 134/58/6 (cortos), 248/5/11 (intermedios), 74/35/89 (largos). full − noMem: 8/65/125, 12/136/116, 118/51/29. noUpd − noMem: 7/56/135, 6/85/173, 82/64/52. full − lin: 130/57/11, 108/155/1, 38/160/0. lin-noMem − GWO: 58/43/97, 142/53/69, 31/43/124. (Sin ids; M-2.) **Lectura por D**, con ids: `schedule_nomem` = 27/82/1 en 10D, 62/48/0 en 20D, 95/13/2 en 120D; `invariant` = 78/20/12 en 10D, 0/27/83 en 80D, 0/2/108 en 120D; `adaptation` = 89/13/8 en 120D; `cauchy` = 24/8/78 en 120D; `schedule_mem` = 74/34/2 en 80D (`[v3: wtl-d:<contraste>:shifted:<D>]`).

**(c) Interpretación.** *H2 (planificación).* `schedule_nomem` casi no pierde (6 derrotas en todo el conteo por grupos) y gana en los tres grupos. Es el componente con efecto más consistente. *H3 (memoria).* El signo de `memory_total` depende del grupo: pierde con cortos e intermedios (125 y 116 derrotas) y gana con largos (118 victorias). `adaptation` siempre gana más de lo que pierde; `cauchy` (ruido sin aprendizaje) pierde con cortos e intermedios: el aprendizaje de M_f compensa el ruido Cauchy (C-21, suggested). `invariant` (solo la distancia) pierde con largos (124 derrotas) y con D alto. Énfasis 5 por D para los ids citados; 4 para la lectura causal. W2 y W3 se declaran como H2 y H3 hasta que se verifiquen R8–R10 y R5–R7 (P-19, P-21).

**(d) Contraejemplos.** En `memory_total` los grupos cortos e intermedios: ILSMGWO es peor que su variante sin memoria; `schedule_only` con largos pierde 89 de 198; `invariant` pierde en 124 de 198 con largos. La suma por grupo mezcla D bajo (donde `memory_total` es casi todo empate) y D alto; por eso hay que releerla por D. Técnico: ninguno; es la limitación del agregado (M-2).

**(e) Respalda / NO respalda.** C-11, C-12, C-18, C-19, C-20 (demonstrated, por D) y C-10, C-17, C-47. NO respalda: "cada componente contribuye" como frase global (la memoria y la distancia aisladas no lo hacen); tampoco C-22 como demonstrated (no hay prueba de interacción, P-10).

### 1.6 `T_ablacion_cec`

**(a) Descripción.** Igual que 1.5 para CEC2014 (30 funciones por D).

**(b) Lectura (resumen de conteo; agrega sobre D).** noMem − GWO: 161/264/25, 323/235/42, 93/160/197. full − noMem: 50/296/104, 101/350/149, 222/182/46. full − lin: 130/313/7, 119/477/4, 79/370/1. noMem − lin-noMem: 208/239/3, 288/303/9, 160/290/0. lin-noMem − GWO: 61/281/108, 137/358/105, 36/171/243. Por D con ids: `schedule_nomem` 220/74/6 en 100D, `schedule_mem` 141/154/5 en 100D, `adaptation` 157/129/14 en 100D, `invariant` 47/178/75 en 30D y 5/108/187 en 100D (`[v3: wtl-d:…:cec:<D>]`).

**(c) Interpretación.** Mismo patrón que desplazadas, con más empates. Con largos, `schedule_only` pierde en 197 de 450 (D alto); `memory_total` gana 222 contra 46. Énfasis 5 por D, 4 para la lectura mecánica.

**(d) Contraejemplos.** `schedule_only` con largos; `invariant` con D ≥ 30 (47/178/75 en 30D, 5/108/187 en 100D). Empates dominantes: sin techo (`ceiling:main:cec:all` = 0 of 532), son no-detección.

**(e) Respalda / NO respalda.** C-10, C-11, C-12, C-20, C-47 (demonstrated, por D). NO respalda: significancia entre contrastes (no hay corrección entre los 8; `methodological.md` §3).

### 1.7 `T_ablacion_math`

**(a) Descripción.** Igual que 1.5 sobre math (incluye `unverified` y `noisy`, §0.6).

**(b) Lectura (agrega sobre D y sobre grupos de ubicación del óptimo).** noMem − GWO: 137/285/199, 248/318/262, 115/154/352. full − noMem: 134/362/125, 110/509/209, 334/239/48. full − lin: 282/316/23, 206/601/21, 60/561/0. noMem − lin-noMem: 350/245/26, 459/332/37, 231/362/28. lin-noMem − GWO: 55/244/322, 199/251/378, 113/121/387. Por D con ids: `wtl-d:schedule_nomem:math-all:10D` y los de C-11 (D ≥ 30); `wtl-d:schedule_mem:math-all:10D` = 5/350/5.

**(c) Interpretación.** `invariant` y `schedule_only` pierden más de lo que ganan con largos (387 y 352 derrotas): en math con óptimo en el origen la propuesta no tiene la ventaja que mueve a GWO; es lo esperado por C-05. La planificación sí mejora a la variante sin memoria (C-11). Énfasis 4 por la mezcla de grupos; 5 solo si se re-lee por grupo (`wtl-d:<contraste>:origin:<D>` y `:off-origin:<D>`).

**(d) Contraejemplos.** Todo `invariant` y `schedule_only` con largos. Técnico: el grupo origen domina.

**(e) Respalda / NO respalda.** C-11 (math con D ≥ 30), C-12, C-05, C-25. NO respalda: una lectura por mecanismo en math sin separar el grupo (la mezcla es el problema).

### 1.8 `T_ablacion_eng`

**(a) Descripción.** Igual que 1.5 sobre los 20 problemas de ingeniería (D fija; no hay agregado sobre D en sentido estricto).

**(b) Lectura.** noMem − GWO: 26/26/8, 33/24/23, 10/10/40; full − noMem: 1/47/12, 2/64/14, 19/37/4; full − noUpd: 3/50/7, 8/66/6, 19/38/3; lin-noMem − GWO: 22/25/13, 28/28/24, 7/11/42. Sin ids por grupo (M-2); los totales por suite están en `[v3: wtl-sum:<contraste>:eng:all]`.

**(c) Interpretación.** Con largos la memoria gana 19 contra 4 y `schedule_only` e `invariant` pierden 40 y 42 (de 60). El mismo patrón por horizonte que en las otras suites, pero con 20 problemas y mayoría de empates. Énfasis 3; sin W atribuible.

**(d) Contraejemplos.** `noMem − GWO` con largos (10/10/40). Técnico: criterio de búsqueda frente a criterio de evaluación (§1.4).

**(e) Respalda / NO respalda.** Contexto de C-26 y C-47; NO respalda ningún claim de mecanismo.

### 1.9 `T_suite_nivel_shifted`

**(a) Descripción.** P3 (post hoc, congelado): Wilcoxon de rangos con signo sobre las medianas por problema (unidad = problema), ILSMGWO frente a GWO, por celda D × perfil. Cada celda muestra "k/m/e" (problemas con mediana menor para ILSMGWO / para GWO / igual) y entre paréntesis el p ajustado por Holm sobre las 60 celdas de la suite. n = 11 (`[can: sl-nmin:shifted]`).

**(b) Lectura.** `[can: sl-sig:shifted]` = 0 de `[can: sl-cells:shifted]` = 60. Piso: `[can: sl-floor:shifted]` = 0.0586, porque 2/2^11 × 60 > 0.05. Con 11/0/0 el p ajustado vale 0.059: `[can: sl:shifted:10D:200x250]` = 11/0/0, `[can: sl-p:shifted:10D:200x250]` = 0.0586. Sentido contrario también sin significancia: `[can: sl:shifted:120D:50x1000]` = 0/11/0 con p = 0.0586 (GWO con la mediana menor en los 11). En D = 120 con E ≤ 50: `sl:shifted:120D:10x5000` = 2/9/0 y `:25x2000` = 1/10/0 (GWO menor en 9 y 10 de 11).

**(c) Interpretación.** Es una limitación de potencia (amenaza a la validez), no un resultado sobre el algoritmo (C-29). Un no significativo aquí no es evidencia de equivalencia ni de ausencia de efecto. Énfasis 5 para el piso (demonstrated); 0 para cualquier lectura de superioridad o de equivalencia.

**(d) Contraejemplos.** Los mismos de 1.1: D ≥ 50 con E ≤ 50. El caso 0/11/0 en 120D, E = 50 prueba que el piso es simétrico.

**(e) Respalda / NO respalda.** Respalda C-29 y la parte desplazadas de C-27. NO respalda: que la ventaja de C-23 "no exista" ni que "exista" a nivel suite.

### 1.10 `T_suite_nivel_cec`

**(a) Descripción.** Igual que 1.9 con CEC; n = 30 problemas (`[can: sl-nmin:cec]`), Holm sobre 50 celdas. Piso 9.31e-8 `[can: sl-floor:cec]`: no limita.

**(b) Lectura.** `[can: sl-sig:cec]` = 2 de 50; ambas favorecen a ILSMGWO (`[can: sl-sig-ilsm:cec]` = 2; `[can: sl-sig-gwo:cec]` = 0). Son 10D, 10×5000: 24/6/0, p = 0.000912 (`[can: sl:cec:10D:10x5000]`, `[can: sl-p:cec:10D:10x5000]`); y 10D, 200×250: 22/8/0, p = 0.0225 (`sl:cec:10D:200x250`, `sl-p:cec:10D:200x250`). Con D = 100 y E = 10: 7/23/0 (p = 0.17, no significativo; GWO menor en 23 de 30, `[can: sl:cec:100D:10x5000]`).

**(c) Interpretación.** La ventaja por prueba (C-24) no se sostiene en 48 de 50 celdas tras Holm sobre las celdas. Énfasis 5 para el recuento (C-27); C-28 queda en 4 (suggested) porque falta el tamaño de efecto a nivel problema (P-11).

**(d) Contraejemplos.** D = 100, E = 10 y E = 25 (11/19/0): GWO con la mediana menor en 23 y 19 de 30, aunque sin significancia.

**(e) Respalda / NO respalda.** C-27, C-28. NO respalda "ILSMGWO mejora a GWO en CEC" sin alcance.

### 1.11 `T_suite_nivel_math`

**(a) Descripción.** Igual que 1.9 con math (32 a 36 problemas por D, `[can: sl-nmin:math]` = 32; Holm sobre 60 celdas). Mezcla grupos (§0.6) y usa el `Final` crudo sin el ajuste a f* (§0.6, `methodological.md` §2.7).

**(b) Lectura.** `[can: sl-sig:math]` = 0 de `[can: sl-cells:math]` = 60. Ejemplo más cercano: D = 10, E = 25: 24/7/5, p = 0.064 (`[can: sl:math:10D:25x2000]`, `[can: sl-p:math:10D:25x2000]`). En D = 120, E ≥ 50 ILSMGWO tiene la mediana menor en 9 o 10 de 32 (`sl:math:120D:50x1000` = 9/22/1).

**(c) Interpretación.** Sin diferencias detectables tras la corrección, pero la tabla mezcla origen y fuera de origen con efectos de signo opuesto (`wtl-d:main:origin:120D` frente a `off-origin:120D`). Énfasis 5 solo para el recuento; no se interpreta como equivalencia (P3 por grupo no se calculó).

**(d) Contraejemplos.** El grupo origen (GWO con la mediana menor), oculto en el promedio de grupos.

**(e) Respalda / NO respalda.** C-27 (parte math). NO respalda: "GWO y ILSMGWO son equivalentes en math".

### 1.12 `T_friedman_shifted`

**(a) Descripción.** P2 (post hoc, congelado): Friedman e Iman-Davenport sobre las medianas por problema de GWO y cinco variantes (ILSM-full ≡ ILSMGWO, noUpd, noMem, lin, lin-noMem), por celda D × perfil, n = 11. Se muestran rangos medios (menor es mejor) y el p de Iman-Davenport; 3 de 10 perfiles (10×5000, 200×250, 5000×10). `[can: fr-id-sig:shifted]` = 60 de `[can: fr-cells:shifted]` = 60.

**(b) Lectura.** Recuento por suite: `[can: fr-first:shifted:ILSM-noMem]` = 43 y `[can: fr-first:shifted:ILSMGWO]` = 14 celdas con el mejor rango de 60. Perfil 10×5000: noMem primero en las 6 D (1.27 a 1.91, `[can: fr-rank:shifted:20D:10x5000:ILSM-noMem]` = 1.27) y ILSMGWO 2.36 a 3.18; GWO es el peor en D = 10 (5.91, `[can: fr-rank:shifted:10D:10x5000:GWO]`) y segundo mejor en D ≥ 50 (2.18, 2.27, 2.09; `fr-rank:shifted:<D>:10x5000:GWO`), por delante de ILSMGWO (3.18). Perfil 200×250: noMem 1.18 a 1.95 en todas las D. Perfil 5000×10: ILSMGWO 1.36 a 1.91, noMem 4.64 a 5.27 y lin-noMem 5.45 a 5.73; en D = 10 ILSMGWO e ILSM-lin empatan (1.91 y 1.91) y en D = 20 ILSM-lin es primero (1.73 contra 1.82, `[can: fr-rank:shifted:20D:5000x10:ILSM-lin]`).

**(c) Interpretación.** La combinación completa no es la mejor de su propia ablación por rango medio en desplazadas (43 contra 14). Con E corto e intermedio la variante sin memoria es la mejor; con E = 5000 la memoria es necesaria (noMem cae al final de la lista; consistente con `schedule_only` = 0/0/11). Es la evidencia más directa de C5 como contribución. Énfasis 5 para el recuento y 4 para "ILSMGWO es primero con horizontes largos" (C-31 no tiene ids por perfil y no se cumple en todas las celdas: pending).

**(d) Contraejemplos.** Para ILSMGWO: E = 10 con D ≥ 50, donde GWO (2.09 a 2.27) le gana en rango. Para la tesis "memoria solo con E largo": D = 20 con E = 5000, donde ILSM-lin (sin planificación) queda por delante. Técnico: el rango es relativo al conjunto de 6 algoritmos; cambiar las variantes cambia los rangos.

**(e) Respalda / NO respalda.** C-30 (demonstrated), parcialmente C-31 (pending) y C-33 (pending). NO respalda: que la memoria "no tenga efecto" o que ILSMGWO y noMem sean equivalentes.

### 1.13 `T_friedman_cec`

**(a) Descripción.** Igual que 1.12 con CEC, n = 30. `[can: fr-id-sig:cec]` = 49 de `[can: fr-cells:cec]` = 50.

**(b) Lectura.** `[can: fr-first:cec:ILSM-noMem]` = 31 y `[can: fr-first:cec:ILSMGWO]` = 19 de 50. 10×5000: noMem primero en D = 10 a 100 salvo D = 30, donde ILSMGWO (2.67) supera a noMem (2.73); en D = 100 GWO (2.23) queda casi igual a noMem (2.07). 200×250: ILSMGWO primero en D = 100 (2.33 contra noMem 2.57). 5000×10: ILSMGWO primero en las cinco D (por ejemplo 2.22 frente a 2.30 de GWO en D = 10, y 2.07 frente a 2.23 de ILSM-lin en D = 20). Rangos de noMem en 5000×10: 4.63 a 4.93.

**(c) Interpretación.** Mismo patrón que 1.12 con rangos más próximos. Énfasis 5 para el recuento; 4 para la lectura por horizonte (C-31 sigue pending).

**(d) Contraejemplos.** 10×5000, D = 100: GWO (2.23) casi iguala al mejor rango; es el único bloque en el que la planificación sin memoria no gana sola. Técnico: ninguno.

**(e) Respalda / NO respalda.** C-30. NO respalda "ILSMGWO es primero con horizontes largos" mientras no existan los ids por perfil.

### 1.14 `T_friedman_math`

**(a) Descripción.** Igual que 1.12 con math; n = 32 a 36. `[can: fr-id-sig:math]` = 60 de 60. Mezcla grupos (§0.6).

**(b) Lectura.** `[can: fr-first:math:ILSM-noMem]` = 26, `[can: fr-first:math:ILSMGWO]` = 19, `[can: fr-first:math:GWO]` = 13 de 60. 10×5000, D = 120: ILSMGWO primero (2.30) y noMem último (4.30, `[can: fr-rank:math:120D:10x5000:ILSM-noMem]`). 5000×10: GWO primero solo en D = 120 (2.22 contra 2.34 de ILSMGWO); en D = 10 y D = 80 ILSMGWO y GWO casi empatan (2.50 y 2.51; 2.26 y 2.29, ILSMGWO delante); ILSMGWO primero en D = 20 a 50. 200×250: noMem primero salvo D = 80 y D = 120, donde GWO es primero (2.70 y 2.61).

**(c) Interpretación.** GWO es primero en 13 de 60 celdas de math, y en 0 de las otras suites (`[can: fr-first:shifted:GWO]` = 0; `[can: fr-first:cec:GWO]` = 0): consistente con W1 y con el grupo origen. Énfasis 5 para el recuento; 4 para la lectura mecánica.

**(d) Contraejemplos.** El patrón "noMem primero con E corto" falla con D alto en math (10×5000, D = 120: noMem es el último). Técnico: la mezcla de grupos.

**(e) Respalda / NO respalda.** C-30 (math). NO respalda lecturas por grupo.

### 1.15 `T_auc_shifted`

**(a) Descripción.** AUC de la ECDF (P1, post hoc): área bajo la fracción resuelta de (problema, corrida, objetivo) frente al NFE (escala log), 51 objetivos log-espaciados de 1e2 a 1e-8 sobre el error f − f*; ILSMGWO, ILSM-noMem y GWO en los perfiles 10×5000, 200×250 y 5000×10, por D. Descriptiva, sin prueba; diferencia < 0.02 = empate práctico. 60 bloques (`[can: auc-blocks:shifted]`). Un punto por época más el inicial.

**(b) Lectura.**
- 200×250: ILSMGWO 0.324 contra GWO 0.141 en D = 10 (`[can: auc:shifted:10D:200x250:ILSMGWO]`, `[can: auc:shifted:10D:200x250:GWO]`, diferencia 0.183, `[can: auc-diff:shifted:10D:200x250]`); en D = 120 la diferencia es 0.003 (`auc-diff:shifted:120D:200x250`).
- 5000×10: ILSMGWO 0.276 contra GWO 0.123 en D = 10 (`auc-diff:shifted:10D:5000x10` = 0.153); en D = 120 la diferencia es −0.001.
- Todas las diferencias mayores de 0.02 ocurren con D ≤ 50. El máximo con D = 80 es 0.016 (`[can: auc-diff:shifted:80D:1000x50]`) y con D = 120 es 0.007 (`[can: auc-diff:shifted:120D:1000x50]`). Resumen de conteo: ILSMGWO mayor en 33 de 60 bloques, GWO en 0 (`[can: auc-count:shifted:all:ilsm]` = 33; `…:gwo` = 0; suma sobre D).
- ILSM-noMem iguala o supera a ILSMGWO en 200×250: 0.241 contra 0.215 en D = 20 (`[can: auc:shifted:20D:200x250:ILSM-noMem]`, `…:ILSMGWO`) y 0.110 contra 0.086 en D = 50.
- 5000×10: ILSM-noMem 0.115 y GWO 0.123 en D = 10: la variante sin memoria queda por debajo de GWO.

**(c) Interpretación.** Con E intermedio e E = 5000 y D ≤ 50, ILSMGWO resuelve más (objetivo, corrida) por unidad de presupuesto que GWO. Esa ventaja desaparece con D alto, lo mismo que en la tabla por prueba. La relación con E = 5000: sin memoria la curva queda plana (ver 2.10). Énfasis 4 (suggested; descriptivo por plan).

**(d) Contraejemplos.** 10×5000 y E corto: ILSMGWO ≈ GWO (`[can: auc-count:shifted:10x5000:tie]` = 5 de 6 bloques). D ≥ 80: empate práctico en todos los perfiles. El techo de la ECDF en desplazadas, 0.57 como máximo en la figura, indica que la mayoría de los objetivos 1e-8 no se alcanza. Técnico: perfiles de pocas épocas dan ECDF gruesos (declarado).

**(e) Respalda / NO respalda.** Respalda una versión corregida de C-34: "ILSMGWO supera a GWO en más de 0.02 de AUC con D ≤ 50 (33 de 60 bloques)". **El C-34 vigente ("en bloques de todos los D") es falso** con estos ids. NO respalda: inferencia estadística (es descriptivo); equivalencia en D ≥ 80.

### 1.16 `T_auc_cec`

**(a) Descripción.** Igual que 1.15 con CEC2014 (50 bloques, `[can: auc-blocks:cec]` = 50; antes faltaban 10). f* = 100·k.

**(b) Lectura.** Todos los valores están entre 0.012 y 0.055 (`[can: auc:cec:100D:1000x50:ILSM-noMem]` = 0.015; `[can: auc:cec:10D:1000x50:ILSM-noMem]` = 0.054). La diferencia ILSMGWO − GWO no pasa de 0.019 (`[can: auc-diff:cec:20D:1000x50]`), y `[can: auc-count:cec:all:tie]` = 50, `…:ilsm` = 0, `…:gwo` = 0. En el perfil 200×250 con D = 10: 0.053 contra 0.044.

**(c) Interpretación.** **Todos los bloques empatan.** La razón es un efecto de suelo del análisis congelado: los objetivos van de 1e2 a 1e-8 y en CEC2014 el error casi nunca baja de 1e2, así que casi nunca se cruza ningún objetivo. Es una limitación del análisis congelado (no se cambian los objetivos), no un resultado a favor ni en contra de ILSMGWO. En particular **no contradice** los W/T/L de 1.2 ni el nivel suite. Énfasis 4; va a las amenazas a la validez. La afirmación "casi nunca baja de 1e2" no tiene id (M-9); lo que sí está respaldado son los valores de AUC.

**(d) Contraejemplos.** No aplica: no hay separación que explicar. Técnico: sí, es un artefacto de los objetivos congelados.

**(e) Respalda / NO respalda.** C-35 (como limitación). NO respalda: ninguna afirmación de superioridad, de paridad o de coste en CEC con la AUC.

### 1.17 `T_auc_math`

**(a) Descripción.** Igual que 1.15 con math, excluyendo `unverified` (41 funciones) y `noisy`; f* = 0 para Sphere, Rastrigin y Rosenbrock (E1). 60 bloques (`[can: auc-blocks:math]`).

**(b) Lectura.** 5000×10: GWO supera a ILSMGWO desde D = 50 (0.280 contra 0.205; `[can: auc-diff:math:50D:5000x10]` = −0.075), y D = 120 (0.221 contra 0.143; `[can: auc-diff:math:120D:5000x10]` = −0.078); D = 10: 0.448 contra 0.441 (`auc-diff:math:10D:5000x10` = −0.007, empate). 10×5000: ILSMGWO es mayor por 0.006 a 0.013, es decir, empate. 200×250 con D = 20: ILSMGWO 0.359 contra GWO 0.315 (`auc-diff:math:20D:200x250` = 0.044). Resumen de conteo: ILSMGWO 20, GWO 14 y empate 26 de 60 bloques (`[can: auc-count:math:all:ilsm]`, `…:gwo`, `…:tie`; suma sobre D); `[can: auc-count:math:5000x10:gwo]` = 4 y `…:ilsm` = 0.

**(c) Interpretación.** En math la ventaja de ILSMGWO en el tiempo se concentra en E intermedio y D ≤ 30; con E = 5000 y D ≥ 50 GWO resuelve más. Es consistente con W1 y con que ILSM-noMem queda plano (0.111 en D = 50, 5000×10). Énfasis 4 (suggested). Los empates incluyen el techo (ambos llegan a f*).

**(d) Contraejemplos.** 5000×10, D ≥ 30 (−0.038, −0.075, −0.073, −0.078).

**(e) Respalda / NO respalda.** C-36 (suggested). NO respalda: inferencia; lectura por grupo (la AUC no se separó por ubicación del óptimo).

### 1.18 `T_e2`

**(a) Descripción.** E2 (post hoc, congelado antes de calcular): tabla cruzada del resultado de ILSMGWO frente a GWO en la misma función sin desplazar (filas, de `math`) y desplazada (columnas). Funciones: Ackley01, Alpine01, ChungReynolds, Csendes, DixonPrice, Griewank, Salomon, Zacharov. Unidad: la celda función × D × perfil; total 480 (`[can: e2:cells]` = 480, `[can: e2:functions]` = 8). Usa resultados ya calculados; no hay prueba nueva. Descriptiva.

**(b) Lectura.** Sin desplazar: 53/97/330 (`[can: e2:wtl:math]`), A12 medio 0.222 (`[can: e2:a12:math]`). Desplazada: 309/67/104 (`[can: e2:wtl:shifted]`), A12 medio 0.704 (`[can: e2:a12:shifted]`). Cambio: 310 celdas mejoran para ILSMGWO al desplazar (`[can: e2:mejora]`), 164 no cambian (`[can: e2:igual]`), 6 empeoran (`[can: e2:empeora]`). Celdas L → W: 178 (`[can: e2:L-to-W]`). Las 104 celdas L→L, 48 L→T, 84 T→W, 13 T→T, 6 W→T y 47 W→W de la tabla cruzada no tienen id propio (M-4).

**(c) Interpretación.** *W1.* La misma función invierte el signo del resultado al alejar el óptimo del origen (de 330 derrotas a 309 victorias). Es la comparación más cercana a un soporte empírico de W1 que sí controla la función, pero sigue siendo una comparación con la propuesta (no es soporte independiente) y hay un límite: el desplazamiento mueve el óptimo respecto del origen y del centro de la caja a la vez, así que no se separa sesgo al origen de sesgo al centro. Énfasis 4 (suggested), post hoc, descriptiva. Las 480 celdas no son independientes (ocho funciones repetidas en 6 D × 10 perfiles) y la tabla agrega sobre D (M-4).

**(d) Contraejemplos.** 104 celdas L→L (ILSMGWO pierde igual desplazada o no); 6 W→T; las 47 W→W. Técnico: aún no sabemos en qué D se concentran las 104 L→L.

**(e) Respalda / NO respalda.** Un nuevo claim (propuesto abajo, C-48). NO respalda: que la invarianza explique la ganancia (la suite no mide equivarianza; C-07/C-08 siguen pending), ni causalidad (no hay traza de trayectorias trasladadas, P-03).

---

## 2. Figuras

### 2.1 `fig_schedule`

**(a) Descripción.** Parámetro de control a (adimensional) frente a la iteración normalizada t/T, para ILSMGWO con T = 9, 99, 999 y 4999 (E = 10, 100, 1000, 5000) y para GWO lineal (línea punteada). Línea horizontal en a = 1. Es determinista (no depende del problema ni de D); no hay instancias ni presupuesto: solo el horizonte T = E − 1.

**(b) Lectura.** El tiempo con a > 1 es 67 % con E = 10 y 92 % con E = 5000 (`[can: sched-a-gt1-pct:10]` = 67; `[can: sched-a-gt1-pct:5000]` = 92; la lineal es 50 % por construcción, analítica). Valor inicial: 1.564 con E = 10 y 1.995 con E = 5000 (`[can: sched-a-first:10]`, `[can: sched-a-first:5000]`). En el último 20 % de las épocas la media de a es 1.030 con E = 5000 y 0.228 con E = 10 (`[v3: trace:ILSM-full:5000x10:4:a]`, `[v3: trace:ILSM-full:10x5000:4:a]`); con la lineal es 0.192 (`[v3: trace:ILSM-lin:5000x10:4:a]`). La curva de E = 10 empieza por debajo de 2 y sube (en t = 1 vale 1.564 y llega a 1.6 hacia t/T ≈ 0.2).

**(c) Interpretación.** *H2.* La fase de paso amplio depende del horizonte con ILSMGWO y no con la lineal (sin dependencia de T). Con E largo, a permanece cerca de 2 casi toda la corrida y cae al final; en la gráfica, a ≈ 1.18 al 90 % con E = 5000 (C-14; falta id). Es un hecho de forma, no un resultado de desempeño. W2 se declara como H2 hasta verificar R8–R10. Énfasis 5 para las cifras (demonstrated, cálculo determinista). La lectura "la ganancia viene de prolongar a > 1" es suggested (C-16), sin traza de diversidad (P-06).

**(d) Contraejemplos.** Con E = 5000 y planificación sola, `schedule_only` pierde todas las pruebas de desplazadas (`wtl:schedule_only:shifted:<D>:5000x10` = 0/0/11 en los seis D), es decir, la forma de a no basta con E largo. Técnico: ninguno; la figura es la fórmula.

**(e) Respalda / NO respalda.** C-13, C-15 (demonstrated); C-16 (suggested); C-14 (pending, id). NO respalda: que la planificación sea "óptima", "nueva" (C-45 retirada) ni que explique la ganancia.

### 2.2 `fig_convergence_ilsm`

**(a) Descripción.** Error mediano f − f* (escala log) frente a NFE para ILSMGWO (azul continuo) y GWO (naranja discontinuo), con D = 30, 8 paneles: dos perfiles (100×500 arriba, 1000×50 abajo) y cuatro funciones: Ackley01 desplazada, Rastrigin desplazada, CEC2014 F1 y CEC2014 F10. Un punto por época. **Sin banda IQR** (P-S1): solo la mediana. El criterio de elección de las funciones no está declarado.

**(b) Lectura (errores finales medianos `[v3: err:<alg>:<función>:<perfil>]`; resultado de la prueba `[v3: outcome:main:<función>:<perfil>]`).**
- F1, 100×500: ILSMGWO 6.39e6 contra GWO 2.90e7, W; F1, 1000×50: 7.84e5 contra 2.75e7, W.
- Ackley01, 100×500: 2.013 contra 2.035, T; 1000×50: 5.75 contra 4.51, T (GWO termina por debajo).
- Rastrigin, 100×500: 59.7 contra 63.0, T; 1000×50: 97.0 contra 69.6, L.
- F10, 100×500: 6020 contra 2504, L; 1000×50: 2076 contra 1886, T.
- En 1000×50 ILSMGWO baja más rápido al principio y se estanca (Ackley01 y Rastrigin hacia 6,000 a 7,000 NFE), mientras GWO desciende al final y cruza hacia 43,000 NFE (aprox.; lectura de la figura).

**(c) Interpretación.** Es una figura ilustrativa (énfasis 3, estado suggested): muestra una forma de curva (ventaja temprana de ILSMGWO y descenso tardío de GWO, cuyo a lineal llega a 0 en la última actualización con T = E − 1). El estancamiento de ILSMGWO es una **hipótesis** mecánica sin evidencia: la escala del movimiento es proporcional a |L − x|, y esa distancia se contrae cuando la población converge hacia los líderes; sería la contrapartida de la invarianza. No hay traza de diversidad (P-06): no se afirma. Hallazgo útil: de ocho paneles, ILSMGWO gana 2, pierde 2 y empata 4; la figura no está seleccionada a favor.

**(d) Contraejemplos.** F10 (100×500) y Rastrigin (1000×50): GWO gana. En las demás, a 1000×50 GWO termina con menor error mediano aun siendo T. Técnico: no (las curvas son medianas de las 30 corridas pareadas); sí falta dispersión.

**(e) Respalda / NO respalda.** Nada demonstrated. Es una figura de apoyo para C-23/C-24 en zona C y para introducir el contraejemplo. NO respalda: "converge más rápido" como claim (no hay prueba ni IQR), ni la causa del estancamiento.

### 2.3 `fig_wtl_heatmap`

**(a) Descripción.** Cuatro mapas de calor (desplazadas, CEC2014, math sin desplazar, ingeniería) de (W − L)/(W + T + L) para ILSMGWO frente a GWO, en D × perfil; azul = mejor ILSMGWO, naranja = mejor GWO; cada celda lleva su W/T/L. Mismos datos que 1.1 a 1.4. En ingeniería una sola fila (D propia).

**(b) Lectura.** Desplazadas: azul intenso en D = 10 y 20 con E de 25 a 500; naranja en E = 10 y 25 con D = 50 a 120 (por ejemplo 1/2/8, 2/1/8, 1/1/9, 0/2/9) y celdas claras en E = 5000 (7/0/4). CEC: azul en todo salvo 100D con E = 10 y 25 (2/14/14 y 5/14/11). Math: azul claro en D = 10 y naranja creciente en D ≥ 50 (por ejemplo 7/4/21 en 120D, 50×1000; 8/3/21 en 100×500). Ingeniería: azul con E corto y naranja con 5000×10 (3/5/12). Ids: `[v3: wtl:main:<suite>:<D>:<perfil>]`.

**(c) Interpretación.** Resumen visual por celda, no es prueba. El color suma W − L y puede ocultar el tamaño de la familia (11, 30, 32 a 36 y 20 problemas). Énfasis 5 para cada número impreso; ninguna lectura agregada.

**(d) Contraejemplos.** Cuadrante inferior izquierdo de desplazadas (E ≤ 50, D ≥ 50), toda la parte D ≥ 50 de math y 5000×10 en ingeniería.

**(e) Respalda / NO respalda.** C-23, C-24, C-25, C-26 y la parte W/T/L de C-05. NO respalda: significancia por suite (C-27); la mediana de A12 de celda no se ve y no hay marca de W con efecto despreciable (M-1).

### 2.4 `fig_ablation`

**(a) Descripción.** Barras horizontales por suite (desplazadas, CEC, math, ingeniería) y contraste (ocho filas): fracción de pruebas con W (azul, a la derecha) y L (naranja, a la izquierda) respecto del total de pruebas de la suite. **Suma sobre todos los D y todos los perfiles** (ids `wtl-sum:<contraste>:<suite>:all`). T no se dibuja.

**(b) Lectura (resumen de conteo, no es prueba).** Desplazadas: ILSMGWO frente a GWO 0.65 W y 0.21 L (`[v3: wtl-sum:main:shifted:all]` = 431/90/139); noMem frente a GWO 0.69 y 0.16 (`wtl-sum:schedule_only:shifted:all` = 456/98/106); full frente a noMem 0.21 y 0.41 (`wtl-sum:memory_total:shifted:all` = 138/252/270); full frente a noUpd 0.56 y 0.04 (371/260/29); noUpd frente a noMem 0.14 y 0.55 (95/205/360); full frente a lin 0.42 y 0.02 (276/372/12); noMem frente a lin-noMem 0.68 y 0.01 (447/207/6); lin-noMem frente a GWO 0.35 y 0.44 (231/139/290). CEC: ILSMGWO 0.45 y 0.19 (676/532/292); math: 0.28 y 0.37 (574/726/770); ingeniería 0.35 y 0.32 (70/67/63).

**(c) Interpretación.** El panorama global del reencuadre: la planificación aporta y casi no cuesta (0.68 W y 0.01 L sin memoria; 0.42 y 0.02 con memoria); la memoria completa pierde más pruebas de las que gana frente a ILSM-noMem en desplazadas (0.21 y 0.41), y lo que se pierde con ruido se recupera con aprendizaje (`cauchy` 0.14/0.55 y `adaptation` 0.56/0.04). Pero **suma sobre D y sobre horizontes de signo opuesto**: el 0.21/0.41 de `memory_total` mezcla E = 5000 (donde gana) con E corto (donde pierde). No se usa como prueba. Énfasis 3 (visual); la lectura por D está en 1.5 a 1.7.

**(d) Contraejemplos.** El mismo `memory_total`: el promedio oculta que con E = 5000 gana 8 a 10 de 11 (`wtl:memory_total:shifted:<D>:5000x10`) y que con E = 50 pierde 10 de 11 en 50D (`[v3: wtl:memory_total:shifted:50D:50x1000]` = 0/1/10). `invariant` (0.35/0.44) tampoco es homogéneo (mejora en D = 10, pierde en D ≥ 80).

**(e) Respalda / NO respalda.** Visual de C-10, C-11, C-12, C-19, C-20. NO respalda ninguna afirmación por D ni por horizonte (por eso C-17, C-18 y C-47 citan ids por celda). La figura debe rehacerse por D y por horizonte (M-2, M-3) antes de ser figura principal de C5.

### 2.5 `fig_memory`

**(a) Descripción.** Factor de memoria medio M_f (adimensional) frente a la porción de la corrida (cinco fases de 20 %), por perfil (10 líneas), para ILSM-full (izquierda) e ILSM-lin (derecha). Promedia sobre problemas, corridas y épocas de **todas las suites y todos los D** (`trace_summary.md`).

**(b) Lectura.** ILSM-full: M_f sube de 0.511 a 0.629 con 10×5000 y de 0.592 a 0.614 con 5000×10 entre la primera y la última fase (`[v3: trace:ILSM-full:10x5000:0:Mf_mean]` y `…:4:Mf_mean`; `trace:ILSM-full:5000x10:0:Mf_mean` y `…:4:…`). ILSM-lin llega a 0.646 y 0.700 en la última fase (`trace:ILSM-lin:10x5000:4:Mf_mean`, `trace:ILSM-lin:5000x10:4:Mf_mean`). Con ILSM-noUpd es 0.500 constante (no hay actualización; `trace:ILSM-noUpd:<perfil>:<fase>:Mf_mean`). Por suite (todas las fases, últimas): 0.664 (CEC), 0.669 (math) y 0.659 (desplazadas) en la fase 4 (`[v3: trace-suite:ILSM-full:cec:4:Mf_mean]`, `…:math:4:…`, `…:shifted:4:…`).

**(c) Interpretación.** *H3.* M_f se aleja de 0.5 y crece hacia el final de la corrida: la memoria aprende (consistente con `adaptation`, C-20). Con la lineal M_f crece más (0.81 con 200×250). Énfasis 4 como mucho: es una traza promediada sobre D y suites. Solo apoya un claim suggested (C-21); el id por suite × D × perfil falta (P-09). Los valores por suite × perfil sí existen (`trace-suite-p:ILSM-full:<suite>:<perfil>:<fase>:Mf_mean`).

**(d) Contraejemplos.** Con ILSM-full y E ≥ 500, M_f cae en las fases intermedias (0.540 a 0.564) antes de recuperarse; la causa no está medida. Técnico: ninguno; no se separó por D.

**(e) Respalda / NO respalda.** C-21 (suggested). NO respalda: C-17/C-18 (desempeño), ni "M_f converge a un valor óptimo" (no es una afirmación del registro).

### 2.6 `fig_success_phase`

**(a) Descripción.** Tasa de éxito de los movimientos de prueba (fracción en que el hijo mejora al padre) frente a la porción de la corrida, por perfil, para ILSM-full, ILSM-lin e ILSM-noUpd (tres paneles). Promedia sobre suites y D.

**(b) Lectura.** Última fase con 5000×10: ILSM-full 0.174, ILSM-lin 0.000, ILSM-noUpd 0.038 (`[v3: trace:ILSM-full:5000x10:4:success_rate]`, `trace:ILSM-lin:5000x10:4:success_rate`, `trace:ILSM-noUpd:5000x10:4:success_rate`). Con 10×5000 la tasa es alta y en U (0.779 → 0.650 → 0.811 en ILSM-full; `trace:ILSM-full:10x5000:<fase>:success_rate`). En 200×250 última fase: 0.436 (full), 0.518 (lin) y 0.504 (noUpd).

**(c) Interpretación.** Con E = 5000, la planificación sin aprendizaje deja de mejorar en la última fase (lin: 0.000; noUpd: 0.038) y la memoria sostiene un 0.174: **es consistente con** C-21 (la memoria evita que el éxito se desplome). Con E = 10 la diferencia es pequeña. Énfasis 4 (suggested); las cifras promedian sobre suites y D y no entran al texto como números de resultado (regla de no agregar sobre D). Falta P-09.

**(d) Contraejemplos.** Con E corto la tasa de éxito de full es menor que la de lin y noUpd en la última fase (0.436 contra 0.518 y 0.504 en 200×250), de acuerdo con que la memoria cueste con pocas épocas. Técnico: el éxito del movimiento de prueba no equivale a mejora del mejor global.

**(e) Respalda / NO respalda.** C-21 (suggested). NO respalda: causalidad, ni que la tasa de éxito mida diversidad.

### 2.7 `fig_ecdf_shifted`

**(a) Descripción.** ECDF (fracción resuelta frente a NFE, escala log) de seis algoritmos (ILSMGWO, GWO, ILSM-noUpd, ILSM-noMem, ILSM-lin, ILSM-lin-noMem) sobre las funciones desplazadas, 51 objetivos de 1e2 a 1e-8, en una cuadrícula D (filas: 10, 20, 30, 50, 80, 120) × perfil (columnas: 10×5000, 200×250, 5000×10). Post hoc, descriptiva.

**(b) Lectura.** Por AUC (ids de 1.15): en 200×250 D = 10 ILSMGWO 0.324 y GWO 0.141; en 5000×10 D = 10, 0.276 y 0.123. En la figura, con 5000×10 y D = 10 ILSMGWO y ILSM-lin llegan a ≈ 0.55 y GWO a ≈ 0.3 solo al final; ILSM-noMem queda plano en ≈ 0.15 (AUC 0.115, `[can: auc:shifted:10D:5000x10:ILSM-noMem]`). Con D = 80 y 120 las curvas se juntan en torno a 0.05 a 0.1. Con 10×5000 todas coinciden. Los valores de la figura no tienen id; los de AUC sí.

**(c) Interpretación.** *H2, H3.* Con E intermedio y largo y D ≤ 50, la ventaja de ILSMGWO aparece en la ECDF; con D alto desaparece. La curva plana de noMem con E = 5000 es consistente con `schedule_only` (0/0/11): sin memoria el algoritmo deja de resolver objetivos. Énfasis 4. GWO resuelve casi todo al final con E = 5000 por su a lineal (cae a 0 en la última actualización).

**(d) Contraejemplos.** D ≥ 80: curvas casi superpuestas. 10×5000: curvas superpuestas. La ECDF escalonada de 10×5000 (9 épocas más el inicial) es gruesa, como se declaró.

**(e) Respalda / NO respalda.** C-34 (corregido, ver 1.15). NO respalda ninguna prueba.

### 2.8 `fig_ecdf_cec`

**(a) Descripción.** Igual que 2.7 con CEC2014, D = 10, 20, 30, 50, 100.

**(b) Lectura.** Todas las curvas permanecen por debajo de ≈ 0.1 y se superponen en todos los paneles. `[can: auc-count:cec:all:tie]` = 50 de 50; la mayor diferencia ILSMGWO − GWO es 0.019 (`auc-diff:cec:20D:1000x50`).

**(c) Interpretación.** **Todas las AUC empatan por el suelo de los objetivos congelados (1e2 a 1e-8): en CEC2014 el error casi nunca baja de 1e2.** Es una limitación del análisis congelado, no un resultado a favor ni en contra. Énfasis 4; va a las amenazas a la validez. El redactor no debe leer la figura como "ILSMGWO y GWO rinden igual en CEC".

**(d) Contraejemplos.** No hay separación entre curvas que explicar. Técnico: sí (los objetivos no se ajustan a la escala de CEC; no se cambian por regla).

**(e) Respalda / NO respalda.** C-35 (limitación). NO respalda: ninguna afirmación de desempeño en CEC con la ECDF. Una ECDF con objetivos relativos al error inicial sería otro análisis, no el congelado.

### 2.9 `fig_ecdf_math`

**(a) Descripción.** Igual que 2.7 con math, D = 10 a 120, excluyendo `unverified` y `noisy`.

**(b) Lectura.** Con 5000×10, GWO supera a ILSMGWO: en D = 10 sube antes (≈ 0.7 con 1,000 NFE) y termina cerca; con D ≥ 50 termina por encima (≈ 0.6 contra 0.47 en D = 50, ≈ 0.55 contra 0.27 en D = 120). Ids de AUC: `auc-diff:math:50D:5000x10` = −0.075 y `auc-diff:math:120D:5000x10` = −0.078. Con 200×250 y D ≥ 80, GWO también va por encima (−0.019 y −0.022). ILSM-noMem queda plano (≈ 0.3 con D = 10, 5000×10). Con 10×5000 todas coinciden.

**(c) Interpretación.** *W1.* Consistente con que GWO se beneficia del origen en math. La ECDF no separa grupos, y el grupo origen domina los problemas resueltos (`[v3: hit:GWO:origin:all]` = 51.547 frente a `hit:ILSMGWO:origin:all` = 34.431, suma sobre D; no se usa como soporte, P-28). Énfasis 4.

**(d) Contraejemplos.** Aquí es ILSMGWO el que va por debajo. Técnico: no.

**(e) Respalda / NO respalda.** C-36 (suggested). NO respalda: que GWO sea "mejor" en general ni lectura por grupo.

---

## 3. Lectura doble: post hoc de Friedman frente a nivel suite

Se reportan juntas, sin elegir la favorable (plan congelado).

| Suite | Post hoc de Friedman (Holm dentro de la celda, 5 comparaciones), ILSMGWO mejor que GWO | Nivel suite (P3, Holm sobre las celdas de la suite), ILSMGWO significativamente distinto de GWO |
|---|---|---|
| Desplazadas (n = 11) | 28 de 60 (`[can: ph-sig:shifted:GWO]`, `ph-cells:shifted`) | 0 de 60 (`[can: sl-sig:shifted]`); piso 0.0586 (`sl-floor:shifted`) |
| CEC (n = 30) | 27 de 50 (`ph-sig:cec:GWO`) | 2 de 50 (`sl-sig:cec`; ambas a favor de ILSMGWO) |
| Math (n = 32 a 36) | 0 de 60 (`ph-sig:math:GWO`) | 0 de 60 (`sl-sig:math`) |

Nunca significativamente peor que GWO: `[can: ph-sig-worse:<suite>:GWO]` = 0 en las tres suites; `sl-sig-gwo:<suite>` = 0.

**Por qué difieren.**
1. **Tamaño de la familia.** Holm del post hoc multiplica el menor p por, como mucho, 5 (comparaciones contra el control en una celda). Holm del nivel suite multiplica por 50 o 60 (todas las celdas D × perfil). Son hipótesis y familias distintas; no hay corrección entre las 170 celdas en el post hoc.
2. **Estadístico.** El post hoc usa las diferencias de rangos medios (z asintótico) de seis algoritmos a la vez; el rango de GWO depende de dónde caen las otras cuatro variantes (por ejemplo GWO es el peor de seis con 5.91 en D = 10, 10×5000; `[can: fr-rank:shifted:10D:10x5000:GWO]`). El nivel suite es un Wilcoxon exacto por pares sobre las medianas: solo mide ILSMGWO frente a GWO.
3. **n = 11 en desplazadas y el suelo 0.0586.** Con 11 problemas, el menor p exacto de dos colas es 2/2^11 = 0.000977; multiplicado por 60 celdas queda 0.0586 > 0.05. Ninguna celda puede ser significativa, aun con 11 de 11 a favor (`sl:shifted:10D:200x250` = 11/0/0, p = 0.0586). El post hoc de Friedman no tiene ese suelo exacto. En CEC y math el suelo es despreciable (`sl-floor:cec` = 9.31e-8; `sl-floor:math` = 2.79e-8): ahí la diferencia viene de la familia y del estadístico.

**Qué se puede escribir.** Las dos lecturas juntas, cada una con su familia. Ninguna autoriza decir "ILSMGWO es mejor que GWO en la suite" (C-27 lo contradice a nivel suite) ni "no hay diferencia" (el suelo en desplazadas es de potencia; en CEC 2 de 50 celdas sí son significativas). Falta tamaño de efecto del post hoc (P-13).

---

## 4. Cambios de estado propuestos para `claims-register.csv`

No se edita el registro. Estado y énfasis siguen la escala de `claims-register.csv`.

| Claim | Estado actual | Estado propuesto | Evidencia (archivo + id) |
|---|---|---|---|
| C-23 | demonstrated | demonstrated, con nota: los W no se declaran "relevantes" hasta M-1 | `claims_ledger_v3.json`: `wtl-d:main:shifted:10D`, `:20D`, `:120D`; `T_wtl_shifted.md` |
| C-24 | demonstrated | demonstrated (sin cambio) | `claims_ledger_v3.json`: `wtl-d:main:cec:10D` … `:100D`; `wtl:main:cec:100D:10x5000` |
| C-25 | demonstrated | demonstrated (sin cambio) | `claims_ledger_v3.json`: `wtl-d:main:math-all:50D`, `:80D`, `:120D` |
| C-05, C-06 | demonstrated | demonstrated, con nota de que `a12:*` es mediana (corregir "media" en `scientific.md`) | `claims_ledger_v3.json`: `wtl-d:main:origin:<D>`, `wtl-d:main:off-origin:<D>`; `ledger/build_ledger_v3.py` |
| C-27 | demonstrated | demonstrated (sin cambio) | `claims_ledger_canelita.json`: `sl-sig:cec`, `sl-sig:math`, `sl-sig:shifted`, `sl-cells:*`; `T_suite_nivel_*.md` |
| C-29 | demonstrated | demonstrated (sin cambio) | `claims_ledger_canelita.json`: `sl-floor:shifted`, `sl-nmin:shifted`, `sl:shifted:10D:200x250`; `T_suite_nivel_shifted.md` |
| C-30 | demonstrated | demonstrated (sin cambio) | `claims_ledger_canelita.json`: `fr-first:cec:*`, `fr-first:shifted:*`, `fr-first:math:*`, `fr-id-sig:*`; `T_friedman_*.md` |
| C-32 | suggested | suggested, y se enlaza con C-27 como "lectura doble" (§3) | `claims_ledger_canelita.json`: `ph-sig:<suite>:GWO`, `ph-sig-worse:<suite>:GWO`, `sl-sig:<suite>` |
| C-33 | pending | **dividir**: C-33a "nunca significativamente peor que ILSM-noMem", demonstrated (recuento); C-33b "significativamente mejor con E = 5000 en todos los D", pending | C-33a: `claims_ledger_canelita.json`: `ph-sig-worse:cec:ILSM-noMem`, `…:math:…`, `…:shifted:…` = 0. C-33b: falta M-6 |
| C-31 | pending | pending, con el texto corregido: no se cumple celda a celda (ILSM-lin primero en desplazadas 20D 5000×10; GWO primero en math 120D 5000×10; noMem último en math 120D 10×5000) | `claims_ledger_canelita.json`: `fr-rank:shifted:20D:5000x10:ILSM-lin` = 1.73; `fr-rank:shifted:20D:5000x10:ILSMGWO` = 1.82; `fr-rank:math:120D:5000x10:GWO` = 2.22; `fr-rank:math:120D:10x5000:ILSM-noMem` = 4.30. Falta M-5 |
| C-34 | pending | pending, **reescribir**: "AUC de ILSMGWO supera a la de GWO en más de 0.02 solo con D ≤ 50 (33 de 60 bloques; GWO nunca la supera)". El texto actual ("todos los D") es falso | `claims_ledger_canelita.json`: `auc-count:shifted:all:ilsm` = 33; `…:gwo` = 0; `auc-diff:shifted:80D:1000x50` = 0.016; `auc-diff:shifted:120D:1000x50` = 0.007. Falta M-5 (por D) para pasar a suggested |
| C-35 | pending | **demonstrated** como limitación (no resultado): 50 de 50 bloques, todos empate | `claims_ledger_canelita.json`: `auc-blocks:cec` = 50; `auc-count:cec:all:tie` = 50; `auc-diff:cec:20D:1000x50` = 0.019; `T_auc_cec.md`. La frase "el error casi nunca baja de 1e2" queda sin id (M-9) |
| C-36 | pending | **suggested** (descriptivo): bloques completos (60) | `claims_ledger_canelita.json`: `auc-blocks:math` = 60; `auc-count:math:all:ilsm` = 20; `…:gwo` = 14; `auc-diff:math:50D:5000x10` = −0.075; `auc-diff:math:120D:5000x10` = −0.078 |
| C-35, C-36 (P-15) | pending (P-15: faltan 10 y 33 bloques) | P-15 cerrado | `claims_ledger_canelita.json`: `auc-blocks:cec` = 50; `auc-blocks:math` = 60; `auc-blocks:shifted` = 60 |
| C-10, C-11, C-12, C-17, C-18, C-19, C-20, C-47 | demonstrated | demonstrated (sin cambio); la lectura debe ser por D y por celda, no la de `T_ablacion_*` ni `fig_ablation` | `claims_ledger_v3.json`: `wtl-d:<contraste>:<suite>:<D>`, `wtl:<contraste>:<suite>:<D>:<perfil>` |
| C-13, C-15 | demonstrated | demonstrated (sin cambio) | `claims_ledger_canelita.json`: `sched-a-gt1-pct:10`, `sched-a-gt1-pct:5000`; `claims_ledger_v3.json`: `trace:ILSM-full:5000x10:4:a`, `trace:ILSM-full:10x5000:4:a`, `trace:ILSM-lin:5000x10:4:a` |
| C-14 | pending | pending (falta M-7) | `fig_schedule.png` (lectura visual, sin id) |
| C-16, C-21, C-22 | suggested | suggested (sin cambio); tope 4 | `fig_schedule.png`, `fig_memory.png`, `fig_success_phase.png`; `claims_ledger_v3.json`: `trace:ILSM-full:5000x10:4:success_rate`, `trace:ILSM-noUpd:5000x10:4:success_rate`; `wtl:schedule_only:shifted:<D>:5000x10` |
| C-28 | suggested | suggested (sin cambio) | `claims_ledger_canelita.json`: `sl:cec:10D:10x5000`, `sl-p:cec:10D:10x5000`, `sl:cec:10D:200x250`, `sl-p:cec:10D:200x250` |
| C-26 | demonstrated | demonstrated, con alcance (20 problemas, 5 sin punto factible) | `claims_ledger_v3.json`: `wtl:main:eng:fixed:10x5000`, `wtl:main:eng:fixed:5000x10`, `count:eng-never-tested` |
| **C-48 (nuevo)** | no existe | suggested, énfasis 4, *post hoc*: "con las 8 funciones comunes ILSMGWO pierde 330 de 480 celdas sin desplazar y gana 309 de 480 desplazadas; 310 celdas mejoran al desplazar, 164 no cambian y 6 empeoran". Contrapartida: 104 celdas L→L | `claims_ledger_canelita.json`: `e2:wtl:math`, `e2:wtl:shifted`, `e2:mejora`, `e2:igual`, `e2:empeora`, `e2:L-to-W`, `e2:a12:math`, `e2:a12:shifted`; `T_e2.md`. Zona C-D, W1 |
| **C-49 (nuevo)** | no existe | demonstrated, énfasis 5 acotado: "en desplazadas con E = 5000, las funciones donde GWO gana son Ackley01, Rastrigin, Salomon y Zacharov (D = 50 y 120) y Ackley01, Csendes, Rastrigin y Salomon (D = 10)" | `claims_ledger_v3.json`: `outcome:main:Shifted_Opfunu_<función>_<D>D:5000x10` |
| **C-50 (nuevo)** | no existe | suggested, énfasis 3, solo ilustrativo (`fig_convergence_ilsm`): "con D = 30, de ocho paneles ILSMGWO gana 2, pierde 2 y empata 4; con 1000×50 GWO termina por debajo en 3 de 4 funciones" (el criterio de selección de funciones debe declararse) | `claims_ledger_v3.json`: `err:<alg>:<función>:<perfil>`, `outcome:main:<función>:<perfil>` |
| C-02, C-07, C-08 | pending | pending (sin cambio; P-03) | — |
| C-37 | pending | pending (sin cambio; P-16) | — |

---

## 5. IDs que faltan (con la fórmula exacta; no calculados a mano)

| # | Id propuesto | Fórmula exacta | Para qué |
|---|---|---|---|
| M-1 | `a12-test:<contraste>:<función>:<D>:<perfil>` y `negl-w:<contraste>:<suite>:<D>:<perfil>` | A12 de Vargha-Delaney sin parear de cada prueba (ya en `tests.csv`, columna `A12`); `negl-w` = número de filas de `tests.csv` con `contrast`, `suite`, `dimension`, `epoch`, `pop` fijos, `outcome == "W"` y `abs(A12 − 0.5) < 0.06` | Marcar los W con efecto despreciable. Hoy `a12:*` es la mediana por celda y oculta los casos |
| M-2 | `wtl-grp:<contraste>:<suite>:<D>:<corto\|interm\|largo>` | suma de W, T, L de `wtl:<contraste>:<suite>:<D>:<perfil>` sobre perfiles con E ∈ {10, 25, 50} (corto), {100, 200, 250, 500} (interm.) y {1000, 2000, 5000} (largo) | Reescribir `T_ablacion_*` por D. Los totales de `T_ablacion_*` (sin D) tampoco tienen id |
| M-3 | `wtl-frac:<contraste>:<suite>:W` y `…:L` | W/(W+T+L) y L/(W+T+L) con `wtl-sum:<contraste>:<suite>:all` | Los números de `fig_ablation`; por D y por grupo de E, una vez resuelto M-2 |
| M-4 | `e2:cross:<estado math>:<estado shifted>` (9 ids) y `e2:cross:<D>:<…>` | conteo de celdas de `results/generated/e2_shift_same_function.csv` por (`outcome_math`, `outcome_shifted`), global y por D | Celdas de `T_e2` (104, 48, 178, 0, 13, 84, 0, 6, 47) y versión por D |
| M-5 | `auc-count:<suite>:<D>:<ilsm\|gwo\|tie>` (P-14) y `fr-first:<suite>:<perfil>:<alg>` (P-12) | para AUC: bloques del `<D>` con `auc-diff` > 0.02, < −0.02 o entre ambos; para Friedman: celdas del perfil donde `<alg>` tiene el menor `average_rank` en `friedman_all.csv` | C-31 y C-34 |
| M-6 | `ph-p:<suite>:<D>:<perfil>:<competidor>` y `ph-sig-cell:<suite>:<D>:<perfil>:<competidor>` | `p_holm` y `(p_holm < 0.05) & control_better` de `posthoc_all.csv` | La tabla del post hoc (`T_posthoc_*`) que citan C-32 y C-33 |
| M-7 | `sched-a-90:5000` | a(t) = 2(1 − (t/T)^ln(t + 1)) con T = 4999 y t = round(0.9·T) | C-14 |
| M-8 | `auc-diff-abl:<suite>:<D>:<perfil>:<noMem\|…>` | AUC(ILSM-noMem) − AUC(ILSMGWO) por bloque, de `auc.csv` | La comparación de la ECDF entre variantes (hoy solo hay `auc-diff` frente a GWO) |
| M-9 | `cec-below-1e2:<D>:<perfil>` | fracción de pares (problema, corrida) de CEC con error mínimo ≤ 1e2 en el bloque, de las trayectorias | Respalda "el error casi nunca baja de 1e2" |
| M-10 | `conv-cross:<función>:<D>:<perfil>` | primer NFE en que el error mediano de GWO es menor que el de ILSMGWO tras la etapa inicial (de `trajectories.csv.gz`) | Respaldar numéricamente la lectura visual de `fig_convergence_ilsm` |
| M-11 | `sl-effect:<suite>:<D>:<perfil>` (P-11) | correlación biserial de rangos pareada de las medianas por problema | C-28 |
| M-12 | `trace-suite-d:<alg>:<suite>:<D>:<perfil>:<fase>:<métrica>` (P-09) | media de la métrica de `trace_summary.csv` por suite × D × perfil × fase | C-21 |
| M-13 | `a12-mean` etiquetado | corregir en `scientific.md` "A12 es la media de la celda" por "mediana" (el ledger usa mediana) | Coherencia de la convención |
