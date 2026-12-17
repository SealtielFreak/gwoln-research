## 4. Diseño experimental

Este estudio es exploratorio. Compara ILSMGWO con GWO y con las 5 <!-- L:design:ablation-variants --> variantes de ablación (una de ellas, ILSM-full, reproduce a ILSMGWO), sobre las suites de §4.2 y 10 <!-- L:design:profiles --> particiones del mismo presupuesto. Las hipótesis de §4.1 y todos los análisis son *post hoc*, como se declara en §4.5 y §4.7. El estudio no incluye algoritmos del estado del arte ni variantes cercanas de GWO, y ningún algoritmo se ajustó. Las desviaciones de la buena práctica se reúnen en §4.7.

### 4.1 Preguntas de investigación (*post hoc*)

Formulamos una pregunta por contribución, cada una ligada a los contrastes que la contestan. Son *post hoc* (§4.5 y §4.7): orientan la lectura y no son hipótesis confirmatorias. Ninguna presupone la dirección del resultado. La etiqueta P-H distingue estas preguntas de los análisis *post hoc* P1 a P3 de §4.5.

**Tabla {TAB:preguntas}.** Preguntas *post hoc*, una por contribución, y los contrastes que las contestan. Los contrastes están definidos en la Tabla {TAB:contrastes}.

| Etiqueta | Contribución | Pregunta | Contrastes y análisis |
|---|---|---|---|
| P-H1 | Movimiento con distancia $\lvert L - x\rvert$ | ¿El cambio de distancia, sin planificación ni memoria, modifica el error final de GWO, y esa diferencia cambia con la ubicación del óptimo respecto del origen? | `invariant` (ILSM-lin-noMem frente a GWO); suite desplazada; math por grupo de ubicación del óptimo; comparación E2 |
| P-H2 | Planificación de $a$ con exponente $\ln(t+1)$ | ¿La planificación modifica el error final respecto de la lineal, con y sin memoria, y respecto de GWO? | `schedule_nomem` (ILSM-noMem frente a ILSM-lin-noMem); `schedule_mem` (ILSM-full frente a ILSM-lin); `schedule_only` (ILSM-noMem frente a GWO) |
| P-H3 | Memoria de éxitos del multiplicador de paso | ¿La memoria completa modifica el error final respecto de la variante sin memoria, y qué parte se debe al muestreo Cauchy y qué parte a la actualización de $M_f$? | `memory_total` (ILSM-full frente a ILSM-noMem); `cauchy` (ILSM-noUpd frente a ILSM-noMem); `adaptation` (ILSM-full frente a ILSM-noUpd) |
| P-H4 | Combinación de los tres cambios, ILSMGWO | ¿ILSMGWO difiere de GWO en el error final por problema, por celda suite × D × perfil y a nivel suite, y ocupa otro lugar que sus variantes en el rango de Friedman? | `main` (ILSMGWO frente a GWO); P2; P3 |
| P-H5 | Ablación por partición del presupuesto | ¿Las diferencias de P-H1 a P-H4 cambian con la partición E × P del presupuesto de 50,000 <!-- L:design:nfe --> evaluaciones? | Los mismos contrastes, leídos perfil por perfil. No se contrasta una interacción perfil × componente (queda como pendiente). |

### 4.2 Suites de problemas

Las suites se presentan en el orden en que se reportan: desplazadas, CEC2014, matemáticas sin desplazar e ingeniería. Todas minimizan. En ninguna se calcula una agregación sobre D que sirva como prueba: cada resultado es por suite × D × perfil.

**Tabla {TAB:suites}.** Número de funciones por suite y dimensión, en las celdas de la prueba principal. "No se usa": la suite no se corrió en esa D.

| D | Desplazadas | CEC2014 | Matemáticas sin desplazar |
|---|---|---|---|
| 10 | 11 <!-- L:count:problems:shifted:10D --> | 30 <!-- L:count:problems:cec:10D --> | 36 <!-- L:count:problems:math:10D --> |
| 20 | 11 <!-- L:count:problems:shifted:20D --> | 30 <!-- L:count:problems:cec:20D --> | 36 <!-- L:count:problems:math:20D --> |
| 30 | 11 <!-- L:count:problems:shifted:30D --> | 30 <!-- L:count:problems:cec:30D --> | 35 <!-- L:count:problems:math:30D --> |
| 50 | 11 <!-- L:count:problems:shifted:50D --> | 30 <!-- L:count:problems:cec:50D --> | 35 <!-- L:count:problems:math:50D --> |
| 80 | 11 <!-- L:count:problems:shifted:80D --> | no se usa | 33 <!-- L:count:problems:math:80D --> |
| 100 | no se usa | 30 <!-- L:count:problems:cec:100D --> | no se usa |
| 120 | 11 <!-- L:count:problems:shifted:120D --> | no se usa | 32 <!-- L:count:problems:math:120D --> |
| Total (problemas × D) | 66 <!-- L:count:problems:shifted --> | 150 <!-- L:count:problems:cec --> | 207 <!-- L:count:problems:math --> |

Ingeniería usa 20 <!-- L:count:problems:eng --> problemas de dimensión propia cada uno, sin variar D.

#### 4.2.1 Desplazadas

- **Construcción.** Partimos de 11 <!-- L:design:shifted-base-functions --> funciones base de opfunu [opfunu]: Ackley01, Alpine01, ChungReynolds, Csendes, DixonPrice, Griewank, Rastrigin, Rosenbrock, Salomon, Sphere y Zacharov. Cada una se evalúa en todas las dimensiones de desplazadas de la Tabla {TAB:suites}, lo que da 66 <!-- L:count:problems:shifted --> problemas. La función desplazada es $f_s(x) = f(x - o)$, con $o_d \sim U(0.8\,l_d,\; 0.8\,u_d)$ y semilla de desplazamiento 2027 <!-- L:design:shift-seed -->. Si $x^* + o$ cae fuera de la caja, las coordenadas afectadas se vuelven a sortear. La caja $[l, u]$ **no** se desplaza: conserva los límites de la función base. Las funciones no se rotan.
- **Qué mide.** Esta suite mide la sensibilidad de cada algoritmo a la ubicación del óptimo respecto del origen y del centro de la caja, es decir, el sesgo al origen o al centro. El tema del sesgo al centro en los benchmarks se discute en [kudela2022bias]. La suite no mide invarianza a traslaciones: como la caja queda fija, la inicialización y el recorte no se trasladan junto con la función, y la propiedad no puede comprobarse con estas corridas. Esa propiedad, para el operador de ILSMGWO, se trata analíticamente en §3.
- **Exclusiones.** Ninguna a priori ni *post hoc*: los 66 <!-- L:count:problems:shifted --> problemas entran a todos los análisis. En P1 se usa la función base para fijar $f^*$.

#### 4.2.2 CEC2014

- **Composición.** Las 30 <!-- L:count:problems:cec:10D --> funciones de la suite CEC2014 de un solo objetivo con parámetros reales, en D = 10, 20, 30, 50 y 100, que son las dimensiones que cmenlab provee hasta 100. El reporte técnico lista D = 10, 30, 50 y 100 [liang2013cec2014], así que D = 20 queda fuera de las dimensiones del protocolo oficial. Las funciones son desplazadas y rotadas por construcción, y $f^*_k = 100\,k$ para la función $k$ [liang2013cec2014]. PENDIENTE: origen de la implementación de CEC2014 que usa cmenlab (¿opfunu?) <!-- resp: curador de literatura -->.
- **Desviación del protocolo oficial.** No seguimos el protocolo oficial. Corremos 30 <!-- L:count:trials --> corridas y 50,000 <!-- L:design:nfe --> evaluaciones, iguales en todas las dimensiones, por decisión del proyecto. El reporte técnico oficial fija 51 <!-- L:lit:cec2014-runs --> corridas por problema y MaxFES = 10000·D <!-- L:lit:cec2014-maxfes --> [liang2013cec2014].
- **Exclusiones.** Ninguna.

#### 4.2.3 Matemáticas sin desplazar

- **Composición.** Funciones de opfunu [opfunu] en su forma original, con el óptimo donde lo sitúa la definición. Se dejan sin desplazar a propósito: su ubicación del óptimo es la variable de lectura. Cada función lleva el grupo de ubicación de su óptimo, tomado de la tabla de óptimos del barrido (`2026-12-07-sweep/optima.csv`): `origin`, `off-origin`, `unverified` (sin óptimo verificado) y `noisy` (función ruidosa). Los resultados de math se leen siempre por grupo y no se suman entre grupos.
- **Número de funciones por D.** Varía con D, como muestra la Tabla {TAB:suites}, por las exclusiones a priori de abajo.
- **Exclusiones a priori (en el código de la corrida).** Deb03 en todas las D, OddSquare desde D = 30, Katsuura desde D = 80, Mishra07 en D = 120, por inutilizables numéricamente. LennardJones en D = 80 y 120, porque opfunu no ofrece esas dimensiones. No se decidieron mirando resultados.
- **Exclusiones *post hoc*.** En P1 (§4.5) se omiten las funciones del grupo `unverified`, que son 41 <!-- L:count:fdcells:math:unverified --> problemas función × D, y la función del grupo `noisy`, cuyo valor evaluado es ruidoso y no define un error. P2 y P3 sí las incluyen. Por eso el conjunto de funciones de math no es idéntico entre análisis.

#### 4.2.4 Ingeniería

- **Composición.** Problemas de enoppy [enoppy], 20 <!-- L:count:problems:eng --> en las pruebas, cada uno con su dimensión.
- **Exclusiones a priori.** Los problemas sin punto factible conocido: PDP_5D, PFSP_3D y TRP_8D. Se fijaron en el código de la corrida.
- **Exclusión *post hoc*.** RobotGripper, porque es copia línea por línea de SCPP <!-- S:eng-duplicate -->. Queda fuera de todas las pruebas.
- **Evaluación.** Ambos brazos optimizan la misma función penalizada de enoppy. La solución final se ordena con factibilidad primero (Deb): las infactibles van después de las factibles, entre ellas por violación de restricciones, y las factibles por valor del objetivo [deb2000constraint, PENDIENTE]. El criterio de búsqueda y el de evaluación no coinciden, y es el mismo para los dos brazos. Los problemas en que ninguna corrida es factible se comparan solo por violación.
- **Alcance.** Esta suite no entra a P1, P2 ni P3: no hay $f^*$ común y la comparación es de factibilidad primero.

### 4.3 Presupuesto, perfiles y condiciones comunes

- **Presupuesto.** 50,000 <!-- L:design:nfe --> evaluaciones de la función objetivo, como tope exacto de `MaxEvaluation`, igual para todos los algoritmos. La población inicial cuesta $P$ evaluaciones dentro del mismo presupuesto.
- **Perfiles E × P.** El presupuesto se parte de 10 <!-- L:design:profiles --> maneras con $E \cdot P$ igual a 50,000 <!-- L:design:nfe -->, donde $E$ es el número de épocas y $P$ el tamaño de la población. Los perfiles son 10×5000, 25×2000, 50×1000, 100×500, 200×250, 250×200, 500×100, 1000×50, 2000×25 y 5000×10 (E × P). Como la inicialización gasta una época de presupuesto, `evolve` corre $T = E - 1$ generaciones, y los programas de $a$ llegan a 0 en la última actualización, en todos los algoritmos.
- **Paro.** Solo por presupuesto. No hay paro por umbral de error, por tiempo ni por estancamiento. Una corrida que alcanza $f^*$ continúa hasta agotar el presupuesto, y el éxito se cuenta después.
- **Límites.** En todos los algoritmos, los hijos se recortan a la caja (`np.clip`) y luego se aplica selección codiciosa: el hijo sustituye al padre solo si lo mejora estrictamente. No hay reinicios, archivo externo, reparación evaluada ni búsqueda local. Un valor NaN se puntúa como $+\infty$ en todos los brazos.
- **Inicialización y pareo.** La población inicial es uniforme en la caja. La semilla de cada corrida es una semilla base más el índice de corrida: las semillas son 1000-1029 <!-- L:design:seeds -->, las mismas en todos los algoritmos, con 30 <!-- L:count:trials --> corridas por celda. Con la misma semilla, los algoritmos comparados parten de la misma población inicial. El pareo de las pruebas es por población inicial. No suponemos ningún acoplamiento posterior de los flujos aleatorios entre brazos.
- **Corridas atípicas.** No se descartó ninguna corrida. Las exclusiones son de problemas y se listan en §4.2.

### 4.4 Algoritmos comparados

Compartimos entre brazos el presupuesto, el criterio de paro, la inicialización, el recorte a la caja y la selección codiciosa, de modo que las diferencias entre brazos no vienen de ellos.

#### 4.4.1 GWO

GWO es una reimplementación sobre el GWO de cmenlab (`base/gwo_cmenlab_2145c99.py`), con la clase `GWO` de `proposal/gwo_budget_sweep_2145c99.py`. Se aparta del GWO original [mirjalili2014gwo] en la **selección codiciosa** entre padre e hijo, que hereda de la colección. Se aparta del GWO de la colección solo en el horizonte: $a_t = 2 - 2t/T$ con $T = E - 1$. Las tres mejores soluciones de la población actual (los guías $L_1, L_2, L_3$) tiran de cada individuo:

$$x_i' = \frac{1}{3}\sum_{j=1}^{3}\Bigl(L_j - A_{ij}\,\lvert C_{ij}\,L_j - x_i\rvert\Bigr),\quad A_{ij} = a_t(2r_1 - 1),\quad C_{ij} = 2 r_2,$$

con $r_1, r_2 \sim U(0,1)$ por individuo, guía y dimensión. GWO no tiene parámetros fuera de su programa lineal.

#### 4.4.2 ILSMGWO

El algoritmo se define en §3. Aquí solo lo necesario para leer los contrastes. En la época $t$, con los mismos tres guías:

$$Y_j = L_j - A\,C\,\lvert L_j - x_i\rvert,\quad A = 2 f_A\, a_t\,(2r_1 - 1),\quad C = 4 f_C\, r_2,\quad a_t = 2\Bigl(1 - (t/T)^{\ln(t+1)}\Bigr),$$

y $x_i' = \frac{1}{3}\sum_j Y_j$, recortado a la caja. La planificación es una ley de potencias con exponente $\ln(t+1)$. Los multiplicadores $f_A, f_C$ se muestrean de una Cauchy truncada centrada en una ranura de la memoria $M_f$; tras cada época, si algún individuo mejora, la ranura siguiente se sobrescribe con la media de Lehmer ponderada de los multiplicadores exitosos. Con $f_A = f_C = 1/2$ se recuperan el $A$ y el $C$ de GWO.

#### 4.4.3 Ablación

Las variantes viven en `proposal/gwo_v5_ablation_d69111f.py`. Cada una apaga un mecanismo de ILSMGWO. En el código y en las figuras de §5.5, ILSMGWO corrida en v5 se rotula ILSM-full; esa clase repite sus pasos y sus llamadas al generador, y reproduce a ILSMGWO <!-- S:check:full-vs-main -->.

**Tabla {TAB:variantes}.** Qué apaga cada variante de ablación. Todas usan la misma distancia $\lvert L_j - x_i\rvert$ del movimiento de ILSMGWO; GWO es la única con la distancia $\lvert C L_j - x_i\rvert$.

| Algoritmo | Programa de $a$ | Muestreo Cauchy de $f_A, f_C$ | Actualización de $M_f$ |
|---|---|---|---|
| GWO | lineal | no (A y C de GWO) | no |
| ILSMGWO (= ILSM-full) | potencia, $\ln(t+1)$ | sí | sí |
| ILSM-noUpd | potencia, $\ln(t+1)$ | sí | no ($M_f$ queda en su valor inicial) |
| ILSM-noMem | potencia, $\ln(t+1)$ | no ($f_A = f_C = 1/2$) | no |
| ILSM-lin | lineal | sí | sí |
| ILSM-lin-noMem | lineal | no ($f_A = f_C = 1/2$) | no |

**Tabla {TAB:contrastes}.** Contrastes pareados. Cada uno es su propia familia de corrección; `full_check` duplica a `main` y es una verificación de reproducibilidad, no un contraste.

| Contraste | Primer brazo | Segundo brazo | Qué aísla | Origen de los datos |
|---|---|---|---|---|
| `main` | ILSMGWO | GWO | La combinación completa | v4 |
| `adaptation` | ILSM-full | ILSM-noUpd | La actualización de $M_f$ | v5 |
| `cauchy` | ILSM-noUpd | ILSM-noMem | El muestreo Cauchy sin aprendizaje | v5 |
| `schedule_mem` | ILSM-full | ILSM-lin | La planificación, con memoria | v5 |
| `schedule_nomem` | ILSM-noMem | ILSM-lin-noMem | La planificación, sin memoria | v5 |
| `memory_total` | ILSM-full | ILSM-noMem | La memoria completa | v5 |
| `invariant` | ILSM-lin-noMem | GWO | Solo el cambio de distancia | v5 y v4 |
| `schedule_only` | ILSM-noMem | GWO | Distancia y planificación, sin memoria | v5 y v4 |
| `full_check` | ILSM-full | GWO | Verificación de que v5 reproduce a v4 | v5 y v4 |

Los contrastes que mezclan v5 con el GWO de v4 (`invariant`, `schedule_only`, `full_check`) usan datos de dos commits, 2145c998fcd0efb26353ae9b485854f5f8696181 <!-- S:count:commit:v4 --> (v4) y d69111f8994b60ecef995916fe4848150edcd7dd <!-- S:count:commit:v5 --> (v5). Entre ambos, el código de `src/` cambia solo en líneas que registran series por época y que no tocan a los algoritmos, el evaluador, el paro ni los límites. Las poblaciones iniciales de v5 coinciden con las de v4 para las mismas semillas.

#### 4.4.4 Parámetros y su origen

Ningún algoritmo se ajustó, así que no hay presupuesto de ajuste ni instancias de ajuste. Los parámetros son fijos.

Los parámetros de ILSMGWO, sus valores y su origen están en la Tabla {TAB:parametros} de §3.2. $H$ = 6 <!-- L:design:memory-H --> ranuras y la escala de la Cauchy truncada de 0.1 <!-- L:design:cauchy-scale --> son elecciones fijas de implementación, y su atribución de origen a SHADE, JADE o L-SHADE está PENDIENTE de leer los textos. El tamaño de población $P$ y las épocas $E$ son los de cada perfil (§4.3). La tabla declara de dónde viene cada valor; no se afirma que el valor sea óptimo.

### 4.5 Métricas y plan estadístico

#### 4.5.1 Plan congelado de la comparación principal y la ablación

El plan se fijó en el script de análisis de la comparación principal, publicado con el código, y no se cambió después. Se declara *post hoc*: no se prerregistró y, cuando se fijó el plan, las corridas de ILSMGWO frente a GWO y las de la ablación ya se habían inspeccionado.

- **Variable.** El valor final de cada corrida. Antes de la prueba, los valores a menos de 1e-8 <!-- L:design:tol-fstar --> de $f^*$ se igualan a $f^*$.
- **Prueba por función.** Rango con signo de Wilcoxon [wilcoxon1945], de dos colas, pareada por semilla, con 30 <!-- L:count:trials --> pares. Las diferencias cero se descartan; si todas lo son, el resultado es empate con $p = 1$. La unidad de pareo es la población inicial: con la misma semilla, los dos brazos parten de la misma población inicial, y cada semilla es un par independiente de los demás. Los flujos aleatorios posteriores no se comparten, así que el pareo es parcial y esa población inicial común es toda su justificación. No corrimos una prueba no pareada como sensibilidad (§5.9).
- **Corrección.** Holm [holm1979] dentro de cada familia contraste × suite × D × perfil. No hay corrección entre contrastes ni entre celdas. Por contraste son 4,430 <!-- L:count:tests:main --> pruebas.
- **Significancia.** Nivel $\alpha$ sobre el $p$ ajustado. El valor es $\alpha$ = 0.05 <!-- L:design:alpha -->.
- **W/T/L.** Es W si el $p$ ajustado es menor que $\alpha$ y la suma de rangos con signo favorece al primer brazo; L si favorece al segundo; T en otro caso. Se cuenta desde el lado del primer brazo. Los conteos W/T/L sumados sobre funciones, perfiles, grupos de horizonte o celdas son conteos de pruebas individuales, cada una con su propio Holm; son un resumen descriptivo, no una prueba, y no hay corrección entre celdas ni entre contrastes.
- **Efecto.** A12 de Vargha y Delaney [vargha2000a12], sin parear: $P(\text{primero mejor}) + 0.5\,P(\text{empate})$ sobre todos los pares de valores de las corridas de los dos brazos. Describe las distribuciones marginales, no las diferencias pareadas. Etiquetas descriptivas por $\lvert A_{12} - 0.5\rvert$: despreciable (menor que 0.06 <!-- L:design:a12-negligible -->), pequeño (menor que 0.14 <!-- L:design:a12-small -->), mediano (menor que 0.21 <!-- L:design:a12-medium -->) y grande en otro caso. Un W con efecto despreciable se informa como "significativo, de efecto despreciable" y no se presenta como ventaja práctica. Las etiquetas no cambian el W/T/L. El A12 de cada prueba está en el material suplementario S1 (`results/generated/S1_pruebas_pareadas.csv`, columna A12) y no en el Apéndice A.
- **Ingeniería.** Factibilidad primero (Deb) [deb2000constraint, PENDIENTE] sobre las corridas de los dos brazos juntas, con rangos promedio en los empates. La prueba se aplica a los rangos pareados. P3 no se aplica en esta suite.

#### 4.5.2 Niveles de afirmación

**Tabla {TAB:niveles}.** Niveles de afirmación del plan estadístico.

| Nivel | Prueba y familia | Qué permite | Qué no permite |
|---|---|---|---|
| Por función (función × D × perfil × contraste) | Rango con signo pareada y Holm dentro de contraste × suite × D × perfil; A12 | Una diferencia en esa función, D y perfil | Generalizar a otras funciones; hablar de ventaja práctica con efecto despreciable; leer un empate como equivalencia |
| Por celda (suite × D × perfil) | (a) W/T/L descriptivo; (b) P3; (c) P2 | (a) Conteos por celda; (b) una afirmación inferencial sobre los problemas de la celda; (c) el orden de las variantes en la celda | Tratar el W/T/L como prueba de superioridad; usar P2 entre celdas |
| Por suite | Solo P3, con Holm sobre todas las celdas D × perfil de la suite | En CEC2014 y math, cuántas celdas son significativas | Agregar sobre D; en desplazadas, cualquier afirmación de significancia (§4.5.3) |
| Entre contrastes | Ninguna corrección | Leer cada contraste por separado | Juntar contrastes para atribuir un efecto a un mecanismo sin declarar que no hay corrección |
| En el tiempo (P1) | AUC de la ECDF, sin prueba | Diferencias descriptivas por bloque | Afirmaciones inferenciales; agregar sobre D |

#### 4.5.3 Análisis *post hoc* congelados antes de calcularse

Los datos de v4 y v5 ya se habían inspeccionado. Los criterios de P1, P2 y P3 se escribieron antes de ejecutar cada análisis y no se cambiaron umbrales, objetivos, perfiles de figura ni familias de corrección después. Si uno contradice a un resultado del plan anterior, se reportan los dos.

**P1. Desempeño en el tiempo.** ECDF, AUC, ERT y una vista de presupuesto fijo, calculados con nuestros scripts de análisis, publicados con el código, sobre el error $f - f^*$. El texto reporta y analiza la ECDF y la AUC. El ERT y el presupuesto fijo se calcularon y se publican con los resultados generados (`results/generated/anytime/<suite>/<D>/<perfil>/ert.csv` y `fixed_budget.csv`); no se analizan en el texto.

- **Valor de $f^*$.** En CEC2014, $100\,k$ para la función $k$. En desplazadas y math, el $f_{\text{global}}$ conocido, tomado de la tabla de óptimos del barrido; para desplazadas, el de la función base. Sphere, Rastrigin y Rosenbrock son clases propias de cmenlab con $f_{\text{global}} = 0$ y no aparecen en esa tabla, así que se usa $f^* = 0$. Los errores negativos por redondeo se recortan a 0.
- **Exclusiones.** Ingeniería, las funciones `unverified` y la `noisy`. La regla de `noisy` y el valor de $f^*$ de esas clases propias se añadieron como enmienda antes del cálculo completo, tras una prueba de humo sobre unos pocos bloques en la que no se miraron resultados de comparación.
- **Objetivos.** 51 <!-- L:design:p1-targets --> objetivos de error log-espaciados, de 1e2 <!-- L:design:p1-target-high --> a 1e-8 <!-- L:design:p1-target-low -->, con los valores por defecto del script.
- **Datos y resolución.** ILSMGWO y GWO de v4; ILSM-noUpd, ILSM-noMem, ILSM-lin e ILSM-lin-noMem de v5. ILSM-full no se duplica porque reproduce a ILSMGWO. La resolución es un punto por época más el punto inicial en NFE = $P$, no uno por evaluación. Los perfiles con pocas épocas dan ECDF gruesas.
- **Agregación.** Por bloque suite × D × perfil: 60 <!-- L:auc-blocks:shifted --> en desplazadas, 50 <!-- L:auc-blocks:cec --> en CEC2014 y 60 <!-- L:auc-blocks:math --> en math. Nunca se agrega sobre D. Las ECDF de las figuras son las de los perfiles 10×5000, 200×250 y 5000×10, por suite y D.
- **Lectura.** La AUC es descriptiva y sin prueba. Una diferencia menor que el umbral de empate práctico, 0.02 <!-- L:design:auc-tie -->, se lee como empate. El umbral se fijó antes de ver los valores.

**P2. Ablación conjunta.** Friedman [friedman1937, PENDIENTE] con la corrección de Iman y Davenport [iman1980friedman], sobre GWO y las 5 <!-- L:design:ablation-variants --> variantes de ablación (con ILSM-full = ILSMGWO), con la mediana por problema como unidad [derrac2011tutorial]. Por suite × D × perfil en desplazadas, CEC2014 y math: 60 <!-- L:fr-cells:shifted --> celdas, 50 <!-- L:fr-cells:cec --> y 60 <!-- L:fr-cells:math --> respectivamente, sin ingeniería. Como prueba posterior, Holm con ILSMGWO como control contra cada una de las demás, dentro de cada celda. Esa prueba se calcula con nuestros scripts de análisis, publicados con el código. Los conteos W/T/L que producen, que son de rangos con suma no pareada, no se usan como evidencia.

**P3. Nivel suite.** Rango con signo de ILSMGWO frente a GWO sobre las medianas por problema, por celda suite × D × perfil, con Holm sobre todas las celdas D × perfil de cada suite: 50 <!-- L:sl-cells:cec --> en CEC2014, 60 <!-- L:sl-cells:math --> en math y 60 <!-- L:sl-cells:shifted --> en desplazadas. Se reportan $n$, el número de problemas con mediana menor para cada brazo, los empates, $p$ crudo y $p$ ajustado. No se aplica en ingeniería.

- **Suelo de significancia en desplazadas.** Con $n$ = 11 <!-- L:sl-nmin:shifted --> problemas por celda y Holm sobre 60 <!-- L:sl-cells:shifted --> celdas, el menor $p$ ajustado alcanzable es 0.0586 <!-- L:sl-floor:shifted -->. Es mayor que 0.05, así que ninguna celda de desplazadas puede ser significativa a nivel suite, por construcción del diseño <!-- C:C-29 -->. Un resultado no significativo ahí no indica equivalencia ni ausencia de efecto. En CEC2014 y math, $n$ mínimo por celda es 30 <!-- L:sl-nmin:cec --> y 32 <!-- L:sl-nmin:math -->.

**E2. Misma función sin desplazar y desplazada.** Se congeló antes de calcularse. Funciones: las que están en math y en desplazadas (Ackley01, Alpine01, ChungReynolds, Csendes, DixonPrice, Griewank, Salomon y Zacharov), en todas las D y perfiles que tengan ambas. Unidad: la celda función × D × perfil. Datos: los resultados ya calculados del contraste `main`; no se hace ninguna prueba nueva. Estadístico: tabla cruzada de resultados W/T/L de ILSMGWO sin desplazar frente a desplazada, y A12 medio de ILSMGWO en cada versión. Lectura, descriptiva y sin prueba: se cuentan las celdas en que el resultado mejora para ILSMGWO al desplazar, las que no cambian y las que empeoran.

#### 4.5.4 Inconsistencias entre análisis

Declaramos tres, que afectan la comparación entre análisis y no los resultados de cada uno:

1. La prueba por función iguala a $f^*$ los valores a menos de 1e-8 <!-- L:design:tol-fstar --> de él. P2 y P3 usan el valor final sin ese ajuste.
2. P1 excluye las funciones `unverified` y `noisy` de math; P2 y P3 las incluyen. El conjunto de funciones de math difiere entre análisis.
3. En la función `noisy`, el valor final es una evaluación ruidosa.

### 4.6 Hardware, software y tiempos

- **Equipo.** Intel Core i5-12600KF, 16 CPU lógicas, 31 GB de RAM; 16 procesos en paralelo (`n_jobs=-1`) <!-- S:count:hardware -->.
- **Sistema operativo.** Linux, openSUSE Leap 16.0 <!-- L:design:os -->, núcleo de la serie 6.12, arquitectura x86_64.
- **Software.** Python, cmenpy, cmenlab, opfunu-core, enoppy-core, numpy, numba y pandas, con las versiones de `versions_v4.json` y `versions_v5.json`: Python 3.13.15 <!-- L:design:python -->, cmenpy 2026b2 <!-- L:design:pkg:cmenpy -->, cmenlab 2026a0 <!-- L:design:pkg:cmenlab -->, opfunu-core 2026.0 <!-- L:design:pkg:opfunu-core -->, enoppy-core 0.1.2.1 <!-- L:design:pkg:enoppy-core -->, numpy 2.5.4 <!-- L:design:pkg:numpy -->, numba 0.68.1 <!-- L:design:pkg:numba --> y pandas 3.1.2 <!-- L:design:pkg:pandas -->. Código de v4 en commit 2145c998fcd0efb26353ae9b485854f5f8696181 <!-- S:count:commit:v4 --> y de v5 en commit d69111f8994b60ecef995916fe4848150edcd7dd <!-- S:count:commit:v5 -->. El código que fija el diseño ejecutado (30 corridas, semillas 1000-1029 <!-- L:design:seeds -->, semilla de desplazamiento 2027 <!-- L:design:shift-seed -->) es `gwo_v4_2145c99.py`, que reutiliza `gwo_v3_2145c99.py`. El script del barrido (`gwo_budget_sweep_2145c99.py`) trae valores por defecto de corridas, semilla y desplazamiento que **no** son los ejecutados. PENDIENTE: enlace del repositorio y lugar de publicación de los datos crudos (v5 es grande) <!-- resp: usuarios -->.
- **Tiempos.** `Runtime_s` se registró por corrida. Se midió con 16 procesos simultáneos y con la compilación JIT de numba incluida. No es una medida limpia de costo: cualquier tiempo se reporta solo como orden de magnitud y con esta salvedad. No se reporta tiempo por evaluación.

### 4.7 Desviaciones respecto de la buena práctica

> **Desviaciones del protocolo y limitaciones del diseño.** Las retomamos en la sección de amenazas a la validez.
>
> - **Sin prerregistro.** El diseño experimental no se prerregistró. Las corridas de ILSMGWO frente a GWO y las de la ablación ya se habían inspeccionado cuando se fijó el plan de análisis. Por eso todas las hipótesis y todas las pruebas son *post hoc*. Los únicos análisis cuyos criterios se congelaron por escrito antes de calcularse son P1, P2 y P3 y la comparación E2, y también son *post hoc*.
> - **Sin estado del arte ni ajuste.** El estudio compara ILSMGWO con GWO y con las 5 <!-- L:design:ablation-variants --> variantes de ablación (una de ellas, ILSM-full, reproduce a ILSMGWO). No incluye algoritmos del estado del arte ni variantes cercanas de GWO, así que no permite conclusiones frente a ellos. Ningún algoritmo se ajustó: los parámetros de ILSMGWO son fijos y GWO no tiene parámetros fuera de su programa lineal.
> - **El GWO comparado.** Es una reimplementación con selección codiciosa padre-hijo, la misma que usa ILSMGWO, y con $a$ llevado a cero en la última actualización. Puede comportarse distinto del GWO original. No se validó contra código de referencia.
> - **Condiciones comunes.** Ambos brazos comparten presupuesto de 50,000 <!-- L:design:nfe --> evaluaciones (contando la población inicial), criterio de paro (solo el presupuesto), inicialización uniforme y recorte a la caja.
> - **Pareo por semilla.** El pareo significa que las dos corridas parten de la misma población inicial, y esa es la unidad de pareo declarada. No se supone ningún acoplamiento posterior de los flujos aleatorios, y no se corrió una prueba no pareada como sensibilidad.
> - **CEC2014.** No se usó su protocolo oficial: se corrieron 30 <!-- L:count:trials --> corridas y el mismo presupuesto en todas las dimensiones [liang2013cec2014].
> - **Suite desplazada.** Se construyó con la semilla de desplazamiento 2027 <!-- L:design:shift-seed -->, fijada por el script de ejecución y no por los valores por defecto del script del barrido. Conserva los límites de la función base. Mide la sensibilidad a la ubicación del óptimo (el sesgo al origen o al centro), no la invarianza a traslaciones.
> - **Funciones con óptimo en el origen.** Los resultados de math se leen por grupo de ubicación del óptimo y no se suman entre grupos. No se interpretan como evidencia de calidad de ninguno de los algoritmos sin esa separación.
> - **Ingeniería.** Ambos algoritmos optimizan la función penalizada de enoppy, pero la evaluación ordena la solución final con factibilidad primero.
> - **Exclusiones.** Algunas se fijaron antes de la corrida: los problemas sin punto factible y las funciones numéricamente inutilizables en ciertas dimensiones. Otras son *post hoc*: un problema de ingeniería duplicado y, en el análisis en el tiempo, las funciones sin óptimo verificado o con ruido. Por eso los conjuntos de funciones de math difieren entre análisis. Además, la prueba por función iguala a $f^*$ los valores a menos de 1e-8 <!-- L:design:tol-fstar --> de él, y P2 y P3 usan el valor final sin ese ajuste.
> - **Comparaciones múltiples y efecto.** La corrección de Holm se aplica dentro de cada familia contraste × suite × D × perfil. No hay corrección entre celdas ni entre contrastes de ablación, así que los conteos agregados son descriptivos. El A12 se calcula sin parear y describe las distribuciones, no las diferencias pareadas.
> - **Potencia a nivel suite.** En desplazadas, con 11 <!-- L:sl-nmin:shifted --> problemas por celda, la prueba a nivel suite no puede alcanzar significancia tras la corrección: el menor $p$ ajustado posible es 0.0586 <!-- L:sl-floor:shifted --> <!-- C:C-29 -->. Su resultado no se interpreta como equivalencia.
> - **Tiempos de cómputo.** Se midieron con ejecución paralela y compilación JIT. Solo indican un orden de magnitud.

<!--
CLAIMS USADOS:
- C-29 (demonstrated): suelo de significancia en desplazadas (4.5.3 y 4.7). Es propiedad del diseño.
- Sección de nivel 1 y 2: sin claims de resultado. No se afirma ninguno.
- Claims relacionados NO afirmados (pending): C-02, C-04 (solo se cita kudela2022bias como tema), C-07/C-08 (equivarianza: no se afirma; se remite a §3), C-42 (el GWO comparado se declara como hecho de diseño verificable en el código, sin apoyarlo en el claim), C-38 (origen de la regla de memoria: se cita con PENDIENTE).

PENDIENTES CREADOS:
- (resueltos en integración: alpha, umbrales A12, objetivos P1, umbral AUC, SO, versiones, protocolo CEC2014)
- id de ledger para los tres umbrales de las etiquetas de A12 | orquestador
- id de ledger para el número de objetivos de P1 (51) y su intervalo (1e2 a 1e-8) | orquestador
- id de ledger para el umbral de empate de AUC | orquestador
- id de ledger para el SO y su versión; versiones de Python y paquetes (P-R3) | orquestador
- lista de perfiles E x P: los pares 10x5000 ... 5000x10 se escribieron como etiquetas de celda (aparecen en los ids de ledger y en versions_v4.json); si el orquestador prefiere, crear design:profile-list | orquestador
- origen de la implementación de CEC2014 en cmenlab | curador de literatura
- valores oficiales de CEC2014 (presupuesto, corridas, dimensiones) | curador de literatura
- confirmar si H = 6 coincide con L-SHADE | curador de literatura
- enlace del repositorio y publicación de datos crudos | usuarios
- claves de citas no verificadas, marcadas PENDIENTE: liang2013cec2014, kudela2022bias, deb2000constraint, wilcoxon1945, vargha2000a12, friedman1937, iman1980friedman (mismatch), tanabe2013shade, zhang2009jade

Gate 6: R-14 (ERT y presupuesto fijo publicados, no analizados), R-15 (A12 en S1), R-22 (tabla de parámetros única en §3.2), R-23, R-24 (D = 20 fuera del protocolo; PENDIENTE cerrado), objeción 3 (justificación del pareo).

OMISIONES DELIBERADAS:
- Del pareo solo se declara la misma población inicial; no se describe el consumo del generador de números aleatorios en ningún contraste.
- No se importa del párrafo del asesor el enunciado de que GWO se favorece en el origen (es un resultado).
- No se dan conteos de pares ni de problemas sin ID (las exclusiones de ingeniería se nombran, no se cuentan).

PROPUESTAS DE NUEVOS CLAIMS (no afirmados):
- N-1: el diseño de las cuatro suites y los 10 perfiles E x P es el descrito en 4.2-4.3 (claim de diseño con evidencia en versions_v4.json y gwo_v4_2145c99.py).
- N-2: v5 reproduce a v4 en las mismas semillas (misma población inicial) con ILSM-full = ILSMGWO (check:full-vs-main).
- N-3: ILSM-lin-noMem aísla el cambio de distancia (equivalencia de operadores GWO vs ILSM-lin-noMem salvo la distancia) | analista del algoritmo.
-->
