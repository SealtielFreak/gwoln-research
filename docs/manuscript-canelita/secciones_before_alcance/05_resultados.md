## 5. Resultados y discusión

Reportamos ILSMGWO frente a GWO con selección codiciosa y la ablación de ILSMGWO, con el diseño de §4. Cada cifra es por suite × D × perfil; un perfil es una partición E × P del presupuesto de 50,000 <!-- L:design:nfe --> evaluaciones (10×5000 es E = 10 épocas con P = 5000 individuos). Hay 10 <!-- L:design:profiles --> perfiles y cada celda reúne 30 <!-- L:design:trials --> corridas pareadas por semilla. Las pruebas por problema son Wilcoxon de rangos con signo pareado, con corrección de Holm por contraste × suite × D × perfil y α = 0.05 <!-- L:design:alpha -->. Los W/T/L se cuentan desde el primer brazo del contraste: W es una prueba en que el primer brazo tiene menor error. Un recuento de un mismo D sobre los perfiles es un resumen de conteo de ese D. No sumamos sobre D como prueba: los pocos recuentos que suman sobre D (los de AUC por perfil o en total y los de E2 en conjunto) se rotulan como resumen de conteo. Los análisis de §5.2, §5.3 y §5.6 son *post hoc* (§4.5.3). La sección no compara con algoritmos del estado del arte. Convención de conteos, válida para toda la sección: un W/T/L sumado sobre perfiles, grupos de horizonte, funciones o celdas es un conteo de pruebas individuales, cada una con su propio Holm; no es una prueba, y no hay corrección entre celdas ni entre contrastes. Los pies de tabla repiten la prueba, la corrección y α, y no repetimos esta salvedad en cada párrafo.

### 5.1 Comparación principal por prueba

La comparación es prueba por prueba (contraste *main*). Las funciones desplazadas van primero, después CEC2014, math e ingeniería. En cada tabla, las filas son D y las columnas son perfiles. Los resultados completos por prueba de ILSMGWO frente a GWO, una tabla por suite × D × perfil, están en el Apéndice A, que no incluye el A12 por prueba: esa columna está en el material suplementario S1 (columna A12). Ninguna celda lleva negrita: la prueba por problema no declara un ganador a nivel de celda, solo cuenta victorias, empates y derrotas.

#### 5.1.1 Funciones desplazadas

**Tabla {TAB:wtl_shifted}. W/T/L de ILSMGWO frente a GWO en funciones desplazadas (11 <!-- L:count:problems:shifted:10D --> problemas por D), por D y perfil. Prueba: Wilcoxon de rangos con signo pareado por semilla (30 <!-- L:design:trials --> corridas); corrección: Holm por contraste × suite × D × perfil; α = 0.05 <!-- L:design:alpha -->. Efecto: A12 de Vargha-Delaney, con efecto despreciable si |A12 − 0.5| < 0.06 <!-- L:design:a12-negligible -->; la mediana de A12 por celda se cita en el texto. Cada celda es W/T/L desde ILSMGWO.**

| D | 10×5000 | 25×2000 | 50×1000 | 100×500 | 200×250 | 250×200 | 500×100 | 1000×50 | 2000×25 | 5000×10 |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 10 | 10/1/0 | 10/1/0 | 11/0/0 | 11/0/0 | 11/0/0 | 11/0/0 | 8/3/0 | 6/5/0 | 6/4/1 | 7/0/4 |
| 20 | 4/7/0 | 10/1/0 | 10/1/0 | 11/0/0 | 11/0/0 | 10/1/0 | 11/0/0 | 8/3/0 | 7/2/2 | 7/2/2 |
| 30 | 1/8/2 | 10/0/1 | 9/1/1 | 8/3/0 | 9/2/0 | 9/2/0 | 8/3/0 | 7/3/1 | 7/1/3 | 8/0/3 |
| 50 | 1/2/8 | 6/4/1 | 8/2/1 | 8/1/2 | 8/1/2 | 8/0/3 | 7/1/3 | 7/1/3 | 7/0/4 | 7/0/4 |
| 80 | 2/1/8 | 0/6/5 | 6/3/2 | 7/1/3 | 7/1/3 | 8/1/2 | 7/1/3 | 7/0/4 | 7/0/4 | 7/0/4 |
| 120 | 1/1/9 | 0/2/9 | 0/6/5 | 7/0/4 | 7/1/3 | 7/0/4 | 7/0/4 | 7/0/4 | 7/0/4 | 7/0/4 |

Sumando los perfiles de cada D (conteo por D, no prueba), ILSMGWO gana más pruebas de las que pierde con D = 10 y D = 20, con 91/14/5 <!-- L:wtl-d:main:shifted:10D --> y 89/17/4 <!-- L:wtl-d:main:shifted:20D --> <!-- C:C-23 -->. La ventaja se reduce al aumentar D: 76/23/11 <!-- L:wtl-d:main:shifted:30D --> con D = 30, 67/12/31 <!-- L:wtl-d:main:shifted:50D --> con D = 50, 58/14/38 <!-- L:wtl-d:main:shifted:80D --> con D = 80 y 50/10/50 <!-- L:wtl-d:main:shifted:120D --> con D = 120, donde las victorias y las derrotas se igualan <!-- C:C-23 -->. En las celdas con más victorias, ILSMGWO gana las 11 pruebas, por ejemplo con D = 10 y 200×250 (11/0/0 <!-- L:wtl:main:shifted:10D:200x250 -->, mediana de A12 de la celda 0.987 <!-- L:a12:main:shifted:10D:200x250 -->) y con D = 20 y 200×250 (11/0/0 <!-- L:wtl:main:shifted:20D:200x250 -->) <!-- C:C-23 -->. Una de las 11 victorias de D = 20 con 500×100 tiene efecto despreciable (1 <!-- L:negl-w:main:shifted:20D:500x100 --> victoria con |A12 − 0.5| < 0.06 <!-- L:design:a12-negligible -->); en las demás celdas de desplazadas no hay victorias con efecto despreciable <!-- C:C-23 -->.

La caída ocurre en dos zonas de la Tabla {TAB:wtl_shifted}.

- **Pocas épocas con D alto.** Con E = 10, ILSMGWO pierde la mayoría de las pruebas con D = 50, 80 y 120 (1/2/8 <!-- L:wtl:main:shifted:50D:10x5000 -->, 2/1/8 <!-- L:wtl:main:shifted:80D:10x5000 --> y 1/1/9 <!-- L:wtl:main:shifted:120D:10x5000 -->; mediana de A12 de la celda con D = 120 de 0.168 <!-- L:a12:main:shifted:120D:10x5000 -->) <!-- C:C-23 -->. Con 25×2000 el resultado es 0/6/5 <!-- L:wtl:main:shifted:80D:25x2000 --> con D = 80 y 0/2/9 <!-- L:wtl:main:shifted:120D:25x2000 --> con D = 120, y con 50×1000 y D = 120 es 0/6/5 <!-- L:wtl:main:shifted:120D:50x1000 --> <!-- C:C-23 -->. Con E = 10 y D = 20 casi todo empata (4/7/0 <!-- L:wtl:main:shifted:20D:10x5000 -->), y con D = 30 el resultado es 1/8/2 <!-- L:wtl:main:shifted:30D:10x5000 --> <!-- C:C-23 -->.
- **E = 5000, en todos los D.** Con 5000×10, ILSMGWO gana la mayoría de las pruebas pero también pierde algunas, y el resultado es el mismo con D = 10 (7/0/4 <!-- L:wtl:main:shifted:10D:5000x10 -->) y con D = 120 (7/0/4 <!-- L:wtl:main:shifted:120D:5000x10 -->) <!-- C:C-23 -->. Las funciones que pierde son las mismas con D = 50 y D = 120: Ackley01, Rastrigin, Salomon y Zacharov; con D = 10 son Ackley01, Csendes, Rastrigin y Salomon <!-- C:C-49 -->. La causa no está identificada.

**Alcance.** Los recuentos valen por celda D × perfil. No sostienen una afirmación a nivel suite (§5.2) y no atribuyen ni la ventaja ni la caída a un componente, porque la comparación incluye a la propuesta con sus tres componentes a la vez; esa atribución es el tema de §5.4.

#### 5.1.2 CEC2014

**Tabla {TAB:wtl_cec}. W/T/L de ILSMGWO frente a GWO en CEC2014 (30 <!-- L:count:problems:cec:10D --> funciones por D), por D y perfil. Prueba: Wilcoxon de rangos con signo pareado por semilla; corrección: Holm por contraste × suite × D × perfil; α = 0.05 <!-- L:design:alpha -->. Efecto: A12 por celda (mediana sobre las funciones de la celda), citado en el texto. Cada celda es W/T/L desde ILSMGWO. No se usó el protocolo oficial de CEC2014 (mismo presupuesto en todos los D).**

| D | 10×5000 | 25×2000 | 50×1000 | 100×500 | 200×250 | 250×200 | 500×100 | 1000×50 | 2000×25 | 5000×10 |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 10 | 10/19/1 | 11/19/0 | 12/16/2 | 14/15/1 | 15/13/2 | 13/14/3 | 11/15/4 | 9/17/4 | 11/13/6 | 8/14/8 |
| 20 | 12/14/4 | 14/14/2 | 15/11/4 | 13/14/3 | 15/10/5 | 14/12/4 | 16/9/5 | 15/10/5 | 15/10/5 | 14/7/9 |
| 30 | 10/17/3 | 11/15/4 | 15/9/6 | 16/7/7 | 16/8/6 | 16/9/5 | 16/9/5 | 15/9/6 | 14/11/5 | 14/8/8 |
| 50 | 7/14/9 | 12/11/7 | 14/10/6 | 14/9/7 | 16/8/6 | 16/8/6 | 15/9/6 | 16/7/7 | 16/8/6 | 15/8/7 |
| 100 | 2/14/14 | 5/14/11 | 11/10/9 | 14/8/8 | 17/4/9 | 18/4/8 | 18/4/8 | 17/4/9 | 17/5/8 | 16/5/9 |

En CEC2014, sumando los perfiles de cada D (conteo por D, no prueba), ILSMGWO gana más pruebas de las que pierde en los cinco D, con 114/155/31 <!-- L:wtl-d:main:cec:10D --> en D = 10, 143/111/46 <!-- L:wtl-d:main:cec:20D --> en D = 20, 143/102/55 <!-- L:wtl-d:main:cec:30D --> en D = 30, 141/92/67 <!-- L:wtl-d:main:cec:50D --> en D = 50 y 135/72/93 <!-- L:wtl-d:main:cec:100D --> en D = 100 <!-- C:C-24 -->. Los empates son frecuentes: con D = 10, el resultado 114/155/31 <!-- L:wtl-d:main:cec:10D --> tiene más empates que victorias o derrotas <!-- C:C-24 -->. Un empate de CEC2014 es de no detección y no de paridad en el óptimo <!-- S:ceiling:main:cec:all -->. La ventaja se concentra en E intermedio y largo: con D = 100 y E ≥ 200, ILSMGWO gana más pruebas de las que pierde (por ejemplo 17/4/9 <!-- L:wtl:main:cec:100D:200x250 --> con 200×250 y 18/4/8 <!-- L:wtl:main:cec:100D:250x200 --> con 250×200) <!-- C:C-24 -->.

Los contraejemplos son dos. Con D = 100 y pocas épocas ILSMGWO pierde: 2/14/14 <!-- L:wtl:main:cec:100D:10x5000 --> con 10×5000 (mediana de A12 de la celda 0.327 <!-- L:a12:main:cec:100D:10x5000 -->) y 5/14/11 <!-- L:wtl:main:cec:100D:25x2000 --> con 25×2000 <!-- C:C-24 -->. Con E = 5000 y D bajo la ventaja se reduce: 8/14/8 <!-- L:wtl:main:cec:10D:5000x10 --> con D = 10 (mediana de A12 0.408 <!-- L:a12:main:cec:10D:5000x10 -->) y 14/7/9 <!-- L:wtl:main:cec:20D:5000x10 --> con D = 20 <!-- C:C-24 -->. **Alcance.** El resultado es por celda y no se extiende a la suite: a nivel suite la ventaja es significativa en pocas celdas (§5.2).

#### 5.1.3 Math sin desplazar

**Tabla {TAB:wtl_math}. W/T/L de ILSMGWO frente a GWO en funciones math sin desplazar (32 <!-- L:count:problems:math:120D --> a 36 <!-- L:count:problems:math:10D --> funciones por D), por D y perfil. Prueba: Wilcoxon de rangos con signo pareado por semilla; corrección: Holm por contraste × suite × D × perfil; α = 0.05 <!-- L:design:alpha -->. La tabla incluye los grupos de óptimo en el origen, fuera del origen y no verificado; la separación por grupo está en la Tabla {TAB:math_grupos}. Cada celda es W/T/L desde ILSMGWO.**

| D | 10×5000 | 25×2000 | 50×1000 | 100×500 | 200×250 | 250×200 | 500×100 | 1000×50 | 2000×25 | 5000×10 |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 10 | 3/33/0 | 11/22/3 | 11/24/1 | 9/26/1 | 9/25/2 | 10/23/3 | 9/22/5 | 10/19/7 | 9/18/9 | 8/18/10 |
| 20 | 9/20/7 | 10/18/8 | 10/19/7 | 9/18/9 | 10/18/8 | 12/15/9 | 12/15/9 | 12/12/12 | 12/12/12 | 11/12/13 |
| 30 | 10/15/10 | 10/14/11 | 10/13/12 | 10/14/11 | 13/11/11 | 11/13/11 | 12/12/11 | 11/14/10 | 12/13/10 | 11/12/12 |
| 50 | 9/8/18 | 10/8/17 | 9/10/16 | 10/8/17 | 9/10/16 | 10/10/15 | 11/12/12 | 10/12/13 | 10/12/13 | 7/10/18 |
| 80 | 8/8/17 | 8/7/18 | 7/7/19 | 8/5/20 | 8/6/19 | 9/7/17 | 11/6/16 | 11/6/16 | 10/7/16 | 10/3/20 |
| 120 | 9/8/15 | 7/7/18 | 7/4/21 | 8/3/21 | 7/5/20 | 9/4/19 | 8/5/19 | 9/3/20 | 9/3/20 | 10/2/20 |

En math, la pérdida de ILSMGWO empieza con D = 50. Sumando los perfiles de cada D (conteo por D, no prueba), el resultado es 89/230/41 <!-- L:wtl-d:main:math-all:10D --> con D = 10, 107/159/94 <!-- L:wtl-d:main:math-all:20D --> con D = 20 y 110/131/109 <!-- L:wtl-d:main:math-all:30D --> con D = 30; con D = 50, 80 y 120 GWO gana más pruebas: 95/100/155 <!-- L:wtl-d:main:math-all:50D -->, 90/62/178 <!-- L:wtl-d:main:math-all:80D --> y 83/44/193 <!-- L:wtl-d:main:math-all:120D --> <!-- C:C-25 -->. La tabla mezcla grupos con signo opuesto, y por eso la separamos por la ubicación del óptimo, que no aparece en la tabla generada.

**Tabla {TAB:math_grupos}. W/T/L de ILSMGWO frente a GWO en math por grupo de ubicación del óptimo, sumando los 10 perfiles de cada D (resumen de conteo por D; cada celda de la Tabla {TAB:wtl_math} se cuenta en un solo grupo). Prueba y corrección: las de la Tabla {TAB:wtl_math}; α = 0.05 <!-- L:design:alpha -->. Los grupos suman la columna de math completa.**

| D | Math completa | Óptimo en el origen | Óptimo fuera del origen | Óptimo no verificado |
|:--|--:|--:|--:|--:|
| 10 | 89/230/41 <!-- L:wtl-d:main:math-all:10D --> | 18/148/24 <!-- L:wtl-d:main:origin:10D --> | 40/44/6 <!-- L:wtl-d:main:off-origin:10D --> | 31/38/11 <!-- L:wtl-d:main:unverified:10D --> |
| 20 | 107/159/94 <!-- L:wtl-d:main:math-all:20D --> | 20/105/65 <!-- L:wtl-d:main:origin:20D --> | 64/18/8 <!-- L:wtl-d:main:off-origin:20D --> | 23/36/21 <!-- L:wtl-d:main:unverified:20D --> |
| 30 | 110/131/109 <!-- L:wtl-d:main:math-all:30D --> | 18/85/87 <!-- L:wtl-d:main:origin:30D --> | 59/15/16 <!-- L:wtl-d:main:off-origin:30D --> | 33/31/6 <!-- L:wtl-d:main:unverified:30D --> |
| 50 | 95/100/155 <!-- L:wtl-d:main:math-all:50D --> | 15/50/125 <!-- L:wtl-d:main:origin:50D --> | 53/10/27 <!-- L:wtl-d:main:off-origin:50D --> | 27/40/3 <!-- L:wtl-d:main:unverified:50D --> |
| 80 | 90/62/178 <!-- L:wtl-d:main:math-all:80D --> | 8/29/143 <!-- L:wtl-d:main:origin:80D --> | 48/7/35 <!-- L:wtl-d:main:off-origin:80D --> | 34/26/0 <!-- L:wtl-d:main:unverified:80D --> |
| 120 | 83/44/193 <!-- L:wtl-d:main:math-all:120D --> | 8/26/146 <!-- L:wtl-d:main:origin:120D --> | 40/3/47 <!-- L:wtl-d:main:off-origin:120D --> | 35/15/0 <!-- L:wtl-d:main:unverified:120D --> |

Con el óptimo en el origen, GWO obtiene menor error en la mayoría de las pruebas para D ≥ 50: ILSMGWO tiene 15/50/125 <!-- L:wtl-d:main:origin:50D --> con D = 50, 8/29/143 <!-- L:wtl-d:main:origin:80D --> con D = 80 y 8/26/146 <!-- L:wtl-d:main:origin:120D --> con D = 120 <!-- C:C-05 -->. Con el óptimo fuera del origen, ILSMGWO gana más pruebas de las que pierde para D ≤ 50 (por ejemplo 64/18/8 <!-- L:wtl-d:main:off-origin:20D --> en D = 20) y pierde más de las que gana con D = 120 (40/3/47 <!-- L:wtl-d:main:off-origin:120D -->) <!-- C:C-06 -->. La columna de óptimo no verificado se muestra por completitud y no se interpreta (PENDIENTE: claim para el grupo de óptimo no verificado). Que GWO gane donde el óptimo está en el origen e ILSMGWO gane fuera de él con D bajo es consistente con que el término $\lvert C\cdot L - x\rvert$ de GWO dependa del origen de coordenadas <!-- C:C-05 --><!-- C:C-06 -->, pero esta comparación incluye a la propuesta y no es soporte independiente de esa lectura. Tampoco muestra que ILSMGWO sea equivariante: la suite no mide equivarianza.

Con D = 10 casi todo empata en el perfil 10×5000 (3/33/0 <!-- L:wtl:main:math-all:10D:10x5000 -->), un contraejemplo más del patrón <!-- C:C-25 -->. Los empates del grupo de óptimo en el origen incluyen casos en que ambos algoritmos llegan al óptimo <!-- S:ceiling:main:origin:all -->, así que un empate allí no mide calidad.

#### 5.1.4 Ingeniería

**Tabla {TAB:wtl_eng}. W/T/L de ILSMGWO frente a GWO en 20 <!-- L:count:problems:eng --> problemas de ingeniería con D propia de cada problema, por perfil. Prueba: rangos de factibilidad primero sobre las corridas de los dos brazos juntos y Wilcoxon pareado; corrección: Holm por contraste × perfil; α = 0.05 <!-- L:design:alpha -->. Cada celda es W/T/L desde ILSMGWO.**

| D | 10×5000 | 25×2000 | 50×1000 | 100×500 | 200×250 | 250×200 | 500×100 | 1000×50 | 2000×25 | 5000×10 |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| propia | 9/7/4 | 7/10/3 | 7/8/5 | 8/8/4 | 8/7/5 | 8/6/6 | 7/6/7 | 7/5/8 | 6/5/9 | 3/5/12 |

La comparación ordena la solución final con factibilidad primero: las soluciones factibles van antes que las infactibles, y entre las infactibles se comparan por violación de restricciones. En 5 <!-- L:count:eng-never-tested --> problemas ninguno de los dos brazos encuentra un punto factible en ningún perfil; en esos solo se compara la violación <!-- C:C-26 -->. El signo del resultado cambia con el perfil: con E = 10 ILSMGWO obtiene 9/7/4 <!-- L:wtl:main:eng:fixed:10x5000 --> (mediana de A12 0.608 <!-- L:a12:main:eng:fixed:10x5000 -->) y con E = 5000 obtiene 3/5/12 <!-- L:wtl:main:eng:fixed:5000x10 --> (mediana de A12 0.161 <!-- L:a12:main:eng:fixed:5000x10 -->); la suma de los perfiles es 70/67/63 <!-- L:wtl-d:main:eng:fixed --> <!-- C:C-26 -->. El resultado vale para estos 20 <!-- L:count:problems:eng --> problemas y este criterio de orden. La búsqueda optimiza la función penalizada y la evaluación ordena con factibilidad primero, de modo que los criterios no coinciden; no atribuimos el cambio de signo a ningún componente.

#### 5.1.5 Resumen visual por celda

![Mapas de calor de (W − L)/(W + T + L) de ILSMGWO frente a GWO por D y perfil, en funciones desplazadas, CEC2014, math sin desplazar e ingeniería](figures/fig_wtl_heatmap.png)

*Figura {FIG:fig_wtl_heatmap}. (W − L)/(W + T + L) de ILSMGWO frente a GWO por D y perfil, con los mismos datos de las Tablas {TAB:wtl_shifted}, {TAB:wtl_cec}, {TAB:wtl_math} y {TAB:wtl_eng}. Azul: más victorias de ILSMGWO; naranja: más victorias de GWO; cada celda imprime su W/T/L. Prueba, corrección y α: las de las tablas citadas (Wilcoxon pareado, Holm por contraste × suite × D × perfil, α = 0.05 <!-- L:design:alpha -->). El color no muestra el tamaño de la familia (11 <!-- L:count:problems:shifted:10D -->, 30 <!-- L:count:problems:cec:10D -->, 32 <!-- L:count:problems:math:120D --> a 36 <!-- L:count:problems:math:10D --> y 20 <!-- L:count:problems:eng --> problemas) ni el tamaño de efecto; es un resumen visual, no una prueba. En ingeniería hay una sola fila.*

El color del mapa no distingue el tamaño de la familia de cada suite ni el tamaño de efecto de cada celda, y no marca las victorias con efecto despreciable; para eso están las tablas de §5.1 y las cifras citadas en el texto.

### 5.2 Nivel suite y lectura doble con Friedman

Dos análisis *post hoc*, congelados antes de calcularse (P2 y P3, §4.5.3), se leen juntos. Ninguno es la comparación por prueba de §5.1; cada uno responde con una unidad y una familia de corrección distintas. Reportamos las dos lecturas sin elegir la favorable.

#### 5.2.1 Nivel suite (P3)

La unidad es el problema: para cada celda D × perfil, un Wilcoxon de rangos con signo compara las medianas por problema de ILSMGWO y de GWO. El Holm corrige sobre las celdas D × perfil de cada suite (60 <!-- L:sl-cells:shifted --> en desplazadas, 50 <!-- L:sl-cells:cec --> en CEC2014 y 60 <!-- L:sl-cells:math --> en math). Cada celda de las tablas imprime k/m/e (problemas con mediana menor para ILSMGWO, para GWO e iguales) y, entre paréntesis, el $p$ ajustado.

**Tabla {TAB:sl_shifted}. Nivel suite, funciones desplazadas (*post hoc*, P3). Cada celda: problemas con mediana menor para ILSMGWO / para GWO / iguales, y entre paréntesis el $p$ ajustado. Prueba: Wilcoxon de rangos con signo sobre medianas por problema (n = 11 <!-- L:sl-nmin:shifted --> problemas); corrección: Holm sobre las 60 <!-- L:sl-cells:shifted --> celdas D × perfil; α = 0.05 <!-- L:design:alpha -->. Ninguna celda es significativa; el menor $p$ ajustado alcanzable es 0.0586 <!-- L:sl-floor:shifted -->.**

| D | 10×5000 | 25×2000 | 50×1000 | 100×500 | 200×250 | 250×200 | 500×100 | 1000×50 | 2000×25 | 5000×10 |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 10 | 11/0/0 (0.059) | 11/0/0 (0.059) | 11/0/0 (0.059) | 11/0/0 (0.059) | 11/0/0 (0.059) | 11/0/0 (0.059) | 11/0/0 (0.059) | 11/0/0 (0.059) | 9/2/0 (1) | 7/4/0 (1) |
| 20 | 9/2/0 (0.8) | 10/1/0 (0.13) | 11/0/0 (0.059) | 11/0/0 (0.059) | 11/0/0 (0.059) | 11/0/0 (0.059) | 10/1/0 (0.8) | 10/1/0 (0.8) | 7/4/0 (1) | 8/3/0 (1) |
| 30 | 4/7/0 (1) | 10/1/0 (0.6) | 10/1/0 (0.8) | 11/0/0 (0.059) | 10/1/0 (0.8) | 9/2/0 (1) | 9/2/0 (1) | 9/2/0 (1) | 8/3/0 (1) | 8/3/0 (1) |
| 50 | 2/9/0 (1) | 8/3/0 (1) | 10/1/0 (0.8) | 9/2/0 (1) | 9/2/0 (1) | 8/3/0 (1) | 8/3/0 (1) | 7/4/0 (1) | 7/4/0 (1) | 7/4/0 (1) |
| 80 | 2/9/0 (1) | 3/8/0 (1) | 8/3/0 (1) | 8/3/0 (1) | 7/4/0 (1) | 8/3/0 (1) | 7/4/0 (1) | 7/4/0 (1) | 7/4/0 (1) | 7/4/0 (1) |
| 120 | 2/9/0 (1) | 1/10/0 (0.13) | 0/11/0 (0.059) | 7/4/0 (1) | 7/4/0 (1) | 7/4/0 (1) | 7/4/0 (1) | 7/4/0 (1) | 7/4/0 (1) | 7/4/0 (1) |

**Tabla {TAB:sl_cec}. Nivel suite, CEC2014 (*post hoc*, P3). Cada celda: problemas con mediana menor para ILSMGWO / para GWO / iguales, y entre paréntesis el $p$ ajustado. Prueba: Wilcoxon de rangos con signo sobre medianas por problema (n = 30 <!-- L:sl-nmin:cec --> problemas); corrección: Holm sobre las 50 <!-- L:sl-cells:cec --> celdas D × perfil; α = 0.05 <!-- L:design:alpha -->. Efecto: correlación biserial de rangos pareada en el texto.**

| D | 10×5000 | 25×2000 | 50×1000 | 100×500 | 200×250 | 250×200 | 500×100 | 1000×50 | 2000×25 | 5000×10 |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 10 | 24/6/0 (0.00091) | 20/10/0 (0.27) | 24/6/0 (0.4) | 21/9/0 (0.54) | 22/8/0 (0.023) | 21/9/0 (0.54) | 22/8/0 (0.29) | 19/11/0 (0.94) | 18/12/0 (1) | 14/16/0 (1) |
| 20 | 18/12/0 (0.94) | 19/11/0 (0.65) | 19/11/0 (0.84) | 18/12/0 (1) | 20/10/0 (0.28) | 18/12/0 (0.73) | 16/14/0 (1) | 19/11/0 (0.65) | 16/14/0 (1) | 17/13/0 (1) |
| 30 | 17/13/0 (1) | 17/13/0 (1) | 21/9/0 (0.36) | 20/10/0 (0.65) | 21/9/0 (0.7) | 17/13/0 (1) | 20/10/0 (0.73) | 17/13/0 (1) | 16/14/0 (1) | 18/12/0 (1) |
| 50 | 14/16/0 (1) | 18/12/0 (1) | 17/13/0 (1) | 19/11/0 (1) | 20/10/0 (0.65) | 19/11/0 (0.94) | 20/10/0 (0.72) | 19/11/0 (0.73) | 18/12/0 (0.89) | 18/12/0 (0.79) |
| 100 | 7/23/0 (0.17) | 11/19/0 (1) | 17/13/0 (1) | 18/12/0 (0.69) | 21/9/0 (0.18) | 20/10/0 (0.27) | 19/11/0 (0.29) | 19/11/0 (0.26) | 18/12/0 (0.25) | 17/13/0 (0.73) |

**Tabla {TAB:sl_math}. Nivel suite, math sin desplazar (*post hoc*, P3). Cada celda: problemas con mediana menor para ILSMGWO / para GWO / iguales, y entre paréntesis el $p$ ajustado. Prueba: Wilcoxon de rangos con signo sobre medianas por problema (n = 32 <!-- L:sl-nmin:math --> a 36 <!-- L:count:problems:math:10D --> problemas, todos los grupos de óptimo); corrección: Holm sobre las 60 <!-- L:sl-cells:math --> celdas D × perfil; α = 0.05 <!-- L:design:alpha -->. Se usa el valor final sin el ajuste a $f^*$ de la prueba por función.**

| D | 10×5000 | 25×2000 | 50×1000 | 100×500 | 200×250 | 250×200 | 500×100 | 1000×50 | 2000×25 | 5000×10 |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 10 | 21/10/5 (0.21) | 24/7/5 (0.064) | 22/9/5 (1) | 18/12/6 (1) | 20/8/8 (1) | 20/8/8 (1) | 15/14/7 (1) | 11/15/10 (1) | 11/16/9 (1) | 12/16/8 (1) |
| 20 | 19/16/1 (1) | 20/15/1 (1) | 15/19/2 (1) | 18/16/2 (1) | 15/19/2 (1) | 16/18/2 (1) | 15/18/3 (1) | 16/16/4 (1) | 15/17/4 (1) | 15/17/4 (1) |
| 30 | 16/18/1 (1) | 15/19/1 (1) | 16/18/1 (1) | 13/20/2 (1) | 16/17/2 (1) | 17/16/2 (1) | 16/17/2 (1) | 16/15/4 (1) | 15/16/4 (1) | 15/17/3 (1) |
| 50 | 14/19/2 (1) | 12/21/2 (1) | 12/21/2 (1) | 13/20/2 (1) | 13/19/3 (1) | 14/18/3 (1) | 15/17/3 (1) | 15/17/3 (1) | 14/18/3 (1) | 14/18/3 (1) |
| 80 | 12/19/2 (1) | 11/20/2 (1) | 10/21/2 (1) | 9/22/2 (1) | 10/21/2 (1) | 11/20/2 (1) | 14/17/2 (1) | 14/16/3 (1) | 14/16/3 (1) | 10/20/3 (1) |
| 120 | 15/16/1 (1) | 11/20/1 (1) | 9/22/1 (1) | 9/22/1 (1) | 10/21/1 (1) | 9/22/1 (1) | 10/21/1 (1) | 10/20/2 (1) | 10/20/2 (1) | 10/20/2 (1) |

A nivel suite, la diferencia entre ILSMGWO y GWO es significativa en 2 <!-- L:sl-sig:cec --> de 50 <!-- L:sl-cells:cec --> celdas de CEC2014, en 0 <!-- L:sl-sig:math --> de 60 <!-- L:sl-cells:math --> de math y en 0 <!-- L:sl-sig:shifted --> de 60 <!-- L:sl-cells:shifted --> de desplazadas <!-- C:C-27 -->. Las dos celdas de CEC2014 favorecen a ILSMGWO <!-- C:C-27 -->. En ellas, ILSMGWO tiene la mediana menor en 24/6/0 <!-- L:sl:cec:10D:10x5000 --> problemas con D = 10 y 10×5000 ($p$ ajustado 0.000912 <!-- L:sl-p:cec:10D:10x5000 -->, correlación biserial de rangos pareada 0.82 <!-- L:sl-effect:cec:10D:10x5000 -->) y en 22/8/0 <!-- L:sl:cec:10D:200x250 --> con D = 10 y 200×250 ($p$ ajustado 0.0225 <!-- L:sl-p:cec:10D:200x250 -->, correlación biserial 0.70 <!-- L:sl-effect:cec:10D:200x250 -->); esto sugiere una ventaja de ILSMGWO en esas dos celdas y no en la suite <!-- C:C-28 -->. Fuera de ellas, la ventaja por prueba de CEC2014 (§5.1.2) no se sostiene tras corregir sobre las celdas: con D = 100 y 10×5000, GWO tiene la mediana menor en la mayoría de los problemas (7/23/0 <!-- L:sl:cec:100D:10x5000 -->, $p$ ajustado 0.167 <!-- L:sl-p:cec:100D:10x5000 -->, no significativo) <!-- C:C-27 -->.

En desplazadas el resultado de 0 de 60 no es un hallazgo sobre el algoritmo. Con n = 11 <!-- L:sl-nmin:shifted --> problemas el menor $p$ exacto de dos colas es $2/2^{n}$; multiplicado por las 60 <!-- L:sl-cells:shifted --> celdas de la familia queda 0.0586 <!-- L:sl-floor:shifted -->, mayor que α. Ninguna celda puede ser significativa, ni siquiera con todos los problemas a favor: con D = 10 y 200×250 el resultado es 11/0/0 <!-- L:sl:shifted:10D:200x250 --> y el $p$ ajustado es 0.0586 <!-- L:sl-p:shifted:10D:200x250 --> <!-- C:C-29 -->. El piso es simétrico: con D = 120 y 50×1000 GWO tiene la mediana menor en todos los problemas (0/11/0 <!-- L:sl:shifted:120D:50x1000 -->) y el $p$ ajustado vuelve a ser 0.0586 <!-- L:sl-p:shifted:120D:50x1000 --> <!-- C:C-29 -->. Un resultado no significativo aquí no indica equivalencia ni ausencia de efecto.

En math tampoco hay celdas significativas <!-- C:C-27 -->. La más cercana es D = 10 con 25×2000, con 24/7/5 <!-- L:sl:math:10D:25x2000 --> y $p$ ajustado 0.0639 <!-- L:sl-p:math:10D:25x2000 --> <!-- C:C-27 -->. La tabla mezcla los grupos de óptimo en el origen y fuera del origen, que tienen efectos de signo opuesto (Tabla {TAB:math_grupos}); no calculamos P3 por grupo. Con D = 120 y 50×1000 el resultado es 9/22/1 <!-- L:sl:math:120D:50x1000 --> (problemas con mediana menor para ILSMGWO / para GWO / iguales) <!-- C:C-27 -->. El resultado no autoriza a decir que ILSMGWO y GWO son equivalentes en math.

#### 5.2.2 Friedman y post hoc (P2)

P2 compara seis algoritmos a la vez (GWO y las cinco variantes de ablación, con ILSM-full = ILSMGWO) con la mediana por problema como unidad, por celda D × perfil. Las tablas de Friedman dan el rango medio de cada algoritmo (menor es mejor) y el $p$ de Iman-Davenport; las tablas de post hoc dan el $p$ de Holm de ILSMGWO, como control, frente a cada competidor dentro de la celda. Las tablas muestran los perfiles 10×5000, 200×250 y 5000×10; los recuentos del texto cubren los 10 <!-- L:design:profiles --> perfiles.

**Tabla {TAB:fr_shifted}. Rangos medios de Friedman en funciones desplazadas (*post hoc*, P2), por perfil y D; menor es mejor. Prueba: Friedman con corrección de Iman-Davenport sobre las medianas por problema (n = 11 <!-- L:count:problems:shifted:10D -->); α = 0.05 <!-- L:design:alpha -->. Se muestran los perfiles 10×5000, 200×250 y 5000×10. El omnibus es significativo en 60 <!-- L:fr-id-sig:shifted --> de 60 <!-- L:fr-cells:shifted --> celdas.**

| perfil | D | ILSMGWO | ILSM-noUpd | ILSM-noMem | ILSM-lin | ILSM-lin-noMem | GWO | p (I-D) |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|
| 10×5000 | 10 | 2.45 | 2.82 | 1.73 | 3.82 | 4.27 | 5.91 | 4.3e-10 |
| 10×5000 | 20 | 2.36 | 3.36 | 1.27 | 4.73 | 5.00 | 4.27 | 3.6e-09 |
| 10×5000 | 30 | 2.64 | 3.73 | 1.55 | 5.45 | 5.09 | 2.55 | 2.7e-11 |
| 10×5000 | 50 | 3.18 | 4.36 | 1.73 | 5.36 | 4.18 | 2.18 | 8.2e-08 |
| 10×5000 | 80 | 3.18 | 4.00 | 1.64 | 5.55 | 4.36 | 2.27 | 1.2e-08 |
| 10×5000 | 120 | 3.18 | 4.09 | 1.91 | 5.45 | 4.27 | 2.09 | 1.9e-07 |
| 200×250 | 10 | 2.59 | 3.05 | 1.95 | 3.50 | 3.91 | 6.00 | 1.7e-10 |
| 200×250 | 20 | 2.82 | 3.73 | 1.18 | 3.45 | 3.91 | 5.91 | 2.9e-11 |
| 200×250 | 30 | 2.73 | 4.18 | 1.27 | 3.36 | 3.91 | 5.55 | 7.9e-09 |
| 200×250 | 50 | 2.45 | 4.18 | 1.64 | 3.55 | 4.27 | 4.91 | 2e-05 |
| 200×250 | 80 | 2.73 | 4.45 | 1.36 | 3.82 | 4.82 | 3.82 | 7.6e-06 |
| 200×250 | 120 | 2.64 | 4.45 | 1.36 | 3.73 | 5.09 | 3.73 | 8.5e-07 |
| 5000×10 | 10 | 1.91 | 4.18 | 4.91 | 1.91 | 5.45 | 2.64 | 1.1e-11 |
| 5000×10 | 20 | 1.82 | 4.18 | 5.18 | 1.73 | 5.45 | 2.64 | 7.9e-16 |
| 5000×10 | 30 | 1.45 | 4.45 | 5.00 | 2.09 | 5.55 | 2.45 | 2.2e-18 |
| 5000×10 | 50 | 1.36 | 4.27 | 5.27 | 2.36 | 5.45 | 2.27 | 1.3e-19 |
| 5000×10 | 80 | 1.73 | 4.27 | 4.64 | 2.36 | 5.73 | 2.27 | 3.6e-13 |
| 5000×10 | 120 | 1.55 | 4.27 | 5.18 | 2.27 | 5.45 | 2.27 | 1.4e-16 |

**Tabla {TAB:fr_cec}. Rangos medios de Friedman en CEC2014 (*post hoc*, P2), por perfil y D; menor es mejor. Prueba: Friedman con corrección de Iman-Davenport sobre las medianas por problema (n = 30 <!-- L:count:problems:cec:10D -->); α = 0.05 <!-- L:design:alpha -->. Se muestran los perfiles 10×5000, 200×250 y 5000×10. El omnibus es significativo en 49 <!-- L:fr-id-sig:cec --> de 50 <!-- L:fr-cells:cec --> celdas.**

| perfil | D | ILSMGWO | ILSM-noUpd | ILSM-noMem | ILSM-lin | ILSM-lin-noMem | GWO | p (I-D) |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|
| 10×5000 | 10 | 3.07 | 3.00 | 2.53 | 3.63 | 3.90 | 4.87 | 6.4e-06 |
| 10×5000 | 20 | 3.10 | 2.97 | 2.40 | 4.00 | 4.37 | 4.17 | 2.8e-05 |
| 10×5000 | 30 | 2.67 | 3.63 | 2.73 | 3.90 | 4.33 | 3.73 | 0.0014 |
| 10×5000 | 50 | 2.80 | 3.17 | 2.40 | 4.80 | 4.57 | 3.27 | 1e-08 |
| 10×5000 | 100 | 3.23 | 3.80 | 2.07 | 5.30 | 4.37 | 2.23 | 3.5e-17 |
| 200×250 | 10 | 2.82 | 3.40 | 2.80 | 3.52 | 3.77 | 4.70 | 0.00032 |
| 200×250 | 20 | 3.18 | 3.40 | 2.42 | 3.60 | 3.77 | 4.63 | 0.00021 |
| 200×250 | 30 | 2.90 | 3.63 | 2.40 | 3.53 | 4.10 | 4.43 | 0.0001 |
| 200×250 | 50 | 2.70 | 3.63 | 2.73 | 3.37 | 4.23 | 4.33 | 0.00041 |
| 200×250 | 100 | 2.33 | 3.90 | 2.57 | 3.53 | 4.80 | 3.87 | 1.2e-07 |
| 5000×10 | 10 | 2.22 | 4.13 | 4.83 | 2.68 | 4.83 | 2.30 | 6.9e-17 |
| 5000×10 | 20 | 2.07 | 3.87 | 4.90 | 2.23 | 5.43 | 2.50 | 3.5e-27 |
| 5000×10 | 30 | 1.87 | 3.97 | 4.93 | 2.47 | 5.37 | 2.40 | 3.9e-28 |
| 5000×10 | 50 | 2.10 | 4.03 | 4.63 | 2.47 | 5.37 | 2.40 | 2.7e-22 |
| 5000×10 | 100 | 2.17 | 3.87 | 4.87 | 2.43 | 5.23 | 2.43 | 2e-21 |

**Tabla {TAB:fr_math}. Rangos medios de Friedman en math sin desplazar (*post hoc*, P2), por perfil y D; menor es mejor. Prueba: Friedman con corrección de Iman-Davenport sobre las medianas por problema (n = 32 <!-- L:count:problems:math:120D --> a 36 <!-- L:count:problems:math:10D -->); α = 0.05 <!-- L:design:alpha -->. Se muestran los perfiles 10×5000, 200×250 y 5000×10. El omnibus es significativo en 60 <!-- L:fr-id-sig:math --> de 60 <!-- L:fr-cells:math --> celdas.**

| perfil | D | ILSMGWO | ILSM-noUpd | ILSM-noMem | ILSM-lin | ILSM-lin-noMem | GWO | p (I-D) |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|
| 10×5000 | 10 | 3.25 | 2.83 | 2.72 | 3.47 | 4.81 | 3.92 | 3.1e-07 |
| 10×5000 | 20 | 2.90 | 3.07 | 2.71 | 4.35 | 4.62 | 3.35 | 7.7e-07 |
| 10×5000 | 30 | 2.67 | 3.30 | 2.99 | 4.01 | 5.04 | 2.99 | 1.7e-08 |
| 10×5000 | 50 | 2.74 | 3.14 | 3.26 | 4.17 | 5.00 | 2.69 | 1.9e-09 |
| 10×5000 | 80 | 2.76 | 2.94 | 3.62 | 3.97 | 5.17 | 2.55 | 9.5e-11 |
| 10×5000 | 120 | 2.30 | 2.86 | 4.30 | 3.67 | 5.17 | 2.70 | 2.7e-13 |
| 200×250 | 10 | 3.38 | 3.25 | 2.71 | 3.53 | 4.01 | 4.12 | 0.0019 |
| 200×250 | 20 | 3.38 | 3.88 | 2.46 | 3.83 | 4.06 | 3.40 | 0.0014 |
| 200×250 | 30 | 3.14 | 4.03 | 2.37 | 3.73 | 4.43 | 3.30 | 1e-05 |
| 200×250 | 50 | 3.10 | 3.97 | 2.66 | 3.41 | 4.86 | 3.00 | 2.7e-07 |
| 200×250 | 80 | 3.12 | 3.94 | 2.76 | 3.73 | 4.76 | 2.70 | 1.3e-06 |
| 200×250 | 120 | 2.95 | 3.80 | 2.98 | 3.64 | 5.02 | 2.61 | 1.4e-07 |
| 5000×10 | 10 | 2.50 | 3.71 | 4.67 | 2.94 | 4.67 | 2.51 | 1e-13 |
| 5000×10 | 20 | 2.35 | 3.69 | 4.94 | 2.61 | 4.85 | 2.56 | 4.3e-20 |
| 5000×10 | 30 | 2.09 | 3.76 | 5.14 | 2.41 | 5.14 | 2.46 | 6.4e-32 |
| 5000×10 | 50 | 2.06 | 3.76 | 5.07 | 2.46 | 5.24 | 2.41 | 1.1e-34 |
| 5000×10 | 80 | 2.26 | 3.73 | 4.85 | 2.48 | 5.39 | 2.29 | 1.2e-30 |
| 5000×10 | 120 | 2.34 | 3.58 | 4.94 | 2.61 | 5.31 | 2.22 | 6.7e-26 |

La configuración completa no tiene el mejor rango medio de su propia ablación en la mayoría de las celdas. ILSM-noMem es el primero en 43 <!-- L:fr-first:shifted:ILSM-noMem --> de 60 <!-- L:fr-cells:shifted --> celdas de desplazadas, frente a 14 <!-- L:fr-first:shifted:ILSMGWO --> de ILSMGWO; en CEC2014 lo es en 31 <!-- L:fr-first:cec:ILSM-noMem --> de 50 <!-- L:fr-cells:cec --> frente a 19 <!-- L:fr-first:cec:ILSMGWO -->; y en math en 26 <!-- L:fr-first:math:ILSM-noMem --> de 60 <!-- L:fr-cells:math --> frente a 19 <!-- L:fr-first:math:ILSMGWO --> de ILSMGWO y 13 <!-- L:fr-first:math:GWO --> de GWO <!-- C:C-30 -->. GWO no es el primero en ninguna celda de desplazadas (0 <!-- L:fr-first:shifted:GWO -->) ni de CEC2014 (0 <!-- L:fr-first:cec:GWO -->) <!-- C:C-30 -->.

El primer lugar no es el mismo en todas las celdas, y los recuentos anteriores no se leen como una regla por perfil. Hay celdas con otro orden: en desplazadas con D = 20 y 5000×10, ILSM-lin queda por delante de ILSMGWO (1.73 <!-- L:fr-rank:shifted:20D:5000x10:ILSM-lin --> frente a 1.82 <!-- L:fr-rank:shifted:20D:5000x10:ILSMGWO -->); en math con D = 120 y 5000×10, GWO queda por delante (2.22 <!-- L:fr-rank:math:120D:5000x10:GWO --> frente a 2.34 <!-- L:fr-rank:math:120D:5000x10:ILSMGWO -->); en math con D = 120 y 10×5000, ILSM-noMem queda quinto de seis (4.30 <!-- L:fr-rank:math:120D:10x5000:ILSM-noMem -->, por delante solo de ILSM-lin-noMem con 5.17 <!-- L:fr-rank:math:120D:10x5000:ILSM-lin-noMem -->) e ILSMGWO primero (2.30 <!-- L:fr-rank:math:120D:10x5000:ILSMGWO -->), con un $p$ ajustado del post hoc de 7.61e-05 <!-- L:ph-p:math:120D:10x5000:ILSM-noMem --> a favor de ILSMGWO; y con E = 10 y D ≥ 50 en desplazadas GWO obtiene mejor rango que ILSMGWO (2.18 <!-- L:fr-rank:shifted:50D:10x5000:GWO --> frente a 3.18 <!-- L:fr-rank:shifted:50D:10x5000:ILSMGWO --> con D = 50) <!-- C:C-30 -->. El rango es relativo a los seis algoritmos: cambiar el conjunto de variantes cambiaría los rangos.

**Tabla {TAB:ph_shifted}. Post hoc de Holm en funciones desplazadas (*post hoc*, P2): $p$ ajustado de cada competidor frente a ILSMGWO como control, dentro de cada celda. "+": ILSMGWO es significativamente mejor ($p$ ajustado < 0.05 <!-- L:design:alpha -->); "−": significativamente peor (en las celdas mostradas no hay ninguna). Prueba: z de diferencias de rangos medios de Friedman; corrección: Holm dentro de la celda; α = 0.05 <!-- L:design:alpha -->; sin tamaño de efecto. Se muestran los perfiles 10×5000, 200×250 y 5000×10.**

| perfil, D | GWO | ILSM-noUpd | ILSM-noMem | ILSM-lin | ILSM-lin-noMem |
|:--|--:|--:|--:|--:|--:|
| 10×5000, D = 10 | 7.4e-05 + | 0.72 | 0.72 | 0.26 | 0.091 |
| 10×5000, D = 20 | 0.05 | 0.34 | 0.34 | 0.012 + | 0.0048 + |
| 10×5000, D = 30 | 0.91 | 0.51 | 0.51 | 0.0021 + | 0.0084 + |
| 10×5000, D = 50 | 0.42 | 0.42 | 0.27 | 0.031 + | 0.42 |
| 10×5000, D = 80 | 0.51 | 0.51 | 0.21 | 0.015 + | 0.42 |
| 10×5000, D = 120 | 0.51 | 0.51 | 0.44 | 0.022 + | 0.51 |
| 200×250, D = 10 | 9.6e-05 + | 0.85 | 0.85 | 0.76 | 0.39 |
| 200×250, D = 20 | 0.00053 + | 0.51 | 0.16 | 0.51 | 0.51 |
| 200×250, D = 30 | 0.0021 + | 0.27 | 0.27 | 0.43 | 0.28 |
| 200×250, D = 50 | 0.01 + | 0.091 | 0.34 | 0.34 | 0.091 |
| 200×250, D = 80 | 0.34 | 0.12 | 0.26 | 0.34 | 0.044 + |
| 200×250, D = 120 | 0.34 | 0.091 | 0.33 | 0.34 | 0.01 + |
| 5000×10, D = 10 | 0.72 | 0.013 + | 0.00068 + | 1 | 4.4e-05 + |
| 5000×10, D = 20 | 0.61 | 0.0091 + | 9.9e-05 + | 0.91 | 2.6e-05 + |
| 5000×10, D = 30 | 0.42 | 0.00051 + | 3.5e-05 + | 0.43 | 1.5e-06 + |
| 5000×10, D = 50 | 0.42 | 0.0008 + | 3.8e-06 + | 0.42 | 1.5e-06 + |
| 5000×10, D = 80 | 0.85 | 0.0043 + | 0.0011 + | 0.85 | 2.7e-06 + |
| 5000×10, D = 120 | 0.72 | 0.0019 + | 2.1e-05 + | 0.72 | 4.8e-06 + |

**Tabla {TAB:ph_cec}. Post hoc de Holm en CEC2014 (*post hoc*, P2): $p$ ajustado de cada competidor frente a ILSMGWO como control, dentro de cada celda. "+": ILSMGWO es significativamente mejor ($p$ ajustado < 0.05 <!-- L:design:alpha -->). Prueba: z de diferencias de rangos medios de Friedman; corrección: Holm dentro de la celda; α = 0.05 <!-- L:design:alpha -->; sin tamaño de efecto. Se muestran los perfiles 10×5000, 200×250 y 5000×10.**

| perfil, D | GWO | ILSM-noUpd | ILSM-noMem | ILSM-lin | ILSM-lin-noMem |
|:--|--:|--:|--:|--:|--:|
| 10×5000, D = 10 | 0.00097 + | 0.89 | 0.72 | 0.72 | 0.34 |
| 10×5000, D = 20 | 0.11 | 0.78 | 0.29 | 0.19 | 0.044 + |
| 10×5000, D = 30 | 0.082 | 0.091 | 0.89 | 0.043 + | 0.0028 + |
| 10×5000, D = 50 | 1 | 1 | 1 | 0.00017 + | 0.001 + |
| 10×5000, D = 100 | 0.077 | 0.24 | 0.063 | 9.4e-05 + | 0.063 |
| 200×250, D = 10 | 0.00048 + | 0.45 | 0.97 | 0.44 | 0.2 |
| 200×250, D = 20 | 0.013 + | 0.78 | 0.45 | 0.78 | 0.68 |
| 200×250, D = 30 | 0.0075 + | 0.39 | 0.39 | 0.39 | 0.052 |
| 200×250, D = 50 | 0.0036 + | 0.16 | 0.94 | 0.34 | 0.006 + |
| 200×250, D = 100 | 0.0047 + | 0.0047 + | 0.63 | 0.026 + | 1.6e-06 + |
| 5000×10, D = 10 | 0.86 | 0.00022 + | 3e-07 + | 0.67 | 3e-07 + |
| 5000×10, D = 20 | 0.74 | 0.00058 + | 1.8e-08 + | 0.74 | 1.6e-11 + |
| 5000×10, D = 30 | 0.43 | 4.1e-05 + | 8.7e-10 + | 0.43 | 2.2e-12 + |
| 5000×10, D = 50 | 0.9 | 0.00019 + | 6.3e-07 + | 0.9 | 6.8e-11 + |
| 5000×10, D = 100 | 1 | 0.0013 + | 9.1e-08 + | 1 | 1.1e-09 + |

**Tabla {TAB:ph_math}. Post hoc de Holm en math sin desplazar (*post hoc*, P2): $p$ ajustado de cada competidor frente a ILSMGWO como control, dentro de cada celda. "+": ILSMGWO es significativamente mejor ($p$ ajustado < 0.05 <!-- L:design:alpha -->). Prueba: z de diferencias de rangos medios de Friedman; corrección: Holm dentro de la celda; α = 0.05 <!-- L:design:alpha -->; sin tamaño de efecto. Se muestran los perfiles 10×5000, 200×250 y 5000×10.**

| perfil, D | GWO | ILSM-noUpd | ILSM-noMem | ILSM-lin | ILSM-lin-noMem |
|:--|--:|--:|--:|--:|--:|
| 10×5000, D = 10 | 0.52 | 0.69 | 0.69 | 0.69 | 0.0021 + |
| 10×5000, D = 20 | 0.94 | 1 | 1 | 0.0042 + | 0.00047 + |
| 10×5000, D = 30 | 0.96 | 0.48 | 0.96 | 0.011 + | 5.7e-07 + |
| 10×5000, D = 50 | 0.9 | 0.75 | 0.75 | 0.0056 + | 2.2e-06 + |
| 10×5000, D = 80 | 1 | 1 | 0.18 | 0.034 + | 8.4e-07 + |
| 10×5000, D = 120 | 0.46 | 0.46 | 7.6e-05 + | 0.0099 + | 3.9e-09 + |
| 200×250, D = 10 | 0.44 | 1 | 0.52 | 1 | 0.52 |
| 200×250, D = 20 | 0.95 | 0.77 | 0.19 | 0.77 | 0.49 |
| 200×250, D = 30 | 0.73 | 0.19 | 0.25 | 0.38 | 0.02 + |
| 200×250, D = 50 | 0.97 | 0.21 | 0.97 | 0.97 | 0.00043 + |
| 200×250, D = 80 | 0.71 | 0.3 | 0.71 | 0.56 | 0.0019 + |
| 200×250, D = 120 | 0.92 | 0.28 | 0.95 | 0.42 | 5.2e-05 + |
| 5000×10, D = 10 | 0.97 | 0.018 + | 4.5e-06 + | 0.63 | 4.5e-06 + |
| 5000×10, D = 20 | 1 | 0.0067 + | 1.9e-08 + | 1 | 5.7e-08 + |
| 5000×10, D = 30 | 0.81 | 0.00056 + | 4.1e-11 + | 0.81 | 4.1e-11 + |
| 5000×10, D = 50 | 0.74 | 0.00043 + | 6.3e-11 + | 0.74 | 5.3e-12 + |
| 5000×10, D = 80 | 1 | 0.0043 + | 7.4e-08 + | 1 | 4.9e-11 + |
| 5000×10, D = 120 | 1 | 0.025 + | 1.2e-07 + | 1 | 1.1e-09 + |

El recuento del post hoc sugiere que, dentro de la celda, ILSMGWO es significativamente mejor que GWO en 28 <!-- L:ph-sig:shifted:GWO --> de 60 <!-- L:ph-cells:shifted --> celdas de desplazadas, en 27 <!-- L:ph-sig:cec:GWO --> de 50 <!-- L:ph-cells:cec --> de CEC2014 y en 0 <!-- L:ph-sig:math:GWO --> de 60 <!-- L:ph-cells:math --> de math, y que en ninguna celda es significativamente peor (0 <!-- L:ph-sig-worse:shifted:GWO --> en desplazadas, 0 <!-- L:ph-sig-worse:cec:GWO --> en CEC2014 y 0 <!-- L:ph-sig-worse:math:GWO --> en math); no incluye tamaño de efecto <!-- C:C-32 -->. En las tablas mostradas, las celdas con "+" frente a GWO están en 10×5000 y 200×250 con D bajo y no hay ninguna con 5000×10; por ejemplo, el $p$ ajustado es 7.44e-05 <!-- L:ph-p:shifted:10D:10x5000:GWO --> con D = 10 y 10×5000, y 0.0501 <!-- L:ph-p:shifted:20D:10x5000:GWO --> con D = 20 y 10×5000, ya sin llegar a α <!-- C:C-32 -->.

Frente a ILSM-noMem, ILSMGWO nunca es significativamente peor en ninguna celda de las tres suites (0 <!-- L:ph-sig-worse:shifted:ILSM-noMem --> en desplazadas, 0 <!-- L:ph-sig-worse:cec:ILSM-noMem --> en CEC2014 y 0 <!-- L:ph-sig-worse:math:ILSM-noMem --> en math), y con 5000×10 es significativamente mejor en todas las celdas: 6 <!-- L:ph-sig-prof:shifted:5000x10:ILSM-noMem --> de 6 <!-- L:ph-cells-prof:shifted:5000x10 --> en desplazadas, 5 <!-- L:ph-sig-prof:cec:5000x10:ILSM-noMem --> de 5 <!-- L:ph-cells-prof:cec:5000x10 --> en CEC2014 y 6 <!-- L:ph-sig-prof:math:5000x10:ILSM-noMem --> de 6 <!-- L:ph-cells-prof:math:5000x10 --> en math <!-- C:C-33 -->. "Nunca significativamente peor" no es equivalencia, y su alcance es ILSM-noMem: frente a ILSM-noUpd, en math ILSMGWO es significativamente peor en 1 <!-- L:ph-sig-worse:math:ILSM-noUpd --> celda <!-- C:C-33 -->.

#### 5.2.3 Por qué las dos lecturas difieren

**Tabla {TAB:lectura_doble}. Las dos lecturas juntas, por suite (*post hoc*, P2 y P3). Post hoc de Friedman: Holm dentro de la celda, ILSMGWO como control frente a GWO. Nivel suite: Wilcoxon sobre medianas por problema con Holm sobre las celdas D × perfil de la suite. α = 0.05 <!-- L:design:alpha -->. Los recuentos cuentan celdas D × perfil de cada suite y no son una prueba sobre la suite.**

| Suite | Post hoc de Friedman: celdas con ILSMGWO mejor que GWO | Post hoc: celdas con ILSMGWO peor que GWO | Nivel suite: celdas significativas | Piso del $p$ ajustado de nivel suite |
|:--|--:|--:|--:|--:|
| Desplazadas | 28 <!-- L:ph-sig:shifted:GWO --> de 60 <!-- L:ph-cells:shifted --> | 0 <!-- L:ph-sig-worse:shifted:GWO --> de 60 <!-- L:ph-cells:shifted --> | 0 <!-- L:sl-sig:shifted --> de 60 <!-- L:sl-cells:shifted --> | 0.0586 <!-- L:sl-floor:shifted --> |
| CEC2014 | 27 <!-- L:ph-sig:cec:GWO --> de 50 <!-- L:ph-cells:cec --> | 0 <!-- L:ph-sig-worse:cec:GWO --> de 50 <!-- L:ph-cells:cec --> | 2 <!-- L:sl-sig:cec --> de 50 <!-- L:sl-cells:cec --> | 9.31e-08 <!-- L:sl-floor:cec --> |
| Math | 0 <!-- L:ph-sig:math:GWO --> de 60 <!-- L:ph-cells:math --> | 0 <!-- L:ph-sig-worse:math:GWO --> de 60 <!-- L:ph-cells:math --> | 0 <!-- L:sl-sig:math --> de 60 <!-- L:sl-cells:math --> | 2.79e-08 <!-- L:sl-floor:math --> |

Las lecturas no se contradicen, porque responden preguntas distintas.

1. **Tamaño de la familia.** El Holm del post hoc corrige dentro de la celda, con las pocas comparaciones del control frente a los demás algoritmos, y el menor $p$ se multiplica por ese número. El Holm de nivel suite corrige sobre 60 <!-- L:sl-cells:shifted --> o 50 <!-- L:sl-cells:cec --> celdas. Son hipótesis y familias distintas, y no hay corrección entre las celdas del post hoc <!-- C:C-32 -->.
2. **Estadístico.** El post hoc usa diferencias de rangos medios de seis algoritmos a la vez, así que el rango de GWO depende de dónde caen las otras variantes: por ejemplo GWO es el último de los seis, con rango 5.91 <!-- L:fr-rank:shifted:10D:10x5000:GWO -->, en D = 10 y 10×5000 <!-- C:C-30 -->. El nivel suite es un Wilcoxon exacto por pares y solo compara ILSMGWO con GWO.
3. **Piso con n = 11.** En desplazadas el piso de $p$ ajustado es 0.0586 <!-- L:sl-floor:shifted --> porque $2/2^{n}\times m > 0.05$, con n = 11 <!-- L:sl-nmin:shifted --> problemas y m = 60 <!-- L:sl-cells:shifted --> celdas; el post hoc no tiene ese piso. En CEC2014 y math el piso no limita (9.31e-08 <!-- L:sl-floor:cec --> y 2.79e-08 <!-- L:sl-floor:math -->), así que ahí la diferencia viene de la familia y del estadístico <!-- C:C-29 -->.

Ninguna de las dos lecturas autoriza a escribir que ILSMGWO es mejor que GWO en la suite, ni que no hay diferencia: a nivel suite la diferencia es significativa en 2 <!-- L:sl-sig:cec --> de 50 <!-- L:sl-cells:cec --> celdas de CEC2014, y en desplazadas el piso es de potencia <!-- C:C-27 --><!-- C:C-29 -->.

### 5.3 Desempeño en el tiempo (ECDF/AUC, *post hoc*)

Esta subsección es descriptiva y no incluye pruebas (P1, §4.5.3). La ECDF da la fracción de combinaciones (problema, corrida, objetivo) resueltas en función de las evaluaciones, con 51 <!-- L:design:p1-targets --> objetivos log-espaciados de 1e2 <!-- L:design:p1-target-high --> a 1e-8 <!-- L:design:p1-target-low --> sobre el error $f - f^*$; la AUC es el área bajo esa curva. Una diferencia de AUC menor que 0.02 <!-- L:design:auc-tie --> se lee como empate práctico. Los perfiles de figura son 10×5000, 200×250 y 5000×10, por bloque suite × D × perfil: 60 <!-- L:auc-blocks:shifted --> bloques en desplazadas, 50 <!-- L:auc-blocks:cec --> en CEC2014 y 60 <!-- L:auc-blocks:math --> en math. Se grafica un punto por época más el punto inicial, de modo que los perfiles con pocas épocas dan curvas gruesas. Math excluye las funciones de óptimo no verificado y la función ruidosa; ingeniería no entra.

#### 5.3.1 Funciones desplazadas

![ECDF de seis algoritmos en funciones desplazadas, por D (filas) y perfil 10×5000, 200×250 y 5000×10 (columnas)](figures/fig_ecdf_shifted.png)

*Figura {FIG:fig_ecdf_shifted}. ECDF (fracción resuelta frente a evaluaciones, escala logarítmica) de ILSMGWO, GWO, ILSM-noUpd, ILSM-noMem, ILSM-lin e ILSM-lin-noMem en funciones desplazadas, con 51 <!-- L:design:p1-targets --> objetivos de 1e2 <!-- L:design:p1-target-high --> a 1e-8 <!-- L:design:p1-target-low --> sobre $f - f^*$. Un panel por D y perfil. Análisis *post hoc* descriptivo: sin prueba, sin corrección y sin α; el efecto se mide con la diferencia de AUC (Tabla {TAB:auc_shifted}). Las curvas se resumen con la AUC de la tabla siguiente.*

**Tabla {TAB:auc_shifted}. AUC de la ECDF en funciones desplazadas, por D y perfil, para ILSMGWO, ILSM-noMem y GWO (*post hoc*, P1). Descriptiva: sin prueba, sin corrección y sin α. Una diferencia menor que 0.02 <!-- L:design:auc-tie --> es un empate práctico. Se muestran los perfiles 10×5000, 200×250 y 5000×10.**

| D | 10×5000 ILSMGWO | 10×5000 ILSM-noMem | 10×5000 GWO | 200×250 ILSMGWO | 200×250 ILSM-noMem | 200×250 GWO | 5000×10 ILSMGWO | 5000×10 ILSM-noMem | 5000×10 GWO |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 10 | 0.166 | 0.165 | 0.140 | 0.324 | 0.328 | 0.141 | 0.276 | 0.115 | 0.123 |
| 20 | 0.088 | 0.093 | 0.087 | 0.215 | 0.241 | 0.092 | 0.179 | 0.066 | 0.078 |
| 30 | 0.065 | 0.068 | 0.067 | 0.155 | 0.184 | 0.077 | 0.124 | 0.050 | 0.063 |
| 50 | 0.045 | 0.047 | 0.046 | 0.086 | 0.110 | 0.058 | 0.067 | 0.036 | 0.047 |
| 80 | 0.032 | 0.033 | 0.032 | 0.052 | 0.062 | 0.044 | 0.038 | 0.024 | 0.034 |
| 120 | 0.024 | 0.024 | 0.024 | 0.037 | 0.042 | 0.034 | 0.027 | 0.017 | 0.028 |

En los perfiles 200×250 y 5000×10 con D ≤ 50, ILSMGWO resuelve más combinaciones por unidad de presupuesto que GWO: con 200×250 y D = 10 la AUC es 0.324 <!-- L:auc:shifted:10D:200x250:ILSMGWO --> frente a 0.141 <!-- L:auc:shifted:10D:200x250:GWO --> (diferencia 0.183 <!-- L:auc-diff:shifted:10D:200x250 -->), y con 5000×10 y D = 10 la diferencia es 0.153 <!-- L:auc-diff:shifted:10D:5000x10 --> <!-- C:C-34 -->. ILSMGWO supera a GWO en más de 0.02 <!-- L:design:auc-tie --> en 10 <!-- L:auc-count:shifted:10D:ilsm --> de los 10 <!-- L:design:profiles --> bloques de D = 10, en 9 <!-- L:auc-count:shifted:20D:ilsm --> de D = 20, en 8 <!-- L:auc-count:shifted:30D:ilsm --> de D = 30 y en 6 <!-- L:auc-count:shifted:50D:ilsm --> de D = 50, y GWO no la supera en ningún bloque con esos D <!-- C:C-34 -->; en total son 33 <!-- L:auc-count:shifted:all:ilsm --> de 60 <!-- L:auc-blocks:shifted --> bloques, con 0 <!-- L:auc-count:shifted:all:gwo --> a favor de GWO (resumen de conteo sobre D, no prueba) <!-- C:C-34 -->. Con D = 80 y D = 120 todos los bloques empatan (10 <!-- L:auc-count:shifted:80D:tie --> y 10 <!-- L:auc-count:shifted:120D:tie --> de 10 <!-- L:design:profiles -->): la mayor diferencia es 0.016 <!-- L:auc-diff:shifted:80D:1000x50 --> con D = 80 y 0.007 <!-- L:auc-diff:shifted:120D:1000x50 --> con D = 120, con 1000×50 <!-- C:C-34 -->.

Hay contrapartes. Con 10×5000, ILSMGWO y GWO empatan en 5 <!-- L:auc-count:shifted:10x5000:tie --> bloques (uno por D) y ILSMGWO supera a GWO en 1 <!-- L:auc-count:shifted:10x5000:ilsm --> (resumen de conteo por perfil sobre D, no prueba) <!-- C:C-34 -->. La Tabla {TAB:auc_shifted} incluye la AUC de ILSM-noMem, y ahí hay otra caída. Con 200×250, la AUC de ILSM-noMem supera a la de ILSMGWO en más de 0.02 <!-- L:design:auc-tie --> con D = 20 (0.241 <!-- L:auc:shifted:20D:200x250:ILSM-noMem --> frente a 0.215 <!-- L:auc:shifted:20D:200x250:ILSMGWO -->, diferencia 0.026 <!-- L:auc-diff-abl:shifted:20D:200x250:ILSM-noMem -->), con D = 30 (0.184 <!-- L:auc:shifted:30D:200x250:ILSM-noMem --> frente a 0.155 <!-- L:auc:shifted:30D:200x250:ILSMGWO -->, 0.029 <!-- L:auc-diff-abl:shifted:30D:200x250:ILSM-noMem -->) y con D = 50 (0.110 <!-- L:auc:shifted:50D:200x250:ILSM-noMem --> frente a 0.086 <!-- L:auc:shifted:50D:200x250:ILSMGWO -->, 0.024 <!-- L:auc-diff-abl:shifted:50D:200x250:ILSM-noMem -->). Estas diferencias son AUC de la variante menos AUC de ILSMGWO, de signo contrario al de las diferencias con GWO. También con 500×100 y D = 20 la diferencia es de 0.035 <!-- L:auc-diff-abl:shifted:20D:500x100:ILSM-noMem -->, y con 5000×10 el signo se invierte (-0.161 <!-- L:auc-diff-abl:shifted:10D:5000x10:ILSM-noMem --> con D = 10). Con 200×250 y esos D, ILSMGWO queda por debajo de ILSM-noMem en AUC; es una lectura descriptiva, sin prueba, y no la interpretamos más <!-- C:C-58 -->.

#### 5.3.2 CEC2014

![ECDF de seis algoritmos en CEC2014, por D (filas) y perfil 10×5000, 200×250 y 5000×10 (columnas)](figures/fig_ecdf_cec.png)

*Figura {FIG:fig_ecdf_cec}. ECDF de los seis algoritmos en CEC2014 (misma construcción que la Figura {FIG:fig_ecdf_shifted}), con $f^* = 100k$ para la función $F_k$. Análisis *post hoc* descriptivo: sin prueba, sin corrección y sin α; el efecto se mide con la diferencia de AUC (Tabla {TAB:auc_cec}). Todas las curvas se superponen y quedan en una fracción baja: por una limitación del análisis (objetivos congelados), esta figura no distingue a los algoritmos.*

**Tabla {TAB:auc_cec}. AUC de la ECDF en CEC2014, por D y perfil, para ILSMGWO, ILSM-noMem y GWO (*post hoc*, P1). Descriptiva: sin prueba, sin corrección y sin α. Se muestran los perfiles 10×5000, 200×250 y 5000×10. El empate de los 50 <!-- L:auc-blocks:cec --> bloques refleja la elección de objetivos, no paridad entre los algoritmos.**

| D | 10×5000 ILSMGWO | 10×5000 ILSM-noMem | 10×5000 GWO | 200×250 ILSMGWO | 200×250 ILSM-noMem | 200×250 GWO | 5000×10 ILSMGWO | 5000×10 ILSM-noMem | 5000×10 GWO |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 10 | 0.047 | 0.046 | 0.044 | 0.053 | 0.055 | 0.044 | 0.047 | 0.040 | 0.039 |
| 20 | 0.029 | 0.029 | 0.028 | 0.045 | 0.046 | 0.030 | 0.039 | 0.025 | 0.027 |
| 30 | 0.021 | 0.022 | 0.021 | 0.030 | 0.032 | 0.023 | 0.025 | 0.017 | 0.020 |
| 50 | 0.016 | 0.016 | 0.016 | 0.022 | 0.024 | 0.018 | 0.019 | 0.015 | 0.016 |
| 100 | 0.012 | 0.012 | 0.012 | 0.015 | 0.017 | 0.013 | 0.013 | 0.012 | 0.012 |

En CEC2014, los 10 <!-- L:design:profiles --> bloques de cada D empatan (10 <!-- L:auc-count:cec:10D:tie --> con D = 10, 10 <!-- L:auc-count:cec:20D:tie --> con D = 20, 10 <!-- L:auc-count:cec:30D:tie --> con D = 30, 10 <!-- L:auc-count:cec:50D:tie --> con D = 50 y 10 <!-- L:auc-count:cec:100D:tie --> con D = 100), de modo que las 50 <!-- L:auc-blocks:cec --> diferencias de AUC entre ILSMGWO y GWO quedan dentro del umbral de empate (resumen de conteo sobre D: 50 <!-- L:auc-count:cec:all:tie --> empates, 0 <!-- L:auc-count:cec:all:ilsm --> a favor de ILSMGWO y 0 <!-- L:auc-count:cec:all:gwo --> a favor de GWO); la mayor diferencia es 0.019 <!-- L:auc-diff:cec:20D:1000x50 --> <!-- C:C-35 -->. Este resultado es una limitación del análisis y no un resultado sobre los algoritmos. Con los objetivos congelados de 1e2 <!-- L:design:p1-target-high --> a 1e-8 <!-- L:design:p1-target-low -->, entre 0.13 <!-- L:cec-below-1e2:min:ILSMGWO --> y 0.49 <!-- L:cec-below-1e2:max:ILSMGWO --> de las corridas de ILSMGWO por bloque terminan con un error de 1e2 <!-- L:design:p1-target-high --> o menor, y entre 0.13 <!-- L:cec-below-1e2:min:GWO --> y 0.45 <!-- L:cec-below-1e2:max:GWO --> en GWO, pero casi ninguna cruza los objetivos más bajos; por eso la fracción resuelta final no pasa de 0.102 <!-- L:ecdf-final:cec:20D:250x200:ILSMGWO --> y las AUC de la tabla quedan entre 0.012 <!-- L:auc:cec:100D:10x5000:GWO --> y 0.055 <!-- L:auc:cec:10D:200x250:ILSM-noMem --> <!-- C:C-35 -->. El empate de AUC en CEC2014 no contradice las victorias por prueba de §5.1.2 ni el nivel suite de §5.2, y no es evidencia de paridad.

#### 5.3.3 Math sin desplazar

![ECDF de seis algoritmos en math sin desplazar, por D (filas) y perfil 10×5000, 200×250 y 5000×10 (columnas)](figures/fig_ecdf_math.png)

*Figura {FIG:fig_ecdf_math}. ECDF de los seis algoritmos en math sin desplazar (misma construcción que la Figura {FIG:fig_ecdf_shifted}); excluye las funciones de óptimo no verificado y la función ruidosa. Análisis *post hoc* descriptivo: sin prueba, sin corrección y sin α; el efecto se mide con la diferencia de AUC (Tabla {TAB:auc_math}). La figura no separa los grupos de ubicación del óptimo.*

**Tabla {TAB:auc_math}. AUC de la ECDF en math sin desplazar, por D y perfil, para ILSMGWO, ILSM-noMem y GWO (*post hoc*, P1). Descriptiva: sin prueba, sin corrección y sin α. Se muestran los perfiles 10×5000, 200×250 y 5000×10.**

| D | 10×5000 ILSMGWO | 10×5000 ILSM-noMem | 10×5000 GWO | 200×250 ILSMGWO | 200×250 ILSM-noMem | 200×250 GWO | 5000×10 ILSMGWO | 5000×10 ILSM-noMem | 5000×10 GWO |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 10 | 0.316 | 0.293 | 0.303 | 0.465 | 0.460 | 0.439 | 0.441 | 0.222 | 0.448 |
| 20 | 0.191 | 0.181 | 0.178 | 0.359 | 0.355 | 0.315 | 0.339 | 0.155 | 0.349 |
| 30 | 0.151 | 0.142 | 0.142 | 0.292 | 0.291 | 0.264 | 0.279 | 0.130 | 0.316 |
| 50 | 0.120 | 0.109 | 0.111 | 0.216 | 0.205 | 0.213 | 0.205 | 0.111 | 0.280 |
| 80 | 0.101 | 0.091 | 0.094 | 0.160 | 0.143 | 0.180 | 0.169 | 0.103 | 0.243 |
| 120 | 0.086 | 0.076 | 0.080 | 0.133 | 0.108 | 0.155 | 0.143 | 0.092 | 0.221 |

La AUC de math es consistente con que la ventaja en el tiempo de ILSMGWO se concentre en E intermedio y D bajo: con 200×250 y D = 20 la AUC es 0.359 <!-- L:auc:math:20D:200x250:ILSMGWO --> frente a 0.315 <!-- L:auc:math:20D:200x250:GWO --> (0.044 <!-- L:auc-diff:math:20D:200x250 -->) <!-- C:C-36 -->. Los recuentos por D sugieren lo mismo: ILSMGWO supera a GWO en más de 0.02 <!-- L:design:auc-tie --> en 6 <!-- L:auc-count:math:10D:ilsm --> de los 10 <!-- L:design:profiles --> bloques de D = 10, en 8 <!-- L:auc-count:math:20D:ilsm --> de D = 20 y en 6 <!-- L:auc-count:math:30D:ilsm --> de D = 30, y con D ≥ 50 no lo supera en ningún bloque (0 <!-- L:auc-count:math:50D:ilsm --> con D = 50, 0 <!-- L:auc-count:math:80D:ilsm --> con D = 80 y 0 <!-- L:auc-count:math:120D:ilsm --> con D = 120) <!-- C:C-36 -->. GWO supera a ILSMGWO en 2 <!-- L:auc-count:math:50D:gwo --> bloques con D = 50, en 5 <!-- L:auc-count:math:80D:gwo --> con D = 80 y en 6 <!-- L:auc-count:math:120D:gwo --> con D = 120; con 5000×10 la diferencia es de -0.075 <!-- L:auc-diff:math:50D:5000x10 --> con D = 50 y de -0.078 <!-- L:auc-diff:math:120D:5000x10 --> con D = 120, mientras que con D = 10 es -0.007 <!-- L:auc-diff:math:10D:5000x10 -->, un empate práctico <!-- C:C-36 -->. Este patrón es consistente con el de §5.1.3: en math, GWO resuelve más combinaciones con D alto. La AUC no está separada por ubicación del óptimo.

### 5.4 Ablación por partición del presupuesto

Cada contraste de ablación quita o cambia un componente por vez (Tabla {TAB:contrastes}) y se lee por D y por grupo de horizonte. Los grupos son: cortos (E = 10, 25 y 50), intermedios (E = 100, 200, 250 y 500) y largos (E = 1000, 2000 y 5000). Cada celda de la Tabla {TAB:ablacion_shifted} suma W/T/L de los perfiles del grupo en ese D (11 <!-- L:count:problems:shifted:10D --> problemas por perfil en desplazadas). Es un resumen de conteo por D y grupo; la prueba es la de cada celda D × perfil, que está en el Apéndice B. Cada contraste es su propia familia de corrección: no hay corrección entre contrastes, así que no comparamos significancia entre ellos. Las sumas sobre D no se usan. Los W/T/L por D que se citan abajo suman los perfiles de ese D y son conteos de pruebas individuales, no pruebas.

**Tabla {TAB:ablacion_shifted}. W/T/L de cada contraste de ablación en funciones desplazadas, por D y grupo de horizonte (cortos: E = 10 a 50; intermedios: E = 100 a 500; largos: E = 1000 a 5000). Contraste = primer brazo − segundo; W es una prueba en que gana el primer brazo. Prueba: Wilcoxon de rangos con signo pareado por semilla; corrección: Holm por contraste × suite × D × perfil; α = 0.05 <!-- L:design:alpha -->. Cada celda suma los perfiles del grupo en ese D; es un resumen de conteo, no una prueba.**

| contraste | D | cortos (10–50) | intermedios (100–500) | largos (1000–5000) |
|:--|--:|--:|--:|--:|
| noMem − GWO | 10 | 30/3/0 | 44/0/0 | 16/5/12 |
| noMem − GWO | 20 | 31/2/0 | 43/1/0 | 15/6/12 |
| noMem − GWO | 30 | 24/9/0 | 43/1/0 | 15/6/12 |
| noMem − GWO | 50 | 21/10/2 | 40/2/2 | 12/8/13 |
| noMem − GWO | 80 | 16/15/2 | 39/1/4 | 8/7/18 |
| noMem − GWO | 120 | 12/19/2 | 39/0/5 | 8/3/22 |
| full − noMem | 10 | 0/27/6 | 0/43/1 | 12/21/0 |
| full − noMem | 20 | 0/22/11 | 0/28/16 | 16/14/3 |
| full − noMem | 30 | 3/7/23 | 4/21/19 | 18/8/7 |
| full − noMem | 50 | 1/4/28 | 6/15/23 | 23/2/8 |
| full − noMem | 80 | 3/1/29 | 2/17/25 | 24/3/6 |
| full − noMem | 120 | 1/4/28 | 0/12/32 | 25/3/5 |
| full − noUpd | 10 | 0/31/2 | 0/44/0 | 14/19/0 |
| full − noUpd | 20 | 6/25/2 | 11/32/1 | 23/10/0 |
| full − noUpd | 30 | 16/15/2 | 22/21/1 | 23/10/0 |
| full − noUpd | 50 | 19/12/2 | 33/9/2 | 27/5/1 |
| full − noUpd | 80 | 20/11/2 | 39/1/4 | 29/2/2 |
| full − noUpd | 120 | 18/13/2 | 40/0/4 | 31/0/2 |
| noUpd − noMem | 10 | 1/31/1 | 0/36/8 | 10/16/7 |
| noUpd − noMem | 20 | 0/14/19 | 0/25/19 | 11/12/10 |
| noUpd − noMem | 30 | 1/4/28 | 1/14/29 | 14/10/9 |
| noUpd − noMem | 50 | 0/4/29 | 0/7/37 | 14/10/9 |
| noUpd − noMem | 80 | 2/2/29 | 1/3/40 | 16/9/8 |
| noUpd − noMem | 120 | 3/1/29 | 4/0/40 | 17/7/9 |
| full − lin | 10 | 1/31/1 | 1/43/0 | 0/33/0 |
| full − lin | 20 | 16/15/2 | 7/37/0 | 2/31/0 |
| full − lin | 30 | 25/6/2 | 13/31/0 | 3/30/0 |
| full − lin | 50 | 30/1/2 | 25/18/1 | 9/24/0 |
| full − lin | 80 | 29/2/2 | 32/12/0 | 13/20/0 |
| full − lin | 120 | 29/2/2 | 30/14/0 | 11/22/0 |
| noMem − lin-noMem | 10 | 15/18/0 | 7/36/1 | 5/28/0 |
| noMem − lin-noMem | 20 | 26/7/0 | 24/20/0 | 12/21/0 |
| noMem − lin-noMem | 30 | 28/4/1 | 35/9/0 | 17/16/0 |
| noMem − lin-noMem | 50 | 29/3/1 | 40/3/1 | 21/12/0 |
| noMem − lin-noMem | 80 | 31/2/0 | 40/4/0 | 22/11/0 |
| noMem − lin-noMem | 120 | 30/3/0 | 41/1/2 | 24/9/0 |
| lin-noMem − GWO | 10 | 27/6/0 | 40/4/0 | 11/10/12 |
| lin-noMem − GWO | 20 | 20/13/0 | 43/1/0 | 10/10/13 |
| lin-noMem − GWO | 30 | 11/12/10 | 40/4/0 | 7/10/16 |
| lin-noMem − GWO | 50 | 0/11/22 | 19/22/3 | 3/7/23 |
| lin-noMem − GWO | 80 | 0/0/33 | 0/21/23 | 0/6/27 |
| lin-noMem − GWO | 120 | 0/1/32 | 0/1/43 | 0/0/33 |

Las tablas equivalentes de CEC2014, math e ingeniería están en el Apéndice C. Abajo, las cifras de esas suites se citan por D.

#### 5.4.1 *schedule_only*: ILSM-noMem frente a GWO

Este contraste mide el efecto conjunto de la distancia $\lvert L - x\rvert$ y la planificación, sin memoria. Por D y grupo de horizonte (Tabla {TAB:ablacion_shifted}), ILSM-noMem gana a GWO en desplazadas con horizontes cortos e intermedios en todos los D: con D = 10 el resultado es 30/3/0 <!-- L:wtl-grp:schedule_only:shifted:10D:corto --> en cortos y 44/0/0 <!-- L:wtl-grp:schedule_only:shifted:10D:interm --> en intermedios. Con horizontes largos el resultado es mixto con D = 10 (16/5/12 <!-- L:wtl-grp:schedule_only:shifted:10D:largo -->) y desfavorable con D = 120 (8/3/22 <!-- L:wtl-grp:schedule_only:shifted:120D:largo -->) <!-- C:C-51 -->. Los grupos son resúmenes de conteo, no pruebas. Con E = 5000, la variante sin memoria pierde todas las pruebas de desplazadas en cada D (primera columna de la Tabla {TAB:interaccion}; por ejemplo 0/0/11 <!-- L:wtl:schedule_only:shifted:10D:5000x10 --> con D = 10 y 0/0/11 <!-- L:wtl:schedule_only:shifted:120D:5000x10 --> con D = 120), lo que es consistente con que la planificación sin memoria no baste con horizontes largos <!-- C:C-22 -->. Con E = 2000 pierde en D alto en desplazadas (0/6/5 <!-- L:wtl:schedule_only:shifted:80D:2000x25 --> con D = 80 y 0/2/9 <!-- L:wtl:schedule_only:shifted:120D:2000x25 --> con D = 120) y en CEC2014 con D = 100 (0/15/15 <!-- L:wtl:schedule_only:cec:100D:2000x25 -->) <!-- C:C-47 -->.

Fuera de desplazadas, *schedule_only* también pierde, pero solo con D alto. En CEC2014 con D = 100 y horizontes largos el resultado es 14/28/48 <!-- L:wtl-grp:schedule_only:cec:100D:largo -->, con más derrotas que victorias; con D = 50 es 15/33/42 <!-- L:wtl-grp:schedule_only:cec:50D:largo -->, con más derrotas que victorias pero sin llegar a la mitad de las pruebas. En math, cuya tabla mezcla los grupos de ubicación del óptimo (§4.2.3), con D = 50 el resultado es 21/34/50 <!-- L:wtl-grp:schedule_only:math:50D:corto --> en cortos, 44/29/67 <!-- L:wtl-grp:schedule_only:math:50D:interm --> en intermedios y 18/20/67 <!-- L:wtl-grp:schedule_only:math:50D:largo --> en largos, y con D = 120 es 14/21/61 <!-- L:wtl-grp:schedule_only:math:120D:corto -->, 29/24/75 <!-- L:wtl-grp:schedule_only:math:120D:interm --> y 20/9/67 <!-- L:wtl-grp:schedule_only:math:120D:largo -->, con más derrotas que la mitad de las pruebas en los tres grupos. Con horizontes largos, la ventaja de ILSM-noMem sobre GWO es, por tanto, un resultado de desplazadas: no se observa en CEC2014 con D = 50 y 100 ni en math con D = 50 y 120 <!-- C:C-57 -->.

#### 5.4.2 *memory_total*: ILSMGWO frente a ILSM-noMem

**Tabla {TAB:interaccion}. Tabla 2 × 2 de planificación y memoria en funciones desplazadas, por D, con E = 5000 (5000×10) y E = 2000 (2000×25). *schedule_only* = ILSM-noMem − GWO; *memory_total* = ILSMGWO − ILSM-noMem; "ILSMGWO frente a GWO" = *main*. Cada celda es W/T/L desde el primer brazo (11 <!-- L:count:problems:shifted:10D --> problemas). Prueba: Wilcoxon de rangos con signo pareado por semilla; corrección: Holm por contraste × suite × D × perfil; α = 0.05 <!-- L:design:alpha -->. No hay prueba formal de interacción entre los dos componentes.**

| D | *schedule_only* 5000×10 | ILSMGWO frente a GWO 5000×10 | *memory_total* 5000×10 | *schedule_only* 2000×25 | ILSMGWO frente a GWO 2000×25 | *memory_total* 2000×25 |
|:--|--:|--:|--:|--:|--:|--:|
| 10 | 0/0/11 <!-- L:wtl:schedule_only:shifted:10D:5000x10 --> | 7/0/4 <!-- L:wtl:main:shifted:10D:5000x10 --> | 9/2/0 <!-- L:wtl:memory_total:shifted:10D:5000x10 --> | 7/3/1 <!-- L:wtl:schedule_only:shifted:10D:2000x25 --> | 6/4/1 <!-- L:wtl:main:shifted:10D:2000x25 --> | 3/8/0 <!-- L:wtl:memory_total:shifted:10D:2000x25 --> |
| 20 | 0/0/11 <!-- L:wtl:schedule_only:shifted:20D:5000x10 --> | 7/2/2 <!-- L:wtl:main:shifted:20D:5000x10 --> | 10/1/0 <!-- L:wtl:memory_total:shifted:20D:5000x10 --> | 7/3/1 <!-- L:wtl:schedule_only:shifted:20D:2000x25 --> | 7/2/2 <!-- L:wtl:main:shifted:20D:2000x25 --> | 5/5/1 <!-- L:wtl:memory_total:shifted:20D:2000x25 --> |
| 30 | 0/0/11 <!-- L:wtl:schedule_only:shifted:30D:5000x10 --> | 8/0/3 <!-- L:wtl:main:shifted:30D:5000x10 --> | 8/3/0 <!-- L:wtl:memory_total:shifted:30D:5000x10 --> | 6/4/1 <!-- L:wtl:schedule_only:shifted:30D:2000x25 --> | 7/1/3 <!-- L:wtl:main:shifted:30D:2000x25 --> | 7/1/3 <!-- L:wtl:memory_total:shifted:30D:2000x25 --> |
| 50 | 0/0/11 <!-- L:wtl:schedule_only:shifted:50D:5000x10 --> | 7/0/4 <!-- L:wtl:main:shifted:50D:5000x10 --> | 10/1/0 <!-- L:wtl:memory_total:shifted:50D:5000x10 --> | 3/7/1 <!-- L:wtl:schedule_only:shifted:50D:2000x25 --> | 7/0/4 <!-- L:wtl:main:shifted:50D:2000x25 --> | 7/0/4 <!-- L:wtl:memory_total:shifted:50D:2000x25 --> |
| 80 | 0/0/11 <!-- L:wtl:schedule_only:shifted:80D:5000x10 --> | 7/0/4 <!-- L:wtl:main:shifted:80D:5000x10 --> | 10/1/0 <!-- L:wtl:memory_total:shifted:80D:5000x10 --> | 0/6/5 <!-- L:wtl:schedule_only:shifted:80D:2000x25 --> | 7/0/4 <!-- L:wtl:main:shifted:80D:2000x25 --> | 7/2/2 <!-- L:wtl:memory_total:shifted:80D:2000x25 --> |
| 120 | 0/0/11 <!-- L:wtl:schedule_only:shifted:120D:5000x10 --> | 7/0/4 <!-- L:wtl:main:shifted:120D:5000x10 --> | 10/1/0 <!-- L:wtl:memory_total:shifted:120D:5000x10 --> | 0/2/9 <!-- L:wtl:schedule_only:shifted:120D:2000x25 --> | 7/0/4 <!-- L:wtl:main:shifted:120D:2000x25 --> | 8/1/2 <!-- L:wtl:memory_total:shifted:120D:2000x25 --> |

En desplazadas, la memoria completa gana con horizontes largos y, con D ≥ 20, pierde con cortos; en math con D alto ocurre lo contrario con cortos. Con E = 5000 gana más pruebas de las que pierde en cada D de las tres suites (columna *memory_total* 5000×10 de la Tabla {TAB:interaccion}): en desplazadas va de 8/3/0 <!-- L:wtl:memory_total:shifted:30D:5000x10 --> con D = 30 a 10/1/0 <!-- L:wtl:memory_total:shifted:20D:5000x10 --> con D = 20; en CEC2014, de 16/14/0 <!-- L:wtl:memory_total:cec:10D:5000x10 --> con D = 10 a 24/5/1 <!-- L:wtl:memory_total:cec:20D:5000x10 --> con D = 20; y en math, de 23/13/0 <!-- L:wtl:memory_total:math-all:10D:5000x10 --> con D = 10 a 29/6/0 <!-- L:wtl:memory_total:math-all:30D:5000x10 --> con D = 30 <!-- C:C-17 -->. Con E = 2000 gana la mayoría de las pruebas en D alto, con 8/1/2 <!-- L:wtl:memory_total:shifted:120D:2000x25 --> en desplazadas con D = 120 y 22/6/2 <!-- L:wtl:memory_total:cec:100D:2000x25 --> en CEC2014 con D = 100, donde la planificación sola pierde frente a GWO (0/2/9 <!-- L:wtl:schedule_only:shifted:120D:2000x25 --> y 0/15/15 <!-- L:wtl:schedule_only:cec:100D:2000x25 -->) <!-- C:C-47 -->. Con D bajo y E = 2000 el efecto es mixto: 3/8/0 <!-- L:wtl:memory_total:shifted:10D:2000x25 --> en desplazadas con D = 10 <!-- C:C-47 -->.

Con horizontes cortos la memoria pierde en desplazadas con D ≥ 20: con 50×1000 el resultado es 0/1/10 <!-- L:wtl:memory_total:shifted:50D:50x1000 --> con D = 50 y 0/1/10 <!-- L:wtl:memory_total:shifted:120D:50x1000 --> con D = 120 <!-- C:C-18 -->. Por grupo de horizonte, con D = 120 el resultado en cortos es 1/4/28 <!-- L:wtl-grp:memory_total:shifted:120D:corto -->, y con D = 10 casi todo empata en cortos (0/27/6 <!-- L:wtl-grp:memory_total:shifted:10D:corto -->) <!-- C:C-18 -->. En math, cuya tabla mezcla los grupos de ubicación del óptimo, la memoria gana también con horizontes cortos con D alto: 31/47/21 <!-- L:wtl-grp:memory_total:math:80D:corto --> con D = 80 y 45/35/16 <!-- L:wtl-grp:memory_total:math:120D:corto --> con D = 120 <!-- C:C-59 -->. Por eso el patrón "la memoria pierde con horizontes cortos" se limita a desplazadas con D ≥ 20. El resultado por grupo en intermedios y largos está en la Tabla {TAB:ablacion_shifted}; el de CEC2014, math e ingeniería, en el Apéndice C; y el W/T/L por perfil de cada contraste, en el Apéndice B. No lo interpretamos por grupo más allá de lo dicho.

#### 5.4.3 *adaptation* y *cauchy*: aprendizaje y ruido

*adaptation* (ILSMGWO frente a ILSM-noUpd) aísla el aprendizaje de $M_f$. Gana más pruebas de las que pierde en todos los D de desplazadas, y la ventaja crece con D: 14/94/2 <!-- L:wtl-d:adaptation:shifted:10D --> con D = 10, 79/26/5 <!-- L:wtl-d:adaptation:shifted:50D --> con D = 50 y 89/13/8 <!-- L:wtl-d:adaptation:shifted:120D --> con D = 120; en CEC2014 con D = 100 es 157/129/14 <!-- L:wtl-d:adaptation:cec:100D --> <!-- C:C-20 -->.

*cauchy* (ILSM-noUpd frente a ILSM-noMem) aísla el ruido Cauchy de los factores sin aprendizaje. En desplazadas con D ≥ 30 pierde la mayoría de las pruebas: 14/21/75 <!-- L:wtl-d:cauchy:shifted:50D --> con D = 50 y 24/8/78 <!-- L:wtl-d:cauchy:shifted:120D --> con D = 120 <!-- C:C-19 -->. Leídos juntos, el efecto neto de la memoria es consistente con un balance entre el costo del ruido y el beneficio del aprendizaje, que en desplazadas solo resulta favorable con horizontes largos <!-- C:C-21 -->; esa lectura no se prueba con estos contrastes.

#### 5.4.4 *schedule_mem* y *schedule_nomem*: planificación con y sin memoria

*schedule_nomem* (ILSM-noMem frente a ILSM-lin-noMem) añade la planificación a la variante sin memoria. Casi no produce pérdidas (el D con más derrotas es math con D = 10, 54/287/19 <!-- L:wtl-d:schedule_nomem:math-all:10D -->) y gana la mayoría de las pruebas en desplazadas con D ≥ 20, en CEC2014 con D ≥ 50 y en math con D ≥ 30: 62/48/0 <!-- L:wtl-d:schedule_nomem:shifted:20D --> en desplazadas con D = 20 y 95/13/2 <!-- L:wtl-d:schedule_nomem:shifted:120D --> con D = 120; 220/74/6 <!-- L:wtl-d:schedule_nomem:cec:100D --> en CEC2014 con D = 100; y 215/121/14 <!-- L:wtl-d:schedule_nomem:math-all:50D --> en math con D = 50 <!-- C:C-11 -->. Con D = 10 predominan los empates, en desplazadas (27/82/1 <!-- L:wtl-d:schedule_nomem:shifted:10D -->) y casi por completo en CEC2014 (39/261/0 <!-- L:wtl-d:schedule_nomem:cec:10D -->) <!-- C:C-11 -->.

*schedule_mem* (ILSMGWO frente a ILSM-lin) añade la planificación a la variante con memoria. Gana más pruebas de las que pierde en todos los D de desplazadas, CEC2014 y math, salvo en math con D = 10, y las pérdidas son pocas (el D con más derrotas es math con D = 50, 123/218/9 <!-- L:wtl-d:schedule_mem:math-all:50D -->): 74/34/2 <!-- L:wtl-d:schedule_mem:shifted:80D --> en desplazadas con D = 80 y 141/154/5 <!-- L:wtl-d:schedule_mem:cec:100D --> en CEC2014 con D = 100; en math con D = 10 el resultado es 5/350/5 <!-- L:wtl-d:schedule_mem:math-all:10D -->, casi todo empate <!-- C:C-12 -->. Una de las victorias de CEC2014 con D = 50 y 2000×25 tiene efecto despreciable (1 <!-- L:negl-w:schedule_mem:cec:50D:2000x25 --> victoria con |A12 − 0.5| < 0.06 <!-- L:design:a12-negligible -->) <!-- C:C-12 -->.

**Lectura por grupo de horizonte.** Los dos contrastes están medidos por D y también por grupo de horizonte (Tabla {TAB:ablacion_shifted} y Apéndice C). En desplazadas con D = 120, *schedule_mem* da 29/2/2 <!-- L:wtl-grp:schedule_mem:shifted:120D:corto --> en cortos, 30/14/0 <!-- L:wtl-grp:schedule_mem:shifted:120D:interm --> en intermedios y 11/22/0 <!-- L:wtl-grp:schedule_mem:shifted:120D:largo --> en largos, y *schedule_nomem* da 30/3/0 <!-- L:wtl-grp:schedule_nomem:shifted:120D:corto -->, 41/1/2 <!-- L:wtl-grp:schedule_nomem:shifted:120D:interm --> y 24/9/0 <!-- L:wtl-grp:schedule_nomem:shifted:120D:largo -->; con D = 20, *schedule_mem* da 16/15/2 <!-- L:wtl-grp:schedule_mem:shifted:20D:corto -->, 7/37/0 <!-- L:wtl-grp:schedule_mem:shifted:20D:interm --> y 2/31/0 <!-- L:wtl-grp:schedule_mem:shifted:20D:largo -->. En CEC2014 con D = 100, *schedule_mem* da 56/32/2 <!-- L:wtl-grp:schedule_mem:cec:100D:corto -->, 54/64/2 <!-- L:wtl-grp:schedule_mem:cec:100D:interm --> y 31/58/1 <!-- L:wtl-grp:schedule_mem:cec:100D:largo -->, y *schedule_nomem*, 71/17/2 <!-- L:wtl-grp:schedule_nomem:cec:100D:corto -->, 98/18/4 <!-- L:wtl-grp:schedule_nomem:cec:100D:interm --> y 51/39/0 <!-- L:wtl-grp:schedule_nomem:cec:100D:largo -->; en math con D = 120, *schedule_mem* da 62/30/4 <!-- L:wtl-grp:schedule_mem:math:120D:corto -->, 64/59/5 <!-- L:wtl-grp:schedule_mem:math:120D:interm --> y 16/80/0 <!-- L:wtl-grp:schedule_mem:math:120D:largo -->. Con horizontes largos predominan los empates y las derrotas casi no aparecen; con D = 10 casi todo empata en los tres grupos (por ejemplo *schedule_mem* con 1/31/1 <!-- L:wtl-grp:schedule_mem:shifted:10D:corto -->, 1/43/0 <!-- L:wtl-grp:schedule_mem:shifted:10D:interm --> y 0/33/0 <!-- L:wtl-grp:schedule_mem:shifted:10D:largo -->). Los grupos tienen distinto número de perfiles, y por eso se comparan las ternas completas y no los W crudos. El efecto de la planificación no crece con el horizonte: es menor con horizontes largos que con cortos e intermedios, y no se invierte, aunque la fracción de épocas con $a > 1$ frente a la lineal sí crece con $E$ (67 % <!-- L:sched-a-gt1-pct:10 --> con $E = 10$ y 92 % <!-- L:sched-a-gt1-pct:5000 --> con $E = 5000$, frente a la mitad) <!-- C:C-56 -->. Los grupos son resúmenes de conteo por D, no pruebas.

#### 5.4.5 *invariant*: solo la distancia

*invariant* (ILSM-lin-noMem frente a GWO) cambia solo la distancia, sin planificación ni memoria. En desplazadas gana la mayoría de las pruebas con D = 10 (78/20/12 <!-- L:wtl-d:invariant:shifted:10D -->) y pierde casi todas con D = 80 y D = 120 (0/27/83 <!-- L:wtl-d:invariant:shifted:80D --> y 0/2/108 <!-- L:wtl-d:invariant:shifted:120D -->) <!-- C:C-10 -->. En CEC2014 pierde más de las que gana desde D = 30 (47/178/75 <!-- L:wtl-d:invariant:cec:30D -->) hasta D = 100 (5/108/187 <!-- L:wtl-d:invariant:cec:100D -->) <!-- C:C-10 -->. Por sí sola, la distancia ayuda con D bajo y perjudica con D alto; no sostiene la ventaja de ILSMGWO con D alto <!-- C:C-10 -->.

#### 5.4.6 Interacción entre planificación y memoria

La Tabla {TAB:interaccion} contiene los dos contrastes de la tabla 2 × 2. Con E = 5000, la planificación sin memoria pierde todas las pruebas frente a GWO en desplazadas (primera columna) y con la memoria ILSMGWO gana la mayoría de las pruebas en cada D (segunda columna; por ejemplo 7/0/4 <!-- L:wtl:main:shifted:10D:5000x10 --> con D = 10 y 8/0/3 <!-- L:wtl:main:shifted:30D:5000x10 --> con D = 30), lo que es consistente con que la planificación y la memoria interactúen en este horizonte <!-- C:C-22 -->; no hay prueba formal de interacción, y la lectura se limita a desplazadas con 5000×10 (E = 5000). Con 2000×25 la planificación sin memoria no pierde todas las pruebas (por ejemplo 7/3/1 <!-- L:wtl:schedule_only:shifted:10D:2000x25 --> con D = 10), así que la lectura no se extiende a esa partición <!-- C:C-22 --><!-- ids: wtl:schedule_only:shifted:<D>:5000x10 y wtl:main:shifted:<D>:5000x10 -->.

#### 5.4.7 Resumen visual

![Fracción de pruebas con victoria y con derrota por contraste de ablación y suite, sumando todos los D y todos los perfiles](figures/fig_ablation.png)

*Figura {FIG:fig_ablation}. Fracción de pruebas con W (azul) y con L (naranja) por contraste de ablación y suite. **Suma sobre todos los D y todos los perfiles**; es un resumen visual de conteo, no una prueba, y no sustituye a la Tabla {TAB:ablacion_shifted} ni a las lecturas por D de esta subsección. Prueba: Wilcoxon de rangos con signo pareado por semilla; corrección: Holm por contraste × suite × D × perfil; α = 0.05 <!-- L:design:alpha -->. T no se dibuja. La suma mezcla horizontes de signo opuesto: por ejemplo, *memory_total* pierde con horizontes cortos y gana con largos, y la barra promedia ambos.*

La figura sirve para ver, por suite, qué contrastes tienen más victorias que derrotas y cuáles no, pero no autoriza ninguna lectura por D ni por horizonte.

### 5.5 Dinámica interna

Se usan la planificación (determinista) y las trazas de la ablación. La forma de la planificación, con la fracción de épocas con $a > 1$ <!-- C:C-13 -->, está en la Figura {FIG:fig_schedule} de §3 y no se repite aquí. Con E = 5000, $a$ vale 1.18 <!-- L:sched-a-90:5000 --> al 90 % de la corrida <!-- C:C-14 -->, y en el último 20 % de las épocas su media es 1.030 <!-- L:trace:ILSM-full:5000x10:4:a --> con E = 5000 frente a 0.228 <!-- L:trace:ILSM-full:10x5000:4:a --> con E = 10; con la planificación lineal y E = 5000 es 0.192 <!-- L:trace:ILSM-lin:5000x10:4:a --> <!-- C:C-15 -->. Como $a$ no depende del problema ni de D, promediar esta traza sobre suites y D no cambia el valor. La forma no es un resultado de desempeño; con E = 5000 la planificación sola pierde todas las pruebas frente a GWO en desplazadas (Tabla {TAB:interaccion}), así que su forma no basta por sí sola.

![Factor de memoria medio por porción de la corrida, por perfil, para ILSMGWO e ILSM-lin](figures/fig_memory.png)

*Figura {FIG:fig_memory}. Factor de memoria medio $M_f$ por porción de la corrida (cinco fases de 20 %), por perfil (10 <!-- L:design:profiles --> líneas), para ILSMGWO (rotulado ILSM-full en la figura, izquierda) e ILSM-lin (derecha). Traza descriptiva: promedia sobre problemas, corridas, épocas, suites y todos los D; no hay prueba, corrección ni α. Con ILSM-noUpd, $M_f$ se queda en 0.5 <!-- L:design:memory-init -->, el valor inicial.*

![Tasa de éxito de los movimientos de prueba por porción de la corrida, por perfil, para ILSMGWO, ILSM-lin e ILSM-noUpd](figures/fig_success_phase.png)

*Figura {FIG:fig_success_phase}. Tasa de éxito de los movimientos de prueba (fracción de hijos que mejoran a su padre) por porción de la corrida y perfil, para ILSMGWO (rotulado ILSM-full en la figura), ILSM-lin e ILSM-noUpd. Traza descriptiva: promedia sobre suites y todos los D; no hay prueba, corrección ni α.*

En las trazas agregadas, $M_f$ de ILSMGWO se aleja de 0.5 <!-- L:design:memory-init --> y crece hacia el final de la corrida en los perfiles 10×5000 y 5000×10, y en ILSM-lin llega más alto. Con E = 5000, la tasa de éxito de la última fase es mayor en ILSMGWO que en ILSM-noUpd y en ILSM-lin, y con la planificación lineal casi se anula. Con 200×250 el orden se invierte: en la última fase ILSMGWO queda por debajo de ILSM-lin y de ILSM-noUpd. Es una observación visual de trazas promediadas sobre suites y sobre todos los D, que contradice la regla de no agregar sobre D; no la usamos para sostener ningún mecanismo, y la lectura del balance entre ruido y aprendizaje se apoya solo en los contrastes de §5.4.3. Con ILSMGWO y E ≥ 500, $M_f$ baja en las fases intermedias antes de recuperarse; la causa no está medida. No reproducimos las cifras de estas trazas porque promedian sobre suites y D y no cumplen la regla de no agregar sobre D. PENDIENTE: valores citables de las trazas por suite × D × perfil × fase.

El éxito del movimiento de prueba no equivale a una mejora del mejor global, y la tasa de éxito no mide diversidad.

### 5.6 Misma función sin desplazar y desplazada (E2, *post hoc*)

E2 compara el resultado de ILSMGWO frente a GWO en la misma función sin desplazar (math) y desplazada, para las 8 <!-- L:e2:functions --> funciones que están en las dos suites: Ackley01, Alpine01, ChungReynolds, Csendes, DixonPrice, Griewank, Salomon y Zacharov. La unidad es la celda función × D × perfil; no hay prueba nueva, solo se cruzan los resultados del contraste *main*. Hay 480 <!-- L:e2:cells --> celdas, 80 <!-- L:e2:cells:10D --> por D, y no son independientes: las mismas funciones se repiten en todos los D y perfiles.

**Tabla {TAB:e2}. Resultado de ILSMGWO frente a GWO en las mismas funciones sin desplazar y desplazadas (E2, *post hoc*), por D. Cada D tiene 80 <!-- L:e2:cells:10D --> celdas función × perfil. "Mejora", "igual" y "empeora" cuentan celdas cuyo resultado cambia (L→T, L→W, T→W), no cambia o empeora al desplazar. Descriptiva: usa W/T/L ya calculados por la prueba pareada con Holm (α = 0.05 <!-- L:design:alpha -->); no hay prueba nueva. Efecto: A12 medio de ILSMGWO en cada versión.**

| D | celdas | W/T/L sin desplazar | W/T/L desplazada | mejora | igual | empeora | A12 medio sin desplazar | A12 medio desplazada |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|
| 10 | 80 | 20/43/17 | 65/11/4 | 50 | 28 | 2 | 0.526 | 0.856 |
| 20 | 80 | 16/26/38 | 63/13/4 | 57 | 21 | 2 | 0.385 | 0.838 |
| 30 | 80 | 11/20/49 | 56/16/8 | 59 | 20 | 1 | 0.279 | 0.772 |
| 50 | 80 | 3/7/70 | 48/10/22 | 54 | 26 | 0 | 0.097 | 0.677 |
| 80 | 80 | 2/0/78 | 41/10/29 | 49 | 30 | 1 | 0.023 | 0.575 |
| 120 | 80 | 1/1/78 | 36/7/37 | 41 | 39 | 0 | 0.023 | 0.503 |

Por D (Tabla {TAB:e2}), el A12 medio sin desplazar cae de 0.526 <!-- L:e2:a12:math:10D --> con D = 10 a 0.023 <!-- L:e2:a12:math:120D --> con D = 120, y el A12 medio desplazado baja de 0.856 <!-- L:e2:a12:shifted:10D --> a 0.503 <!-- L:e2:a12:shifted:120D -->; la diferencia entre las dos versiones crece de 0.856 <!-- L:e2:a12:shifted:10D --> frente a 0.526 <!-- L:e2:a12:math:10D --> con D = 10 a 0.503 <!-- L:e2:a12:shifted:120D --> frente a 0.023 <!-- L:e2:a12:math:120D --> con D = 120, lo que sugiere que el desplazamiento favorece más a ILSMGWO cuanto mayor es D <!-- C:C-48 -->. Las celdas que mejoran para ILSMGWO al desplazar son 50 <!-- L:e2:mejora:10D --> de 80 <!-- L:e2:cells:10D --> con D = 10, 59 <!-- L:e2:mejora:30D --> con D = 30 y 41 <!-- L:e2:mejora:120D --> con D = 120, y las que empeoran no pasan de 2 <!-- L:e2:empeora:10D --> en ningún D <!-- C:C-48 -->. El número de celdas que mejoran no crece de forma monótona con D: el máximo está en D = 30 (59 <!-- L:e2:mejora:30D -->) <!-- C:C-48 -->.

Como resumen de conteo sobre D (no prueba), sin desplazar ILSMGWO obtiene 53/97/330 <!-- L:e2:wtl:math --> en las 480 <!-- L:e2:cells --> celdas (A12 medio 0.222 <!-- L:e2:a12:math -->) y desplazada obtiene 309/67/104 <!-- L:e2:wtl:shifted --> (A12 medio 0.704 <!-- L:e2:a12:shifted -->); al desplazar, 310 <!-- L:e2:mejora --> celdas mejoran, 164 <!-- L:e2:igual --> no cambian y 6 <!-- L:e2:empeora --> empeoran, y 178 <!-- L:e2:L-to-W --> pasan de derrota a victoria <!-- C:C-48 -->. Este resumen sugiere el mismo cambio de signo <!-- C:C-48 -->.

Los recuentos son consistentes con que, en estas funciones, el signo del resultado dependa de la ubicación del óptimo: al alejarlo del origen, ILSMGWO pasa de perder a ganar <!-- C:C-48 -->. Es la comparación que más se acerca a controlar la función, pero incluye a la propuesta y no es soporte independiente de esa lectura. El desplazamiento mueve el óptimo respecto del origen y del centro de la caja a la vez, así que no separa el sesgo al origen del sesgo al centro, y la suite no mide equivarianza.

Hay contrapartes (recuento sobre D, no prueba): 104 <!-- L:e2:cross:L:L --> celdas son derrota en ambas versiones, 48 <!-- L:e2:cross:L:T --> pasan de derrota a empate, 84 <!-- L:e2:cross:T:W --> de empate a victoria, 13 <!-- L:e2:cross:T:T --> son empate en ambas, 6 <!-- L:e2:cross:W:T --> pasan de victoria a empate y 47 <!-- L:e2:cross:W:W --> son victoria en ambas <!-- C:C-48 -->. Ninguna celda pasa de victoria o empate a derrota (0 <!-- L:e2:cross:W:L --> y 0 <!-- L:e2:cross:T:L -->) <!-- C:C-48 -->. PENDIENTE: valores citables de los W/T/L por D de la Tabla {TAB:e2}.

### 5.7 Curvas de convergencia ilustrativas

![Error mediano frente a evaluaciones para ILSMGWO y GWO con D = 30, en ocho paneles](figures/fig_convergence_ilsm.png)

*Figura {FIG:fig_convergence_ilsm}. Error mediano $f - f^*$ (escala logarítmica) frente a evaluaciones para ILSMGWO (azul, continua) y GWO (naranja, discontinua), con D = 30. Cuatro funciones (Ackley01 desplazada, Rastrigin desplazada, CEC2014 F1 y CEC2014 F10) y dos perfiles (100×500 arriba, 1000×50 abajo). **Figura ilustrativa: sin banda intercuartílica (solo la mediana de las corridas), sin prueba, sin corrección y sin α.** La elección de las cuatro funciones no sigue un criterio declarado.*

La figura ilustra la forma de las curvas con D = 30; no se lee como muestra representativa. Las cuatro funciones se escogieron sin un criterio que podamos declarar, y las curvas no llevan banda de dispersión: la ausencia de la banda intercuartílica y del criterio de selección es una limitación de esta figura ilustrativa, que no se usa como evidencia, y no hay forma de ver en ella la variación entre corridas. Lo que muestra es consistente con una comparación mixta, con victorias, derrotas y empates según el panel <!-- C:C-50 -->. Las cifras que siguen son los errores finales medianos de las funciones desplazadas y el resultado de la prueba por problema en la misma celda. Con 100×500, ILSMGWO termina con error mediano de 2.013 <!-- L:err:ILSMGWO:Shifted_Opfunu_Ackley01_30D:100x500 --> en Ackley01 frente a 2.035 <!-- L:err:GWO:Shifted_Opfunu_Ackley01_30D:100x500 --> de GWO, y de 59.7 <!-- L:err:ILSMGWO:Shifted_Opfunu_Rastrigin_30D:100x500 --> en Rastrigin frente a 63.0 <!-- L:err:GWO:Shifted_Opfunu_Rastrigin_30D:100x500 -->; en ambas la prueba por problema da empate <!-- C:C-50 -->. Con 1000×50, a simple vista ILSMGWO baja más rápido al principio y se estanca, y GWO desciende al final y termina por debajo: en Ackley01 el error final mediano es 5.75 <!-- L:err:ILSMGWO:Shifted_Opfunu_Ackley01_30D:1000x50 --> frente a 4.51 <!-- L:err:GWO:Shifted_Opfunu_Ackley01_30D:1000x50 -->, con empate en la prueba, y en Rastrigin 97.0 <!-- L:err:ILSMGWO:Shifted_Opfunu_Rastrigin_30D:1000x50 --> frente a 69.6 <!-- L:err:GWO:Shifted_Opfunu_Rastrigin_30D:1000x50 -->, con derrota de ILSMGWO <!-- C:C-50 -->. En CEC2014 F1, ILSMGWO termina con menor error mediano y gana la prueba en los dos perfiles; en F10, pierde con 100×500 y empata con 1000×50 <!-- C:C-50 -->. PENDIENTE: valores citables del recuento de paneles ganados, perdidos y empatados, y de los errores finales de F1 y F10 de CEC2014.

El estancamiento de ILSMGWO con 1000×50 es una observación visual. No tenemos una traza de diversidad que lo explique y no afirmamos su causa.

<!--
Claims usados: C-05, C-06, C-10, C-11, C-12, C-13, C-14, C-15, C-17, C-18, C-19, C-20, C-21, C-22, C-23, C-24, C-25, C-26, C-27, C-28, C-29, C-30, C-32, C-33, C-34, C-35, C-36, C-47, C-48, C-49, C-50.
No se afirman: C-31 (pending; el primer lugar de Friedman por perfil se describe con recuentos de C-30 y no se resume como regla), C-37 (pending, tiempo de pared), C-02, C-07, C-08 (pending, mecanismo de equivarianza), C-43 (retirado).

PENDIENTES creados:
1. Ids de ledger de las trazas por suite x D x perfil x fase (M-12) para reportar cifras de fig_memory y fig_success_phase.
2. Ids de ledger de los W/T/L por D de T_e2.
3. Criterio de selección de las 4 funciones de fig_convergence_ilsm, recuento de paneles y errores finales de CEC2014 F1 y F10 (ids con espacios, no citables).
4. Apéndice B debe incluir T_ablacion_cec, T_ablacion_math y T_ablacion_eng (la sección remite a ellas).
5. Claims para: schedule_only por D y grupo de horizonte; grupo de óptimo no verificado de math; comparación de AUC entre ILSMGWO e ILSM-noMem (la sección no los afirma).
6. Inconsistencia de registro: C-14, C-31, C-33, C-34, C-35 y C-36 tienen max_emphasis = 0 con estado demonstrated o suggested. Se redactaron según el estado, no según max_emphasis.
7. C-28 tiene "tamaño de efecto PENDIENTE", pero existen ids sl-effect:cec:10D:10x5000 y :200x250; se citaron en el texto y el registro debería actualizarse.
8. Las tablas math_grupos, interaccion y lectura_doble están construidas con ids del ledger (wtl-d, wtl, ph-sig, sl-sig, sl-floor), no copiadas de tablas/. El resto de las tablas son copias literales de tablas/.
9. Dos frases de caveat se apoyan solo en ids de tipo "X of Y" (ceiling:main:cec:all = 0 of 532; ceiling:main:origin:all = 228 of 443), citados con S: sin número en el texto: los empates de CEC2014 son no detección y los del grupo de óptimo en el origen de math incluyen casos de techo. No tienen claim.

Gate 6 (R-04, R-05, R-08, R-11, R-12, R-13, R-17, R-18, R-19, R-31, R-35): ver respuestas_review.md. Marcadores NUEVO-CLAIM-PROPUESTO: N-A (planificación por grupo de horizonte), N-B (schedule_only en CEC2014 y math), N-C (AUC de ILSM-noMem frente a ILSMGWO), N-D (memoria en math con cortos).
Propuestas de nuevos claims (no afirmados):
- C-55: el grupo de óptimo no verificado de math (wtl-d:main:unverified:<D>) con W/T/L por D.
- C-51: ya registrado y usado en §5.4.1.
- C-52: en desplazadas con D = 120 el contraste invariant pierde en los tres grupos de horizonte (wtl-grp:invariant:shifted:120D:<grupo>).
- C-54: los empates de CEC2014 en *main* son de no detección y no de paridad en el óptimo (ceiling:main:cec:all); parte de los empates del grupo de óptimo en el origen de math son de techo (ceiling:main:origin:all).
- C-53: ILSMGWO obtiene un único W con efecto despreciable en desplazadas y ninguno en CEC2014, math e ingeniería en *main* (negl-w:main:<suite>:all).
-->


### 5.8 Discusión

Leemos la evidencia de §5.1 a §5.7 contra la debilidad W1 y las hipótesis de diseño H2 y H3 (§2.3). Cada lectura lleva su alcance, que es una suite, un D y una partición E × P. Ninguna se extiende a otras suites ni a otros algoritmos, y todas son *post hoc* (§4.7).

**Lo que muestra la ablación.** El efecto de cada componente de ILSMGWO depende del horizonte y de D. La planificación de $a$ casi no produce pérdidas y su efecto crece con D <!-- C:C-11 --><!-- C:C-12 -->. La memoria mejora a la variante sin memoria con horizontes largos y la empeora con horizontes cortos en desplazadas con D ≥ 20 <!-- C:C-17 --><!-- C:C-18 --><!-- C:C-47 -->. El cambio de distancia, por sí solo, ayuda con D bajo y perjudica con D alto <!-- C:C-10 -->. La comparación completa con GWO hereda esa dependencia: a nivel suite, la diferencia solo es significativa en 2 <!-- L:sl-sig:cec --> de 50 <!-- L:sl-cells:cec --> celdas de CEC2014 <!-- C:C-27 -->.

**W1: el término de distancia depende del origen.** W1 es una motivación algebraica de M1 (§3.3), sin comprobación con trayectorias. Su contexto en la literatura es la advertencia de que los benchmarks con el óptimo en el centro favorecen a los algoritmos con sesgo hacia el centro [kudela2022bias] <!-- C:C-04 -->, junto con el defecto que reportan Niu et al. [niu2019defect]. Nuestros datos son consistentes con esa lectura y no la demuestran. Con el óptimo en el origen y D ≥ 50, GWO gana la mayoría de las pruebas (8/26/146 <!-- L:wtl-d:main:origin:120D --> con D = 120) <!-- C:C-05 -->, y con el óptimo fuera del origen ILSMGWO gana más pruebas de las que pierde con D ≤ 50 (64/18/8 <!-- L:wtl-d:main:off-origin:20D --> en D = 20) <!-- C:C-06 -->. Al desplazar las 8 <!-- L:e2:functions --> funciones comunes, 310 <!-- L:e2:mejora --> de 480 <!-- L:e2:cells --> celdas mejoran para ILSMGWO y 6 <!-- L:e2:empeora --> empeoran (resumen de conteo sobre D, no prueba), lo que sugiere que el signo del resultado depende de la ubicación del óptimo <!-- C:C-48 -->. Estas comparaciones incluyen a la propuesta, así que no son soporte independiente de W1. Hay además dos límites. El primero: con la planificación y la memoria fuera, la distancia sola gana la mayoría de las pruebas en desplazadas con D = 10 y las pierde casi todas con D = 80 y D = 120 <!-- C:C-10 -->; la distancia no explica por sí sola la ventaja de ILSMGWO con D alto. El segundo: el desplazamiento mueve el óptimo respecto del origen y del centro de la caja a la vez, de modo que no separa ambos sesgos. W1 queda como argumento algebraico sin comprobación empírica y sin atribución causal; no atribuimos a la equivarianza ninguna parte del desempeño.

**H2: la fase de paso amplio debería depender del horizonte.** La planificación con exponente $\ln(t+1)$ mantiene $a > 1$ durante el 67 % <!-- L:sched-a-gt1-pct:10 --> de las épocas con E = 10 y el 92 % <!-- L:sched-a-gt1-pct:5000 --> con E = 5000, frente a la mitad con la planificación lineal <!-- C:C-13 -->. Añadirla a la variante sin memoria casi no produce pérdidas y gana la mayoría de las pruebas en desplazadas con D ≥ 20, en CEC2014 con D ≥ 50 y en math con D ≥ 30 <!-- C:C-11 -->. Con memoria el patrón se repite <!-- C:C-12 -->. Con D = 10 predominan los empates (27/82/1 <!-- L:wtl-d:schedule_nomem:shifted:10D --> en desplazadas) <!-- C:C-11 -->. Por grupo de horizonte (§5.4.4), el efecto de la planificación es menor con horizontes largos, donde predominan los empates, que con cortos e intermedios, y no se invierte. Esa gradación no es la que esperaríamos si la ganancia viniera de mantener la fase de paso amplio durante más épocas, porque la diferencia con la lineal en la fracción de épocas con $a > 1$ crece con $E$; por eso no sostenemos esa lectura, y no hay traza de diversidad que la pruebe <!-- C:C-56 -->. Lo que la evidencia tampoco muestra es que la planificación baste sola: con E = 5000 la variante sin memoria pierde todas las pruebas de desplazadas frente a GWO (0/0/11 <!-- L:wtl:schedule_only:shifted:10D:5000x10 --> con D = 10) <!-- C:C-22 -->. H2 no recibe apoyo de la lectura por grupo de horizonte.

**H3: los coeficientes de paso podrían adaptarse al historial de éxitos.** Los datos son consistentes con H3 con horizontes largos y no con cortos en desplazadas con D ≥ 20; en math con D alto la memoria gana también con cortos (§5.4.2). Con E = 5000 la memoria completa gana más pruebas de las que pierde en cada D de las tres suites <!-- C:C-17 -->, y con E = 2000 la gana con D alto (8/1/2 <!-- L:wtl:memory_total:shifted:120D:2000x25 --> en desplazadas con D = 120 y 22/6/2 <!-- L:wtl:memory_total:cec:100D:2000x25 --> en CEC2014 con D = 100), donde la planificación sola pierde frente a GWO <!-- C:C-47 -->. Con horizontes cortos la memoria pierde en desplazadas con D ≥ 20 (0/1/10 <!-- L:wtl:memory_total:shifted:50D:50x1000 --> con D = 50 y 50×1000) <!-- C:C-18 -->. Dentro de la memoria, el aprendizaje de $M_f$ gana frente a ILSM-noUpd en todos los D <!-- C:C-20 --> y el muestreo Cauchy sin aprendizaje pierde frente a la variante sin memoria en desplazadas con D ≥ 30 <!-- C:C-19 -->. El efecto neto es consistente con un balance entre el ruido y el aprendizaje, que en desplazadas solo resulta favorable con horizontes largos <!-- C:C-21 -->. Los datos son consistentes con H3 con ese alcance y no más; no es una validación de H3.

**Interacción entre planificación y memoria.** La lectura de §5.4.6 es consistente con que los dos controladores del mismo multiplicador se necesiten mutuamente con E = 5000 <!-- C:C-22 -->. No hay prueba formal de interacción, y la lectura se limita a desplazadas con 5000×10 (§5.4.6).

**Dónde la evidencia favorece o no a cada componente.** La Tabla {TAB:recomendacion} resume en qué celdas de D y de la partición E × P la evidencia favorece o no a cada componente, con su suite. Es una lectura *post hoc* dentro del alcance de este estudio, no una recomendación de uso ni una regla general.

**Tabla {TAB:recomendacion}. Dónde la evidencia favorece o no a cada componente, según D y la partición E × P. Resume las lecturas de §5.1 a §5.4 por D y por perfil; no es una prueba y no corrige entre contrastes. Cada fila declara su suite (desplazadas, CEC2014, math o ingeniería); los análisis de Friedman y de nivel suite solo se citan donde la fila lo dice.**

| Componente (contraste) | La evidencia favorece | La evidencia no favorece |
|---|---|---|
| Distancia $\lvert L - x\rvert$ sola (*invariant*) | Desplazadas con D = 10 | Desplazadas con D ≥ 80; CEC2014 con D ≥ 30 <!-- C:C-10 --> |
| Planificación de $a$ (*schedule_nomem*, *schedule_mem*) | Con o sin memoria: desplazadas con D ≥ 20, CEC2014 con D ≥ 50, math con D ≥ 30 | Con D = 10 no aporta: predominan los empates. Sola, con E = 5000, pierde frente a GWO en desplazadas; con E = 2000 también, en D alto <!-- C:C-11, C-12, C-22, C-47 --> |
| Memoria $M_f$ (*memory_total*) | E = 5000 en todos los D de las tres suites; E = 2000 con D alto (desplazadas con D = 120, CEC2014 con D = 100); en math, horizontes cortos con D ≥ 80 (31/47/21 <!-- L:wtl-grp:memory_total:math:80D:corto --> con D = 80) | Horizontes cortos en desplazadas con D ≥ 20; E = 2000 con D bajo, donde el efecto es mixto <!-- C:C-17, C-18, C-47 --> |
| ILSMGWO frente a GWO (*main*) | Por prueba, en la suma por D: desplazadas con D = 10 y 20; CEC2014 en los cinco D, salvo las celdas de CEC2014 donde no gana más de las que pierde: con D = 100 y 10×5000 (2/14/14 <!-- L:wtl:main:cec:100D:10x5000 -->) y 25×2000 (5/14/11 <!-- L:wtl:main:cec:100D:25x2000 -->), con D = 50 y 10×5000 (7/14/9 <!-- L:wtl:main:cec:50D:10x5000 -->) y con D = 10 y 5000×10 (8/14/8 <!-- L:wtl:main:cec:10D:5000x10 -->); math fuera del origen con D ≤ 50 | Math con el óptimo en el origen y D ≥ 50; ingeniería con E = 5000; a nivel suite, salvo 2 <!-- L:sl-sig:cec --> celdas de CEC2014 <!-- C:C-23, C-24, C-05, C-06, C-26, C-27 --> |
| ILSM-noMem frente a ILSMGWO | Horizontes cortos en desplazadas con D ≥ 20, donde la memoria pierde (*memory_total*, Wilcoxon por prueba) <!-- C:C-18 --> | E = 5000: en el post hoc de Friedman, ILSMGWO es significativamente mejor en todas las celdas con 5000×10 de las tres suites <!-- C:C-33 --> |

La última fila no resume la ventaja de ILSM-noMem sobre GWO por grupo de horizonte, que está en §5.4.1 <!-- C:C-51 -->. Tampoco dice que ILSM-noMem sea preferible a ILSMGWO fuera de las celdas indicadas.

**Qué significa que ILSM-noMem quede primero en Friedman.** ILSM-noMem tiene el mejor rango medio en más celdas que ILSMGWO en las tres suites (43 <!-- L:fr-first:shifted:ILSM-noMem --> de 60 <!-- L:fr-cells:shifted --> frente a 14 <!-- L:fr-first:shifted:ILSMGWO --> en desplazadas) <!-- C:C-30 -->. La lectura tiene cuatro partes.

1. La configuración completa no es la mejor de su propia ablación por rango medio. ILSMGWO no queda primero por rango medio en la mayoría de las celdas de las tres suites <!-- C:C-30 -->.
2. No lo derivamos de las pruebas pareadas. En desplazadas con D ≥ 20 la memoria pierde con horizontes cortos y gana con largos <!-- C:C-17 --><!-- C:C-18 -->, pero en math con D alto gana también con cortos (§5.4.2). No enunciamos el recuento de primer lugar por perfil como regla, y hay celdas que no la cumplen (§5.2.2).
3. No es equivalencia ni dominio. Frente a ILSM-noMem, ILSMGWO nunca es significativamente peor en ninguna celda (0 <!-- L:ph-sig-worse:shifted:ILSM-noMem --> en desplazadas), y con 5000×10 es significativamente mejor en todas las celdas: 6 <!-- L:ph-sig-prof:shifted:5000x10:ILSM-noMem --> de 6 <!-- L:ph-cells-prof:shifted:5000x10 --> en desplazadas <!-- C:C-33 -->.
4. No autoriza a sustituir la propuesta. Elegir ILSM-noMem después de ver estos resultados sería seleccionar tras observar los datos, y esa variante pierde frente a GWO con E = 5000 en desplazadas <!-- C:C-22 -->. Lo que el rango sí indica es que la memoria de ILSMGWO es un componente condicionado al horizonte.

**Lo que la evidencia no sostiene.** La ventaja por prueba sobre GWO no se sostiene a nivel suite, salvo en 2 <!-- L:sl-sig:cec --> de 50 <!-- L:sl-cells:cec --> celdas de CEC2014 <!-- C:C-27 -->. En desplazadas, con n = 11 <!-- L:sl-nmin:shifted --> problemas, el menor $p$ ajustado alcanzable es 0.0586 <!-- L:sl-floor:shifted --> y ninguna celda puede ser significativa; un resultado no significativo ahí no indica equivalencia <!-- C:C-29 -->. El post hoc de Friedman da otra lectura, con ILSMGWO significativamente mejor que GWO en 28 <!-- L:ph-sig:shifted:GWO --> de 60 <!-- L:ph-cells:shifted --> celdas de desplazadas y 27 <!-- L:ph-sig:cec:GWO --> de 50 <!-- L:ph-cells:cec --> de CEC2014 y en 0 <!-- L:ph-sig:math:GWO --> de 60 <!-- L:ph-cells:math --> de math; sugiere una ventaja que depende de la familia de corrección y del estadístico <!-- C:C-32 -->. En math con D ≥ 50 GWO gana más pruebas, *schedule_only* pierde en math y en CEC2014 con horizontes largos y D alto (§5.4.1), y en ingeniería el signo cambia con el perfil: ILSMGWO obtiene 9/7/4 <!-- L:wtl:main:eng:fixed:10x5000 --> con E = 10 y 3/5/12 <!-- L:wtl:main:eng:fixed:5000x10 --> con E = 5000 <!-- C:C-25 --><!-- C:C-26 -->. En desplazadas con E = 5000 GWO gana en funciones concretas (Ackley01, Rastrigin y Salomon, entre otras) <!-- C:C-49 -->. Con E = 5000 y D bajo la ventaja de ILSMGWO en CEC2014 también se reduce (8/14/8 <!-- L:wtl:main:cec:10D:5000x10 --> con D = 10) <!-- C:C-24 -->. Y en CEC2014 el empate de AUC no se lee como paridad, porque proviene de los objetivos congelados <!-- C:C-35 -->.

### 5.9 Amenazas a la validez y limitaciones

Aquí se reúne lo que limita la lectura de §5.1 a §5.8. Las desviaciones del diseño están en §4.7; aquí decimos qué le hacen a las conclusiones.

- **Sin prerregistro.** El diseño no se prerregistró: las corridas de la comparación principal y de la ablación ya se habían inspeccionado cuando se fijó el plan de análisis. Todas las pruebas y las preguntas P-H son *post hoc*, incluidos P1, P2, P3 y E2, aunque sus criterios se congelaron por escrito antes de calcularse (§4.5.3). Los valores $p$ no tienen la lectura confirmatoria de un diseño prerregistrado.
- **Sin comparador del estado del arte ni GWO canónico.** Solo comparamos ILSMGWO con GWO y con las 5 <!-- L:design:ablation-variants --> variantes de ablación (una de ellas, ILSM-full, reproduce a ILSMGWO). No hay algoritmos de la familia SHADE [tanabe2014lshade], ni variantes cercanas de GWO con retroalimentación de búsquedas exitosas [luo2026searchstate], ni CMA-ES [hansen2001cma], ni el GWO canónico sin selección codiciosa como brazo. Es una decisión del reencuadre exploratorio del estudio, y nada de lo reportado permite concluir algo frente a ellos.
- **La ablación no es factorial y le falta un brazo.** Cada variante cambia un factor por paso a partir de ILSMGWO o de GWO. No hay un brazo con la distancia de GWO más la planificación M2 y la memoria M3 (ni GWO + M2 ni GWO + M3), que sería el que diría si M1 aporta dentro del algoritmo completo. Por eso no atribuimos a un componente la diferencia con GWO y no reclamamos novedad algorítmica.
- **Sin ajuste de parámetros.** Ningún algoritmo se ajustó. Los valores de ILSMGWO son fijos, entre ellos $H$ = 6 <!-- L:design:memory-H --> ranuras y la escala de Cauchy de 0.1 <!-- L:design:cauchy-scale -->. Que la memoria pierda con horizontes cortos puede deberse en parte a esos valores, y este diseño no lo separa. La atribución de esos detalles a SHADE o a L-SHADE no está verificada en el texto (PENDIENTE: pasajes de [tanabe2013shade] y [tanabe2014lshade]).
- **El GWO comparado es una reimplementación.** Usa selección codiciosa padre-hijo, la misma que ILSMGWO, y $a$ llevado a cero en la última actualización <!-- C:C-42 -->. No es el GWO canónico [mirjalili2014gwo] y no se validó contra código de referencia. Una parte de la diferencia con GWO puede venir de la reimplementación, y no incluimos el GWO canónico como brazo ni como validación en una celda.
- **La suite desplazada mide sesgo, no invarianza.** Conserva los límites de la función base y se construyó con una sola semilla de desplazamiento, 2027 <!-- L:design:shift-seed -->, de modo que el resultado de las desplazadas depende de un único vector de desplazamiento y no muestrea la variabilidad entre instancias. Mide la sensibilidad a la ubicación del óptimo, y el desplazamiento no separa el sesgo al origen del sesgo al centro. La equivarianza del operador es una propiedad analítica de §3.3 que esta suite no comprueba (PENDIENTE: prueba unitaria de trayectorias idénticas con la caja trasladada).
- **Potencia en desplazadas.** Con n = 11 <!-- L:sl-nmin:shifted --> problemas por D y Holm sobre 60 <!-- L:sl-cells:shifted --> celdas, el suelo de significancia es 0.0586 <!-- L:sl-floor:shifted --> <!-- C:C-29 -->. El nivel suite no puede dar un resultado significativo en esa suite, y su ausencia no es evidencia de equivalencia.
- **En CEC2014 la AUC empata por los objetivos.** Las 50 <!-- L:auc-count:cec:all:tie --> diferencias de AUC caen dentro del umbral de empate. Con los objetivos congelados, entre 0.13 <!-- L:cec-below-1e2:min:ILSMGWO --> y 0.49 <!-- L:cec-below-1e2:max:ILSMGWO --> de las corridas de ILSMGWO por bloque terminan con error de 1e2 o menor y pocas cruzan los objetivos más bajos, así que la ECDF final queda baja. El empate es una limitación del análisis y no paridad <!-- C:C-35 -->.
- **No se siguió el protocolo oficial de CEC2014.** El reporte técnico fija 51 <!-- L:lit:cec2014-runs --> corridas por problema y un presupuesto de 10000·D <!-- L:lit:cec2014-maxfes --> evaluaciones [liang2013cec2014]. Nosotros corrimos 30 <!-- L:design:trials --> corridas y 50,000 <!-- L:design:nfe --> evaluaciones en todos los D. Los resultados en CEC2014 no son comparables con los publicados con el protocolo oficial.
- **Pareo parcial.** El pareo por semilla comparte la población inicial entre brazos y esa es la unidad de pareo declarada; los números aleatorios posteriores no se comparten. No suponemos ningún acoplamiento posterior entre brazos, y no corrimos una prueba no pareada como sensibilidad.
- **Corrección de comparaciones múltiples.** Holm corrige dentro de cada familia contraste × suite × D × perfil. No hay corrección entre celdas ni entre contrastes de ablación, y por eso los conteos agregados son descriptivos. El A12 se calcula sin parear, y el post hoc de Friedman no lleva tamaño de efecto.
- **Las trazas de §5.5 y las curvas de §5.7.** Las trazas promedian sobre suites y D, y las curvas de convergencia no llevan banda de dispersión ni criterio de selección de funciones; ambas son ilustrativas y no sostienen ningún claim por sí solas.
- **ERT y presupuesto fijo.** Se calcularon y se publican con los resultados generados, pero no se analizan en el texto (§4.5.3).
- **E2 es descriptiva.** Cruza resultados ya calculados de 8 <!-- L:e2:functions --> funciones. Sus 480 <!-- L:e2:cells --> celdas repiten las mismas funciones en todos los D y perfiles, de modo que no son independientes, y no hay prueba nueva <!-- C:C-48 -->.
- **Ingeniería y math.** En ingeniería la búsqueda optimiza la función penalizada y la evaluación ordena con factibilidad primero, y en 5 <!-- L:count:eng-never-tested --> problemas ningún brazo encuentra un punto factible. En math, los conjuntos de funciones difieren ligeramente entre análisis por las exclusiones.
- **Los tiempos no se reportan.** El tiempo de ejecución se midió con 16 procesos en paralelo y con compilación JIT incluida, de modo que no sirve como medida de costo. No afirmamos nada sobre el costo computacional de ILSMGWO frente a GWO.
- **Citas pendientes.** Tsai y Shi 2024 [tsai2024corrections, PENDIENTE] solo se conoce por sus metadatos: no leímos sus ecuaciones, así que no afirmamos novedad ni ausencia de novedad en sacar $C$ del término de distancia. También quedan pendientes [deb2000constraint, PENDIENTE] y [friedman1937, PENDIENTE].

<!--
CLAIMS USADOS (5.8 y 5.9): C-04, C-05, C-06, C-10, C-11, C-12, C-13, C-17, C-18, C-19, C-20, C-21, C-22, C-24, C-25, C-26, C-27, C-29, C-30, C-32, C-33, C-35, C-42, C-47, C-48, C-49.
En la Tabla {TAB:recomendacion} los claims van como etiquetas C: en comentarios al final de cada fila (C-05, C-06, C-10, C-11, C-12, C-17, C-18, C-22, C-23, C-24, C-26, C-27, C-33, C-47) y se citan con etiqueta en la prosa; C-23 solo aparece en la tabla.
No se afirman: C-02, C-07, C-08 (equivarianza), C-09 (Tsai y Shi), C-31 (primer lugar de Friedman por perfil), C-37 (tiempos), C-38 (origen de la regla de memoria).

PENDIENTES CREADOS:
1. Pasajes de tanabe2013shade y tanabe2014lshade sobre H, Cauchy 0.1 y Lehmer | curador de literatura.
2. Prueba unitaria de equivarianza (P-03) | orquestador.
3. Ids de ledger para las 51 corridas y 10000·D del protocolo oficial de CEC2014 (se escriben sin id, citados a liang2013cec2014) | orquestador.
4. (Resuelto en integración) C-51 etiquetado en §5.4.1.
5. Ids de ledger del primer lugar de Friedman por perfil (C-31) | analista.
6. Citas con estado distinto de verified: niu2019defect (mismatch), tsai2024corrections, deb2000constraint, friedman1937.

PROPUESTAS DE NUEVOS CLAIMS (no afirmados):
- C-51: ya registrado y usado en §5.4.1.
- N-A: la dependencia con el horizonte del efecto de la planificación (schedule_nomem y schedule_mem por grupo wtl-grp:*), para cerrar la parte de H2 que habla del horizonte.
- N-B: protocolo oficial de CEC2014 (51 corridas, 10000·D) como hecho de diseño citado a liang2013cec2014.
-->
