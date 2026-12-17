## 5. Resultados y discusión

Reportamos LCGWO frente a GWO con selección codiciosa, con el diseño de §4. Cada cifra es por suite × D × perfil; un perfil es una partición E × P del presupuesto de 50,000 <!-- L:design:nfe --> evaluaciones (10×5000 es E = 10 épocas con P = 5000 individuos). Hay 10 <!-- L:design:profiles --> perfiles y cada algoritmo aporta 30 <!-- L:design:trials --> corridas por problema y perfil. La prueba por problema es la prueba de suma de rangos de Wilcoxon (Mann-Whitney U), bilateral, sobre el valor final de las 30 corridas de cada algoritmo; Holm dentro de cada bloque suite × D × perfil (en ingeniería, dentro de cada perfil y de cada dimensión del problema); α = 0.05 <!-- L:design:alpha -->. Los W/T/L se cuentan desde LCGWO: W es una prueba con $p$ ajustado menor que α cuya suma de rangos favorece a LCGWO, L una cuya suma de rangos favorece a GWO, y T las demás. Como tamaño de efecto usamos $r$ (correlación biserial de rangos, §4.5.1), y de él reportamos solo la mediana de $|r|$ entre las pruebas significativas de cada suite. Un recuento sumado sobre perfiles o sobre D es un conteo descriptivo de pruebas individuales, cada una con su propio Holm; no es una prueba, y no hay corrección entre bloques. Los pies de tabla repiten la prueba, la corrección y α, y no repetimos esta salvedad en cada párrafo. Todos los análisis son *post hoc*; los de §5.2–§5.4 además se congelaron por escrito antes de calcularse (§4.5.3). La sección no compara con algoritmos del estado del arte.

### 5.1 Comparación por prueba

Presentamos primero las funciones desplazadas, después CEC2014, math sin desplazar (con la separación por ubicación del óptimo) e ingeniería. En las cuatro suites reportamos victorias, empates y derrotas por celda D × perfil.

#### 5.1.1 Funciones desplazadas

**Tabla {TAB:wtl_shifted}. W/T/L de LCGWO frente a GWO en funciones desplazadas (11 <!-- L:count:problems:shifted:10D --> problemas por D), por D y perfil. Prueba: suma de rangos de Wilcoxon (Mann-Whitney U), bilateral, sobre el valor final de las 30 <!-- L:design:trials --> corridas de cada algoritmo; corrección: Holm dentro de cada bloque suite × D × perfil; α = 0.05 <!-- L:design:alpha -->. Efecto: mediana de $|r|$ (correlación biserial de rangos, §4.5.1) de las pruebas significativas, 0.967 <!-- L:rs:r-med-sig:shifted -->. Cada celda es W/T/L desde LCGWO.**

| D | 10×5000 | 25×2000 | 50×1000 | 100×500 | 200×250 | 250×200 | 500×100 | 1000×50 | 2000×25 | 5000×10 |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 10 | 11/0/0 | 11/0/0 | 11/0/0 | 11/0/0 | 11/0/0 | 11/0/0 | 10/1/0 | 9/2/0 | 8/2/1 | 7/0/4 |
| 20 | 4/6/1 | 10/1/0 | 10/1/0 | 10/1/0 | 11/0/0 | 10/1/0 | 9/2/0 | 8/3/0 | 7/1/3 | 7/2/2 |
| 30 | 1/8/2 | 10/0/1 | 9/1/1 | 8/3/0 | 9/2/0 | 9/2/0 | 9/0/2 | 8/1/2 | 7/1/3 | 8/0/3 |
| 50 | 1/3/7 | 6/4/1 | 8/2/1 | 8/1/2 | 8/1/2 | 8/0/3 | 7/1/3 | 7/1/3 | 7/0/4 | 7/0/4 |
| 80 | 1/3/7 | 0/6/5 | 6/3/2 | 7/1/3 | 7/1/3 | 8/0/3 | 7/1/3 | 7/0/4 | 7/0/4 | 7/0/4 |
| 120 | 1/2/8 | 0/2/9 | 0/5/6 | 6/1/4 | 7/1/3 | 7/0/4 | 7/0/4 | 7/0/4 | 7/0/4 | 7/0/4 |

Sumando los perfiles de cada D (conteo por D, no prueba), LCGWO gana más pruebas de las que pierde con D = 10 a 80, con 100/5/5 <!-- L:rs:d:shifted:10D --> con D = 10, 86/18/6 <!-- L:rs:d:shifted:20D --> con D = 20 y 78/18/14 <!-- L:rs:d:shifted:30D --> con D = 30 <!-- C:C-60 -->. La ventaja se reduce al aumentar D: 67/13/30 <!-- L:rs:d:shifted:50D --> con D = 50 y 57/15/38 <!-- L:rs:d:shifted:80D --> con D = 80, y con D = 120 el conteo es 49/11/50 <!-- L:rs:d:shifted:120D -->, donde las victorias y las derrotas quedan parejas <!-- C:C-60 -->. En las celdas con más victorias, LCGWO gana las 11 pruebas, por ejemplo con D = 10 y 200×250 (11/0/0 <!-- L:rs:shifted:10D:200x250 -->) <!-- C:C-60 -->. La mediana de $|r|$ de las pruebas significativas es 0.967 <!-- L:rs:r-med-sig:shifted --> <!-- C:C-60 -->. Sin la corrección de Holm, el conteo de la suite sumado sobre D y perfiles es 439/72/149 <!-- L:rs:sum-raw:shifted -->, y con Holm es 437/80/143 <!-- L:rs:sum:shifted --> (conteos descriptivos, no pruebas) <!-- C:C-60 -->.

La caída ocurre en dos zonas de la Tabla {TAB:wtl_shifted}.

- **Pocas épocas con D alto.** Con E = 10, LCGWO pierde la mayoría de las pruebas con D = 50, 80 y 120 (1/3/7 <!-- L:rs:shifted:50D:10x5000 -->, 1/3/7 <!-- L:rs:shifted:80D:10x5000 --> y 1/2/8 <!-- L:rs:shifted:120D:10x5000 -->) <!-- C:C-60 -->. Con 25×2000 el resultado es 0/6/5 <!-- L:rs:shifted:80D:25x2000 --> con D = 80 y 0/2/9 <!-- L:rs:shifted:120D:25x2000 --> con D = 120, y con 50×1000 y D = 120 es 0/5/6 <!-- L:rs:shifted:120D:50x1000 --> <!-- C:C-60 -->. Con E = 10 y D = 20 predominan los empates (4/6/1 <!-- L:rs:shifted:20D:10x5000 -->), y con D = 30 el resultado es 1/8/2 <!-- L:rs:shifted:30D:10x5000 --> <!-- C:C-60 -->.
- **E = 5000, en todos los D.** Con 5000×10, LCGWO gana la mayoría de las pruebas pero también pierde algunas, y el resultado es el mismo con D = 10 (7/0/4 <!-- L:rs:shifted:10D:5000x10 -->) y con D = 120 (7/0/4 <!-- L:rs:shifted:120D:5000x10 -->) <!-- C:C-60 -->. Las funciones en que gana GWO son las mismas con D = 50, 80 y 120: Ackley01, Rastrigin, Salomon, Zacharov <!-- L:rs:L5000:shifted:120D -->; con D = 10 son Ackley01, Csendes, Rastrigin, Salomon <!-- L:rs:L5000:shifted:10D --> <!-- C:C-68 -->. La causa no está identificada.

**Alcance.** Los recuentos valen por celda D × perfil. No sostienen una afirmación a nivel suite (§5.2) y no atribuyen ni la ventaja ni la caída a ningún componente de LCGWO, porque la comparación es con el algoritmo completo.

#### 5.1.2 CEC2014

**Tabla {TAB:wtl_cec}. W/T/L de LCGWO frente a GWO en CEC2014 (30 <!-- L:count:problems:cec:10D --> funciones por D), por D y perfil. Prueba: suma de rangos de Wilcoxon (Mann-Whitney U), bilateral, sobre el valor final de las 30 <!-- L:design:trials --> corridas de cada algoritmo; corrección: Holm dentro de cada bloque suite × D × perfil; α = 0.05 <!-- L:design:alpha -->. Efecto: mediana de $|r|$ (correlación biserial de rangos, §4.5.1) de las pruebas significativas, 0.882 <!-- L:rs:r-med-sig:cec -->. Cada celda es W/T/L desde LCGWO. No se usó el protocolo oficial de CEC2014 (mismo presupuesto en todos los D).**

| D | 10×5000 | 25×2000 | 50×1000 | 100×500 | 200×250 | 250×200 | 500×100 | 1000×50 | 2000×25 | 5000×10 |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 10 | 10/20/0 | 13/17/0 | 12/18/0 | 14/15/1 | 16/13/1 | 16/11/3 | 13/15/2 | 10/17/3 | 13/11/6 | 8/15/7 |
| 20 | 12/14/4 | 15/12/3 | 14/13/3 | 14/13/3 | 14/11/5 | 15/10/5 | 17/8/5 | 14/12/4 | 15/7/8 | 14/7/9 |
| 30 | 7/21/2 | 11/15/4 | 14/10/6 | 14/10/6 | 16/8/6 | 16/9/5 | 16/9/5 | 14/10/6 | 14/9/7 | 15/7/8 |
| 50 | 5/17/8 | 11/12/7 | 14/9/7 | 13/11/6 | 16/7/7 | 16/7/7 | 15/8/7 | 15/8/7 | 16/8/6 | 15/8/7 |
| 100 | 1/17/12 | 4/15/11 | 11/8/11 | 14/7/9 | 17/4/9 | 18/4/8 | 18/3/9 | 17/4/9 | 17/5/8 | 16/5/9 |

Sumando los perfiles de cada D (conteo por D, no prueba), LCGWO gana más pruebas de las que pierde en los cinco D, con 125/152/23 <!-- L:rs:d:cec:10D --> en D = 10, 144/107/49 <!-- L:rs:d:cec:20D --> en D = 20, 137/108/55 <!-- L:rs:d:cec:30D --> en D = 30, 136/95/69 <!-- L:rs:d:cec:50D --> en D = 50 y 133/72/95 <!-- L:rs:d:cec:100D --> en D = 100 <!-- C:C-61 -->. Los empates son frecuentes: con D = 10, el resultado 125/152/23 <!-- L:rs:d:cec:10D --> tiene más empates que victorias o derrotas <!-- C:C-61 -->. Con D = 100, la ventaja aparece desde E = 100: LCGWO gana más pruebas de las que pierde (14/7/9 <!-- L:rs:cec:100D:100x500 --> con 100×500, 17/4/9 <!-- L:rs:cec:100D:200x250 --> con 200×250 y 18/4/8 <!-- L:rs:cec:100D:250x200 --> con 250×200) <!-- C:C-61 -->. La mediana de $|r|$ de las pruebas significativas es 0.882 <!-- L:rs:r-med-sig:cec --> <!-- C:C-61 -->.

Los contraejemplos son dos. Con D = 100 y pocas épocas LCGWO pierde más de las que gana: 1/17/12 <!-- L:rs:cec:100D:10x5000 --> con 10×5000 y 4/15/11 <!-- L:rs:cec:100D:25x2000 --> con 25×2000 <!-- C:C-61 -->. Con E = 5000 y D bajo la ventaja se reduce: 8/15/7 <!-- L:rs:cec:10D:5000x10 --> con D = 10 y 14/7/9 <!-- L:rs:cec:20D:5000x10 --> con D = 20 <!-- C:C-61 -->. **Alcance.** El resultado es por celda y no se extiende a la suite: a nivel suite la ventaja es significativa en pocas celdas (§5.2).

#### 5.1.3 Math sin desplazar

**Tabla {TAB:wtl_math}. W/T/L de LCGWO frente a GWO en funciones math sin desplazar (32 <!-- L:count:problems:math:120D --> a 36 <!-- L:count:problems:math:10D --> funciones por D), por D y perfil. Prueba: suma de rangos de Wilcoxon (Mann-Whitney U), bilateral, sobre el valor final de las 30 <!-- L:design:trials --> corridas de cada algoritmo; corrección: Holm dentro de cada bloque suite × D × perfil; α = 0.05 <!-- L:design:alpha -->. Efecto: mediana de $|r|$ (correlación biserial de rangos, §4.5.1) de las pruebas significativas, 1.0 <!-- L:rs:r-med-sig:math -->. La tabla incluye los grupos de óptimo en el origen, fuera del origen y no verificado; la separación por grupo está en la Tabla {TAB:wtl_grupos}. Cada celda es W/T/L desde LCGWO.**

| D | 10×5000 | 25×2000 | 50×1000 | 100×500 | 200×250 | 250×200 | 500×100 | 1000×50 | 2000×25 | 5000×10 |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 10 | 6/30/0 | 18/13/5 | 18/16/2 | 17/15/4 | 16/15/5 | 15/17/4 | 14/14/8 | 11/12/13 | 10/12/14 | 9/11/16 |
| 20 | 10/19/7 | 13/13/10 | 14/12/10 | 15/8/13 | 13/7/16 | 14/6/16 | 14/5/17 | 15/5/16 | 14/6/16 | 12/7/17 |
| 30 | 10/14/11 | 12/10/13 | 11/9/15 | 13/4/18 | 13/7/15 | 13/7/15 | 14/5/16 | 15/6/14 | 14/6/15 | 12/8/15 |
| 50 | 9/8/18 | 11/6/18 | 10/7/18 | 11/5/19 | 11/7/17 | 12/7/16 | 13/5/17 | 11/8/16 | 11/7/17 | 10/7/18 |
| 80 | 8/9/16 | 8/6/19 | 9/4/20 | 9/3/21 | 9/5/19 | 10/5/18 | 11/5/17 | 13/4/16 | 12/5/16 | 10/4/19 |
| 120 | 8/9/15 | 7/6/19 | 7/3/22 | 8/2/22 | 8/4/20 | 9/4/19 | 9/3/20 | 9/4/19 | 9/4/19 | 10/2/20 |

En math, GWO gana más pruebas que LCGWO desde D = 20. Sumando los perfiles de cada D (conteo por D, no prueba), el resultado es 134/155/71 <!-- L:rs:d:math:10D --> con D = 10, donde LCGWO gana más de las que pierde, y 134/88/138 <!-- L:rs:d:math:20D --> con D = 20, 127/76/147 <!-- L:rs:d:math:30D --> con D = 30, 109/67/174 <!-- L:rs:d:math:50D --> con D = 50, 99/50/181 <!-- L:rs:d:math:80D --> con D = 80 y 84/41/195 <!-- L:rs:d:math:120D --> con D = 120 <!-- C:C-62 -->. La mediana de $|r|$ de las pruebas significativas es 1.0 <!-- L:rs:r-med-sig:math --> <!-- C:C-62 -->. La tabla mezcla grupos de signo opuesto, y por eso los separamos por la ubicación del óptimo (Tabla {TAB:wtl_grupos}).

**Tabla {TAB:wtl_grupos}. W/T/L de LCGWO frente a GWO en math por grupo de ubicación del óptimo, sumando los 10 <!-- L:design:profiles --> perfiles de cada D (resumen de conteo por D). Prueba y corrección: las de la Tabla {TAB:wtl_math}; α = 0.05 <!-- L:design:alpha -->. Cada prueba cuenta en un solo grupo.**

| D | óptimo en el origen | óptimo fuera del origen | óptimo no verificado |
|:--|--:|--:|--:|
| 10 | 51/81/58 | 42/43/5 | 41/31/8 |
| 20 | 30/52/108 | 69/14/7 | 35/22/23 |
| 30 | 26/38/126 | 63/11/16 | 38/27/5 |
| 50 | 19/28/143 | 59/4/27 | 31/35/4 |
| 80 | 8/25/147 | 52/4/34 | 39/21/0 |
| 120 | 8/20/152 | 40/7/43 | 36/14/0 |

Con el óptimo en el origen, GWO obtiene menor error en la mayoría de las pruebas para D ≥ 20: LCGWO tiene 30/52/108 <!-- L:rs:d:origin:20D --> con D = 20, 19/28/143 <!-- L:rs:d:origin:50D --> con D = 50 y 8/20/152 <!-- L:rs:d:origin:120D --> con D = 120 <!-- C:C-64 -->. Con el óptimo fuera del origen, LCGWO gana más pruebas de las que pierde con D ≤ 80 (por ejemplo 69/14/7 <!-- L:rs:d:off-origin:20D --> en D = 20) y queda parejo con D = 120 (40/7/43 <!-- L:rs:d:off-origin:120D -->) <!-- C:C-65 -->. La columna de óptimo no verificado (por ejemplo 41/31/8 <!-- L:rs:d:unverified:10D --> con D = 10) se muestra por completitud y no se interpreta en calidad <!-- C:C-66 -->. Que GWO gane donde el óptimo está en el origen y LCGWO gane fuera de él es consistente con la advertencia de que los benchmarks con el óptimo en el centro favorecen a los algoritmos con sesgo hacia el centro [kudela2022bias] <!-- C:C-04 -->, pero esta comparación no separa la causa y no es una prueba de ese mecanismo. Tampoco muestra que LCGWO sea equivariante: la suite no mide equivarianza.

Con D = 10 casi todo empata en el perfil 10×5000 (6/30/0 <!-- L:rs:math:10D:10x5000 -->) <!-- C:C-62 -->.

#### 5.1.4 Ingeniería

**Tabla {TAB:wtl_eng}. W/T/L de LCGWO frente a GWO en 21 <!-- L:rs:problems:eng --> problemas de ingeniería con D propia de cada problema, por perfil. Prueba: suma de rangos de Wilcoxon (Mann-Whitney U), bilateral, sobre el valor final penalizado de las 30 <!-- L:design:trials --> corridas de cada algoritmo, sin regla de factibilidad primero; corrección: Holm dentro de cada perfil y de cada dimensión del problema (familias de 1 a 3 problemas); α = 0.05 <!-- L:design:alpha -->. Efecto: mediana de $|r|$ (correlación biserial de rangos, §4.5.1) de las pruebas significativas, 0.842 <!-- L:rs:r-med-sig:eng -->. Cada celda es W/T/L desde LCGWO.**

| D | 10×5000 | 25×2000 | 50×1000 | 100×500 | 200×250 | 250×200 | 500×100 | 1000×50 | 2000×25 | 5000×10 |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| propia | 11/6/4 | 12/5/4 | 12/5/4 | 14/4/3 | 13/5/3 | 13/4/4 | 12/4/5 | 11/4/6 | 11/3/7 | 6/4/11 |

La prueba compara el valor final de la función penalizada (el objetivo más la penalización por violación de restricciones), sin una regla de factibilidad primero. Sumando los 10 <!-- L:design:profiles --> perfiles, LCGWO obtiene 115/44/51 <!-- L:rs:sum:eng --> sobre 21 <!-- L:rs:problems:eng --> problemas (conteo descriptivo, no prueba) <!-- C:C-63 -->. LCGWO gana más pruebas de las que pierde en todos los perfiles salvo 5000×10. El signo del resultado cambia con el perfil: con E = 10 LCGWO obtiene 11/6/4 <!-- L:rs:p:eng:10x5000 --> y con E = 5000 obtiene 6/4/11 <!-- L:rs:p:eng:5000x10 --> <!-- C:C-63 -->. La mediana de $|r|$ de las pruebas significativas es 0.842 <!-- L:rs:r-med-sig:eng --> <!-- C:C-63 -->. El resultado vale para estos problemas y este criterio de comparación, y no atribuimos el cambio de signo a ningún componente.

#### 5.1.5 Resumen visual por celda

![Mapas de calor de (W − L)/(W + T + L) de LCGWO frente a GWO por D y perfil, en funciones desplazadas, CEC2014, math sin desplazar e ingeniería](figures/fig_wtl_heatmap.png)

*Figura {FIG:fig_wtl_heatmap}. (W − L)/(W + T + L) de LCGWO frente a GWO por D y perfil, con los mismos datos de las Tablas {TAB:wtl_shifted}, {TAB:wtl_cec}, {TAB:wtl_math} y {TAB:wtl_eng}. Azul: más victorias de LCGWO; naranja: más victorias de GWO; cada celda imprime su W/T/L. Prueba, corrección y α: las de las tablas citadas (suma de rangos de Wilcoxon bilateral, Holm dentro de cada bloque suite × D × perfil y, en ingeniería, dentro de cada perfil y de cada dimensión del problema, α = 0.05 <!-- L:design:alpha -->). El color no muestra el tamaño de la familia (11 <!-- L:count:problems:shifted:10D -->, 30 <!-- L:count:problems:cec:10D -->, 32 <!-- L:count:problems:math:120D --> a 36 <!-- L:count:problems:math:10D --> y 21 <!-- L:rs:problems:eng --> problemas) ni el tamaño de efecto; es un resumen visual, no una prueba. En ingeniería hay una sola fila.*

El color del mapa no distingue el tamaño de la familia de cada suite ni el tamaño de efecto de cada celda; para eso están las tablas de §5.1 y las cifras citadas en el texto.

Como resumen descriptivo, sumado sobre D y perfiles, la tabla original da con dos algoritmos un rango de Friedman menor para LCGWO en desplazadas (1.285 <!-- L:rs:frank:shifted:ILSMGWO --> frente a 1.715 <!-- L:rs:frank:shifted:GWO -->), CEC2014 (1.381 <!-- L:rs:frank:cec:ILSMGWO --> frente a 1.619 <!-- L:rs:frank:cec:GWO -->) e ingeniería (1.386 <!-- L:rs:frank:eng:ILSMGWO --> frente a 1.614 <!-- L:rs:frank:eng:GWO -->), y menor para GWO en math (1.428 <!-- L:rs:frank:math:GWO --> frente a 1.572 <!-- L:rs:frank:math:ILSMGWO -->); el rango ordena por la media, por lo que puede discrepar de los W/T/L anteriores, y no es una prueba <!-- C:C-70 -->.

### 5.2 Nivel suite (AP2, *post hoc*)

El análisis *post hoc* AP2, fijado antes de calcularse (§4.5.3), no es la comparación por prueba de §5.1: responde con otra unidad y otra familia de corrección.

La unidad de AP2 es el problema: para cada celda D × perfil, una prueba de rangos con signo de Wilcoxon, bilateral, pareada por problema, compara las medianas por problema de LCGWO y de GWO (cada problema aporta la mediana de las 30 corridas de cada algoritmo); a diferencia de la prueba por problema de §5.1, aquí la unidad es el problema. El Holm corrige sobre las celdas D × perfil de cada suite (60 <!-- L:sl-cells:shifted --> en desplazadas, 50 <!-- L:sl-cells:cec --> en CEC2014 y 60 <!-- L:sl-cells:math --> en math). Cada celda de las tablas imprime k/m/e (problemas con mediana menor para LCGWO, para GWO e iguales) y, entre paréntesis, el $p$ ajustado.

**Tabla {TAB:sl_shifted}. Nivel suite, funciones desplazadas (*post hoc*, AP2). Cada celda: problemas con mediana menor para LCGWO / para GWO / iguales, y entre paréntesis el $p$ ajustado. Prueba: prueba de rangos con signo de Wilcoxon, bilateral, pareada por problema, con la mediana de las 30 corridas de cada algoritmo (a diferencia de la prueba por problema, la unidad es el problema) (n = 11 <!-- L:sl-nmin:shifted --> problemas); corrección: Holm sobre las 60 <!-- L:sl-cells:shifted --> celdas D × perfil; α = 0.05 <!-- L:design:alpha -->. Ninguna celda es significativa; el menor $p$ ajustado alcanzable es 0.0586 <!-- L:sl-floor:shifted -->.**

| D | 10×5000 | 25×2000 | 50×1000 | 100×500 | 200×250 | 250×200 | 500×100 | 1000×50 | 2000×25 | 5000×10 |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 10 | 11/0/0 (0.059) | 11/0/0 (0.059) | 11/0/0 (0.059) | 11/0/0 (0.059) | 11/0/0 (0.059) | 11/0/0 (0.059) | 11/0/0 (0.059) | 11/0/0 (0.059) | 9/2/0 (1) | 7/4/0 (1) |
| 20 | 9/2/0 (0.8) | 10/1/0 (0.13) | 11/0/0 (0.059) | 11/0/0 (0.059) | 11/0/0 (0.059) | 11/0/0 (0.059) | 10/1/0 (0.8) | 10/1/0 (0.8) | 7/4/0 (1) | 8/3/0 (1) |
| 30 | 4/7/0 (1) | 10/1/0 (0.6) | 10/1/0 (0.8) | 11/0/0 (0.059) | 10/1/0 (0.8) | 9/2/0 (1) | 9/2/0 (1) | 9/2/0 (1) | 8/3/0 (1) | 8/3/0 (1) |
| 50 | 2/9/0 (1) | 8/3/0 (1) | 10/1/0 (0.8) | 9/2/0 (1) | 9/2/0 (1) | 8/3/0 (1) | 8/3/0 (1) | 7/4/0 (1) | 7/4/0 (1) | 7/4/0 (1) |
| 80 | 2/9/0 (1) | 3/8/0 (1) | 8/3/0 (1) | 8/3/0 (1) | 7/4/0 (1) | 8/3/0 (1) | 7/4/0 (1) | 7/4/0 (1) | 7/4/0 (1) | 7/4/0 (1) |
| 120 | 2/9/0 (1) | 1/10/0 (0.13) | 0/11/0 (0.059) | 7/4/0 (1) | 7/4/0 (1) | 7/4/0 (1) | 7/4/0 (1) | 7/4/0 (1) | 7/4/0 (1) | 7/4/0 (1) |

**Tabla {TAB:sl_cec}. Nivel suite, CEC2014 (*post hoc*, AP2). Cada celda: problemas con mediana menor para LCGWO / para GWO / iguales, y entre paréntesis el $p$ ajustado. Prueba: prueba de rangos con signo de Wilcoxon, bilateral, pareada por problema, con la mediana de las 30 corridas de cada algoritmo (a diferencia de la prueba por problema, la unidad es el problema) (n = 30 <!-- L:sl-nmin:cec --> problemas); corrección: Holm sobre las 50 <!-- L:sl-cells:cec --> celdas D × perfil; α = 0.05 <!-- L:design:alpha -->. Efecto: correlación biserial de rangos pareada, citada en el texto.**

| D | 10×5000 | 25×2000 | 50×1000 | 100×500 | 200×250 | 250×200 | 500×100 | 1000×50 | 2000×25 | 5000×10 |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 10 | 24/6/0 (0.00091) | 20/10/0 (0.27) | 24/6/0 (0.4) | 21/9/0 (0.54) | 22/8/0 (0.023) | 21/9/0 (0.54) | 22/8/0 (0.29) | 19/11/0 (0.94) | 18/12/0 (1) | 14/16/0 (1) |
| 20 | 18/12/0 (0.94) | 19/11/0 (0.65) | 19/11/0 (0.84) | 18/12/0 (1) | 20/10/0 (0.28) | 18/12/0 (0.73) | 16/14/0 (1) | 19/11/0 (0.65) | 16/14/0 (1) | 17/13/0 (1) |
| 30 | 17/13/0 (1) | 17/13/0 (1) | 21/9/0 (0.36) | 20/10/0 (0.65) | 21/9/0 (0.7) | 17/13/0 (1) | 20/10/0 (0.73) | 17/13/0 (1) | 16/14/0 (1) | 18/12/0 (1) |
| 50 | 14/16/0 (1) | 18/12/0 (1) | 17/13/0 (1) | 19/11/0 (1) | 20/10/0 (0.65) | 19/11/0 (0.94) | 20/10/0 (0.72) | 19/11/0 (0.73) | 18/12/0 (0.89) | 18/12/0 (0.79) |
| 100 | 7/23/0 (0.17) | 11/19/0 (1) | 17/13/0 (1) | 18/12/0 (0.69) | 21/9/0 (0.18) | 20/10/0 (0.27) | 19/11/0 (0.29) | 19/11/0 (0.26) | 18/12/0 (0.25) | 17/13/0 (0.73) |

**Tabla {TAB:sl_math}. Nivel suite, math sin desplazar (*post hoc*, AP2). Cada celda: problemas con mediana menor para LCGWO / para GWO / iguales, y entre paréntesis el $p$ ajustado. Prueba: prueba de rangos con signo de Wilcoxon, bilateral, pareada por problema, con la mediana de las 30 corridas de cada algoritmo (a diferencia de la prueba por problema, la unidad es el problema) (n = 32 <!-- L:sl-nmin:math --> a 36 <!-- L:count:problems:math:10D --> problemas, todos los grupos de óptimo); corrección: Holm sobre las 60 <!-- L:sl-cells:math --> celdas D × perfil; α = 0.05 <!-- L:design:alpha -->. Se usa el valor final, como en la prueba por problema.**

| D | 10×5000 | 25×2000 | 50×1000 | 100×500 | 200×250 | 250×200 | 500×100 | 1000×50 | 2000×25 | 5000×10 |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 10 | 21/10/5 (0.21) | 24/7/5 (0.064) | 22/9/5 (1) | 18/12/6 (1) | 20/8/8 (1) | 20/8/8 (1) | 15/14/7 (1) | 11/15/10 (1) | 11/16/9 (1) | 12/16/8 (1) |
| 20 | 19/16/1 (1) | 20/15/1 (1) | 15/19/2 (1) | 18/16/2 (1) | 15/19/2 (1) | 16/18/2 (1) | 15/18/3 (1) | 16/16/4 (1) | 15/17/4 (1) | 15/17/4 (1) |
| 30 | 16/18/1 (1) | 15/19/1 (1) | 16/18/1 (1) | 13/20/2 (1) | 16/17/2 (1) | 17/16/2 (1) | 16/17/2 (1) | 16/15/4 (1) | 15/16/4 (1) | 15/17/3 (1) |
| 50 | 14/19/2 (1) | 12/21/2 (1) | 12/21/2 (1) | 13/20/2 (1) | 13/19/3 (1) | 14/18/3 (1) | 15/17/3 (1) | 15/17/3 (1) | 14/18/3 (1) | 14/18/3 (1) |
| 80 | 12/19/2 (1) | 11/20/2 (1) | 10/21/2 (1) | 9/22/2 (1) | 10/21/2 (1) | 11/20/2 (1) | 14/17/2 (1) | 14/16/3 (1) | 14/16/3 (1) | 10/20/3 (1) |
| 120 | 15/16/1 (1) | 11/20/1 (1) | 9/22/1 (1) | 9/22/1 (1) | 10/21/1 (1) | 9/22/1 (1) | 10/21/1 (1) | 10/20/2 (1) | 10/20/2 (1) | 10/20/2 (1) |

A nivel suite, la diferencia entre LCGWO y GWO es significativa en 2 <!-- L:sl-sig:cec --> de 50 <!-- L:sl-cells:cec --> celdas de CEC2014, en 0 <!-- L:sl-sig:math --> de 60 <!-- L:sl-cells:math --> de math y en 0 <!-- L:sl-sig:shifted --> de 60 <!-- L:sl-cells:shifted --> de desplazadas <!-- C:C-27 -->. Las dos celdas de CEC2014 favorecen a LCGWO <!-- C:C-27 -->. En ellas, LCGWO tiene la mediana menor en 24/6/0 <!-- L:sl:cec:10D:10x5000 --> problemas con D = 10 y 10×5000 ($p$ ajustado 0.000912 <!-- L:sl-p:cec:10D:10x5000 -->, correlación biserial de rangos pareada 0.82 <!-- L:sl-effect:cec:10D:10x5000 -->) y en 22/8/0 <!-- L:sl:cec:10D:200x250 --> con D = 10 y 200×250 ($p$ ajustado 0.0225 <!-- L:sl-p:cec:10D:200x250 -->, correlación biserial 0.70 <!-- L:sl-effect:cec:10D:200x250 -->); esto sugiere una ventaja de LCGWO en esas dos celdas y no en la suite <!-- C:C-28 -->. Fuera de ellas, la ventaja por prueba de CEC2014 (§5.1.2) no se sostiene a nivel suite: con D = 100 y 250×200, LCGWO gana 18/4/8 <!-- L:rs:cec:100D:250x200 --> por prueba, pero a nivel suite el resultado es 20/10/0 <!-- L:sl:cec:100D:250x200 --> con $p$ ajustado 0.273 <!-- L:sl-p:cec:100D:250x200 -->, no significativo; y con D = 100 y 10×5000, GWO tiene la mediana menor en la mayoría de los problemas (7/23/0 <!-- L:sl:cec:100D:10x5000 -->, $p$ ajustado 0.167 <!-- L:sl-p:cec:100D:10x5000 -->, no significativo) <!-- C:C-27 -->.

En desplazadas el resultado de 0 de 60 no es un hallazgo sobre el algoritmo. Con n = 11 <!-- L:sl-nmin:shifted --> problemas el menor $p$ exacto de dos colas es $2/2^{n}$; multiplicado por las 60 <!-- L:sl-cells:shifted --> celdas de la familia queda 0.0586 <!-- L:sl-floor:shifted -->, mayor que α. Ninguna celda puede ser significativa, ni siquiera con todos los problemas a favor: con D = 10 y 200×250 el resultado es 11/0/0 <!-- L:sl:shifted:10D:200x250 --> y el $p$ ajustado es 0.0586 <!-- L:sl-p:shifted:10D:200x250 --> <!-- C:C-29 -->. El piso es simétrico: con D = 120 y 50×1000 GWO tiene la mediana menor en todos los problemas (0/11/0 <!-- L:sl:shifted:120D:50x1000 -->) y el $p$ ajustado vuelve a ser 0.0586 <!-- L:sl-p:shifted:120D:50x1000 --> <!-- C:C-29 -->. Un resultado no significativo aquí no indica equivalencia ni ausencia de efecto.

En math tampoco hay celdas significativas <!-- C:C-27 -->. La más cercana es D = 10 con 25×2000, con 24/7/5 <!-- L:sl:math:10D:25x2000 --> y $p$ ajustado 0.0639 <!-- L:sl-p:math:10D:25x2000 --> <!-- C:C-27 -->. La tabla mezcla los grupos de óptimo en el origen y fuera del origen, que tienen resultados de signo opuesto (Tabla {TAB:wtl_grupos}); no calculamos AP2 por grupo. Con D = 120 y 50×1000 el resultado es 9/22/1 <!-- L:sl:math:120D:50x1000 --> (problemas con mediana menor para LCGWO / para GWO / iguales) <!-- C:C-27 -->. El resultado no autoriza a decir que LCGWO y GWO son equivalentes en math.

### 5.3 Desempeño en el tiempo (ECDF/AUC, *post hoc*)

Esta subsección es descriptiva y no incluye pruebas (AP1, §4.5.3). La ECDF da la fracción de combinaciones (problema, corrida, objetivo) resueltas en función de las evaluaciones, con 51 <!-- L:design:p1-targets --> objetivos log-espaciados de 1e2 <!-- L:design:p1-target-high --> a 1e-8 <!-- L:design:p1-target-low --> sobre el error $f - f^*$; la AUC es el área bajo esa curva. Una diferencia de AUC menor que 0.02 <!-- L:design:auc-tie --> se lee como empate práctico. Los perfiles de figura son 10×5000, 200×250 y 5000×10, por bloque suite × D × perfil: 60 <!-- L:auc-blocks:shifted --> bloques en desplazadas, 50 <!-- L:auc-blocks:cec --> en CEC2014 y 60 <!-- L:auc-blocks:math --> en math. Se grafica un punto por época más el punto inicial, de modo que los perfiles con pocas épocas dan curvas gruesas. Math excluye las funciones de óptimo no verificado; ingeniería no entra.

#### 5.3.1 Funciones desplazadas

![ECDF de LCGWO y GWO en funciones desplazadas, por D (filas) y perfil 10×5000, 200×250 y 5000×10 (columnas)](figures/fig_ecdf_shifted.png)

*Figura {FIG:fig_ecdf_shifted}. ECDF (fracción resuelta frente a evaluaciones, escala logarítmica) de LCGWO y GWO en funciones desplazadas, con 51 <!-- L:design:p1-targets --> objetivos de 1e2 <!-- L:design:p1-target-high --> a 1e-8 <!-- L:design:p1-target-low --> sobre $f - f^*$. Un panel por D y perfil. Análisis *post hoc* descriptivo: sin prueba, sin corrección y sin α; el efecto se mide con la diferencia de AUC (Tabla {TAB:auc_shifted}).*

**Tabla {TAB:auc_shifted}. AUC de la ECDF en funciones desplazadas, por D y perfil, para LCGWO y GWO (*post hoc*, AP1). Descriptiva: sin prueba, sin corrección y sin α. Una diferencia menor que 0.02 <!-- L:design:auc-tie --> es un empate práctico. Se muestran los perfiles 10×5000, 200×250 y 5000×10.**

| D | 10×5000 LCGWO | 10×5000 GWO | 200×250 LCGWO | 200×250 GWO | 5000×10 LCGWO | 5000×10 GWO |
|:--|--:|--:|--:|--:|--:|--:|
| 10 | 0.166 | 0.140 | 0.324 | 0.141 | 0.276 | 0.123 |
| 20 | 0.088 | 0.087 | 0.215 | 0.092 | 0.179 | 0.078 |
| 30 | 0.065 | 0.067 | 0.155 | 0.077 | 0.124 | 0.063 |
| 50 | 0.045 | 0.046 | 0.086 | 0.058 | 0.067 | 0.047 |
| 80 | 0.032 | 0.032 | 0.052 | 0.044 | 0.038 | 0.034 |
| 120 | 0.024 | 0.024 | 0.037 | 0.034 | 0.027 | 0.028 |

En los perfiles 200×250 y 5000×10 con D ≤ 50, LCGWO resuelve más combinaciones por unidad de presupuesto que GWO: con 200×250 y D = 10 la AUC es 0.324 <!-- L:auc:shifted:10D:200x250:ILSMGWO --> frente a 0.141 <!-- L:auc:shifted:10D:200x250:GWO --> (diferencia 0.183 <!-- L:auc-diff:shifted:10D:200x250 -->), y con 5000×10 y D = 10 la diferencia es 0.153 <!-- L:auc-diff:shifted:10D:5000x10 --> <!-- C:C-34 -->. LCGWO supera a GWO en más de 0.02 <!-- L:design:auc-tie --> en 10 <!-- L:auc-count:shifted:10D:ilsm --> de los 10 <!-- L:design:profiles --> bloques de D = 10, en 9 <!-- L:auc-count:shifted:20D:ilsm --> de D = 20, en 8 <!-- L:auc-count:shifted:30D:ilsm --> de D = 30 y en 6 <!-- L:auc-count:shifted:50D:ilsm --> de D = 50, y GWO no la supera en ningún bloque con esos D <!-- C:C-34 -->; en total son 33 <!-- L:auc-count:shifted:all:ilsm --> de 60 <!-- L:auc-blocks:shifted --> bloques, con 0 <!-- L:auc-count:shifted:all:gwo --> a favor de GWO (resumen de conteo sobre D, no prueba) <!-- C:C-34 -->. Con D = 80 y D = 120 todos los bloques empatan (10 <!-- L:auc-count:shifted:80D:tie --> y 10 <!-- L:auc-count:shifted:120D:tie --> de 10 <!-- L:design:profiles -->): la mayor diferencia es 0.016 <!-- L:auc-diff:shifted:80D:1000x50 --> con D = 80 y 0.007 <!-- L:auc-diff:shifted:120D:1000x50 --> con D = 120, con 1000×50 <!-- C:C-34 -->.

Hay una contraparte. Con 10×5000, LCGWO y GWO empatan en 5 <!-- L:auc-count:shifted:10x5000:tie --> de los 6 D, y con D = 10 LCGWO supera a GWO (1 <!-- L:auc-count:shifted:10x5000:ilsm --> bloque, con diferencia 0.026 <!-- L:auc-diff:shifted:10D:10x5000 -->; resumen de conteo por perfil sobre D, no prueba) <!-- C:C-34 -->.

#### 5.3.2 CEC2014

![ECDF de LCGWO y GWO en CEC2014, por D (filas) y perfil 10×5000, 200×250 y 5000×10 (columnas)](figures/fig_ecdf_cec.png)

*Figura {FIG:fig_ecdf_cec}. ECDF de LCGWO y GWO en CEC2014 (misma construcción que la Figura {FIG:fig_ecdf_shifted}), con $f^* = 100k$ para la función $F_k$. Análisis *post hoc* descriptivo: sin prueba, sin corrección y sin α; el efecto se mide con la diferencia de AUC (Tabla {TAB:auc_cec}). Las dos curvas se superponen y quedan en una fracción baja: por una limitación del análisis (objetivos congelados), esta figura no distingue a los algoritmos.*

**Tabla {TAB:auc_cec}. AUC de la ECDF en CEC2014, por D y perfil, para LCGWO y GWO (*post hoc*, AP1). Descriptiva: sin prueba, sin corrección y sin α. Se muestran los perfiles 10×5000, 200×250 y 5000×10. El empate de los 50 <!-- L:auc-blocks:cec --> bloques refleja la elección de objetivos, no paridad entre los algoritmos.**

| D | 10×5000 LCGWO | 10×5000 GWO | 200×250 LCGWO | 200×250 GWO | 5000×10 LCGWO | 5000×10 GWO |
|:--|--:|--:|--:|--:|--:|--:|
| 10 | 0.047 | 0.044 | 0.053 | 0.044 | 0.047 | 0.039 |
| 20 | 0.029 | 0.028 | 0.045 | 0.030 | 0.039 | 0.027 |
| 30 | 0.021 | 0.021 | 0.030 | 0.023 | 0.025 | 0.020 |
| 50 | 0.016 | 0.016 | 0.022 | 0.018 | 0.019 | 0.016 |
| 100 | 0.012 | 0.012 | 0.015 | 0.013 | 0.013 | 0.012 |

En CEC2014, los 10 <!-- L:design:profiles --> bloques de cada D empatan (10 <!-- L:auc-count:cec:10D:tie --> con D = 10, 10 <!-- L:auc-count:cec:20D:tie --> con D = 20, 10 <!-- L:auc-count:cec:30D:tie --> con D = 30, 10 <!-- L:auc-count:cec:50D:tie --> con D = 50 y 10 <!-- L:auc-count:cec:100D:tie --> con D = 100), de modo que las 50 <!-- L:auc-blocks:cec --> diferencias de AUC entre LCGWO y GWO quedan dentro del umbral de empate (resumen de conteo sobre D: 50 <!-- L:auc-count:cec:all:tie --> empates, 0 <!-- L:auc-count:cec:all:ilsm --> a favor de LCGWO y 0 <!-- L:auc-count:cec:all:gwo --> a favor de GWO); la mayor diferencia es 0.019 <!-- L:auc-diff:cec:20D:1000x50 --> <!-- C:C-35 -->. Este resultado es una limitación del análisis y no un resultado sobre los algoritmos. Con los objetivos congelados de 1e2 <!-- L:design:p1-target-high --> a 1e-8 <!-- L:design:p1-target-low -->, entre 0.13 <!-- L:cec-below-1e2:min:ILSMGWO --> y 0.49 <!-- L:cec-below-1e2:max:ILSMGWO --> de las corridas de LCGWO por bloque terminan con un error de 1e2 <!-- L:design:p1-target-high --> o menor, y entre 0.13 <!-- L:cec-below-1e2:min:GWO --> y 0.45 <!-- L:cec-below-1e2:max:GWO --> en GWO, pero casi ninguna cruza los objetivos más bajos; por eso la fracción resuelta final no pasa de 0.102 <!-- L:ecdf-final:cec:20D:250x200:ILSMGWO --> y las AUC de la tabla quedan entre 0.012 <!-- L:auc:cec:100D:10x5000:GWO --> y 0.053 <!-- L:auc:cec:10D:200x250:ILSMGWO --> <!-- C:C-35 -->. El empate de AUC en CEC2014 no contradice las victorias por prueba de §5.1.2 ni el nivel suite de §5.2, y no es evidencia de paridad.

#### 5.3.3 Math sin desplazar

![ECDF de LCGWO y GWO en math sin desplazar, por D (filas) y perfil 10×5000, 200×250 y 5000×10 (columnas)](figures/fig_ecdf_math.png)

*Figura {FIG:fig_ecdf_math}. ECDF de LCGWO y GWO en math sin desplazar (misma construcción que la Figura {FIG:fig_ecdf_shifted}); excluye las funciones de óptimo no verificado. Análisis *post hoc* descriptivo: sin prueba, sin corrección y sin α; el efecto se mide con la diferencia de AUC (Tabla {TAB:auc_math}). La figura no separa los grupos de ubicación del óptimo.*

**Tabla {TAB:auc_math}. AUC de la ECDF en math sin desplazar, por D y perfil, para LCGWO y GWO (*post hoc*, AP1). Descriptiva: sin prueba, sin corrección y sin α. Se muestran los perfiles 10×5000, 200×250 y 5000×10.**

| D | 10×5000 LCGWO | 10×5000 GWO | 200×250 LCGWO | 200×250 GWO | 5000×10 LCGWO | 5000×10 GWO |
|:--|--:|--:|--:|--:|--:|--:|
| 10 | 0.316 | 0.303 | 0.465 | 0.439 | 0.441 | 0.448 |
| 20 | 0.191 | 0.178 | 0.359 | 0.315 | 0.339 | 0.349 |
| 30 | 0.151 | 0.142 | 0.292 | 0.264 | 0.279 | 0.316 |
| 50 | 0.120 | 0.111 | 0.216 | 0.213 | 0.205 | 0.280 |
| 80 | 0.101 | 0.094 | 0.160 | 0.180 | 0.169 | 0.243 |
| 120 | 0.086 | 0.080 | 0.133 | 0.155 | 0.143 | 0.221 |

La AUC de math es consistente con que la ventaja en el tiempo de LCGWO se concentre en E intermedio y D bajo: con 200×250 y D = 20 la AUC es 0.359 <!-- L:auc:math:20D:200x250:ILSMGWO --> frente a 0.315 <!-- L:auc:math:20D:200x250:GWO --> (0.044 <!-- L:auc-diff:math:20D:200x250 -->) <!-- C:C-36 -->. Los recuentos por D sugieren lo mismo: LCGWO supera a GWO en más de 0.02 <!-- L:design:auc-tie --> en 6 <!-- L:auc-count:math:10D:ilsm --> de los 10 <!-- L:design:profiles --> bloques de D = 10, en 8 <!-- L:auc-count:math:20D:ilsm --> de D = 20 y en 6 <!-- L:auc-count:math:30D:ilsm --> de D = 30, y con D ≥ 50 no lo supera en ningún bloque (0 <!-- L:auc-count:math:50D:ilsm --> con D = 50, 0 <!-- L:auc-count:math:80D:ilsm --> con D = 80 y 0 <!-- L:auc-count:math:120D:ilsm --> con D = 120) <!-- C:C-36 -->. GWO supera a LCGWO en 2 <!-- L:auc-count:math:50D:gwo --> bloques con D = 50, en 5 <!-- L:auc-count:math:80D:gwo --> con D = 80 y en 6 <!-- L:auc-count:math:120D:gwo --> con D = 120; con 5000×10 la diferencia es de -0.075 <!-- L:auc-diff:math:50D:5000x10 --> con D = 50 y de -0.078 <!-- L:auc-diff:math:120D:5000x10 --> con D = 120, mientras que con D = 10 es -0.007 <!-- L:auc-diff:math:10D:5000x10 -->, un empate práctico <!-- C:C-36 -->. Este patrón es consistente con el de §5.1.3: en math, GWO resuelve más combinaciones con D alto. La AUC no está separada por ubicación del óptimo.

### 5.4 Misma función sin desplazar y desplazada (AP3, *post hoc*)

AP3 compara el resultado de LCGWO frente a GWO en la misma función sin desplazar (math) y desplazada, para las 8 <!-- L:rs:e2:functions --> funciones que están en las dos suites: Ackley01, Alpine01, ChungReynolds, Csendes, DixonPrice, Griewank, Salomon y Zacharov. La unidad es la celda función × D × perfil; no hay prueba nueva, solo se cruzan los resultados de §5.1. Hay 480 <!-- L:rs:e2:cells --> celdas, repartidas por igual entre los seis D, y no son independientes: las mismas funciones se repiten en todos los D y perfiles.

**Tabla {TAB:e2}. Resultado de LCGWO frente a GWO en las mismas funciones sin desplazar y desplazadas (AP3, *post hoc*), por D. Cada D tiene 80 celdas función × perfil. "Mejora", "igual" y "empeora" cuentan celdas cuyo resultado cambia (L→T, L→W, T→W), no cambia o empeora al desplazar. Descriptiva: usa los W/T/L ya calculados por la prueba de suma de rangos de Wilcoxon con Holm por bloque (α = 0.05 <!-- L:design:alpha -->); no hay prueba nueva.**

| D | celdas | W/T/L sin desplazar | W/T/L desplazada | mejora | igual | empeora |
|:--|--:|--:|--:|--:|--:|--:|
| 10 | 80 | 30/21/29 | 74/2/4 | 46 | 34 | 0 |
| 20 | 80 | 16/16/48 | 62/13/5 | 54 | 26 | 0 |
| 30 | 80 | 11/10/59 | 58/12/10 | 57 | 22 | 1 |
| 50 | 80 | 2/4/74 | 48/11/21 | 56 | 24 | 0 |
| 80 | 80 | 1/1/78 | 40/12/28 | 50 | 29 | 1 |
| 120 | 80 | 1/1/78 | 36/8/36 | 42 | 38 | 0 |

Al pasar de la versión sin desplazar a la desplazada, el resultado de LCGWO frente a GWO mejora en 305 <!-- L:rs:e2:mejora --> de las 480 <!-- L:rs:e2:cells --> celdas, queda igual en 173 <!-- L:rs:e2:igual --> y empeora en 2 <!-- L:rs:e2:empeora --> (resumen de conteo sobre D, no prueba) <!-- C:C-67 -->. Sumando las celdas, el W/T/L es 61/53/366 <!-- L:rs:e2:math --> sin desplazar y 318/58/104 <!-- L:rs:e2:shifted --> desplazadas <!-- C:C-67 -->. Esto es consistente con que el signo del resultado dependa de la ubicación del óptimo, pero el desplazamiento mueve el óptimo respecto del origen y del centro de la caja a la vez, y no separa ambos sesgos. Es una comparación descriptiva entre dos suites y no una prueba de causa.

### 5.5 Curvas de convergencia ilustrativas

![Error mediano frente a evaluaciones para LCGWO y GWO con D = 30, en ocho paneles](figures/fig_convergence_ilsm.png)

*Figura {FIG:fig_convergence_ilsm}. Error mediano $f - f^*$ (escala logarítmica) frente a evaluaciones para LCGWO (azul, continua) y GWO (naranja, discontinua), con D = 30. Cuatro funciones (Ackley01 desplazada, Rastrigin desplazada, CEC2014 F1 y CEC2014 F10) y dos perfiles (100×500 arriba, 1000×50 abajo). **Figura ilustrativa: sin banda intercuartílica (solo la mediana de las corridas), sin prueba propia, sin corrección y sin α.** La elección de las cuatro funciones no sigue un criterio declarado.*

La figura ilustra la forma de las curvas con D = 30; no se lee como muestra representativa. Las cuatro funciones se escogieron sin un criterio que podamos declarar, y las curvas no llevan banda de dispersión: es una limitación de esta figura ilustrativa, que no se usa como evidencia. Según la prueba de §5.1, en los ocho paneles LCGWO gana, empata y pierde en la distribución 2/4/2 <!-- L:rs:conv-panels --> (ganados/empatados/perdidos); esto sugiere un panorama mixto, sin que los ocho paneles permitan generalizar <!-- C:C-69 -->. Con 100×500, LCGWO termina con error mediano de 2.013 <!-- L:err:ILSMGWO:Shifted_Opfunu_Ackley01_30D:100x500 --> en Ackley01 frente a 2.035 <!-- L:err:GWO:Shifted_Opfunu_Ackley01_30D:100x500 --> de GWO, y de 59.7 <!-- L:err:ILSMGWO:Shifted_Opfunu_Rastrigin_30D:100x500 --> en Rastrigin frente a 63.0 <!-- L:err:GWO:Shifted_Opfunu_Rastrigin_30D:100x500 -->; en ambas la prueba da empate <!-- C:C-69 -->. Con 1000×50, a simple vista LCGWO baja más rápido al principio y se estanca, y GWO desciende al final y termina por debajo: en Ackley01 el error final mediano es 5.75 <!-- L:err:ILSMGWO:Shifted_Opfunu_Ackley01_30D:1000x50 --> frente a 4.51 <!-- L:err:GWO:Shifted_Opfunu_Ackley01_30D:1000x50 -->, y en Rastrigin 97.0 <!-- L:err:ILSMGWO:Shifted_Opfunu_Rastrigin_30D:1000x50 --> frente a 69.6 <!-- L:err:GWO:Shifted_Opfunu_Rastrigin_30D:1000x50 -->, con derrota de LCGWO en ambas <!-- C:C-69 -->. En CEC2014 F1, LCGWO gana en los dos perfiles; en F10 empata en ambos <!-- C:C-69 -->.

El estancamiento de LCGWO con 1000×50 es una observación visual. No tenemos una traza de diversidad que lo explique y no afirmamos su causa.

### 5.6 Discusión

Leemos la evidencia de §5.1 a §5.5 como una comparación entre LCGWO y GWO, cada lectura con su alcance (una suite, un D y una partición E × P). Ninguna se extiende a otras suites ni a otros algoritmos, y todos los análisis son *post hoc*; los de §5.2 a §5.4 además se congelaron por escrito antes de calcularse (§4.5.3). Las hipótesis de diseño H1 y H2 (§2.3) no se prueban aquí.

**Lo que dice la comparación.** Por prueba, LCGWO gana más pruebas de las que pierde a GWO en desplazadas con D ≤ 80 y en CEC2014 en los cinco D (por ejemplo 100/5/5 <!-- L:rs:d:shifted:10D --> con D = 10 en desplazadas y 133/72/95 <!-- L:rs:d:cec:100D --> con D = 100 en CEC2014) <!-- C:C-60 --><!-- C:C-61 -->. En math sin desplazar GWO gana más desde D = 20 (84/41/195 <!-- L:rs:d:math:120D --> con D = 120) <!-- C:C-62 -->, y en ingeniería el signo cambia con el perfil: 11/6/4 <!-- L:rs:p:eng:10x5000 --> con E = 10 y 6/4/11 <!-- L:rs:p:eng:5000x10 --> con E = 5000 <!-- C:C-63 -->. La ventaja no es uniforme: depende de la suite, de D y de la partición E × P.

**La ubicación del óptimo.** En math, el resultado separa los grupos: GWO gana la mayoría de las pruebas cuando el óptimo está en el origen con D ≥ 20 (8/20/152 <!-- L:rs:d:origin:120D --> con D = 120) <!-- C:C-64 -->, y LCGWO gana más de las que pierde fuera del origen con D ≤ 80 (69/14/7 <!-- L:rs:d:off-origin:20D --> con D = 20) <!-- C:C-65 -->. La advertencia de que los benchmarks con el óptimo en el centro favorecen a los algoritmos con sesgo hacia el centro [kudela2022bias] <!-- C:C-04 --> es un contexto coherente con ese patrón. En AP3, desplazar las mismas funciones mejora el resultado de LCGWO en 305 <!-- L:rs:e2:mejora --> de 480 <!-- L:rs:e2:cells --> celdas <!-- C:C-67 -->. Estos datos son consistentes con W1, sin ser soporte independiente (§5.1.3, §5.4), y no la demuestran: no separan el sesgo al origen del sesgo al centro y no atribuimos a ninguna propiedad de LCGWO la diferencia.

**Lo que no se sostiene.** La ventaja por prueba sobre GWO no se sostiene a nivel suite, salvo en 2 <!-- L:sl-sig:cec --> de 50 <!-- L:sl-cells:cec --> celdas de CEC2014 <!-- C:C-27 -->. En desplazadas, con n = 11 <!-- L:sl-nmin:shifted --> problemas, el menor $p$ ajustado alcanzable es 0.0586 <!-- L:sl-floor:shifted --> y ninguna celda puede ser significativa; un resultado no significativo ahí no indica equivalencia <!-- C:C-29 -->. El rango de Friedman de dos algoritmos favorece a LCGWO en tres de las cuatro suites, pero es un resumen descriptivo y no una prueba <!-- C:C-70 -->. En desplazadas con E = 5000 GWO gana en funciones concretas (Ackley01, Rastrigin y Salomon, entre otras) <!-- C:C-68 -->. Con E = 5000 y D bajo la ventaja de LCGWO en CEC2014 también se reduce (8/15/7 <!-- L:rs:cec:10D:5000x10 --> con D = 10) <!-- C:C-61 -->. Y en CEC2014 el empate de AUC no se lee como paridad, porque proviene de los objetivos congelados <!-- C:C-35 -->.

**Qué atribuimos y qué no.** La comparación es entre dos algoritmos completos. La diferencia con GWO es la de LCGWO tal como se corrió, y no la atribuimos a ningún componente de su diseño (planificación de $a$, memoria de pasos o cambio de distancia). Las motivaciones de diseño H1 y H2 siguen sin probarse en este artículo; los resultados de §5.1 a §5.4 no las apoyan ni las contradicen.

### 5.7 Amenazas a la validez y limitaciones

Aquí se reúne lo que limita la lectura de §5.1 a §5.6. Las desviaciones del diseño están en §4.7; aquí decimos qué le hacen a las conclusiones.

- **Sin prerregistro.** El diseño no se prerregistró: las corridas ya se habían inspeccionado cuando se fijó el plan de análisis. Todas las pruebas y las preguntas P-H son *post hoc*, incluidos AP1, AP2 y AP3, aunque sus criterios se congelaron por escrito antes de calcularse (§4.5.3). Los valores $p$ no tienen la lectura confirmatoria de un diseño prerregistrado.
- **Prueba no pareada.** Las 30 <!-- L:design:trials --> corridas de los dos algoritmos comparten semillas (1000-1029 <!-- L:design:seeds -->), pero la prueba de suma de rangos no las empareja. Mantuvimos la prueba original del barrido; este artículo no reporta otra prueba como análisis de sensibilidad. Una prueba que use la estructura de las semillas podría dar otros recuentos.
- **Sin comparador del estado del arte ni GWO canónico.** Solo comparamos LCGWO con GWO. No hay algoritmos de la familia SHADE [tanabe2014lshade], ni variantes cercanas de GWO con retroalimentación de búsquedas exitosas [luo2026searchstate], ni CMA-ES [hansen2001cma], ni el GWO canónico sin selección codiciosa como brazo. Es una decisión de diseño de este estudio exploratorio, y nada de lo reportado permite concluir algo frente a ellos.
- **Sin atribución a componentes.** La comparación es con LCGWO completo; no separa la contribución de ninguna parte de su diseño, y no reclamamos novedad algorítmica.
- **Sin ajuste de parámetros.** Ningún algoritmo se ajustó. Los valores de LCGWO son fijos, entre ellos $H$ = 6 <!-- L:design:memory-H --> ranuras y la escala de Cauchy de 0.1 <!-- L:design:cauchy-scale -->. Los resultados pueden depender de esos valores, y este diseño no lo separa.
- **El GWO comparado es una reimplementación.** Usa selección codiciosa padre-hijo, la misma que LCGWO, y horizonte $T = E - 1$ <!-- C:C-42 -->. No es el GWO canónico [mirjalili2014gwo] y no se validó contra código de referencia. La diferencia podría no trasladarse al GWO canónico.
- **La suite desplazada mide sesgo, no invarianza.** Se construyó con una sola semilla de desplazamiento, 2027 <!-- L:design:shift-seed -->, de modo que su resultado depende de un único vector de desplazamiento y no muestrea la variabilidad entre instancias. El desplazamiento no separa el sesgo al origen del sesgo al centro.
- **Potencia en desplazadas.** Con n = 11 <!-- L:sl-nmin:shifted --> problemas por D y Holm sobre 60 <!-- L:sl-cells:shifted --> celdas, el suelo de significancia es 0.0586 <!-- L:sl-floor:shifted --> <!-- C:C-29 -->. El nivel suite no puede dar un resultado significativo en esa suite, y su ausencia no es evidencia de equivalencia. En las tres suites el nivel suite casi nunca es significativo (2 <!-- L:sl-sig:cec --> de 50 <!-- L:sl-cells:cec --> celdas en CEC2014 y 0 <!-- L:sl-sig:math --> de 60 <!-- L:sl-cells:math --> en math) <!-- C:C-27 -->.
- **En CEC2014 la AUC empata por los objetivos.** Las 50 <!-- L:auc-count:cec:all:tie --> diferencias de AUC caen dentro del umbral de empate. Con los objetivos congelados, entre 0.13 <!-- L:cec-below-1e2:min:ILSMGWO --> y 0.49 <!-- L:cec-below-1e2:max:ILSMGWO --> de las corridas de LCGWO por bloque terminan con error de 1e2 o menor y pocas cruzan los objetivos más bajos, así que la ECDF final queda baja. El empate es una limitación del análisis y no paridad <!-- C:C-35 -->.
- **No se siguió el protocolo oficial de CEC2014.** El reporte técnico fija 51 <!-- L:lit:cec2014-runs --> corridas por problema y un presupuesto de 10000·D <!-- L:lit:cec2014-maxfes --> evaluaciones [liang2013cec2014]. Nosotros corrimos 30 <!-- L:design:trials --> corridas y 50,000 <!-- L:design:nfe --> evaluaciones en todos los D. Los resultados en CEC2014 no son comparables con los publicados con el protocolo oficial.
- **Corrección de comparaciones múltiples.** Holm corrige dentro de cada bloque suite × D × perfil (en ingeniería, dentro de cada perfil y de cada dimensión del problema). En ingeniería las familias son de 1 a 3 problemas, de modo que muchas pruebas quedan sin corrección efectiva. No hay corrección entre bloques, y por eso los conteos agregados sobre D o perfiles son descriptivos. El tamaño de efecto $r$ se reporta solo como mediana entre las pruebas significativas.
- **Los análisis AP1, AP2, AP3 y las curvas son descriptivos o *post hoc*.** Las curvas de convergencia (§5.5) no llevan banda de dispersión ni criterio de selección de funciones, son ilustrativas y no sostienen ningún claim por sí solas. AP3 cruza resultados ya calculados de 8 <!-- L:rs:e2:functions --> funciones; sus 480 <!-- L:rs:e2:cells --> celdas repiten las mismas funciones en todos los D y perfiles, de modo que no son independientes.
- **Ingeniería.** La prueba compara el valor final penalizado, sin una regla de factibilidad primero, de modo que un valor bajo puede corresponder a una solución que viola restricciones. Los 21 <!-- L:rs:problems:eng --> problemas incluyen RobotGripperProblem y SCPP, que pueden ser el mismo problema (sus resultados resumidos son idénticos en los 10 perfiles de la tabla de ingeniería del apéndice); si lo fueran, el conjunto tendría un problema duplicado y los recuentos de ingeniería lo contarían dos veces.
- **Math.** Los conjuntos de funciones difieren ligeramente entre análisis por las exclusiones (grupo de óptimo no verificado).
- **Los tiempos no se reportan.** El tiempo de ejecución se midió con 16 procesos en paralelo y con compilación JIT incluida, de modo que no sirve como medida de costo. No afirmamos nada sobre el costo computacional de LCGWO frente a GWO.

<!--
Claims usados: C-04, C-27, C-28, C-29, C-34, C-35, C-36, C-42, C-60, C-61, C-62, C-63, C-64, C-65, C-66, C-67, C-68, C-69 (suggested), C-70 (suggested). C-28 (suggested) se redactó con "sugiere".
No se usan: C-01, C-13, C-14, C-71 (el cronograma de a y la forma analítica no se discuten en esta sección).

PENDIENTES creados:
Ninguno con la marca PENDIENTE. Observaciones:
1. Sin id de ledger, y por eso sin número en el texto: recuento de perfiles de ingeniería con ILSMGWO mejor (se dice "todos los perfiles salvo 5000×10"); W/T/L por D de la Tabla AP3 (la tabla los trae sin id, solo se citan los totales rs:e2:*).
2. Los resultados por panel de fig_convergence_ilsm (Ackley01, Rastrigin, F1, F10) se verificaron contra rs_tests.csv (resultado de Outcome_Holm: 100×500 empate/empate, 1000×50 derrota/derrota en desplazadas; F1 victoria/victoria y F10 empate/empate en CEC2014) pero no tienen id por panel; se respaldan con rs:conv-panels = 2/4/2.
3. La tabla T_wtl_grupos no trae la columna "Math completa" (la tabla anterior sí); la suma por D de math está en rs:d:math:<D>.
4. C-61 menciona "gana más de las que pierde en los cinco D"; verificado con rs:d:cec:* (125/152/23 ... 133/72/95).

Propuestas de nuevos claims (no afirmados):
- N-1: ingeniería, en todos los perfiles salvo 5000×10 ILSMGWO gana más de las que pierde (rs:p:eng:*); C-63 dice "9 perfiles" pero ese número no tiene id.
- N-2: resultados por panel de la figura de convergencia (rs_tests.csv, D = 30, 100×500 y 1000×50).
- N-3: el efecto de Holm sobre el conteo de desplazadas (rs:sum-raw:shifted frente a rs:sum:shifted) como descripción de la corrección.
Correcciones del revisor (2026-12-16): desplazadas con D = 120 queda parejo (rs:d:shifted:120D); sin grupo de funciones ruidosas; análisis AP1-AP3; ejemplo de AP2 con 100D 250x200; Friedman de dos algoritmos movido al final de §5.1; E = 100 en CEC2014 con D = 100; pie de sl_math corregido; Holm de ingeniería con la amenaza de familias de 1 a 3 problemas; RobotGripperProblem y SCPP con resultados resumidos idénticos en los 10 perfiles (apéndice).
-->
