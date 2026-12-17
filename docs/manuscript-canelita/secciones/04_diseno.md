## 4. Diseño experimental

Este estudio es exploratorio. Compara LCGWO con GWO sobre las suites de §4.2 y 10 <!-- L:design:profiles --> particiones del mismo presupuesto. La prueba por problema es la original del barrido de corridas v4, y los análisis AP1, AP2 y AP3 son *post hoc*, como se declara en §4.5 y §4.7. El estudio no incluye algoritmos del estado del arte ni variantes cercanas de GWO, y ningún algoritmo se ajustó. Las desviaciones de la buena práctica se reúnen en §4.7.

### 4.1 Preguntas de investigación (*post hoc*)

Formulamos cinco preguntas, cada una ligada al análisis que la contesta. Son *post hoc* (§4.5 y §4.7): orientan la lectura y no son hipótesis confirmatorias. Ninguna presupone la dirección del resultado, y ninguna atribuye una diferencia a un componente de LCGWO: el algoritmo se compara completo. La etiqueta P-H distingue estas preguntas de los análisis *post hoc* AP1 y AP2 de §4.5.

**Tabla {TAB:preguntas}.** Preguntas *post hoc* y los análisis que las contestan.

| Etiqueta | Pregunta | Análisis |
|---|---|---|
| P-H1 | ¿LCGWO difiere de GWO en el valor final por problema, dentro de cada bloque suite × D × perfil? | Prueba original (§4.5.1); W/T/L por bloque |
| P-H2 | ¿La diferencia se sostiene a nivel suite, con el problema como unidad? | AP2 |
| P-H3 | ¿La diferencia cambia con la ubicación del óptimo respecto del origen? | Suite desplazada; math por grupo de ubicación del óptimo; comparación AP3 |
| P-H4 | ¿La diferencia cambia con la partición E × P del presupuesto de 50,000 <!-- L:design:nfe --> evaluaciones? | La misma prueba, leída perfil por perfil. No se contrasta una interacción perfil × algoritmo (queda como pendiente). |
| P-H5 | ¿Cómo se ven los dos algoritmos a lo largo del presupuesto? | AP1 (ECDF y AUC, descriptivo) |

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

Ingeniería usa 21 <!-- L:rs:problems:eng --> problemas de dimensión propia cada uno, sin variar D.

#### 4.2.1 Desplazadas

- **Construcción.** Partimos de 11 <!-- L:design:shifted-base-functions --> funciones base: Sphere, Rastrigin y Rosenbrock son clases propias de la biblioteca experimental cmenlab, y las otras 8 vienen de opfunu [opfunu]: Ackley01, Alpine01, ChungReynolds, Csendes, DixonPrice, Griewank, Salomon y Zacharov. Cada una se evalúa en todas las dimensiones de desplazadas de la Tabla {TAB:suites}, lo que da 66 <!-- L:count:problems:shifted --> problemas. La función desplazada es $f_s(x) = f(x - o)$, con $o_d \sim U(0.8\,l_d,\; 0.8\,u_d)$ y semilla de desplazamiento 2027 <!-- L:design:shift-seed -->. Si $x^* + o$ cae fuera de la caja, las coordenadas afectadas se vuelven a sortear. La caja $[l, u]$ **no** se desplaza: conserva los límites de la función base. Las funciones no se rotan.
- **Qué mide.** Esta suite mide la sensibilidad de cada algoritmo a la ubicación del óptimo respecto del origen y del centro de la caja, es decir, el sesgo al origen o al centro. El tema del sesgo al centro en los benchmarks se discute en [kudela2022bias]. La suite no mide invarianza a traslaciones: como la caja queda fija, la inicialización y el recorte no se trasladan junto con la función, y la propiedad no puede comprobarse con estas corridas. Esa propiedad, para el operador de LCGWO, se trata analíticamente en §3.
- **Exclusiones.** Ninguna a priori ni *post hoc*: los 66 <!-- L:count:problems:shifted --> problemas entran a todos los análisis. En AP1 se usa la función base para fijar $f^*$.

#### 4.2.2 CEC2014

- **Composición.** Las 30 <!-- L:count:problems:cec:10D --> funciones de la suite CEC2014 de un solo objetivo con parámetros reales, en D = 10, 20, 30, 50 y 100, que son las dimensiones que cmenlab provee hasta 100. El reporte técnico lista D = 10, 30, 50 y 100 [liang2013cec2014], así que D = 20 queda fuera de las dimensiones del protocolo oficial. Las funciones son desplazadas y rotadas por construcción, y $f^*_k = 100\,k$ para la función $k$ [liang2013cec2014]. PENDIENTE: origen de la implementación de CEC2014 que usa cmenlab (¿opfunu?) <!-- resp: curador de literatura -->.
- **Desviación del protocolo oficial.** No seguimos el protocolo oficial. Corremos 30 <!-- L:count:trials --> corridas y 50,000 <!-- L:design:nfe --> evaluaciones, iguales en todas las dimensiones, por decisión del proyecto. El reporte técnico oficial fija 51 <!-- L:lit:cec2014-runs --> corridas por problema y MaxFES = 10000·D <!-- L:lit:cec2014-maxfes --> [liang2013cec2014].
- **Exclusiones.** Ninguna.

#### 4.2.3 Matemáticas sin desplazar

- **Composición.** Funciones de opfunu [opfunu] en su forma original, con el óptimo donde lo sitúa la definición. Se dejan sin desplazar a propósito: su ubicación del óptimo es la variable de lectura. Cada función lleva el grupo de ubicación de su óptimo, tomado de la tabla de óptimos del barrido (material suplementario): *origin*, *off-origin* y *unverified* (sin óptimo verificado); los tres grupos suman los 207 <!-- L:count:problems:math --> problemas función × D. Los resultados de math se leen siempre por grupo y no se suman entre grupos.
- **Número de funciones por D.** Varía con D, como muestra la Tabla {TAB:suites}, por las exclusiones a priori de abajo.
- **Exclusiones a priori (en el código de la corrida).** Deb03 en todas las D, OddSquare desde D = 30, Katsuura desde D = 80, Mishra07 en D = 120, por inutilizables numéricamente. LennardJones en D = 80 y 120, porque opfunu no ofrece esas dimensiones. No se decidieron mirando resultados.
- **Exclusiones *post hoc*.** En AP1 (§4.5) se omiten las funciones del grupo *unverified*, que son 41 <!-- L:count:fdcells:math:unverified --> problemas función × D. AP2 y la tabla original sí las incluyen. Por eso el conjunto de funciones de math no es idéntico entre análisis.

#### 4.2.4 Ingeniería

- **Composición.** Problemas de enoppy [enoppy], 21 <!-- L:rs:problems:eng --> en las pruebas, entre ellos RobotGripperProblem, cada uno con su dimensión.
- **Exclusiones a priori.** Los problemas sin punto factible conocido: PDP_5D, PFSP_3D y TRP_8D. Se fijaron en el código de la corrida.
- **Evaluación.** Ambos brazos optimizan la misma función penalizada de enoppy, y la prueba compara el valor final de esa función, es decir, el objetivo penalizado por la violación de restricciones. No aplicamos una regla de factibilidad primero: un valor final infactible se compara por su valor penalizado, igual que uno factible.
- **Alcance.** Esta suite no entra a AP1 ni a AP2: no hay $f^*$ común.

### 4.3 Presupuesto, perfiles y condiciones comunes

- **Presupuesto.** 50,000 <!-- L:design:nfe --> evaluaciones de la función objetivo, como tope exacto de evaluaciones, igual para todos los algoritmos. La población inicial cuesta $P$ evaluaciones dentro del mismo presupuesto.
- **Perfiles E × P.** El presupuesto se parte de 10 <!-- L:design:profiles --> maneras con $E \cdot P$ igual a 50,000 <!-- L:design:nfe -->, donde $E$ es el número de épocas y $P$ el tamaño de la población. Los perfiles son 10×5000, 25×2000, 50×1000, 100×500, 200×250, 250×200, 500×100, 1000×50, 2000×25 y 5000×10 (E × P). Como la inicialización gasta una época de presupuesto, el bucle evolutivo corre $T = E - 1$ generaciones, y las planificaciones de $a$ llegan a 0 en la última actualización, en todos los algoritmos.
- **Paro.** Solo por presupuesto. No hay paro por umbral de error, por tiempo ni por estancamiento. Una corrida que alcanza $f^*$ continúa hasta agotar el presupuesto, y el éxito se cuenta después.
- **Límites.** En todos los algoritmos, los hijos se recortan a la caja y luego se aplica selección codiciosa: el hijo sustituye al padre solo si lo mejora estrictamente. No hay reinicios, archivo externo, reparación evaluada ni búsqueda local. Un valor NaN se puntúa como $+\infty$ en todos los brazos.
- **Inicialización y semillas.** La población inicial es uniforme en la caja. La semilla de cada corrida es una semilla base más el índice de corrida: las semillas son 1000-1029 <!-- L:design:seeds -->, las mismas en los dos algoritmos, con 30 <!-- L:count:trials --> corridas por celda. Con la misma semilla, los dos algoritmos parten de la misma población inicial. La prueba de §4.5.1 no empareja las corridas: trata los dos conjuntos de 30 valores como muestras independientes. No suponemos ningún acoplamiento posterior de los flujos aleatorios entre algoritmos.
- **Corridas atípicas.** No se descartó ninguna corrida. Las exclusiones son de problemas y se listan en §4.2.

### 4.4 Algoritmos comparados

Compartimos entre brazos el presupuesto, el criterio de paro, la inicialización, el recorte a la caja y la selección codiciosa, de modo que las diferencias entre brazos no vienen de ellos.

#### 4.4.1 GWO

GWO es una reimplementación sobre el GWO de la implementación de referencia de cmenlab. Se aparta del GWO original [mirjalili2014gwo] en la **selección codiciosa** entre padre e hijo, que hereda de la colección. Se aparta del GWO de la colección solo en el horizonte: $a_t = 2 - 2t/T$ con $T = E - 1$. Las tres mejores soluciones de la población actual (los guías $L_1, L_2, L_3$) tiran de cada individuo:

$$x_i' = \frac{1}{3}\sum_{j=1}^{3}\Bigl(L_j - A_{ij}\,\lvert C_{ij}\,L_j - x_i\rvert\Bigr),\quad A_{ij} = a_t(2r_1 - 1),\quad C_{ij} = 2 r_2,$$

con $r_1, r_2 \sim U(0,1)$ por individuo, guía y dimensión. GWO no tiene parámetros fuera de su programa lineal.

#### 4.4.2 LCGWO

El algoritmo se define en §3. Aquí solo lo necesario para leer la comparación. En la época $t$, con los mismos tres guías:

$$Y_j = L_j - A\,C\,\lvert L_j - x_i\rvert,\quad A = 2 f_A\, a_t\,(2r_1 - 1),\quad C = 4 f_C\, r_2,\quad a_t = 2\Bigl(1 - (t/T)^{\ln(t+1)}\Bigr),$$

y $x_i' = \frac{1}{3}\sum_j Y_j$, recortado a la caja. La planificación es una ley de potencias con exponente $\ln(t+1)$. Los multiplicadores $f_A, f_C$ se muestrean de una Cauchy truncada centrada en una ranura de la memoria $M_f$; tras cada época, si algún individuo mejora, la ranura siguiente se sobrescribe con la media de Lehmer ponderada de los multiplicadores exitosos. Con $f_A = f_C = 1/2$ se recuperan el $A$ y el $C$ de GWO.

#### 4.4.3 Parámetros y su origen

Ningún algoritmo se ajustó, así que no hay presupuesto de ajuste ni instancias de ajuste. Los parámetros son fijos.

Los parámetros de LCGWO, sus valores y su origen están en la Tabla {TAB:parametros} de §3.2. $H$ = 6 <!-- L:design:memory-H --> ranuras y la escala de la Cauchy truncada de 0.1 <!-- L:design:cauchy-scale --> son elecciones fijas de implementación, y su atribución de origen a SHADE, JADE o L-SHADE está PENDIENTE de leer los textos. El tamaño de población $P$ y las épocas $E$ son los de cada perfil (§4.3). La tabla declara de dónde viene cada valor; no se afirma que el valor sea óptimo.

### 4.5 Métricas y plan estadístico

#### 4.5.1 Prueba por problema: la original del barrido

La comparación por problema usa la prueba original del barrido de v4, que definimos antes de este artículo. No se prerregistró el análisis y las corridas ya se habían inspeccionado cuando se fijaron los análisis AP1, AP2 y AP3, así que todo es *post hoc*. Las corridas de los dos algoritmos comparten semillas, pero la prueba no las empareja. Mantuvimos la prueba original.

- **Fuente de la tabla.** La tabla de resultados es `ILSMGWO_vs_GWO.xlsx` con sha256 649aed7e4caedd52be896b5b9f96abcf0d12d71c74e71bdbeafaa307b27b03c8 <!-- L:rs:xlsx-sha256 -->. Se recalculó con el código del barrido (commit 05b89de <!-- L:rs:recalc-commit -->) a partir de los valores finales guardados de v4, sin corridas nuevas. El mismo código reproduce sin diferencias las pruebas que el barrido guardó con su configuración original.
- **Variable.** El valor final de cada corrida, sin ajustes.
- **Prueba por problema.** Prueba de suma de rangos de Wilcoxon (Mann-Whitney U) [wilcoxon1945], bilateral, sobre el valor final de las 30 <!-- L:count:trials --> corridas de cada algoritmo.
- **Corrección.** Holm [holm1979] dentro de cada bloque suite × D × perfil y, en ingeniería, dentro de cada perfil y de cada dimensión del problema (familias de 1 a 3 problemas). No hay corrección entre bloques ni entre suites.
- **Significancia.** Nivel $\alpha$ sobre el $p$ ajustado. El valor es $\alpha$ = 0.05 <!-- L:design:alpha -->.
- **W/T/L.** Es W si el $p$ ajustado es menor que $\alpha$ y la suma de rangos favorece a LCGWO; L si favorece a GWO; T en otro caso. Los conteos W/T/L sumados sobre problemas, perfiles, D o grupos son conteos de pruebas individuales, cada una con su propio Holm; son un resumen descriptivo, no una prueba, y no hay corrección entre bloques.
- **Efecto.** El tamaño de efecto es $r$ de la tabla original (`Effect_Size_r`): $r$ es la correlación biserial de rangos de la prueba de suma de rangos, $r = 1 - 2U/(n_1 n_2)$, positiva a favor de LCGWO. Reportamos solo $|r|$ y solo su mediana entre las pruebas significativas de cada suite; no asignamos etiquetas de magnitud.
- **Ingeniería.** La prueba compara el valor final penalizado de cada corrida, sin regla de factibilidad primero (§4.2.4). AP2 no se aplica en esta suite.
- **Rango descriptivo.** La tabla original incluye un rango medio de Friedman con dos algoritmos por suite (1 para el mejor, 2 para el peor, 1.5 en empate). Ordena por la media, por lo que puede discrepar del W/T/L. Es descriptivo, sin prueba, y no sustituye al W/T/L.

#### 4.5.2 Niveles de afirmación

**Tabla {TAB:niveles}.** Niveles de afirmación del plan estadístico.

| Nivel | Prueba y familia | Qué permite | Qué no permite |
|---|---|---|---|
| Por problema (problema × D × perfil) | Suma de rangos de Wilcoxon y Holm dentro de suite × D × perfil (en ingeniería, dentro de cada perfil y de cada dimensión del problema); $\lvert r \rvert$ | Una diferencia en ese problema, D y perfil | Generalizar a otros problemas; leer un empate como equivalencia |
| Por celda (suite × D × perfil) | (a) W/T/L descriptivo; (b) AP2 | (a) Conteos por celda; (b) una afirmación inferencial sobre los problemas de la celda | Tratar el W/T/L como prueba de superioridad |
| Por suite | Solo AP2, con Holm sobre todas las celdas D × perfil de la suite | En CEC2014 y math, cuántas celdas son significativas | Agregar sobre D; en desplazadas, cualquier afirmación de significancia (§4.5.3) |
| En el tiempo (AP1) | AUC de la ECDF, sin prueba | Diferencias descriptivas por bloque | Afirmaciones inferenciales; agregar sobre D |

#### 4.5.3 Análisis *post hoc* congelados antes de calcularse

Los datos de v4 ya se habían inspeccionado. Los criterios de AP1 y AP2 se escribieron antes de ejecutar cada análisis y no se cambiaron umbrales, objetivos, perfiles de figura ni familias de corrección después. Si uno contradice a un resultado de la prueba por problema (§4.5.1), se reportan los dos.

**AP1. Desempeño en el tiempo.** ECDF, AUC, ERT y una vista de presupuesto fijo, calculados con nuestros scripts de análisis, publicados con el código, sobre el error $f - f^*$. El texto reporta y analiza la ECDF y la AUC. El ERT y el presupuesto fijo se calcularon y se publican con los resultados generados (material suplementario); no se analizan en el texto.

- **Valor de $f^*$.** En CEC2014, $100\,k$ para la función $k$. En desplazadas y math, el $f_{\text{global}}$ conocido, tomado de la tabla de óptimos del barrido; para desplazadas, el de la función base. Sphere, Rastrigin y Rosenbrock son implementaciones propias de cmenlab, no de opfunu, con $f_{\text{global}} = 0$ y no aparecen en esa tabla, así que se usa $f^* = 0$. Los errores negativos por redondeo se recortan a 0.
- **Exclusiones.** Ingeniería y las funciones *unverified*. El valor de $f^*$ de esas clases propias se añadió como enmienda antes del cálculo completo, tras una prueba de humo sobre unos pocos bloques en la que no se miraron resultados de comparación.
- **Objetivos.** 51 <!-- L:design:p1-targets --> objetivos de error log-espaciados, de 1e2 <!-- L:design:p1-target-high --> a 1e-8 <!-- L:design:p1-target-low -->, con los valores por defecto del script.
- **Datos y resolución.** LCGWO y GWO de v4. La resolución es un punto por época más el punto inicial en NFE = $P$, no uno por evaluación. Los perfiles con pocas épocas dan ECDF gruesas.
- **Agregación.** Por bloque suite × D × perfil: 60 <!-- L:auc-blocks:shifted --> en desplazadas, 50 <!-- L:auc-blocks:cec --> en CEC2014 y 60 <!-- L:auc-blocks:math --> en math. Nunca se agrega sobre D. Las ECDF de las figuras son las de los perfiles 10×5000, 200×250 y 5000×10, por suite y D.
- **Lectura.** La AUC es descriptiva y sin prueba. Una diferencia menor que el umbral de empate práctico, 0.02 <!-- L:design:auc-tie -->, se lee como empate. El umbral se fijó antes de ver los valores.

**AP2. Nivel suite.** Prueba de rangos con signo de Wilcoxon, bilateral, pareada por problema (cada problema aporta la mediana de las 30 corridas de cada algoritmo), de LCGWO frente a GWO, por celda suite × D × perfil; a diferencia de la prueba por problema, aquí la unidad es el problema. Holm corrige sobre todas las celdas D × perfil de cada suite: 50 <!-- L:sl-cells:cec --> en CEC2014, 60 <!-- L:sl-cells:math --> en math y 60 <!-- L:sl-cells:shifted --> en desplazadas. Se reportan $n$, el número de problemas con mediana menor para cada brazo, los empates, $p$ crudo y $p$ ajustado. No se aplica en ingeniería.

- **Suelo de significancia en desplazadas.** Con $n$ = 11 <!-- L:sl-nmin:shifted --> problemas por celda y Holm sobre 60 <!-- L:sl-cells:shifted --> celdas, el menor $p$ ajustado alcanzable es 0.0586 <!-- L:sl-floor:shifted -->. Es mayor que 0.05, así que ninguna celda de desplazadas puede ser significativa a nivel suite, por construcción del diseño <!-- C:C-29 -->. Un resultado no significativo ahí no indica equivalencia ni ausencia de efecto. En CEC2014 y math, $n$ mínimo por celda es 30 <!-- L:sl-nmin:cec --> y 32 <!-- L:sl-nmin:math -->.

**AP3. Misma función sin desplazar y desplazada.** Se congeló antes de calcularse. Funciones: las que están en math y en desplazadas (Ackley01, Alpine01, ChungReynolds, Csendes, DixonPrice, Griewank, Salomon y Zacharov), en todas las D y perfiles que tengan ambas. Unidad: la celda función × D × perfil. Datos: los resultados ya calculados de la tabla original; no se hace ninguna prueba nueva. Estadístico: tabla cruzada de resultados W/T/L de LCGWO sin desplazar frente a desplazada. Lectura, descriptiva y sin prueba: se cuentan las celdas en que el resultado mejora para LCGWO al desplazar, las que no cambian y las que empeoran.

#### 4.5.4 Inconsistencias entre análisis

Declaramos dos, que afectan la comparación entre análisis y no los resultados de cada uno:

1. AP1 excluye las funciones *unverified* de math; AP2 y la tabla original las incluyen. El conjunto de funciones de math difiere entre análisis.
2. La unidad difiere: la tabla original usa las 30 corridas de cada problema; AP2 usa la mediana por problema.

### 4.6 Hardware, software y tiempos

- **Equipo.** Intel Core i5-12600KF, 16 CPU lógicas, 31 GB de RAM; 16 procesos en paralelo (todos los núcleos lógicos) <!-- S:count:hardware -->.
- **Sistema operativo.** Linux, openSUSE Leap 16.0 <!-- L:design:os -->, núcleo de la serie 6.12, arquitectura x86_64.
- **Software.** Python, cmenpy, cmenlab, opfunu-core, enoppy-core, numpy, numba y pandas, con las versiones registradas en los resultados publicados: Python 3.13.15 <!-- L:design:python -->, cmenpy 2026b2 <!-- L:design:pkg:cmenpy -->, cmenlab 2026a0 <!-- L:design:pkg:cmenlab -->, opfunu-core 2026.0 <!-- L:design:pkg:opfunu-core -->, enoppy-core 0.1.2.1 <!-- L:design:pkg:enoppy-core -->, numpy 2.5.4 <!-- L:design:pkg:numpy -->, numba 0.68.1 <!-- L:design:pkg:numba --> y pandas 3.1.2 <!-- L:design:pkg:pandas -->. Código de v4 en commit 2145c998fcd0efb26353ae9b485854f5f8696181 <!-- S:count:commit:v4 -->. El código que fija el diseño ejecutado (30 corridas, semillas 1000-1029 <!-- L:design:seeds -->, semilla de desplazamiento 2027 <!-- L:design:shift-seed -->) es el script de v4 del commit 2145c99, que reutiliza el de v3. El script del barrido de presupuesto trae valores por defecto de corridas, semilla y desplazamiento que **no** son los ejecutados. PENDIENTE: enlace del repositorio y lugar de publicación de los datos crudos <!-- resp: usuarios -->.
- **Tiempos.** El tiempo de ejecución se registró por corrida. Se midió con 16 procesos simultáneos y con la compilación JIT de numba incluida. No es una medida limpia de costo: cualquier tiempo se reporta solo como orden de magnitud y con esta salvedad. No se reporta tiempo por evaluación.

### 4.7 Desviaciones respecto de la buena práctica

> **Desviaciones del protocolo y limitaciones del diseño.** Las retomamos en la sección de amenazas a la validez.
>
> - **Sin prerregistro.** El diseño experimental no se prerregistró. Las corridas de LCGWO frente a GWO ya se habían inspeccionado cuando se fijaron los análisis AP1, AP2 y AP3. Por eso todas las hipótesis y todas las pruebas son *post hoc*. Los únicos análisis cuyos criterios se congelaron por escrito antes de calcularse son AP1, AP2 y AP3, y también son *post hoc*.
> - **Sin estado del arte ni ajuste.** El estudio compara LCGWO con GWO. No incluye algoritmos del estado del arte ni variantes cercanas de GWO, así que no permite conclusiones frente a ellos. No atribuye la diferencia a ningún componente de LCGWO. Ningún algoritmo se ajustó: los parámetros de LCGWO son fijos y GWO no tiene parámetros fuera de su programa lineal.
> - **El GWO comparado.** Es una reimplementación con selección codiciosa padre-hijo, la misma que usa LCGWO, y con $a$ llevado a cero en la última actualización. Puede comportarse distinto del GWO original. No se validó contra código de referencia.
> - **Condiciones comunes.** Ambos algoritmos comparten presupuesto de 50,000 <!-- L:design:nfe --> evaluaciones (contando la población inicial), criterio de paro (solo el presupuesto), inicialización uniforme y recorte a la caja.
> - **Prueba original, sin emparejar.** Las corridas de los dos algoritmos comparten semillas (1000-1029 <!-- L:design:seeds -->), pero la prueba de suma de rangos no las empareja. Decidimos mantener la prueba original del barrido; este artículo no reporta otra prueba como análisis de sensibilidad.
> - **CEC2014.** No se usó su protocolo oficial: se corrieron 30 <!-- L:count:trials --> corridas y el mismo presupuesto en todas las dimensiones [liang2013cec2014].
> - **Suite desplazada.** Se construyó con la semilla de desplazamiento 2027 <!-- L:design:shift-seed -->, fijada por el script de ejecución y no por los valores por defecto del script del barrido. Conserva los límites de la función base. Mide la sensibilidad a la ubicación del óptimo (el sesgo al origen o al centro), no la invarianza a traslaciones.
> - **Funciones con óptimo en el origen.** Los resultados de math se leen por grupo de ubicación del óptimo y no se suman entre grupos. No se interpretan como evidencia de calidad de ninguno de los algoritmos sin esa separación.
> - **Ingeniería.** Ambos algoritmos optimizan la función penalizada de enoppy y la prueba compara su valor final penalizado, sin regla de factibilidad primero. RobotGripperProblem y SCPP pueden ser el mismo problema, y no se excluyó ninguno.
> - **Exclusiones.** Algunas se fijaron antes de la corrida: los problemas sin punto factible y las funciones numéricamente inutilizables en ciertas dimensiones. Otras son *post hoc*: en el análisis en el tiempo, las funciones sin óptimo verificado. Por eso los conjuntos de funciones de math difieren entre análisis.
> - **Comparaciones múltiples y efecto.** La corrección de Holm se aplica dentro de cada bloque suite × D × perfil (en ingeniería, dentro de cada perfil y de cada dimensión del problema). No hay corrección entre bloques, así que los conteos agregados son descriptivos. El tamaño de efecto $\lvert r \rvert$ se reporta solo como mediana entre las pruebas significativas de cada suite.
> - **Potencia a nivel suite.** En desplazadas, con 11 <!-- L:sl-nmin:shifted --> problemas por celda, la prueba a nivel suite no puede alcanzar significancia tras la corrección: el menor $p$ ajustado posible es 0.0586 <!-- L:sl-floor:shifted --> <!-- C:C-29 -->. Su resultado no se interpreta como equivalencia.
> - **Tiempos de cómputo.** Se midieron con ejecución paralela y compilación JIT. Solo indican un orden de magnitud.

<!--
CLAIMS USADOS:
- C-29 (demonstrated): suelo de significancia en desplazadas (§4.5.3 y §4.7). Es propiedad del diseño.
- Sección de nivel 1 y 2: sin claims de resultado. No se afirma ninguno. C-70 (rango de Friedman con dos algoritmos) solo se describe como columna de la tabla original, sin cifras.
- Claims relacionados NO afirmados (pending): C-02, C-07/C-08 (se remite a §3), C-42 (hecho de diseño verificable en el código), C-38 (origen de la regla de memoria).

ALCANCE: solo ILSMGWO frente a GWO de la corrida original v4, con la prueba original (decisions/alcance_ilsmgwo_vs_gwo.md). Ids usados para la fuente: rs:xlsx-sha256, rs:recalc-commit, rs:problems:eng.

PENDIENTES CREADOS:
- origen de la implementación de CEC2014 en cmenlab | curador de literatura
- confirmar si H = 6 coincide con L-SHADE | curador de literatura
- enlace del repositorio y publicación de datos crudos | usuarios
- claves de citas no verificadas, marcadas PENDIENTE: ninguna en esta sección (tanabe2013shade, zhang2009jade, liang2013cec2014, kudela2022bias y wilcoxon1945 son verified en el log)
Correcciones del revisor (2026-12-16): sin grupo de funciones ruidosas (rs:problems:noisy = 0; origin/off-origin/unverified suman los 207 problemas); lista de 11 funciones base corregida; análisis AP1-AP3; r definida; W/L por suma de rangos; AP2 descrita como Wilcoxon pareada por problema; Holm de ingeniería por perfil y dimensión (familias de 1 a 3 problemas).
-->
