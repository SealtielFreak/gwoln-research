## 4. Diseño experimental

Evaluamos LCGWO frente a GWO con reemplazo voraz en cuatro conjuntos de problemas, con diez perfiles de presupuesto de un mismo presupuesto total, y ejecutamos una ablación de los componentes de LCGWO sobre los mismos problemas, semillas y perfiles. Cada brazo recibe el mismo presupuesto, las mismas semillas y las mismas poblaciones iniciales, y las pruebas se calculan una dimensión a la vez. Los conjuntos se presentan primero desplazados, porque las funciones cuyo óptimo no está en el origen son la evidencia que cuenta para una variante de GWO (Sección 2.4). El diseño no sigue el protocolo CEC (Sección 4.7).

### 4.1 Problemas

Una *celda función-dimensión* es una función en una dimensión. Una *prueba* es una celda en un perfil de presupuesto (Sección 4.3), por lo que cada conjunto aporta diez pruebas por celda a cada contraste. La Tabla 2 resume los conjuntos; cada contraste tiene 4430 pruebas.

**Tabla 2.** Conjuntos de problemas: fuente, número de celdas función-dimensión, dimensiones, valor óptimo y número de pruebas por contraste (celdas por diez perfiles).

| Conjunto | Fuente | Celdas | Dimensiones D | f^\* | Pruebas por contraste |
|---|---|---|---|---|---|
| shifted | 11 funciones con un desplazamiento semilla (Sección 4.1.1) | 66 | 10, 20, 30, 50, 80, 120 | 0 | 660 |
| CEC2014 | opfunu `cec2014`, F1–F30 (Liang et al., 2013) | 150 | 10, 20, 30, 50, 100 | 100k para la función k | 1500 |
| unshifted math | funciones opfunu por nombre (Van Thieu, 2024) | 207 | 10, 20, 30, 50, 80, 120 | declarado por la biblioteca | 2070 |
| engineering | problemas RWCO 2020 de enoppy [[NEEDS-REF: RWCO 2020 real-world constrained optimization suite and the enoppy library]] | 20 problemas distintos | fija por problema (2 a 48) | no se publica aquí | 200 |

#### 4.1.1 Funciones desplazadas

El conjunto desplazado tiene 11 funciones en cada una de seis dimensiones. Cada función se evalúa como f_sh(x) = f(x − o), donde f es la función base y o ∈ ℝ^D un vector de desplazamiento, al estilo CEC: cada coordenada se obtiene como o_d ∼ U(0.8 lb_d, 0.8 ub_d), el óptimo se mueve a x^\* = x^\*_base + o, cualquier coordenada con x^\*_d fuera de [lb_d, ub_d] se vuelve a sortear hasta quedar dentro, y f^\* = 0. El generador se inicializa con la terna (semilla de desplazamiento 2027, D, índice de la función), de modo que todos los algoritmos ven el mismo o para una función y una dimensión dadas, y los vectores para dimensiones distintas son sorteos independientes. Se almacenan en `shift_vectors.csv`. Los límites no se mueven, por lo que el conjunto prueba la sensibilidad a la ubicación del óptimo y no la invariancia a la traslación (Sección 4.7).

**Tabla 3.** Conjunto desplazado: función base, dominio de búsqueda (el mismo en cada coordenada) y óptimo base x^\*_base antes del desplazamiento. Ocho funciones provienen de opfunu (Van Thieu, 2024). Sphere, Rastrigin y Rosenbrock están implementadas en el marco experimental, y el envoltorio de desplazamiento es el del marco. Cada función usa la regla de desplazamiento anterior y tiene f^\* = 0.

| Función base | Dominio de búsqueda | Óptimo base x^\*_base |
|---|---|---|
| Ackley01 | [−35, 35]^D | 0 |
| Alpine01 | [−10, 10]^D | 0 |
| ChungReynolds | [−100, 100]^D | 0 |
| Csendes | [−1, 1]^D | 0 |
| DixonPrice | [−10, 10]^D | no nulo, según la biblioteca |
| Griewank | [−100, 100]^D | 0 |
| Rastrigin | [−5.12, 5.12]^D | 0 |
| Rosenbrock | [−30, 30]^D | 1 |
| Salomon | [−100, 100]^D | 0 |
| Sphere | [−100, 100]^D | 0 |
| Zacharov | [−5, 10]^D | 0 |

Zacharov tiene una caja asimétrica, por lo que para ella el origen no es el centro del dominio ni siquiera antes del desplazamiento.

#### 4.1.2 CEC2014

El conjunto CEC2014 tiene 30 funciones, de F1 a F30, tomadas de la implementación de opfunu de las definiciones de 2014 (Liang et al., 2013): tres unimodales, trece multimodales simples, seis híbridas y ocho de composición. Están desplazadas, y la mayoría están rotadas, en el dominio [−100, 100]^D, con f^\*_k = 100k para la función k. Usamos las dimensiones que define el conjunto hasta 100, a saber 10, 20, 30, 50 y 100, con 30 funciones en cada dimensión. El presupuesto no es el presupuesto CEC (Sección 4.3).

#### 4.1.3 Funciones matemáticas no desplazadas, agrupadas por ubicación del óptimo

El conjunto matemático toma las funciones que opfunu proporciona por nombre, en D = 10, 20, 30, 50, 80 y 120. Tiene 207 celdas, con 36, 36, 35, 35, 33 y 32 funciones en las seis dimensiones. Quartic y XinSheYang01 se excluyen porque contienen términos de ruido aleatorio, y Deb03 porque es NaN casi en todas partes. Otras celdas se dejan fuera cuando la función no puede usarse: OddSquare desde D = 30 (su evaluación produce un error), Katsuura desde D = 80 (desbordamiento), Mishra07 en D = 120, y LennardJones en D = 80 y 120 (la biblioteca devuelve una versión de seis dimensiones, que el filtro de dimensión descarta).

Etiquetamos cada celda según la ubicación de su óptimo, evaluando la función en el origen y en el óptimo declarado por la biblioteca (`optima.csv`). En el grupo *origen*, f(0) es igual al f^\* declarado dentro de 10^−6 max(1, |f^\*|). En el grupo *fuera del origen*, f(0) no es igual a f^\*, pero f(x^\*) sí lo es, para el x^\* de la biblioteca. En el grupo *no verificado* existe un f^\* declarado pero no pudo confirmarse: no se cumple ninguna de las dos condiciones, por lo que el valor declarado no se reproduce con el óptimo propio de la biblioteca. Los grupos son conjuntos de funciones distintas, de modo que una diferencia entre grupos es una diferencia entre conjuntos de funciones, no entre dos versiones de una misma función.

**Tabla 4.** Conjunto matemático no desplazado, agrupado por ubicación del óptimo. Los rangos de dimensiones entre paréntesis indican dónde una función tiene menos de seis celdas.

| Grupo | Funciones | Celdas |
|---|---|---|
| origen | AMGM, Ackley01, Alpine01, Brown, ChungReynolds, Cigar, Csendes, DropWave, Exponential, Griewank, Infinity, Katsuura (D ≤ 50), Mishra11, MultiModal, NeedleEye, Salomon, YaoLiu04, Zacharov, ZeroSum | 112 |
| fuera del origen | CosineMixture, Deceptive, DeflectedCorrugatedSpring, DixonPrice, Levy03, Mishra01, Mishra02, Qing, Quintic | 54 |
| f^\* no verificado | Alpine02, Deb01, EggHolder, LennardJones (D ≤ 50), Mishra07 (D ≤ 80), OddSquare (D ≤ 20), Parsopoulos, Rana | 41 |

#### 4.1.4 Problemas de ingeniería

El conjunto de ingeniería es la colección de problemas reales con restricciones de enoppy (RWCO 2020) [[NEEDS-REF: RWCO 2020 real-world constrained optimization suite and the enoppy library]]. La colección tiene 24 problemas, y se ejecutaron 21. Tres, PDP, PFSP y TRP, no se ejecutaron, porque ejecuciones previas no encontraron ningún punto factible en ellos; no afirmamos que no exista ningún punto factible. De los 21 problemas ejecutados, RobotGripperProblem es una copia de StepConePulleyProblem (SCPP): los cuerpos de clase son idénticos salvo por el nombre y una dimensión declarada de 7 que el marco reduce a 5, y los resultados son idénticos. Se excluye de todas las pruebas y conteos, lo que deja 20 problemas distintos y 200 pruebas por contraste, y el Apéndice A lo registra como duplicado.

La Tabla 5 muestra la definición de cada problema tal como la implementa la biblioteca. Ningún problema de ingeniería tiene un valor óptimo en la biblioteca (`f_global` está vacío), por lo que no se define un error respecto de f^\*. Las restricciones se contaron a partir del código de la biblioteca, y las variables enteras son las que la biblioteca trunca en su evaluación.

**Tabla 5.** Problemas de ingeniería tal como se ejecutaron: etiqueta como en los datos (`Enoppy_<label>_<D>D`), dimensión D, números de restricciones de desigualdad (n_g) y de igualdad (n_h), variables enteras según las aplica la biblioteca, rango de las cotas de las variables (menor y mayor cota inferior l, menor y mayor cota superior u; las cotas por variable están en la biblioteca) y mejor valor objetivo conocido.

| Etiqueta | Problema | D | n_g | n_h | Variables enteras | Cotas | Mejor valor conocido |
|---|---|---|---|---|---|---|---|
| HENDC1P | Diseño de red de intercambiadores de calor, caso 1 | 9 | 0 | 8 | 0 | l ∈ [0, 10^3], u ∈ [10, 2 × 10^6] | no se publica aquí |
| HENDC2P | Diseño de red de intercambiadores de calor, caso 2 | 11 | 0 | 9 | 0 | l ∈ [0, 10^4], u ∈ [0.05074, 2.05 × 10^6] | no se publica aquí |
| HPP | Problema de mezclado (pooling) de Haverly | 9 | 2 | 4 | 0 | l = 0, u ∈ [100, 200] | no se publica aquí |
| BPSP | Problema de mezcla, pooling y separación | 38 | 0 | 32 | 0 | l = 0, u ∈ [0.5, 150] | no se publica aquí |
| PINBNSP | Separación no nítida de propano, isobutano y n-butano | 48 | 0 | 38 | 0 | l ∈ [0, 0.85], u ∈ [1, 150] | no se publica aquí |
| OOAUP | Operación óptima de una unidad de alquilación | 7 | 14 | 0 | 0 | l ∈ [0, 2000], u ∈ [20, 4000] | no se publica aquí |
| RNDP | Diseño de red de reactores | 6 | 1 | 4 | 0 | l ∈ [0, 10^−5], u ∈ [1, 16] | no se publica aquí |
| PS01P | Síntesis de procesos 01 | 2 | 2 | 0 | 1 | l = 0, u ∈ [1.6, 1.99] | no se publica aquí |
| PSADP | Síntesis y diseño de procesos | 3 | 1 | 1 | 1 | l ∈ [0, 0.5], u ∈ [1.4, 1.99] | no se publica aquí |
| PS02P | Síntesis de procesos 02 | 7 | 9 | 0 | 4 | l = 0, u ∈ [1.99, 100] | no se publica aquí |
| MPBP | Planta de lotes multiproducto | 10 | 13 | 0 | 3 | l ∈ [1, 250], u ∈ [3.99, 2500] | no se publica aquí |
| WMSRP | Minimización del peso de un reductor de velocidad | 7 | 11 | 0 | 0 | l ∈ [0.7, 17], u ∈ [0.8, 28] | no se publica aquí |
| ODIRSP | Diseño óptimo de un sistema industrial de refrigeración | 14 | 15 | 0 | 0 | l = 0.001, u = 5 | no se publica aquí |
| CCSDP | Diseño de resorte de tensión/compresión | 3 | 4 | 0 | 0 | l ∈ [0.05, 2], u ∈ [1.3, 15] | no se publica aquí |
| PVDP | Diseño de recipiente a presión | 4 | 4 | 0 | 2 | l ∈ [1, 10], u ∈ [99.99, 200] | no se publica aquí |
| WBDP | Diseño de viga soldada | 4 | 5 | 0 | 0 | l ∈ [0.1, 0.125], u ∈ [2, 10] | no se publica aquí |
| TBTDP | Diseño de armadura de tres barras | 2 | 3 | 0 | 0 | l = 0, u = 1 | no se publica aquí |
| MDCBDP | Diseño de embrague-freno de discos múltiples | 5 | 8 | 0 | 0 | l ∈ [0, 90], u ∈ [3.99, 1000.99] | no se publica aquí |
| PGTDOP | Optimización del diseño de tren de engranajes planetarios | 9 | 10 | 1 | 9 | l ∈ [0, 48], u ∈ [5.99, 124.99] | no se publica aquí |
| SCPP | Polea escalonada | 5 | 8 | 3 | 0 | l = 0, u ∈ [60, 90] | no se publica aquí |
| RobotGripperProblem | Pinza robótica (duplicado de SCPP, excluido de todas las pruebas) | 5 | 8 | 3 | 0 | l = 0, u ∈ [60, 90] | no se publica aquí |

En PGTDOP la biblioteca trunca cada variable a un entero. Los demás problemas con cero variables enteras no tienen regla de entero, cualquiera que sea la formulación original.

De los 20 problemas probados, cinco (BPSP, HENDC1P, HENDC2P, PINBNSP y SCPP) no tuvieron ninguna ejecución factible para ninguno de los dos algoritmos en ningún perfil, y 15 tuvieron una ejecución factible en algún perfil. Los cinco permanecen dentro de las familias de Holm de la Sección 4.5 y se deciden por el rango de violación, no como empate (Sección 5.4). Se diferencian de los tres problemas que no se ejecutaron, los cuales se dejaron fuera antes del estudio. El duplicado RobotGripperProblem tampoco es nunca factible y se cuenta por separado.

*Qué minimiza la búsqueda.* Los algoritmos no contienen ninguna regla de manejo de restricciones. El marco construye cada problema llamando a la clase de la biblioteca sin una función de penalización, por lo que se aplica la penalización estática por defecto de la biblioteca, y la búsqueda minimiza

```latex
f(x) + w \sum_k \max(0, c_k(x)), \qquad w = 10^{8}, \tag{10}
```

donde c_k es g_k(x) para una desigualdad y |h_k(x)| − 10^−4 para una igualdad, y las variables enteras se truncan dentro de la evaluación. La factibilidad entra solo en el análisis: para cada solución final el marco calcula la violación Σ_k max(0, g_k) + Σ_k max(0, |h_k| − 10^−6), reemplazando los valores no finitos de las restricciones por valores finitos grandes, y una ejecución es factible cuando su violación es como máximo 10^−6. Las dos tolerancias de igualdad difieren, lo que supone una amenaza a la validez (Sección 4.7). El marco repara PGTDOP, cuya evaluación original desempaqueta siete nombres a partir de seis valores, y las restricciones de igualdad de SCPP y del duplicado, que la biblioteca devuelve como un arreglo anidado.

#### 4.1.5 Figura de paisajes

La Figura 2 muestra cuatro funciones como superficies (a1 a a4) y como mapas de contorno (b1 a b4), con el origen marcado × y el óptimo x^\* marcado ⋆. Ackley01 y Griewank se dibujan en dos variables, con el óptimo en el origen. Los paneles 3 y 4 son cortes de problemas con D = 10 a través de x^\* (las coordenadas 1 y 2 varían sobre las cotas, las 3 a 10 quedan fijas en x^\*): el Ackley01 desplazado con el vector de desplazamiento usado en las ejecuciones, y CEC2014 F10, la función de Schwefel desplazada con f^\* = 1000.

*[Figura 2 — figures/fig_landscape.png, en el repositorio y el PDF]*

*Figura 2.* Paisajes de Ackley01 en [−35, 35]^2 (a1, b1) y de Griewank en [−100, 100]^2 (a2, b2), y de cortes bidimensionales a través de x^\* del Ackley01 desplazado en D = 10 tal como se ejecutó (a3, b3) y de CEC2014 F10 (a4, b4). Arriba: superficies. Abajo: mapas de contorno. El origen se marca con ×, el óptimo x^\* con ⋆. Un corte en D = 10 es ilustrativo: no es la función en D = 10, y una función en D = 30 o D = 120 no se ve en dos variables.
