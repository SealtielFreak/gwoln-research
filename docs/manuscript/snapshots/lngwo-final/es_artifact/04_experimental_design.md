## 4. Diseño experimental

Evaluamos GWO_LN (GWOLN), la variante en evaluación, frente a su línea base, GWO con reemplazo voraz, en cuatro conjuntos de problemas, con diez perfiles de presupuesto del mismo número total de evaluaciones de función. Ambos algoritmos reciben el mismo presupuesto, las mismas semillas y las mismas poblaciones iniciales. El barrido también ejecutó ILSMGWO, que no se reporta (Sección 4.7, Alcance). El diseño no sigue el protocolo CEC, y sus números no son comparables con las tablas CEC publicadas (Sección 4.6).

### 4.1 Conjuntos de problemas

La Tabla 3 resume los conjuntos. Toda tabla de victorias, empates y derrotas y todo tamaño del efecto se calcula por dimensión (y por perfil). Nada se agrupa sobre dimensiones.

**Tabla 3.** Conjuntos de problemas: fuente, número de problemas, dimensiones, valor óptimo y para qué sirve cada conjunto. Los conteos son celdas función-dimensión.

| Conjunto | Fuente | Problemas | Dimensiones D | f^\* | Propósito |
|---|---|---|---|---|---|
| matemático | funciones por nombre de la biblioteca opfunu (Van Thieu, 2024) | 38 funciones, 219 celdas | 10, 20, 30, 50, 80, 120 | conocido o mejor conocido, por función | amplitud; agrupa por ubicación del óptimo |
| desplazado | la misma biblioteca, 11 funciones envueltas con un desplazamiento | 11 funciones, 66 celdas | 10, 20, 30, 50, 80, 120 | 0 | si los resultados se sostienen cuando el óptimo está fuera del origen |
| CEC2014 | opfunu `cec2014` (Liang et al., 2013) | 30 funciones, 150 celdas | 10, 20, 30, 50, 100 | 100k para la función k | conjunto estándar desplazado y rotado |
| ingeniería | problemas RWCO 2020 de enoppy [[NEEDS-REF: RWCO 2020 y enoppy]] | 20 problemas distintos | fija por problema (2 a 48) | mejor conocido, no leído del código | problemas con restricciones |

#### 4.1.1 Funciones matemáticas, agrupadas por ubicación del óptimo

El conjunto matemático toma las funciones que la biblioteca opfunu provee por nombre. Etiquetamos cada celda función-dimensión según dónde está su óptimo, evaluando la función en el origen y en el x^\* óptimo que declara la biblioteca (`optima.csv`). En el grupo *origen*, f(0) iguala a f^\* dentro de una tolerancia de 10⁻⁶max(1, |f^\*|). En el grupo *fuera del origen*, f(x^\*) coincide con f^\* pero f(0) no. En el grupo *no verificado*, ninguno de los dos se cumple, de modo que el f^\* declarado no queda confirmado por el propio óptimo de la biblioteca. Quartic y XinSheYang01, cuyo ruido es aditivo y multiplicativo respectivamente, forman un grupo *ruidoso*. La Tabla 4 enumera los grupos. Las etiquetas se asignaron a partir de evaluaciones, no a partir de las fórmulas de las funciones. Solo una función cambia de grupo entre dimensiones: Mishra07, `(\prod_d x_d - D!)^2`, es no verificada en D = 10 y D = 20 y *degenerada* en D = 30, 50 y 80. Su f^\* = 0 requiere `\prod_d x_d = D!` dentro de [-10, 10]^D, cuyo producto máximo posible es 10^D, y D! > 10^D para D ≥ 25, así que el óptimo declarado es inalcanzable. La regla se adoptó después de calcular las pruebas, con un criterio que no depende de los resultados (la desigualdad anterior). Por tanto, no es una exclusión pre-registrada. Su efecto sobre la comparación principal es pequeño: LN frente a GWO en las tres celdas degeneradas con 5000 × 10 es 0/2/1 sumando las tres celdas. Las tres celdas degeneradas se excluyen de todos los conteos del texto, con una nota al pie cuando se da un conteo por grupo; permanecen en el Apéndice A. Las celdas por grupo y dimensión son las siguientes: para el grupo origen, 19 en cada una de D = 10, 20, 30 y 50, y 18 en D = 80 y 120; para el grupo fuera del origen, 9 en cada dimensión; para el grupo no verificado, 8 en D = 10 y 20, 6 en D = 30 y 50, y 5 en D = 80 y 120; para el grupo ruidoso, 2 en cada dimensión; y 1 celda degenerada en cada una de D = 30, 50 y 80.

**Tabla 4.** Conjunto matemático: grupos por ubicación del óptimo, con el número de funciones y de celdas función-dimensión ejecutadas. Mishra07 se cuenta una vez como función, en no verificado, y sus celdas en D = 30, 50, 80 están en la fila de degenerados. Los cinco grupos juntos contienen las 219 celdas del conjunto.

| Grupo | Funciones | Celdas | Miembros |
|---|---|---|---|
| origen | 19 | 112 | AMGM, Ackley01, Alpine01, Brown, ChungReynolds, Cigar, Csendes, DropWave, Exponential, Griewank, Infinity, Katsuura, Mishra11, MultiModal, NeedleEye, Salomon, YaoLiu04, Zacharov, ZeroSum |
| fuera del origen (sin desplazar) | 9 | 54 | CosineMixture, Deceptive, DeflectedCorrugatedSpring, DixonPrice, Levy03, Mishra01, Mishra02, Qing, Quintic |
| f^\* no verificado | 8 | 38 | Alpine02, Deb01, EggHolder, LennardJones, Mishra07 (solo en D = 10, 20), OddSquare, Parsopoulos, Rana |
| degenerado | — (Mishra07, contado en no verificado) | 3 | Mishra07 en D = 30, 50, 80 |
| ruidoso | 2 | 12 | Quartic, XinSheYang01 |

Dos puntos sobre la tabla. Primero, el grupo fuera del origen no está desplazado: sus óptimos están lejos del origen por las fórmulas, sin aplicar ningún desplazamiento. Es una prueba débil de dependencia del origen. La prueba válida es el conjunto desplazado. Segundo, XinSheYang01 satisface f(0) = f^\* porque su ruido multiplicativo se anula en el origen, así que `optima.csv` lo incluye en el grupo origen, pero el análisis lo pasa al grupo ruidoso: lejos del óptimo, el ruido sesga el valor que conserva una corrida. Quartic agrega un término de ruido no nulo en cada evaluación. Una corrida voraz conserva el valor ruidoso más bajo que ha visto, así que su error almacenado no es f - f^\*. Reportamos el grupo ruidoso por separado y no sacamos conclusiones de él.

Las victorias que provienen de funciones centradas en el origen son evidencia débil sobre la calidad de búsqueda. Kůdela (2022) describe por qué, y el mecanismo para GWO se analiza en la Sección 3. Reportamos el grupo origen por separado de los demás por esa razón.

#### 4.1.2 Funciones desplazadas

El conjunto desplazado tiene 11 funciones: Ackley01, Sphere, Rastrigin, Rosenbrock, Alpine01, ChungReynolds, Csendes, DixonPrice, Griewank, Salomon y Zacharov. Cada una se evalúa como f_shift(x) = f(x - o) con las mismas dimensiones que el conjunto matemático y f^\* = 0, de modo que el óptimo se mueve a x^\* + o. Se conservan los límites de la función base. El desplazamiento es un vector aleatorio con semilla, extraído una vez por función y dimensión, con cada coordenada `o_d \sim U(0.8\,l_d,\ 0.8\,u_d)`, de tal forma que x^\* + o quede dentro de los límites. Ambos algoritmos y todas las corridas usan el mismo vector. La semilla es (2014, D, índice de la función), y las coordenadas que pondrían x^\* + o fuera de los límites se vuelven a extraer. Los vectores se guardan en `shift_vectors.csv` (columnas problem, dim, coordinate, shift, x_global), que acompaña a los datos.

**Tabla 5.** Conjunto desplazado: función base y dominio de búsqueda (idénticos en cada coordenada). Cada función usa la regla de desplazamiento anterior, o_d ~ U(0.8 l_d, 0.8 u_d) por coordenada, y tiene f^\* = 0.

| Función | Dominio | f^\* |
|---|---|---|
| Ackley01 | [-35, 35] | 0 |
| Sphere | [-100, 100] | 0 |
| Rastrigin | [-5.12, 5.12] | 0 |
| Rosenbrock | [-30, 30] | 0 |
| Alpine01 | [-10, 10] | 0 |
| ChungReynolds | [-100, 100] | 0 |
| Csendes | [-1, 1] | 0 |
| DixonPrice | [-10, 10] | 0 |
| Griewank | [-100, 100] | 0 |
| Salomon | [-100, 100] | 0 |
| Zacharov | [-5, 10] | 0 |

Como los límites no se mueven con la función, el origen, el centro del dominio y la media de una población inicial uniforme siguen coincidiendo. Por tanto, una función desplazada separa la dependencia del origen de la traslación solo en parte (Sección 4.6).

#### 4.1.3 CEC2014

El conjunto CEC2014 (Liang et al., 2013) tiene 30 funciones de un solo objetivo en [-100, 100]^D con f^\* = 100k para la función k. Se dividen en cuatro clases: unimodales (k = 1–3), multimodales simples (k = 4–16), híbridas (k = 17–22) y de composición (k = 23–30). La mayoría están desplazadas y rotadas, y unas pocas solo desplazadas. Ejecutamos D ∈ 10, 20, 30, 50, 100. Las dimensiones oficiales son 10, 30, 50 y 100; D = 20 proviene de la biblioteca y no tiene contraparte en la competencia. El error de una corrida es f - 100k.

#### 4.1.4 Problemas de ingeniería

El conjunto de ingeniería tiene 20 problemas distintos con restricciones, de la implementación enoppy de la colección RWCO 2020 [[NEEDS-REF: RWCO 2020 y enoppy]]. El barrido ejecutó 21 problemas, y RobotGripperProblem se elimina como duplicado: es una copia línea por línea de StepConePulleyProblem (SCPP), que permanece en el conjunto. PDP, PFSP y TRP no se ejecutaron en este barrido [[NEEDS-CHECK: motivo por el que se dejaron fuera los tres; el documento de planeación (brief) indica que no se encontró ningún punto factible para ellos, lo cual es una afirmación sobre una corrida anterior y no sobre este barrido]]. La Tabla 6 define los 20 problemas. Las dimensiones, el número de restricciones y los límites se leen del código de la biblioteca tal como se ejecutó. Las variables enteras son las que la biblioteca impone truncando la posición antes de evaluar, así que la columna describe el código y puede diferir de las variables enteras del enunciado original del problema. El mejor valor conocido no está almacenado en la biblioteca (`f_global` está vacío para todos los problemas), así que la última columna de la Tabla 6 dice "no reportado" para cada problema. No reportamos una distancia al mejor valor conocido.

Después del barrido, los 20 problemas se dividieron en dos. La división es post hoc y describe el resultado. Cinco problemas, BPSP, HENDC1P, HENDC2P, PINBNSP y SCPP, nunca tuvieron una corrida factible para ninguno de los dos algoritmos en ninguno de los diez perfiles. Forman el grupo *nunca factibles*, y los dos algoritmos se comparan en ellos solo por violación de restricciones. Los otros 15 forman el grupo *resoluble*, definido así: al menos una corrida factible de algún algoritmo en algún perfil. Un problema resoluble puede tener aun 0% de factibilidad en un perfil dado para ambos algoritmos, como ocurre con PSADP en 5000 × 10. Los 15 y los 5 problemas se cuentan en el registro de afirmaciones (ledger).

**Tabla 6.** Problemas de ingeniería tal como se ejecutaron: dimensión D, número de restricciones de desigualdad (Desig.) e igualdad (Ig.), variables enteras tal como las impone la biblioteca, rango de los límites de las variables (menor límite inferior y mayor límite superior sobre las variables; los límites por variable están en la biblioteca) y valor objetivo mejor conocido.

| Problema | D | Desig. | Ig. | Vars. enteras | Límites (rango) | Mejor conocido |
|---|---|---|---|---|---|---|
| BPSP, separación por mezcla y agrupación | 38 | 0 | 32 | 0 | [0, 150] | no reportado |
| CCSDP, resorte de tensión/compresión | 3 | 4 | 0 | 0 | [0.05, 15] | no reportado |
| HENDC1P, red de intercambiadores de calor, caso 1 | 9 | 0 | 8 | 0 | [0, 2×10⁶] | no reportado |
| HENDC2P, red de intercambiadores de calor, caso 2 | 11 | 0 | 9 | 0 | [0, 2.05×10⁶] | no reportado |
| HPP, agrupamiento de Haverly | 9 | 2 | 4 | 0 | [0, 200] | no reportado |
| MDCBDP, freno de embrague de disco múltiple | 5 | 8 | 0 | 0 | [0, 1000.99] | no reportado |
| MPBP, planta de lotes multiproducto | 10 | 13 | 0 | 3 | [1, 2500] | no reportado |
| ODIRSP, sistema de refrigeración industrial | 14 | 15 | 0 | 0 | [0.001, 5] | no reportado |
| OOAUP, unidad de operación de alquilación | 7 | 14 | 0 | 0 | [0, 4000] | no reportado |
| PGTDOP, tren de engranajes planetarios | 9 | 10 | 1 | 9 | [0, 124.99] | no reportado |
| PINBNSP, separación propano-isobutano-n-butano | 48 | 0 | 38 | 0 | [0, 150] | no reportado |
| PS01P, síntesis de procesos 01 | 2 | 2 | 0 | 1 | [0, 1.99] | no reportado |
| PS02P, síntesis de procesos 02 | 7 | 9 | 0 | 4 | [0, 100] | no reportado |
| PSADP, síntesis y diseño de procesos | 3 | 1 | 1 | 1 | [0, 1.99] | no reportado |
| PVDP, recipiente a presión | 4 | 4 | 0 | 2 | [1, 200] | no reportado |
| RNDP, red de reactores | 6 | 1 | 4 | 0 | [0, 1] | no reportado |
| SCPP, polea escalonada de cono | 5 | 8 | 3 | 0 | [0, 90] | no reportado |
| TBTDP, armadura de tres barras | 2 | 3 | 0 | 0 | [0, 1] | no reportado |
| WBDP, viga soldada | 4 | 5 | 0 | 0 | [0.1, 10] | no reportado |
| WMSRP, peso de reductor de velocidad | 7 | 11 | 0 | 0 | [0.7, 28] | no reportado |

La búsqueda minimiza el objetivo penalizado de la biblioteca, f(x) + w Σ_k max(0, c_k(x)) con w = 10⁸. Los términos c_k son los valores de desigualdad g_k y, para las igualdades, |h_k| - ε con ε = 10⁻⁴. Las variables enteras se truncan hacia cero dentro de la evaluación. La penalización es estática, y los algoritmos no contienen ninguna regla de manejo de restricciones. La factibilidad entra solo en el análisis. Una corrida se llama factible cuando todo g_k ≤ 0 y todo |h_k| ≤ 10⁻⁶, y el análisis trata la factibilidad primero (Sección 4.5). Las dos tolerancias para igualdades difieren, lo que es una amenaza a la validez (Sección 4.6).

### 4.2 Figura de paisaje

La Figura 2 muestra cuatro funciones. Los paneles (a1–a4) son superficies y (b1–b4) los mapas de contorno correspondientes, con el origen marcado × y el óptimo x^\* marcado ★. Ackley01 en [-35, 35]² y Griewank en [-100, 100]² se dibujan para dos variables, y sus óptimos coinciden con el origen. El tercer y el cuarto paneles son cortes bidimensionales de problemas de D = 10 a través de x^\*: las coordenadas 1 y 2 varían sobre los límites y las coordenadas 3–10 se fijan en x^\*. El tercero es el Ackley01 desplazado de la corrida, cuyas dos primeras coordenadas de desplazamiento son (4.11, -18.15), y el cuarto es CEC2014 F10, la función de Schwefel desplazada con f^\* = 1000. Una vista bidimensional no muestra cómo se comporta una función en dimensiones más altas.

*[Figura 2 — figures/fig_landscape.png, en el repositorio y el PDF]*

**Figura 2.** Figura de paisaje. Ackley01 es casi plana fuera de un embudo central estrecho, y Griewank tiene una cuenca amplia con ondulaciones regulares. El corte de Ackley01 desplazado tiene la misma forma que Ackley01 con el embudo movido fuera del origen. Un corte en D = 10 no es la función en D = 10.

### 4.3 Algoritmos y perfiles de presupuesto

Ambos algoritmos minimizan sobre la caja [l, u], parten de una población aleatoria uniforme, recortan las posiciones a los límites y reemplazan un agente solo cuando su nueva posición es mejor. En cada actualización t se ordena la población y se toman los tres mejores agentes como líderes X_1, X_2, X_3. La nueva posición de un agente es la media de tres puntos Y_j, uno por líder.

*GWO con reemplazo voraz.* a = 2(1 - t/T) decrece linealmente de 2 a 0, A_j = a(2r_1 - 1), C_j = 2r_2 y Y_j = X_j - A_j ⊙ |C_j ⊙ X_j - x|. Lo llamamos GWO (con reemplazo voraz) y no el original, porque el original de Mirjalili et al. (2014) reemplaza cada agente incondicionalmente.

*GWO_LN.* El movimiento es el mismo, con a = 2(1 - (t/T)^(ln(max(t, 2)))) y C_j = a r_2. El max(t, 2) evita ln 1 = 0, lo que daría a = 0 en la primera actualización.

En ambos calendarios el horizonte es T = E - 1, porque la población inicial cuesta una época. Las actualizaciones corren para t = 1, …, T, y a = 0 en la última actualización. El calendario de GWO es, por tanto, a = 2 - 2t/T.

Los algoritmos no tienen parámetros ajustados más allá del número de épocas E y del tamaño de población N.

*Presupuesto.* Cada corrida está limitada a exactamente 50,000 evaluaciones de función, y la población inicial cuenta para el límite. Un perfil E × N con E · N = 50,000 evoluciona, por tanto, E - 1 generaciones. La Tabla 7 enumera los diez perfiles, y los diez se reportan con el mismo análisis. Ningún perfil se eligió después de ver los resultados.

**Tabla 7.** Perfiles de presupuesto (épocas E × población N), generaciones evolucionadas después de la población inicial y evaluaciones por corrida.

| Perfil E × N | Generaciones (E - 1) | Evaluaciones |
|---|---|---|
| 10 × 5000 | 9 | 50,000 |
| 25 × 2000 | 24 | 50,000 |
| 50 × 1000 | 49 | 50,000 |
| 100 × 500 | 99 | 50,000 |
| 200 × 250 | 199 | 50,000 |
| 250 × 200 | 249 | 50,000 |
| 500 × 100 | 499 | 50,000 |
| 1000 × 50 | 999 | 50,000 |
| 2000 × 25 | 1999 | 50,000 |
| 5000 × 10 | 4999 | 50,000 |

Cada configuración se ejecuta 15 veces. La corrida i usa la semilla 42 + i para ambos algoritmos, y los dos parten de la misma población inicial, porque la inicialización uniforme es el primer uso del generador aleatorio. Las corridas están, por tanto, pareadas por semilla, que es lo que necesitan las pruebas pareadas de la Sección 4.5. Los flujos aleatorios pueden dejar de estar alineados después de la inicialización, así que el emparejamiento es exacto solo al inicio. El presupuesto es el mismo en cada D y no escala con la dimensión (Sección 4.6). Los conteos de celdas están en la Tabla 3. Cada celda presente en la salida del barrido tiene 15 corridas y exactamente 50,000 evaluaciones; las nueve celdas matemáticas ausentes de la salida se listan en la Sección 4.6.

El perfil 5000 × 10 se llama confirmatorio. Se designó antes de este barrido, pero se eligió como la mejor configuración de un piloto anterior, así que no es independiente de miradas previas a los datos (Sección 4.6). Los otros nueve perfiles son exploratorios (Sección 4.5).

### 4.4 Medidas

El error de una corrida es e = f(x_best) - f^\* para los conjuntos matemático, desplazado y CEC2014. Los valores dentro de 10⁻⁸ de f^\* se fijan en f^\*, que es la convención de CEC (Liang et al., 2013; Awad et al., 2016; Kumar et al., 2021), y una corrida tiene éxito cuando e ≤ 10⁻⁸. Para cada configuración reportamos el mejor, la mediana, la media y la desviación estándar del error final, y la tasa de éxito sobre las 15 corridas. Los valores crudos se guardan, y el piso se aplica a cada corrida en el análisis, antes de tomar cualquier media. Quartic se reporta por separado (Sección 4.1.1).

Para los problemas de ingeniería f^\* no está disponible (Tabla 6), así que la medida es el valor objetivo final de la función penalizada junto con dos medidas de factibilidad: la proporción de corridas que terminan factibles y la violación media de restricciones. Una corrida es factible cuando su violación de restricciones es como máximo 10⁻⁶, donde la violación es Σ_k max(0, g_k) + Σ_k max(0, |h_k| - 10⁻⁶) tal como la escribe el marco de trabajo; esta es la única definición de factibilidad usada. El resumen reporta el mejor, la mediana, la media y la desviación estándar del objetivo penalizado sobre las 15 corridas, y la tasa de factibilidad y la violación por separado.

El análisis es de presupuesto fijo. Cada corrida aporta su valor final, y las pruebas usan estos valores por corrida. Los resultados por corrida se conservan, así que es posible repetir pruebas exactas y calcular Â_12. El estudio reporta solo valores finales. No analiza evaluaciones hasta un objetivo ni tiempo esperado de ejecución, porque ambos dependen de un umbral que no fijamos, y no usa las medidas durante la corrida que contienen los archivos de salida (el área normalizada bajo la curva y las evaluaciones hasta el objetivo). Las curvas por época son medias, así que el efecto de en qué punto se detiene el presupuesto no puede leerse de las medianas o los cuantiles. Las corridas adicionales de la Sección 4.7 guardan trayectorias por corrida. Para cada problema, la corrida guarda la media sobre las 15 corridas, por época, de la mejor aptitud, la diversidad y la proporción de exploración. La biblioteca de benchmark guarda las curvas como un archivo por problema con medias por época sobre las 15 corridas. Por tanto, los gráficos de convergencia son curvas medias, sin medianas ni bandas intercuartílicas.

### 4.5 Protocolo estadístico

Un *bloque* es un conjunto en una dimensión y un perfil; ingeniería tiene un bloque por perfil. El único *par* es GWO_LN frente a GWO. El protocolo sigue la práctica no paramétrica habitual (García et al., 2009; Derrac et al., 2011; Carrasco et al., 2020).

*Perfiles confirmatorio y exploratorios.* El perfil 5000 × 10 es confirmatorio: sus hipótesis y pruebas se declararon antes de la corrida. Los otros nueve perfiles son exploratorios y se reportan con las mismas tablas. Ninguna afirmación descansa en una sola celda exploratoria; las afirmaciones que descansan en perfiles exploratorios (H2 en el barrido, H3) se etiquetan como exploratorias; H2 se probó luego con la réplica pre-registrada (Sección 5.8), y enunciamos patrones que se repiten a través de perfiles y dimensiones en lugar de una única celda significativa.

*Pruebas por pares.* Para cada problema y par comparamos los 15 valores finales, pareados por semilla, con una prueba de rangos con signo de Wilcoxon de dos colas (Wilcoxon, 1945) con α = 0.05. Si todas las diferencias son cero, el par es un empate y p = 1. En otro caso se descartan las diferencias cero y las diferencias absolutas empatadas reciben rangos medios. El estadístico es la suma de rangos con signo, y su valor p es exacto: proviene de enumerar todas las 2ⁿ asignaciones de signo (n ≤ 15), nunca de la aproximación normal. La prueba pareada es válida porque las semillas y las poblaciones iniciales se comparten, aunque los flujos aleatorios pueden dejar de estar alineados después de la inicialización. Cuando las 15 diferencias son distintas de cero, el valor p bilateral mínimo posible es 2⁻¹⁴, así que el procedimiento de Holm (Holm, 1979) puede rechazar, pero la potencia para detectar un efecto pequeño es limitada.

*Multiplicidad.* La corrección de Holm se aplica dentro de un par, un conjunto, una dimensión y un perfil, sobre todos los problemas del bloque. Los tamaños de familia son 11 funciones desplazadas, 30 funciones CEC2014, 20 problemas de ingeniería y de 34 a 38 funciones matemáticas, según la dimensión. El bloque contiene cada celda del conjunto en esa dimensión y perfil, así que las celdas matemáticas ruidosas, no verificadas y degeneradas, y los cinco problemas de ingeniería nunca factibles están dentro de la familia de Holm aunque se excluyan de las afirmaciones. Los grupos del conjunto matemático son estratos de reporte que no forman familias de Holm separadas. No se aplica corrección entre bloques, perfiles o conjuntos. Esta es una decisión declarada. Los perfiles exploratorios multiplican el número de bloques sin corregir, y el perfil confirmatorio sigue sin corregir entre dimensiones y conjuntos. Como verificación de robustez solo en el perfil confirmatorio, LN frente a GWO también se corrige una vez sobre las pruebas agrupadas de los cinco grupos de evidencia (origen, fuera del origen, desplazado, CEC2014 e ingeniería resoluble; 397 pruebas) con el procedimiento de Holm, y con el procedimiento de Benjamini–Hochberg para la tasa de falsos descubrimientos (Sección 5). Llamamos a estos los conteos de Holm global y de BH global.

*Victoria, empate, derrota.* Desde el lado del primer algoritmo, un problema es un empate si la p ajustada por Holm ≥ 0.05, y en otro caso una victoria o una derrota según el signo de la suma de rangos con signo. Los empates se clasifican después de la prueba: un empate de techo tiene 100% de éxito para ambos algoritmos, un empate tipo piso tiene 0% de éxito para ambos y un Â_12 a menos de 0.1 de 0.5 (un sustituto de dos algoritmos atascados en un nivel parecido lejos de f^\*), y cualquier otro empate queda no resuelto (Sección 5.7).

*Tamaño del efecto.* Para cada problema y par calculamos el Â_12 de Vargha–Delaney (Vargha & Delaney, 2000) sobre todos los 15 × 15 pares de corridas (es un tamaño del efecto no pareado, y no usa el emparejamiento por semilla), con el mismo orden que las pruebas (en ingeniería, el orden de factibilidad primero descrito abajo), como `P(\text{first better}) + \tfrac{1}{2} P(\text{equal})`, de modo que los valores por encima de 0.5 favorecen al primer algoritmo. Reportamos la mediana por grupo, por separado para cada dimensión y perfil. Una prueba significativa con Â_12 cercano a 0.5 es un efecto pequeño.

*Factibilidad primero.* Para los problemas de ingeniería las corridas se ordenan lexicográficamente: una corrida factible vence a una infactible, dos corridas factibles se comparan por objetivo y dos infactibles se comparan por violación. Cuando todas las corridas de ambos algoritmos en un par son factibles, la prueba de Wilcoxon anterior se aplica al objetivo. En otro caso aplicamos una prueba del signo exacta de dos colas a las victorias y derrotas por semilla de este orden. Esta es una regla de análisis, no una regla de selección: los algoritmos seleccionan solo por el objetivo penalizado. Los archivos por corrida registran la violación de restricciones y la bandera de factibilidad.

*Lectura de las tablas.* Un resultado se muestra en negrita cuando es el ganador significativo de la prueba LN frente a GWO según Holm (p ajustada por Holm < 0.05); en los problemas de ingeniería esa prueba usa el orden de factibilidad primero descrito arriba. El Apéndice A da las estadísticas descriptivas de cada problema, dimensión y perfil, con los ganadores en negrita; y los Datos suplementarios D1 dan cada prueba por pares con su valor p, su valor p ajustado por Holm, su Â_12 y su resultado.

*Desplazado frente a centrado.* La pregunta sobre el origen es si las ganancias de GWO_LN sobre GWO se sostienen en problemas desplazados. Comparamos el patrón victoria-empate-derrota de GWO_LN frente a GWO en el grupo origen del conjunto matemático con el patrón en el conjunto desplazado, en la misma dimensión y perfil, en tablas por dimensión de ambos. La comparación del grupo origen con el conjunto desplazado es descriptiva, como se predeclaró, y no se corre ninguna prueba de interacción. El análisis sobre las 8 funciones presentes tanto sin desplazar como desplazadas (Sección 5.1) no fue predeclarado: se agregó después de la primera revisión de estos datos, y es una verificación de sensibilidad post hoc. Reutiliza los resultados de Holm de los bloques completos del conjunto, sin una segunda corrección, así que sus familias difieren en tamaño entre las dos versiones (los bloques sin desplazar son más grandes que los desplazados). Una réplica pre-registrada con familias iguales se describe en la Sección 4.7.

### 4.6 Amenazas a la validez

*Presupuesto.* El presupuesto es de 50,000 evaluaciones en cada dimensión, frente a 10⁴ D en CEC. Como fracción de la asignación CEC es 1/2 en D = 10, 1/4 en 20, 1/6 en 30, 1/10 en 50, 1/16 en 80, 1/20 en 100 y 1/24 en 120. Los resultados describen el desempeño bajo un presupuesto restringido, y en D altas, la parte temprana de la búsqueda. No pueden compararse con cifras publicadas de CEC2014. Los perfiles con una población muy grande, como 10 × 5000, evolucionan solo nueve generaciones, y en D = 120 están cerca de la búsqueda aleatoria.

*Rotación.* Ninguno de los dos algoritmos es invariante a la rotación. GWO y GWO_LN extraen sus coeficientes por coordenada. Los conjuntos matemático y desplazado no están rotados, así que pueden favorecer la búsqueda coordenada por coordenada. Solo CEC2014 contiene funciones rotadas.

*Desplazamiento.* Cada función desplazada tiene un desplazamiento aleatorio fijo por dimensión, así que un resultado sobre una función es un resultado para una ubicación del óptimo. Los límites no se mueven, y el origen, el centro del dominio y la media de la población inicial coinciden, así que el desplazamiento separa la dependencia del origen de la traslación solo en parte. El grupo fuera del origen del conjunto matemático no está desplazado: sus óptimos están fuera del origen por las fórmulas y no necesariamente están lejos de él.

*Ruido.* Quartic tiene ruido aditivo que no se anula en el óptimo, y XinSheYang01 tiene ruido multiplicativo. Ninguno respalda una afirmación sobre la calidad de búsqueda.

*Estadística.* Con 15 corridas la potencia para detectar efectos pequeños es limitada; el piloto usó 30 corridas, y las 15 corridas aquí corresponden al tamaño del barrido y no se fijaron con un cálculo de potencia. Las corridas adicionales de la Sección 4.7 usan 30. Los tamaños del efecto se presentan sin intervalos de confianza; las corridas adicionales agregan intervalos bootstrap. Varias decisiones aquí son conservadoras dentro de un bloque y permisivas entre bloques, como indica el párrafo de multiplicidad de la Sección 4.5. Los problemas de un mismo conjunto no son muestras independientes de una población de problemas, así que los conteos describen solo este conjunto de problemas.

*Perfil confirmatorio y piloto.* El perfil 5000 × 10 se designó confirmatorio antes de este barrido, pero se eligió como la mejor configuración observada en un piloto anterior. El piloto usó seis regímenes (de 5000 × 10 a 10 × 5000), 14 funciones analíticas, 30 corridas por celda y guardó solo estadísticas agregadas. Las notas de la revisión del colaborador registran que 5000 × 10 fue "la mejor configuración observada", y un documento de planeación anterior registra que el régimen de referencia se eligió después de inspeccionar las corridas [[NEEDS-AUTHOR: criterio usado para declarar 5000 × 10 como el mejor en el piloto]]. El piloto está superado porque no guardó valores por corrida, así que no permitió ni pruebas pareadas ni tamaños del efecto, y porque usó un conjunto de funciones distinto y ningún problema desplazado o con restricciones. Lo que sugirió sobre las preguntas no está documentado más allá de esa elección. En este barrido GWO_LN no tiene ninguna victoria significativa en 5000 × 10 en ningún conjunto excepto dos celdas de CEC2014 (Sección 5), así que la preferencia del piloto por este régimen no se replicó. La tratamos como una no replicación.

*Algoritmos.* Como a = 0 en la última actualización, la actualización final es una contracción pura hacia la media de los líderes para ambos calendarios. GWO_LN cambia el calendario y el acoplamiento de C a la vez, así que una diferencia entre GWO_LN y GWO no puede atribuirse a uno de ellos, y el artículo no incluye ninguna ablación factorial.

*Ingeniería.* La búsqueda y el análisis usan tolerancias distintas para las restricciones de igualdad (ε = 10⁻⁴ en la búsqueda, 10⁻⁶ en la regla de factibilidad), así que una corrida puede minimizar el objetivo penalizado y aun así ser llamada infactible. La factibilidad tiene una sola definición en el análisis (violación como máximo de 10⁻⁶), y la búsqueda no la usa. Verificamos la sensibilidad a esta elección recalculando la factibilidad con la tolerancia de búsqueda, 10⁻⁴: cambian 0 de los 200 resultados de ingeniería de LN frente a GWO; LN frente a GWO se mantiene en 0/121/79 (idéntico al análisis principal); y el conjunto nunca factible de los dos algoritmos se reduce a BPSP_38D, HENDC1P_9D, HENDC2P_11D y PINBNSP_48D, porque SCPP se vuelve resoluble con 10⁻⁴. El grupo nunca factible es, por tanto, un resultado con la tolerancia más estricta. El análisis también alterna entre la prueba de Wilcoxon y la prueba del signo exacta, según si alguna corrida de un par es infactible, de modo que se aplican pruebas de potencia distinta a problemas distintos de un mismo bloque. Las variables enteras se truncan dentro de la evaluación. El truncamiento ocurre dentro de la evaluación y la fila almacenada es la truncada: reevaluar el mejor punto guardado dio valores idénticos bit a bit para GWO_LN y GWO en MPBP, PS01P, PS02P, PSADP y PVDP. PGTDOP y SCPP se ejecutan en versiones reparadas por el marco del experimento: en PGTDOP la evaluación original desempaqueta siete nombres de seis valores, y en SCPP las restricciones de igualdad llegan como un arreglo anidado que se aplana. Las reparaciones no cambian el álgebra. El peso de penalización 10⁸ es grande, y no se usa ningún método de manejo de restricciones distinto de la penalización estática. Los mejores valores conocidos no se leen de la biblioteca, así que no se reporta ninguna distancia al óptimo y la columna de mejor conocido de la Tabla 6 dice "no reportado".

*Datos.* El conjunto matemático tiene 219 de las 228 celdas de su cuadrícula de 38 funciones por seis dimensiones. Nueve celdas no tienen resultado en la salida del barrido (de `metrics.csv`): Katsuura y LennardJones en D = 80 y 120, OddSquare en D = 30, 50, 80 y 120, y Mishra07 en D = 120 [[NEEDS-CHECK: por qué faltan estas nueve celdas; los datos no lo dicen]]. El conjunto desplazado tiene 66 celdas, CEC2014 tiene 150 e ingeniería tiene 20.

### 4.7 Réplica confirmatoria (pre-registrada)

Después del análisis del barrido descrito arriba, y en respuesta a la revisión de esta evaluación, registramos un segundo conjunto de corridas el 2026-12-10 (archivo `docs/experiments/prereg_v3.md`, congelado al escribirse, sha256 registrado en la solicitud al responsable del benchmark). El registro, por tanto, es posterior al análisis de v2. El registro tuvo dos partes. La parte A, la réplica de la comparación pareada, se describe aquí y se reporta en la Sección 5.8.

*Parte A, réplica confirmatoria de la comparación pareada.* Las ocho funciones de la Sección 5.1 se ejecutan en D = 10, 20, 30, 50, 80 y 120 en tres versiones: sin desplazar, con los límites de la biblioteca; desplazada, con vectores de desplazamiento nuevos, extraídos con semillas nuevas y no con las semillas del barrido anterior; y sin desplazar, con la caja trasladada 0.3 de su ancho, de modo que el óptimo sigue dentro de la caja mientras el origen, el centro de la caja y la media de la población inicial ya no coinciden. El perfil primario es 10 × 5000, y 100 × 500 y 5000 × 10 son secundarios. Cada celda tiene 30 corridas con semillas compartidas y poblaciones iniciales idénticas dentro de una versión, y exactamente 50,000 evaluaciones. La hipótesis primaria es direccional: para cada función y dimensión en 10 × 5000, sea Δ el Â_12 de LN frente a GWO en la versión sin desplazar menos el mismo valor en la versión desplazada, y se prueba que la mediana de Δ es mayor que cero con una prueba del signo exacta de una cola sobre las 48 celdas, descartando ceros, con α = 0.05. Las hipótesis secundarias repiten la prueba en los otros dos perfiles con la corrección de Holm; comparan la versión sin desplazar con la versión de límites desplazados con una prueba del signo de dos colas cuyas lecturas se declaran de antemano (ninguna diferencia: la ganancia sigue el origen de coordenadas, como en la ecuación (11); una diferencia: sigue el centro de la caja y la población inicial; una diferencia invertida no tiene lectura preparada); y reportan los resultados por celda con familias de Holm de igual tamaño en todos los lados, Â_12 con intervalos bootstrap, y empates clasificados como de techo, de piso o no resueltos frente al mejor valor de la población inicial.

*Alcance.* El barrido también ejecutó ILSMGWO como comparador predeclarado de la familia GWO, y el registro anterior incluyó una segunda variante, I-GWO (Parte B), que se ejecutó y analizó según lo registrado. Una vez reunidos todos los datos, el alcance de este artículo se redujo a GWO_LN frente a su línea base. Los resultados de ILSMGWO e I-GWO, las respuestas registradas de la Parte B y los scripts de análisis se conservan en el repositorio del proyecto y no se reportan aquí. Una tercera variante registrada, mGWO, fue retirada mediante una enmienda fechada antes de que se ejecutara el análisis registrado, y tampoco se reporta. No reportar la Parte B se aparta del plan de reporte registrado; es una decisión de reporte posterior a los datos, no una enmienda. H1 a H4 se formularon con ILSMGWO en el diseño, y las pruebas de Friedman declaradas para H1 no se reportan.

### 4.8 Trabajo futuro

Ninguno de los siguientes se reporta en este artículo. Primero, una comparación reportada con otras variantes de GWO: ILSMGWO e I-GWO (Nadimi-Shahraki et al., 2021), que se ejecutaron pero no se reportan (Sección 4.7, Alcance), mGWO (Mittal et al., 2016), cuyo calendario debe verificarse primero contra su artículo, e IGWO (Long et al., 2018), que también debe revisarse contra su artículo. Segundo, los conjuntos CEC2017 y CEC2022 (Awad et al., 2016; Kumar et al., 2021). Tercero, comparadores del estado del arte con los valores por defecto de sus autores en los presupuestos CEC: L-SHADE (Tanabe & Fukunaga, 2014), jSO (Brest et al., 2017), NL-SHADE-RSP (Stanovov et al., 2021) y CMA-ES (Hansen & Ostermeier, 2001). Cuarto, una ablación factorial de los dos cambios de GWO_LN, cruzando el calendario (lineal o GWO_LN) con el acoplamiento de C (2r_2 o a r_2), con el reemplazo voraz como tercer factor frente a un GWO que reemplaza incondicionalmente. Quinto, presupuestos que escalen con D y versiones rotadas de las funciones matemáticas.
