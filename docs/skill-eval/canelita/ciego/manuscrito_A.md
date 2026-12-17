## Resumen

El Grey Wolf Optimizer (GWO) desplaza cada miembro hacia la media de tres tirones de líderes, con un calendario lineal y coeficientes aleatorios fijos, y su paso conserva un residuo que se anula solo en el origen. Proponemos ILSMGWO, que saca el coeficiente C fuera del valor absoluto para que el paso sea cero en la coincidencia, usa un calendario logarítmico y extrae dos factores de escala de una memoria de historial de éxitos con muestreo de Cauchy. Lo comparamos con GWO (con reemplazo voraz) con 50000 evaluaciones, 30 corridas por brazo y 10 perfiles de épocas por población, sobre funciones desplazadas, CEC2014, funciones de referencia no desplazadas agrupadas por ubicación del óptimo y problemas de ingeniería, usando pruebas de Wilcoxon pareadas con corrección de Holm por dimensión y perfil. ILSMGWO gana más de lo que pierde en funciones desplazadas (431/90/139 ) y en CEC2014 (676/532/292 ), salvo en alta dimensión con pocas épocas. En funciones no desplazadas pierde donde el óptimo está en el origen (87/443/590 ) y gana en el resto (304/97/139 ). En los 15 problemas de ingeniería en los que hubo alguna corrida factible en algún perfil, lidera con 10 épocas (6/7/2 ) y queda detrás con 5000 (1/4/10 ). Un análisis de ablación muestra componentes complementarios: el movimiento invariante más el calendario logarítmico gana en perfiles cortos e intermedios, pero pierde todas las pruebas desplazadas con 5000 épocas (0/0/66 ), donde la memoria es decisiva. El estudio es exploratorio, no incluye un comparador del estado del arte y no desplaza los límites de la batería desplazada; las explicaciones ofrecidas son candidatas, no hallazgos.

*Términos índice*—optimizador de lobos grises, invarianza a la traslación, memoria de historial de éxitos, adaptación de parámetros, estudio de ablación, perfiles de presupuesto, evaluación comparativa.

## 1. Introducción

Muchos problemas de ingeniería y análisis de datos se reducen a minimizar una función f: ℝ^D → ℝ sobre una caja cuando f solo puede evaluarse y cada evaluación es costosa. Los metaheurísticos basados en poblaciones son una opción habitual para esta tarea. Uno de los más aplicados es el Grey Wolf Optimizer (GWO; Mirjalili et al., 2014), que cuenta con una amplia literatura de variantes y aplicaciones (Faris et al., 2018; Makhadmeh et al., 2024). Su atractivo es práctico: no tiene parámetros a nivel de población más allá del tamaño de la población, su actualización son unas pocas líneas de código y no necesita ajuste específico del problema para ejecutarse.

GWO mantiene una población de soluciones candidatas. En cada actualización ordena la población y toma a los tres mejores miembros como líderes X_1, X_2, X_3. Cada miembro x construye un candidato por líder, desplazándose desde el líder por un múltiplo aleatorio de una distancia, y se mueve a la media de los tres candidatos. Para un líder X_j, un escalar a y números aleatorios por coordenada r_1, r_2 ~ U(0,1), el candidato es

```latex
Y_j = X_j - A\,\lvert C X_j - x\rvert, \qquad A = a\,(2r_1 - 1), \quad C = 2 r_2, \qquad x' = \tfrac{1}{3}(Y_1 + Y_2 + Y_3), \tag{1}
```

donde las operaciones actúan coordenada por coordenada. El escalar a disminuye linealmente de 2 a 0 a lo largo de la corrida, a = 2(1 − t/T) en la actualización t de T, de modo que los pasos son grandes al principio y pequeños al final. Los experimentos de este artículo usan GWO con reemplazo voraz: el candidato x′, recortado a los límites, reemplaza a x solo si mejora la función objetivo. Escribimos GWO (con reemplazo voraz) cuando nos referimos a esta forma y no afirmamos que sea la única manera de ejecutar el algoritmo.

La literatura documenta tres propiedades de esta actualización que revisamos. La primera es un sesgo hacia el origen. Cuando un miembro coincide con un líder, x = X_j, el paso de la Ecuación (1) no se anula: es A|(C − 1)X_j|, que es cero en cada coordenada solo cuando el líder se encuentra en el origen. La distancia depende entonces de dónde está el origen respecto del óptimo, y la búsqueda no es insesgada con respecto a la ubicación. Niu et al. (2019) muestran que GWO se degrada cuando el óptimo se aleja del origen, Kononova et al. (2015) analizan el sesgo estructural de los algoritmos basados en poblaciones de forma más general, y Kůdela (2022) muestra cómo las baterías de prueba que ubican los óptimos en el origen o en el centro de la caja premian dicho sesgo. Si este paso residual importa en los problemas y presupuestos estudiados aquí es una pregunta empírica que planteamos, no un supuesto.

La segunda y la tercera propiedades son decisiones de diseño, no defectos. Mirjalili et al. (2014) presentan la disminución lineal de a como el mecanismo que lleva la búsqueda de la exploración a la explotación, y mantienen el coeficiente C aleatorio en cada actualización, de modo que la influencia de los líderes sobre un miembro es estocástica. Un calendario fijado de antemano no responde a lo que encuentra la búsqueda, y las distribuciones de A y C no cambian durante la corrida. Revisamos ambas decisiones: preguntamos si una forma distinta de a a lo largo de la corrida, y parámetros de distribución adaptados a partir de los éxitos de la propia búsqueda, cambian el resultado con un presupuesto fijo. Son preguntas sobre alternativas a decisiones deliberadas, y no presentamos el calendario de GWO como un defecto.

Una línea de crítica distinta se refiere a la novedad. Camacho Villalón et al. (2020) y Camacho-Villalón et al. (2022) sostienen que varios algoritmos de uso amplio, entre ellos GWO, ocultan operadores conocidos tras una metáfora animal y deberían evaluarse como tales, y Camacho-Villalón et al. (2026) extienden el argumento a cómo se usan las metáforas en el diseño de algoritmos. Lo tomamos en serio de dos maneras. Primero, describimos el algoritmo que proponemos por sus operadores, que son una media ponderada de los tirones de los líderes, una memoria de historial de éxitos para dos parámetros de escala y un calendario; el vocabulario de lobos aparece solo donde nombra a GWO. Segundo, no afirmamos novedad conceptual. Los ingredientes son conocidos: la memoria es la de SHADE (Tanabe & Fukunaga, 2013, 2014) y su muestreo de Cauchy truncado proviene de JADE . Lo que preguntamos es empírico: bajo qué condiciones esta combinación, aplicada al movimiento de tirón de los líderes de GWO, se comporta de manera distinta a GWO (con reemplazo voraz), y cuáles de sus partes explican la diferencia.

Proponemos ILSMGWO (Invariant Log-nonlinear Shared-Memory Grey Wolf Optimizer). Conserva los líderes de GWO, la media de tres tirones, el recorte y el reemplazo voraz, y introduce tres cambios. Primero, la distancia saca el coeficiente C fuera del valor absoluto, de modo que el paso es proporcional a la distancia entre líder y miembro:

```latex
Y_j = X_j - A\,C\,\lvert X_j - x\rvert, \qquad A = 2 f_A\, a\,(2r_1 - 1), \quad C = 4 f_C\, r_2. \tag{2}
```

El paso es cero cuando x = X_j, sea cual sea la posición del líder, y el movimiento depende de las posiciones solo a través de diferencias. Con esto se pretende eliminar el paso residual y la dependencia de la ubicación que lo acompaña. Segundo, el calendario pasa a ser a = 2(1 − (t/T)^{ln(t+1)}), que tiene una forma distinta de la lineal y una forma que depende de T. Tercero, los factores de escala f_A y f_C dejan de estar fijos en 0.5, el valor con el que A y C tienen las distribuciones de GWO. Se extraen por miembro de una distribución de Cauchy truncada centrada en un valor tomado de una pequeña memoria de valores exitosos pasados, y la memoria se actualiza a partir de los miembros cuyos candidatos mejoraron. Con esto se pretende que el tamaño de paso efectivo y el peso del líder sigan a la búsqueda, en lugar de coeficientes fijos. La Ecuación (2) con f_A = f_C = 0.5 y el calendario lineal sigue sin ser GWO: el término de distancia difiere, y la Sección 3 indica exactamente qué es compartido.

Planteamos cuatro preguntas de investigación, no hipótesis, por la razón que se indica más abajo. RQ1: frente a GWO (con reemplazo voraz) con un presupuesto igual de 50,000 evaluaciones, ¿dónde gana, empata y pierde ILSMGWO, por batería, dimensión y perfil de presupuesto, con las funciones desplazadas primero? RQ2: ¿depende el resultado de dónde se encuentra el óptimo, cuando se comparan funciones desplazadas, no desplazadas fuera del origen y no desplazadas centradas en el origen? RQ3: ¿qué aporta cada componente, medido mediante contrastes pareados entre ILSMGWO y variantes que eliminan un componente a la vez? RQ4: ¿cómo evolucionan el valor de la memoria, los coeficientes muestreados y la tasa de éxito a lo largo de la corrida y entre perfiles de presupuesto? La Tabla 1 vincula cada deficiencia con las preguntas, los contrastes que la someten a prueba y las tablas y figuras que la reportan.

**Tabla 1.** Correspondencia entre cada deficiencia documentada de GWO, las preguntas de investigación, los contrastes que la prueban y el lugar donde se reportan los resultados.

| Deficiencia | Preguntas | Contrastes | Resultados |
|---|---|---|---|
| Sesgo hacia el origen (paso residual) | RQ1, RQ2 | main (ILSMGWO vs GWO); invariant (ILSM-lin-noMem vs GWO) | Tablas 9–17, Figuras 3–4; Tablas 25–26 |
| Calendario lineal fijo | RQ3, RQ4 | schedule_mem y schedule_nomem (log vs lineal); schedule_only (movimiento invariante más calendario logarítmico vs GWO) | Tablas 18, 23–24, 28; Figuras 5, 7 |
| Coeficientes fijos | RQ3, RQ4 | memory_total, adaptation, cauchy | Tablas 19–22, 27–28; Figuras 5–7 |

ILSMGWO se compara únicamente con GWO (con reemplazo voraz). Las contribuciones de este artículo son:

1. Una especificación de ILSMGWO como ecuaciones y pseudocódigo, con el costo de una época (Sección 3).
2. Una derivación breve de que el movimiento de ILSMGWO es invariante a la traslación, bajo condiciones establecidas, y de que el movimiento de GWO no lo es. Ambos movimientos son invariantes a la escala positiva por coordenada, porque |C s X − s x| = s |C X − x| cuando los límites también se escalan, de modo que la invarianza a la escala no es una ventaja de ILSMGWO (Sección 3.4).
3. Una comparación pareada con GWO (con reemplazo voraz) con un presupuesto igual de 50000 evaluaciones: 30 corridas por brazo, 10 perfiles de épocas y tamaño de población, funciones desplazadas y CEC2014, funciones de referencia no desplazadas agrupadas según la posición del óptimo, y problemas de ingeniería juzgados primero por factibilidad. Cada contraste tiene 4430 pruebas pareadas, reportadas una dimensión a la vez, nunca agrupadas sobre D.
4. Un estudio de ablación por componentes con siete contrastes y trazas de la memoria y de la tasa de éxito a lo largo de la corrida (Sección 6).

No se afirman varias cosas: no hay comparadores del estado del arte, el presupuesto no es el de CEC, la batería desplazada no desplaza los límites, la invarianza se muestra solo analíticamente, y no se realizó un análisis de sensibilidad al tamaño de la memoria ni un control del sesgo de la media de Lehmer ponderada. La Sección 4.7 enumera las limitaciones una sola vez, y la Sección 7.4 indica cómo limitan la lectura de los resultados.

El estudio es exploratorio, y la razón está en su historia. ILSMGWO pasó a ser el tema de este artículo después de que vimos sus resultados en el experimento completo, en el que fue la más fuerte de las variantes evaluadas. Para estos datos no se registró ninguna hipótesis sobre ILSMGWO ni ningún perfil confirmatorio. Por ello planteamos preguntas de investigación, reportamos los diez perfiles de presupuesto por igual, no consideramos ninguno como primario, y leemos cada valor p como evidencia descriptiva para las celdas en las que se calculó. Las explicaciones que ofrecemos para los patrones son candidatas para un trabajo confirmatorio posterior (Sección 7).

El resto del artículo se organiza como sigue. La Sección 2 revisa variantes y calendarios de GWO, la adaptación de parámetros en evolución diferencial, el sesgo hacia el origen y hacia el centro, y las críticas a la evaluación comparativa y a los algoritmos basados en metáforas. La Sección 3 establece GWO (con reemplazo voraz) y ILSMGWO, el argumento de invarianza a la traslación, el calendario y la memoria. La Sección 4 describe el diseño experimental. La Sección 5 reporta la comparación con GWO (con reemplazo voraz). La Sección 6 reporta la ablación y la dinámica de la memoria. La Sección 7 discute explicaciones candidatas, factores de confusión y lo que no puede concluirse. La Sección 8 concluye, ofrece orientación práctica y la disponibilidad de datos y código. El Apéndice A contiene las tablas completas por prueba de la comparación principal. El Apéndice B presenta, para cada contraste de la ablación, batería y dimensión, los conteos W/T/L y la media Â_12 por perfil. El archivo suplementario S1 enumera cada prueba pareada de cada contraste.

## 2. Trabajo relacionado

Esta sección cubre el Grey Wolf Optimizer y sus variantes (Sección 2.1), las críticas a GWO y a las metaheurísticas basadas en metáforas (Sección 2.2), la adaptación de parámetros en evolución diferencial, de donde proviene la memoria que toma ILSMGWO (Sección 2.3), el sesgo de origen, de centro y estructural (Sección 2.4) y la práctica de evaluación comparativa (benchmarking) (Sección 2.5). La Sección 2.6 indica qué hace y qué no hace este artículo.

### 2.1 El Grey Wolf Optimizer, sus variantes y sus calendarios

Mirjalili et al. (2014) introdujeron el Grey Wolf Optimizer (GWO) para optimización continua, y Rezaei et al. (2018) ofrecen una exposición de referencia. Sin la narrativa, GWO mantiene una población de soluciones candidatas y, en cada actualización, elige las tres mejores como líderes. Cada solución se mueve entonces hacia la media de tres puntos, cada uno un paso aleatorio relativo a un líder. Para un líder X_j el punto es Y_j = X_j − A |C X_j − x|, con A extraído uniformemente de [−a, a] y C uniformemente de [0, 2], por coordenada. El escalar a decrece linealmente de 2 a 0 a lo largo de la corrida, de modo que los pasos alrededor de los líderes son grandes al inicio y se contraen al final. La Sección 3 da la formulación completa.

Faris et al. (2018) y Makhadmeh et al. (2024) revisan las numerosas variantes modificadas, hibridadas y específicas de aplicación. Dos grupos importan aquí. El primero conserva el movimiento y cambia el calendario de a. Mittal et al. (2016) introdujeron un GWO modificado (mGWO) en el que a sigue un decaimiento de tipo exponencial en lugar de lineal, y Long et al. (2018) combinaron un control no lineal de a con una actualización de posición modificada para problemas de gran escala . Faris et al. (2018) y Makhadmeh et al. (2024) enumeran otras variantes de calendario . La premisa común a todas es que el momento de la transición de pasos grandes a pequeños afecta el resultado bajo un presupuesto fijo. Esa premisa suele argumentarse a través del umbral |A| > 1, que Mirjalili et al. (2014) usan para separar exploración de explotación, aunque exploración y explotación rara vez se miden directamente (Črepinšek et al., 2013; Morales-Castañeda et al., 2020; Dhiman et al., 2026). Por ello tratamos el efecto de un calendario como algo que hay que medir, por dimensión y por perfil de presupuesto, y no como algo que el nombre del calendario explica.

El segundo grupo cambia el movimiento en sí. Nadimi-Shahraki et al. (2021) introdujeron un GWO mejorado (I-GWO) con un paso de caza basado en aprendizaje de dimensiones: cada solución construye un segundo candidato a partir de información compartida con sus vecinas, y se conserva el mejor de los dos. I-GWO construye más de un candidato por solución, así que su costo por actualización difiere del de GWO, y las comparaciones con él deben hacerse a igual número de evaluaciones de función. Long et al. (2018) y Nadimi-Shahraki et al. (2021) son algoritmos diferentes pese a sus abreviaturas similares. Ni mGWO, ni IGWO, ni I-GWO se ejecutan en este artículo, y una comparación con ellos queda como trabajo futuro (Sección 4.8).

El algoritmo que proponemos, ILSMGWO, pertenece a este segundo grupo. Cambia el término de distancia del movimiento, de modo que el paso es A C |X_j − x| y C ya no multiplica al líder. También reemplaza el calendario lineal de a por uno de tipo logarítmico y escala A y C por factores extraídos de una memoria de historial de éxitos (Sección 2.3). Su relación con otras variantes de GWO se expone en la Sección 3. No conocemos ninguna variante de GWO que combine estos tres cambios, pero no hemos revisado la literatura de forma sistemática .

### 2.2 Críticas a GWO y a las metaheurísticas basadas en metáforas

Una larga línea de críticas sostiene que muchas metaheurísticas recientes se esconden tras una metáfora. Sörensen (2015) planteó el caso general: un vocabulario de animales o procesos físicos dificulta ver si un método difiere de los existentes. Piotrowski et al. (2014) cuestionaron qué tan nuevo es el enfoque de optimización por agujero negro. Molina et al. (2020) construyeron dos taxonomías de algoritmos inspirados en la naturaleza y en lo biológico, una por inspiración y otra por comportamiento algorítmico, y recomiendan el análisis por comportamiento. Del Ser et al. (2019) hacen balance de la computación bioinspirada y de lo que necesita a continuación. Wang et al. (2025) revisan el mito de la novedad, Swan et al. (2022) abogan por tratar las metaheurísticas como componentes reutilizables, y Camacho-Villalón et al. (2026) repiensan el papel de las metáforas en el diseño.

GWO es un objetivo nombrado. Camacho Villalón et al. (2020) analizaron GWO junto con los algoritmos de luciérnagas y de murciélagos y argumentaron que ninguno contiene un componente nuevo respecto de métodos anteriores. Camacho-Villalón et al. (2022) extendieron el argumento a seis algoritmos inspirados en animales, entre ellos GWO, y los llamaron técnicas engañosas: la metáfora sugiere mecanismos que las ecuaciones no implementan, y las ecuaciones recombinan operadores conocidos. Una nueva variante de GWO es exactamente lo que critica esta línea de trabajo, así que le respondemos directamente.

Aceptamos el punto central. GWO es un método de población que mueve soluciones mediante pasos aleatorios relativos a las mejores soluciones actuales, con un calendario del tamaño del paso. Describimos ILSMGWO por sus operadores: un promedio ponderado de atracciones hacia los líderes, una memoria de historial de éxitos de escalas de parámetros y un calendario. No explicamos ningún resultado mediante la metáfora, y no afirmamos un mecanismo nuevo. La memoria es la de SHADE (Tanabe y Fukunaga, 2013, 2014), y el calendario es un cambio a un parámetro que variantes anteriores ya cambiaron. Lo que este artículo ofrece es una combinación específica de operadores conocidos y un relato medido de cuándo ayuda. Mirjalili et al. (2014) eligieron el calendario lineal de a y el C aleatorio a propósito, como recursos para equilibrar búsqueda amplia y estrecha y para dar énfasis estocástico a los líderes. Revisamos esas elecciones y no las tratamos como errores.

### 2.3 Adaptación de parámetros en evolución diferencial

La memoria de ILSMGWO proviene de la línea de historial de éxitos de la evolución diferencial (DE; Storn y Price, 1997). Las variantes adaptativas de DE reemplazan los parámetros de control fijos por valores muestreados alrededor de una ubicación aprendida. En JADE el factor de escala F de cada individuo se extrae de una distribución de Cauchy centrada en una media que se actualiza a partir de los valores que produjeron descendientes exitosos, y el sorteo de Cauchy se repite cuando no es positivo y se trunca en 1 . SHADE (Tanabe y Fukunaga, 2013) reemplaza la media única por una memoria de H entradas. Cada individuo extrae sus parámetros alrededor de una entrada elegida al azar, y tras cada generación una entrada se sobrescribe con una media de Lehmer ponderada de los valores exitosos, con pesos proporcionales a la mejora de aptitud. L-SHADE (Tanabe y Fukunaga, 2014) añade una reducción lineal del tamaño de la población y, con una memoria de H = 6 entradas, ganó CEC 2014. NL-SHADE-RSP (Stanovov et al., 2021) usa una reducción no lineal del tamaño de la población, un archivo adaptativo y presión selectiva, y fue presentado a CEC 2021. jSO (Brest et al., 2017) es un refinamiento adicional de esta línea. Neri y Tirronen (2009) revisan las variantes de DE de forma más amplia.

ILSMGWO toma tres piezas de esta línea: la memoria de H = 6 entradas inicializada en 0.5, el muestreo de Cauchy truncado alrededor de una entrada elegida al azar y la actualización de Lehmer ponderada por mejora. Se diferencia en lo que hacen los valores muestreados. En DE fijan la escala de mutación y la tasa de cruce. En ILSMGWO escalan los dos coeficientes aleatorios del movimiento de GWO, A y C, y una sola memoria sirve a ambos. ILSMGWO no tiene archivo, ni reducción del tamaño de la población, ni cruce. Por eso no lo llamamos una variante de SHADE, y no esperamos que iguale a L-SHADE, jSO o NL-SHADE-RSP. Si un método de la familia GWO con una memoria al estilo SHADE compite con la propia DE de la familia SHADE es una pregunta que este artículo no responde (Sección 4.7).

La advertencia sobre revisiones de la Sección 2.1 también aplica a las variantes de GWO con coeficientes adaptativos, y no reclamamos prioridad.

### 2.4 Sesgo de origen, sesgo de centro y sesgo estructural

Muchas funciones de prueba tienen su óptimo en el origen, que además es el centro de un dominio simétrico. Kůdela (2022) mostró que los algoritmos con sesgo hacia el centro del espacio de búsqueda pueden verse fuertes en tales funciones, y que los resultados sobre ellas dicen poco de otros problemas. Kononova et al. (2015) definen el sesgo estructural de forma más general: una tendencia de los algoritmos basados en población a concentrarse en regiones particulares del espacio de búsqueda, sin importar el objetivo, que puede probarse con una función que no contiene información sobre dónde están las buenas soluciones. Para GWO, Niu et al. (2019) informaron que su desempeño se degrada cuando el óptimo de una función de prueba se aleja del origen. Citamos ese trabajo solo por la degradación observada.

El mecanismo que examinamos en la Sección 3 es un análisis propio. En el paso |C X_j − x| el término C X_j depende de las coordenadas del líder medidas desde el origen. Cuando los lobos coinciden con el líder, permanece un residuo |(C − 1) X_j|, que solo se anula si el líder está en el origen. El paso de ILSMGWO, A C |X_j − x|, es exactamente cero en ese caso. Presentamos esto como una explicación candidata de por qué los dos algoritmos podrían comportarse de forma distinta en funciones centradas en el origen y en funciones fuera del origen. Los experimentos de este artículo preguntan si la diferencia aparece en los datos (RQ2), y por sí solos no pueden mostrar que este mecanismo la cause.

Desplazar el óptimo dejando los límites en su lugar separa los efectos solo en parte: el origen, el centro de la caja y la media de una población inicial uniforme siguen coincidiendo. Una prueba de invarianza a la traslación también movería los límites. La suite desplazada de la Sección 4.1 no lo hace, así que prueba sensibilidad a dónde está el óptimo y no invarianza. La Sección 4.7 vuelve sobre este límite.

### 2.5 Práctica de evaluación comparativa

*Metodología.* La orientación sobre experimentos computacionales con heurísticas se remonta a Barr et al. (1995) y Hooker (1995). Beiranvand et al. (2017) reúnen buenas prácticas, Bartz-Beielstein et al. (2020) revisan la evaluación comparativa y sus problemas abiertos, y Weise et al. (2012) catalogan errores frecuentes. Piotrowski et al. (2017) compararon algoritmos de enjambre y evolutivos bajo distintos límites en el número de llamadas a función, y el título de ese estudio, rendimiento frente a velocidad, enuncia la lección: un resultado obtenido con un presupuesto describe ese presupuesto. Por eso ejecutamos diez perfiles de presupuesto de un presupuesto total y los reportamos todos por igual.

*Visiones del desempeño.* Una visión de presupuesto fijo reporta la calidad alcanzada tras un número dado de evaluaciones. Una visión de objetivo fijo reporta las evaluaciones necesarias para alcanzar una calidad. COCO (Hansen et al., 2020) se construye alrededor de la segunda visión, Hansen et al. (2022) abogan por la evaluación en cualquier momento (*anytime*), e IOHprofiler e IOHanalyzer (Doerr et al., 2018; Wang et al., 2022) admiten ambas. Nuestro análisis es de presupuesto fijo. Reportamos por problema y por dimensión, y no agregamos sobre dimensiones, así que no usamos perfiles de desempeño (Dolan y Moré, 2002; Gould y Scott, 2016) ni perfiles de datos (Moré y Wild, 2009).

*Estadística.* El campo ha adoptado en gran medida pruebas no paramétricas. García et al. (2009) y Derrac et al. (2011) exponen el procedimiento habitual, con la prueba de rangos con signo de Wilcoxon (Wilcoxon, 1945) para pares. La multiplicidad se controla con el procedimiento de Holm (Holm, 1979) o, para la tasa de descubrimientos falsos, con el procedimiento de Benjamini–Hochberg (Benjamini y Hochberg, 1995). Carrasco et al. (2020) revisan el uso y el mal uso, y Eftimov et al. (2017) comparan distribuciones completas. Un valor p significativo no muestra el tamaño de una diferencia, por lo que Arcuri y Briand (2011, 2012) recomiendan el A12 de Vargha–Delaney (Vargha y Delaney, 2000) junto con cada prueba. La Sección 4.5 expone nuestro protocolo.

*Bancos de prueba.* Las competencias CEC proporcionan las suites habituales. La suite de 2014 (Liang et al., 2013) define problemas desplazados y, para la mayoría de las funciones, rotados, en [−100, 100]^D con un presupuesto de 10^4 D evaluaciones, y las ediciones posteriores siguen el mismo patrón (Awad et al., 2016; Kumar et al., 2021). Molina et al. (2017) compararon a los ganadores de varias ediciones para preguntar si cada nuevo ganador mejora a sus predecesores. La biblioteca opfunu (Van Thieu, 2024) provee las colecciones de funciones que usamos. Para los problemas de ingeniería con restricciones, la suite es la colección de problemas con restricciones del mundo real implementada en la biblioteca enoppy . Los métodos de manejo de restricciones, incluidas las funciones de penalización y las reglas de factibilidad, son un campo propio . Nuestros algoritmos no contienen regla de manejo de restricciones más allá de la penalización estática de la biblioteca de prueba (Sección 4.1). Los teoremas de *no free lunch* (Wolpert y Macready, 1997) descartan afirmaciones de superioridad general, por lo que cada enunciado de este artículo lleva consigo la suite, la dimensión y el perfil de presupuesto bajo los que se sostiene.

### 2.6 Posición de este artículo

Este artículo propone ILSMGWO, una variante de la familia GWO con un movimiento modificado, una memoria de historial de éxitos al estilo SHADE y un calendario no lineal, y evalúa la propuesta frente a GWO (con reemplazo voraz). Lo hace en cuatro suites, una dimensión a la vez, y en diez perfiles de presupuesto del mismo número total de evaluaciones de función. Una ablación separa los componentes: el término de distancia del movimiento, el calendario y la memoria con sus dos partes, el muestreo de Cauchy y la adaptación. Trazamos la memoria durante la corrida, de modo que su comportamiento pueda leerse y no solo inferirse de los errores finales.

Las críticas de la Sección 2.2 imponen tres obligaciones a un artículo sobre una variante de GWO: describir el cambio al nivel de operadores, probar con problemas cuyo óptimo no esté en el origen y comparar de forma justa a igual número de evaluaciones. Cumplimos la primera en la Sección 3. Cumplimos la segunda con una suite desplazada, CEC2014 y problemas de ingeniería, y con una agrupación de las funciones no desplazadas según dónde está su óptimo (Sección 4.1), dentro de los límites de la Sección 4.7. Cumplimos la tercera en parte: el presupuesto es igual para todos los algoritmos y se declara por completo, pero el único comparador es GWO. Los métodos del estado del arte de la Sección 2.3, otras variantes de GWO, problemas rotados y presupuestos que escalan con D siguen siendo trabajo futuro (Sección 4.8). El estudio es exploratorio, y la Sección 4.6 explica cómo se llegó a eso.

## 3. GWO e ILSMGWO

Esta sección enuncia ambos algoritmos tal como se ejecutaron, y luego las propiedades de ILSMGWO que sondean los experimentos: invarianza a la traslación, el calendario y la memoria. Cuando la configuración de un experimento difiere de una descripción de libro de texto, se usa la configuración enunciada aquí.

### 3.1 Notación

La función objetivo es f: ℝ^D → ℝ, que se minimiza sobre la caja B = ∏_{d=1}^{D} [lb_d, ub_d]. La población tiene N miembros x_i^t ∈ B y la corrida tiene E épocas. La población inicial se evalúa en la primera época, de modo que el presupuesto es exactamente N·E evaluaciones, y el movimiento se aplica en las actualizaciones t = 1, …, T con T = E − 1. En la actualización t, los tres miembros con los valores objetivo más bajos, con empates resueltos por índice, son los líderes X_1, X_2, X_3. Para el miembro i, el líder j ∈ {1,2,3} y la coordenada d, r_{1,ijd} y r_{2,ijd} son extracciones independientes de U(0,1). Las operaciones sobre vectores actúan coordenada por coordenada, y clip proyecta sobre B. Un candidato x_i' reemplaza a su padre solo si f(x_i') < f(x_i) (reemplazo voraz estricto); en caso contrario se conserva el padre. Escribimos Δ_i = f(x_i) − f(x_i') > 0 para la ganancia de un miembro cuyo candidato fue aceptado.

### 3.2 GWO (con reemplazo voraz)

GWO (con reemplazo voraz) se ejecuta con el calendario y el movimiento

```latex
a_t = 2 - \frac{2t}{T}, \qquad A_{ijd} = a_t\,(2 r_{1,ijd} - 1), \qquad C_{ijd} = 2\, r_{2,ijd}, \tag{3}
```

```latex
Y_{ijd} = X_{jd} - A_{ijd}\,\bigl\lvert C_{ijd} X_{jd} - x_{id}\bigr\rvert, \qquad x_i' = \operatorname{clip}\Bigl(\tfrac{1}{3}\sum_{j=1}^{3} Y_{ij}\Bigr). \tag{4}
```

El calendario alcanza a_T = 0 en la última actualización, y A y C se extraen de forma independiente para cada miembro, líder y coordenada. La única desviación respecto de la actualización de Mirjalili et al. (2014) que introducimos es el reemplazo voraz y el horizonte T = E − 1, que concuerda con la contabilidad del presupuesto anterior.

### 3.3 ILSMGWO

ILSMGWO tiene el mismo esqueleto: inicialización uniforme sobre B, tres líderes, una media de tres tirones, recorte y reemplazo voraz estricto. Se diferencia en el calendario, el término de distancia y los factores de escala. En la actualización t,

```latex
a_t = 2\Bigl(1 - \bigl(t/T\bigr)^{\ln(t+1)}\Bigr). \tag{5}
```

El tiempo t es el índice absoluto de actualización, no una fracción de T, de modo que la forma de la curva depende de T (Sección 3.5). Una memoria M_f ∈ (0,1]^H de H = 6 ranuras, todas inicializadas en 0.5, guarda valores exitosos pasados de un factor de escala, y un puntero de escritura k_w comienza en la ranura 1. Para el miembro i se extrae uniformemente una ranura k_i de {1,…,H}, y se extraen dos valores independientes

```latex
f_{A,i},\ f_{C,i} \sim \operatorname{randc}\bigl(M_f[k_i]\bigr) \tag{6}
```

donde randc(μ) es una distribución de Cauchy con ubicación μ y escala 0.1, que se vuelve a extraer mientras el valor sea negativo y se limita a 1. Ambos valores usan la misma ranura. Para cada líder j y coordenada d,

```latex
A_{ijd} = 2 f_{A,i}\, a_t\,(2 r_{1,ijd} - 1), \qquad C_{ijd} = 4 f_{C,i}\, r_{2,ijd}, \tag{7}
```

```latex
Y_{ijd} = X_{jd} - A_{ijd}\,C_{ijd}\,\bigl\lvert X_{jd} - x_{id}\bigr\rvert, \qquad x_i' = \operatorname{clip}\Bigl(\tfrac{1}{3}\sum_{j=1}^{3} Y_{ij}\Bigr). \tag{8}
```

Sea S el conjunto de miembros cuyos candidatos fueron aceptados. Si S no es vacío, los pesos son w_i = Δ_i / Σ_{l∈S} Δ_l para i ∈ S, o pesos iguales 1/|S| si esa suma no es finita. Los valores f_{A,i} y f_{C,i} de los miembros de S se agrupan en una muestra de 2|S| valores, cada uno con peso w_i/2, y la memoria se actualiza con su media de Lehmer ponderada:

```latex
M_f[k_w] \leftarrow \frac{\sum_{i \in S}\tfrac{w_i}{2}\,\bigl(f_{A,i}^2 + f_{C,i}^2\bigr)}{\sum_{i \in S}\tfrac{w_i}{2}\,\bigl(f_{A,i} + f_{C,i}\bigr)}, \qquad k_w \leftarrow (k_w \bmod H) + 1, \tag{9}
```

y solo si el denominador es positivo. Si S es vacío, o si el denominador no es positivo, ni la memoria ni el puntero cambian. La ranura que se escribe es el puntero k_w, que no tiene relación con las ranuras k_i que se muestrearon.

En términos de operadores, ILSMGWO es una media de tres tirones hacia líderes en la que cada tirón se escala por una distancia, un calendario que fija la amplitud de un factor, y una memoria de historial de éxitos que fija la escala de dos factores. Una única memoria sirve tanto a f_A como a f_C, por lo que no puede representar mejores valores distintos para cada uno. Con f_{A,i} = f_{C,i} = 0.5, A y C en la Ecuación (7) tienen las mismas distribuciones que en la Ecuación (3). El movimiento sigue sin ser el de GWO, porque el término de distancia difiere: A C |X_j − x| frente a A |C X_j − x|. Las variantes de ablación de la Sección 4 usan esta identidad, cambiando cada una un componente: muestreo de Cauchy alrededor de 0.5 sin actualizaciones de memoria, f = 0.5 fijo, y el calendario lineal de la Ecuación (3) en lugar de la Ecuación (5). La memoria es la que usan SHADE y L-SHADE (Tanabe & Fukunaga, 2013, 2014): un arreglo circular de H ranuras, una ranura aleatoria por individuo, muestreo de Cauchy truncado tomado de JADE , y una media de Lehmer ponderada sobre los éxitos con pesos proporcionales a la ganancia. ILSMGWO la aplica a factores de escala de un movimiento de tirón hacia líderes, en lugar de aplicarla al factor de mutación y a la tasa de cruce de la evolución diferencial.

### 3.4 Invarianza a la traslación y paso residual

Consideremos dos problemas, f sobre una caja B y g(z) = f(z − o) sobre la caja B + o, para un vector fijo o. Ejecutamos ILSMGWO en ambos con el mismo flujo de números aleatorios. Las trayectorias se corresponden, z_i^t = x_i^t + o para cada miembro y cada actualización, siempre que se cumplan todas las siguientes condiciones:

- los límites se desplazan junto con el problema, de modo que la caja es B + o;
- la población inicial se extrae uniformemente sobre la caja desplazada, mediante el mismo mapa afín de las mismas extracciones uniformes;
- el recorte es sobre la caja desplazada;
- A, C, f_A, f_C y las elecciones de ranura se extraen de forma independiente de las posiciones, lo que es cierto para las Ecuaciones (6) y (7);
- la aritmética es exacta. En punto flotante las trayectorias coinciden salvo redondeo y no necesariamente coinciden bit a bit.

El argumento es por inducción sobre t. Supongamos z_i^t = x_i^t + o. Entonces g(z_i^t) = f(x_i^t), por lo que coinciden el ordenamiento, los líderes (los de g son los de f más o) y cada decisión de aceptación, y también coinciden las ganancias Δ_i y, por tanto, la actualización de memoria de la Ecuación (9), que usa solo ganancias y factores de escala. En el movimiento, (X_{jd} + o_d) − (x_{id} + o_d) = X_{jd} − x_{id}, así que el término de distancia no cambia, y con A y C iguales el candidato de la Ecuación (8) satisface Y_{ij}^{(g)} = Y_{ij}^{(f)} + o. La media de los tirones se desplaza por o, el recorte a B + o conmuta con el desplazamiento, y la afirmación se cumple en t + 1.

La misma argumentación muestra la invarianza a un escalado positivo por coordenada z_d = s_d x_d, s_d > 0, cuando los límites se escalan de la misma forma: la distancia en cada coordenada se escala por s_d, y lo mismo ocurre con los líderes y los límites de recorte. El movimiento de GWO también tiene esta propiedad, porque |C s_d X_{jd} − s_d x_{id}| = s_d |C X_{jd} − x_{id}|, así que la invarianza a escalado no es una ventaja de ILSMGWO. Ninguno de los dos movimientos es invariante a rotaciones, porque el valor absoluto en las Ecuaciones (4) y (8) actúa sobre cada coordenada por separado y una rotación mezcla coordenadas. Los dos movimientos difieren en la traslación. El movimiento de GWO de la Ecuación (4) no es invariante a traslaciones: bajo el mismo desplazamiento, C(X_{jd} + o_d) − (x_{id} + o_d) = C X_{jd} − x_{id} + (C − 1) o_d, lo que añade un término que depende de la C aleatoria y de o.

Los dos movimientos difieren de forma más marcada cuando un miembro coincide con un líder. Con x = X_j, el paso de GWO es A |(C − 1) X_j| y deja un residuo de tamaño proporcional a |X_{jd}|, que se anula en una coordenada solo cuando la coordenada del líder es cero o C = 1. El paso de ILSMGWO es A C |X_j − x| = 0 exactamente, para cada posición del líder. Esta es la propiedad que el movimiento pretende dar: una búsqueda que no favorece los óptimos en el origen. También significa que un miembro en un líder no se aleja del tirón de ese líder, lo que puede importar hacia el final de la corrida (la Sección 7 lo discute como una explicación candidata, no como un resultado). Esta explicación del paso residual se enuncia aquí una vez y se referencia en otros lugares.

El conjunto desplazado de la Sección 4 no mueve los límites, así que prueba la sensibilidad a dónde se encuentra el óptimo y no esta invarianza. Mostramos la invarianza solo analíticamente.

### 3.5 El calendario

*[Figura 1 — figures/fig_schedule.png, en el repositorio y el PDF]*

*Figura 1.* Parámetro de control a frente al índice de actualización normalizado t/T para ILSMGWO, Ecuación (5), en cuatro horizontes (T = 9, 99, 999, 4999, correspondientes a 10, 100, 1000 y 5000 épocas), y el calendario lineal de GWO (con reemplazo voraz), Ecuación (3). Ambos alcanzan a = 0 en t = T.

La Ecuación (5) se evalúa en t entero, con t/T elevado a una potencia que crece con el índice absoluto t, de modo que la curva no es una única función de t/T (Figura 1). Para horizontes largos, a se mantiene cerca de 2 durante la mayor parte de la corrida y cae al final, y la caída se concentra en la última fracción de las actualizaciones a medida que T crece. Para horizontes cortos la curva es más baja desde el inicio y no es monótona. Con T = 9 el valor trazado de a es 1.564 en el primer quinto de la corrida y 1.590 en el segundo, de modo que a primero sube y luego cae a cero en t = T. El calendario lineal es el mismo para cada T cuando se grafica contra t/T y decrece monótonamente. Describimos esta forma y no damos una justificación para el exponente ln(t+1) más allá de esto: mantiene a > 0 en t = 1, algo que un exponente proporcional a ln t no haría, y eso es todo para lo que lo usamos. La comparación de los dos calendarios, con y sin memoria, es un contraste de la Sección 6.

### 3.6 La memoria

La memoria de la Ecuación (9) cambia la escala efectiva de A y C durante la corrida. Como f_A multiplica la amplitud de A y f_C multiplica a C, un valor cercano a 1 duplica los rangos de ambos factores en relación con GWO, y un valor cercano a 0 los reduce. Una ranura solo se escribe después de una época con al menos un candidato aceptado, de modo que, hacia el final de una corrida en la que pocos candidatos son aceptados, la memoria cambia con poca frecuencia. Dado que el puntero avanza solo en una escritura, las H ranuras guardan los valores de las H épocas más recientes que tuvieron éxitos.

Dos mecanismos empujan los factores muestreados por encima de 0.5 incluso cuando no actúa ninguna selección. El primero es la media de Lehmer ponderada de la Ecuación (9), que es al menos tan grande como la media aritmética ponderada de los mismos valores, con igualdad solo cuando todos los valores son iguales. Es una propiedad del estimador y se cumple sin señal de selección: si los miembros de S se hubieran elegido al azar e independientemente de sus valores f, el valor escrito aun así tendería a superar el promedio de los valores muestreados. El segundo es el truncamiento de randc, que vuelve a extraer los valores negativos y limita en 1, de modo que la media muestreada supera a su ubicación. En ILSM-noUpd, cuya ubicación se mantiene en 0.5 y que no tiene selección de valores en absoluto, la media de f_A muestreada en el último quinto con 5000 × 10 es 0.534 . Parte de cualquier aumento de M_f o de los factores muestreados a lo largo de una corrida puede, por tanto, reflejar estas dos fuentes de deriva ascendente y no aprendizaje. No se ejecutó ningún control sin selección, y volvemos a este punto en la Sección 7.

### 3.7 Pseudocódigo y costo por época

```
Algorithm 1. GWO (with greedy replacement)
Input: f, bounds B, N, E. T <- E - 1.
Initialize x_1..x_N uniformly on B; evaluate.
for t = 1..T:
 X_1, X_2, X_3 <- the three best members (ties by index)
 a <- 2 - 2t/T
 for each member i, leader j, coordinate d:
 A <- a(2 r1 - 1); C <- 2 r2
 Y_ij,d <- X_j,d - A * |C X_j,d - x_i,d|
 x_i' <- clip(mean_j Y_ij); evaluate x_i'
 if f(x_i') < f(x_i): x_i <- x_i'
```

```
Algorithm 2. ILSMGWO
Input: f, bounds B, N, E, H = 6. T <- E - 1.
Initialize x_1..x_N uniformly on B; evaluate. M_f[1..H] <- 0.5; k_w <- 1
for t = 1..T:
 X_1, X_2, X_3 <- the three best members (ties by index)
 a <- 2 (1 - (t/T)^ln(t+1))
 for each member i:
 draw slot k_i uniformly; fA_i, fC_i <- randc(M_f[k_i]) (two draws)
 for each leader j, coordinate d:
 A <- 2 fA_i a (2 r1 - 1); C <- 4 fC_i r2
 Y_ij,d <- X_j,d - A * C * |X_j,d - x_i,d|
 x_i' <- clip(mean_j Y_ij); evaluate x_i'
 S <- {i : f(x_i') < f(x_i)}; replace those parents
 if S nonempty:
 w_i <- gain_i / sum_S gain (equal weights if the sum is not finite)
 pool {fA_i, fC_i : i in S} with weights w_i / 2
 if sum(weights * f) > 0:
 M_f[k_w] <- sum(weights * f^2) / sum(weights * f)
 k_w <- k_w mod H + 1
```

Ambos algoritmos evalúan N candidatos por época. El movimiento cuesta O(N D) por época para tres líderes, y el ordenamiento cuesta O(N log N). Los dos algoritmos extraen el mismo número de variables uniformes por época, 2 · 3 N D. ILSMGWO también extrae 2N valores de randc, con un número esperado pequeño de nuevas extracciones por cada valor negativo, y realiza una actualización de memoria O(N) con una memoria O(H). El trabajo extra no depende de D más allá del propio movimiento. En cuanto al costo de la función objetivo, el tiempo medio de ejecución por corrida es una cantidad descriptiva: para el conjunto desplazado en 10 × 5000 es 0.5907 s para ILSMGWO y 0.5877 s para GWO (con reemplazo voraz), y en 5000 × 10 es 2.5106 s y 2.0629 s . Estos tiempos incluyen la evaluación de la función objetivo y dependen de la máquina, así que los usamos solo para mostrar que el sobrecosto por época es pequeño frente a la evaluación con pocas épocas, y que es visible cuando el número de épocas es grande y la población pequeña.

### 3.8 Relación con otras variantes de GWO

Muchas variantes cambian el calendario de GWO. Mittal et al. (2016) reemplazan la disminución lineal de a por una exponencial, y Long et al. (2018) usan un factor de convergencia no lineal para problemas de gran escala. La Ecuación (5) pertenece a esta familia: cambia la forma de a_t y, a diferencia de esos calendarios, tiene una forma que depende de T. Nadimi-Shahraki et al. (2021) añaden un paso de caza basado en aprendizaje de dimensiones al movimiento de tirón hacia líderes, lo que cambia cómo se generan los candidatos y no las distribuciones de los coeficientes. Las revisiones de Faris et al. (2018) y Makhadmeh et al. (2024) catalogan estas y otras modificaciones. ILSMGWO difiere en el término de distancia del movimiento, que es la fuente de su invarianza a la traslación, y en la memoria de parámetros, que no tiene contraparte en las variantes anteriores hasta donde sabemos (aplica la advertencia sobre el estudio de la Sección 2.1). Si la combinación es lo bastante distinta como para importar es la pregunta de los experimentos. En el espíritu de Camacho Villalón et al. (2020) y Camacho-Villalón et al. (2022, 2026), la enunciamos como una composición de operadores: un paso proporcional a la distancia, una amplitud programada y una escala de historial de éxitos.

## 4. Diseño experimental

Evaluamos ILSMGWO frente a GWO con reemplazo voraz en cuatro conjuntos de problemas, con diez perfiles de presupuesto de un mismo presupuesto total, y ejecutamos una ablación de los componentes de ILSMGWO sobre los mismos problemas, semillas y perfiles. Cada brazo recibe el mismo presupuesto, las mismas semillas y las mismas poblaciones iniciales, y las pruebas se calculan una dimensión a la vez. Los conjuntos se presentan primero desplazados, porque las funciones cuyo óptimo no está en el origen son la evidencia que cuenta para una variante de GWO (Sección 2.4). El diseño no sigue el protocolo CEC (Sección 4.7).

### 4.1 Problemas

Una *celda función-dimensión* es una función en una dimensión. Una *prueba* es una celda en un perfil de presupuesto (Sección 4.3), por lo que cada conjunto aporta diez pruebas por celda a cada contraste. La Tabla 2 resume los conjuntos; cada contraste tiene 4430 pruebas.

**Tabla 2.** Conjuntos de problemas: fuente, número de celdas función-dimensión, dimensiones, valor óptimo y número de pruebas por contraste (celdas por diez perfiles).

| Conjunto | Fuente | Celdas | Dimensiones D | f^\* | Pruebas por contraste |
|---|---|---|---|---|---|
| shifted | 11 funciones con un desplazamiento semilla (Sección 4.1.1) | 66 | 10, 20, 30, 50, 80, 120 | 0 | 660 |
| CEC2014 | opfunu `cec2014`, F1–F30 (Liang et al., 2013) | 150 | 10, 20, 30, 50, 100 | 100k para la función k | 1500 |
| unshifted math | funciones opfunu por nombre (Van Thieu, 2024) | 207 | 10, 20, 30, 50, 80, 120 | declarado por la biblioteca | 2070 |
| engineering | problemas RWCO 2020 de enoppy | 20 problemas distintos | fija por problema (2 a 48) | no se publica aquí | 200 |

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

El conjunto de ingeniería es la colección de problemas reales con restricciones de enoppy (RWCO 2020) . La colección tiene 24 problemas, y se ejecutaron 21. Tres, PDP, PFSP y TRP, no se ejecutaron, porque ejecuciones previas no encontraron ningún punto factible en ellos; no afirmamos que no exista ningún punto factible. De los 21 problemas ejecutados, RobotGripperProblem es una copia de StepConePulleyProblem (SCPP): los cuerpos de clase son idénticos salvo por el nombre y una dimensión declarada de 7 que el marco reduce a 5, y los resultados son idénticos. Se excluye de todas las pruebas y conteos, lo que deja 20 problemas distintos y 200 pruebas por contraste, y el Apéndice A lo registra como duplicado.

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

### 4.2 Algoritmos y variantes de la ablación

La Sección 3 presenta ambos algoritmos por completo. GWO (con reemplazo voraz) no es el original, porque Mirjalili et al. (2014) reemplazan a cada lobo de forma incondicional. ILSMGWO también usa reemplazo voraz, de modo que la comparación aísla el movimiento, el calendario y la memoria, y no la regla de reemplazo. La ablación usa cinco variantes que se ejecutan por una misma ruta de código y que difieren en un solo ajuste cada una (Tabla 6).

**Tabla 6.** Variantes de ablación de ILSMGWO. f_A, f_C son las escalas de A y C; "randc" es el muestreo de Cauchy truncado de la Sección 3.3.

| Variante | f_A, f_C | Actualización de memoria | Calendario |
|---|---|---|---|
| ILSM-full | randc(M_f) | sí | logarítmico |
| ILSM-noUpd | randc(0.5) | nunca | logarítmico |
| ILSM-noMem | 0.5 fijo | ninguna | logarítmico |
| ILSM-lin | randc(M_f) | sí | lineal, 2 − 2t/T |
| ILSM-lin-noMem | 0.5 fijo | ninguna | lineal |

ILSM-full repite exactamente los pasos y los sorteos aleatorios de ILSMGWO, y da el mismo resultado de victoria-empate-derrota que ILSMGWO en la corrida principal en 4430 de 4430 pruebas. Llamamos a esta comparación `full_check`. Es una verificación de reproducibilidad y no un contraste.

La ablación tiene siete contrastes (Tabla 7), cada uno con el primer brazo frente al segundo brazo, con conteos desde el lado del primer brazo y 4430 pruebas. El identificador de la primera columna es el que se usa en el registro y en el apéndice.

**Tabla 7.** Los siete contrastes de la ablación. Las filas 1 a 3 aíslan la memoria, las filas 4 y 5 comparan calendarios, y las filas 6 y 7 comparan una variante con GWO.

| Identificador | Primer brazo vs segundo brazo | Qué compara |
|---|---|---|
| `memory_total` | ILSM-full vs ILSM-noMem | El bloque completo de memoria (muestreo de Cauchy más adaptación) frente a f = 0.5 fijo. |
| `adaptation` | ILSM-full vs ILSM-noUpd | Actualizaciones de memoria frente a muestreo de Cauchy alrededor de 0.5 fijo. |
| `cauchy` | ILSM-noUpd vs ILSM-noMem | Muestreo de Cauchy alrededor de 0.5, sin adaptación, frente a 0.5 fijo. |
| `schedule_mem` | ILSM-full vs ILSM-lin | Calendario logarítmico frente a lineal, con memoria. |
| `schedule_nomem` | ILSM-noMem vs ILSM-lin-noMem | Calendario logarítmico frente a lineal, sin memoria. |
| `schedule_only` | ILSM-noMem vs GWO | El movimiento invariante más el calendario logarítmico, frente a GWO. Cambia a la vez el término de distancia y el calendario, con f = 0.5 fijo y sin memoria. |
| `invariant` | ILSM-lin-noMem vs GWO | El cambio del término de distancia bajo el calendario lineal de GWO y f = 0.5. |

En `invariant`, los dos brazos comparten la inicialización, el calendario lineal, las distribuciones de A y C, el recorte, el reemplazo voraz y el flujo de números aleatorios (ILSM-lin-noMem no hace sorteos randc). La única diferencia es el término de distancia, A C |X_j − x| frente al A |C X_j − x| de GWO, de modo que C pasa del líder a la distancia. Este es el contraste más limpio del estudio. `schedule_only` cambia el término de distancia y el calendario juntos, por lo que siempre lo describimos como el movimiento invariante más el calendario logarítmico. Ningún brazo combina el movimiento propio de GWO con el calendario logarítmico, así que el calendario y el movimiento no pueden separarse en este diseño.

### 4.3 Presupuesto y perfiles

Cada corrida tiene exactamente 50,000 evaluaciones de función, incluida la población inicial. Un perfil es un par de épocas E y tamaño de población N con E · N = 50,000: la población inicial cuesta N evaluaciones y la búsqueda evoluciona T = E − 1 épocas de N evaluaciones cada una. Ambos calendarios alcanzan a = 0 en t = T. Hay 10 perfiles (Tabla 8).

**Tabla 8.** Perfiles de presupuesto: épocas E, tamaño de población N y épocas evolucionadas T = E − 1.

| Perfil (E × N) | T |
|---|---|
| 10 × 5000 | 9 |
| 25 × 2000 | 24 |
| 50 × 1000 | 49 |
| 100 × 500 | 99 |
| 200 × 250 | 199 |
| 250 × 200 | 249 |
| 500 × 100 | 499 |
| 1000 × 50 | 999 |
| 2000 × 25 | 1999 |
| 5000 × 10 | 4999 |

Realizamos 30 corridas independientes por brazo y celda, con semillas 1000 a 1029. La corrida i usa la semilla 1000 + i para cada brazo, de modo que todos los brazos parten de la misma población inicial y las pruebas están emparejadas por semilla. El emparejamiento concierne solo al inicio: los brazos que sortean números aleatorios distintos divergen después de la inicialización. Los brazos de la ablación y GWO comparten las semillas de la misma manera, incluidos los dos contrastes que emparejan un brazo de la ablación con GWO de la corrida principal.

ILSMGWO y GWO provienen de la corrida principal, commit `2145c99` de cmenlab, y las cinco variantes de la ablación provienen de la corrida de ablación, commit `d69111f`, que tiene el mismo diseño, conjuntos, perfiles, semillas y semilla de desplazamiento. Ambas corridas usaron Python 3.13.15, cmenpy 2026b2, cmenlab 2026a0, opfunu-core 2026.0, enoppy-core 0.1.2.1 y NumPy 2.5.4.

### 4.4 Medidas

*Error y éxito.* Para los conjuntos shifted, CEC2014 y matemático, el error de una corrida es e = f(x_best) − f^\* con el f^\* declarado. Los valores a menos de 10^−8 de f^\* se fijan en f^\*, la convención CEC (Liang et al., 2013), antes de tomar cualquier estadístico, y una corrida tiene éxito cuando e ≤ 10^−8. La tasa de acierto exacto de un grupo (Sección 4.1.3) es la media, sobre sus celdas, del porcentaje de corridas que tienen éxito. En el grupo no verificado el f^\* declarado no está confirmado, por lo que el error y el éxito allí son relativos a un valor que el óptimo quizá no alcance, y la tasa de acierto exacto no se informa para ese grupo.

*Ingeniería.* No hay f^\* disponible (Tabla 5), por lo que las medidas son la proporción de las 30 corridas que terminan factibles, la violación de restricciones de la solución final (Sección 4.1.4) y la mediana del objetivo penalizado sobre las corridas factibles. Un problema sin ninguna corrida factible no tiene mediana objetivo.

*Tiempo de ejecución.* El tiempo medio en segundos por corrida, a partir de la corrida principal, es solo descriptivo y no se prueba (Sección 3.7). Las corridas usaron un Intel Core i5-12600KF, 16 CPUs lógicas, 31 GB de RAM; 16 trabajadores en paralelo (n_jobs=-1), de modo que los tiempos incluyen contención.

*Trazas.* Para ILSM-full, ILSM-noUpd e ILSM-lin, la corrida de ablación registra por época el valor del calendario a, la tasa de éxito (la proporción de lobos cuyo hijo mejoró), las medias de f_A y f_C muestreadas, y la media, la desviación estándar y el puntero de escritura de M_f (cada época hasta 100 épocas, y luego unas 100 épocas equiespaciadas). Resumimos cada corrida en cinco fases (0 a 20 %, hasta 80 a 100 %), promediadas sobre corridas y, cuando se indica, sobre conjuntos. Las trazas responden a RQ4 y son descriptivas.

*Curvas de convergencia.* La Figura 3 muestra la mediana, sobre las 30 corridas, del error del mejor hasta el momento frente a las evaluaciones, a partir de las trayectorias almacenadas. Sus cuatro paneles provienen de una lista fija en el script de la figura: Ackley01 desplazada y Rastrigin, y CEC2014 F1 y F10, todas con D = 30, en los perfiles 100 × 500 y 1000 × 50. La lista se fijó al escribir el script, antes de graficar cualquier curva de convergencia, pero después de conocer los conteos de victorias, empates y derrotas. Los paneles son ilustrativos y no representativos de los conjuntos.

El análisis es de presupuesto fijo: todas las pruebas usan el valor final de cada corrida. No analizamos las evaluaciones hasta alcanzar un objetivo, porque eso depende de un umbral que no fijamos.

### 4.5 Protocolo estadístico

Un *bloque* es un contraste, un conjunto, una dimensión y un perfil; ingeniería tiene un bloque por perfil. Cada prueba usa solo los dos brazos de su contraste. El protocolo sigue la práctica no paramétrica habitual (García et al., 2009; Derrac et al., 2011; Carrasco et al., 2020).

*Prueba por pares.* Para cada celda y perfil comparamos los 30 valores finales, emparejados por semilla, con una prueba de rangos con signo de Wilcoxon de dos colas (Wilcoxon, 1945) con α = 0.05 (valores por defecto de SciPy). Las diferencias nulas se descartan, y si todas las diferencias son nulas el par es un empate con p = 1.

*Multiplicidad.* El procedimiento de Holm (Holm, 1979) se aplica dentro de un bloque, a través de sus celdas. Los tamaños de familia son 11 para el conjunto desplazado, 30 para CEC2014, 32 a 36 para el conjunto matemático, y 20 para el conjunto de ingeniería. Los tres grupos de ubicación del óptimo del conjunto matemático son estratos de reporte y no familias separadas, por lo que las celdas no verificadas y los cinco problemas de ingeniería nunca factibles están dentro de la familia de Holm de su bloque. No hay corrección entre contrastes, conjuntos, dimensiones o perfiles, así que cada contraste de la ablación es su propia familia (Sección 4.7).

*Victoria, empate, derrota.* Desde el lado del primer brazo, una celda es un empate si el p ajustado por Holm es ≥ 0.05, y en otro caso una victoria o una derrota según el signo de la suma de rangos con signo. Los empates en los que ambos brazos alcanzan f^\* en las 30 corridas (*empates de techo*) se informan por separado de los empates no concluyentes. Una suma de victorias, empates y derrotas sobre dimensiones, perfiles o ambos es un resumen de pruebas por dimensión y no una prueba; lo indicamos aquí y en los títulos de tales sumas, y damos los conteos por dimensión donde una afirmación depende de la dimensión.

*Tamaño del efecto.* Para cada celda calculamos el A12 de Vargha-Delaney (Vargha & Delaney, 2000) como P(primero mejor) + ½P(empate) sobre todos los 30 × 30 pares de corridas, con los mismos valores que usa la prueba. Es no emparejado, por lo que no usa el emparejamiento por semilla, y los valores por encima de 0.5 favorecen al primer brazo. Informamos la media de A12 sobre las celdas de un conjunto o grupo, y el Apéndice B la imprime por contraste, conjunto, dimensión y perfil. Una media de A12 es solo descriptiva.

*Factibilidad primero.* Para los problemas de ingeniería, las 60 corridas de los dos brazos se ordenan conjuntamente según las reglas de factibilidad de Deb : una corrida factible vence a una infactible, dos corridas factibles se comparan por objetivo, y dos infactibles se comparan por violación. Los empates reciben rangos promedio. La prueba de Wilcoxon se aplica luego a los rangos emparejados. Un problema en el que ningún brazo alcanza nunca un punto factible se decide, por tanto, por violación y no como empate. Esta es una regla de análisis y no una regla de selección: los algoritmos seleccionan solo por el objetivo penalizado (Sección 4.1.4).

*Cómo leer las tablas.* La negrita marca solo al ganador significativo según Holm de un contraste. El Apéndice A da cada prueba del contraste principal, y el archivo suplementario S1 cada prueba por pares de cada contraste, con A12 y el valor p ajustado.

### 4.6 Estado exploratorio y alcance

ILSMGWO se convirtió en el foco de este artículo después de que la corrida principal lo mostrara como el más fuerte de los algoritmos ejecutados. No se registró ninguna hipótesis sobre ILSMGWO ni ningún perfil confirmatorio para estos datos, y la ablación se añadió después. Por tanto, todo análisis de este artículo es exploratorio. Planteamos las cuatro preguntas de investigación de la Sección 1 y no hipótesis, no llamamos primario ni confirmatorio a ningún perfil, y los diez se informan por igual. Una variante anterior de los autores, con un calendario de tipo logarítmico estrechamente relacionado, un movimiento no invariante y C = a r_2, se evaluó en las mismas corridas, fue objeto de un preregistro anterior, y no se arrastra a este artículo. El comparador de este artículo es GWO con reemplazo voraz, y nada más se compara con ILSMGWO fuera de la ablación.

### 4.7 Amenazas a la validez

Esta es la única lista completa de limitaciones; otras secciones remiten a ella.

*Sin comparadores del estado del arte.* El único comparador es GWO. ILSMGWO toma prestada la memoria de SHADE (Sección 2.3), por lo que no se responde si un método de la familia GWO con una memoria de historial de éxitos compite con la DE de la familia SHADE. No se ejecutaron L-SHADE, jSO, NL-SHADE-RSP ni CMA-ES.

*Presupuesto.* El presupuesto es de 50,000 evaluaciones en cada dimensión, frente a 10^4 D en el protocolo CEC (10^6 en D = 100). Los resultados describen un presupuesto restringido, y en dimensiones altas la parte temprana de la búsqueda, y no pueden compararse con las tablas CEC2014 publicadas. Los perfiles con una población muy grande, como 10 × 5000, evolucionan solo 9 épocas. El calendario logarítmico depende de t y T, de modo que una diferencia entre perfiles es a la vez una diferencia en el reparto del presupuesto y en la forma de a(t).

*Conjunto desplazado.* Hay un vector de desplazamiento por función y dimensión, por lo que un resultado sobre una función es un resultado para una ubicación del óptimo. Los límites no se mueven, por lo que el origen, el centro de la caja y la media de una población inicial uniforme siguen coincidiendo, y el conjunto prueba la sensibilidad a la ubicación del óptimo, no la invariancia. Siete de sus once funciones base (Ackley01, Alpine01, ChungReynolds, Csendes, Griewank, Salomon, Zacharov) son funciones del grupo origen del conjunto matemático (Tabla 4).

*Rotación.* No hacemos ninguna prueba de rotación. El movimiento de ILSMGWO es invariante a la traslación bajo las condiciones de la Sección 3.4. Ambos movimientos son invariantes al escalado positivo por coordenada, y ninguno es invariante a la rotación. Los conjuntos matemático y desplazado no están rotados y pueden favorecer la búsqueda coordenada a coordenada; solo CEC2014 contiene funciones rotadas.

*Diseño exploratorio.* El estudio se diseñó después de la corrida principal (Sección 4.6). Los contrastes, la tolerancia de 10^−8 y la agrupación de las funciones matemáticas las fijamos nosotros, y cualquier patrón que reportemos necesita una réplica preregistrada antes de considerarse confirmado.

*Multiplicidad.* La corrección de Holm se aplica dentro de un bloque y no entre los siete contrastes, los diez perfiles, los conjuntos o las dimensiones. Cada contraste tiene 4430 pruebas, así que algunas celdas significativas se esperan por azar, y leemos patrones a través de perfiles y dimensiones, no celdas aisladas.

*Memoria.* No probamos ningún tamaño de memoria distinto de H = 6. La media de Lehmer y el truncamiento del sorteo de Cauchy empujan hacia arriba los factores muestreados incluso cuando no actúa ninguna selección (Sección 3.6), por lo que parte de cualquier aumento de M_f puede ser deriva y no aprendizaje, y no se ejecutó ningún control sin selección.

*Estadística.* Con 30 corridas, la potencia para detectar efectos pequeños es limitada. A12 es no emparejado y no tiene intervalo de confianza. Las funciones de un conjunto no son muestras independientes de una población de problemas, por lo que los conteos describen solo este conjunto, y los tamaños de familia difieren según el conjunto. Los contrastes que emparejan un brazo de la ablación con GWO de la corrida principal dependen de semillas y poblaciones iniciales compartidas (Sección 4.3).

*Conjunto matemático.* Las celdas no utilizables se dejan fuera (Sección 4.1.3). El grupo no verificado tiene un f^\* declarado que el propio óptimo de la biblioteca no reproduce, y los grupos de ubicación del óptimo son conjuntos de funciones distintas, por lo que las diferencias entre grupos están confundidas con la identidad de las funciones.

*Ingeniería.* La búsqueda y el análisis usan tolerancias de igualdad distintas (10^−4 y 10^−6), por lo que una corrida puede minimizar el objetivo penalizado y aun así considerarse infactible, y una corrida contada como factible puede llevar una penalización residual pequeña. No se ejecutó ningún análisis de sensibilidad a la tolerancia. La penalización es estática y la factibilidad entra solo en el análisis, por lo que los resultados describen los algoritmos bajo esta penalización y no su manejo de restricciones. Cinco de los 20 problemas nunca alcanzaron un punto factible (Sección 4.1.4), y los tres problemas no ejecutados (PDP, PFSP, TRP) no dieron ningún punto factible en ejecuciones previas. PGTDOP y el par SCPP se ejecutan con versiones reparadas. 

*Implementación.* Un GWO voraz es una línea base más fuerte que el original, y nuestros resultados no describen al original. Los tiempos de ejecución dependen de la máquina.

### 4.8 Trabajo futuro no ejecutado

Nada de lo siguiente se informa. Primero, la comparación con métodos del estado del arte con presupuestos CEC escalados con D: L-SHADE (Tanabe & Fukunaga, 2014), jSO (Brest et al., 2017), NL-SHADE-RSP (Stanovov et al., 2021) y CMA-ES (Hansen & Ostermeier, 2001). Segundo, otras variantes de GWO como mGWO (Mittal et al., 2016), IGWO (Long et al., 2018) e I-GWO (Nadimi-Shahraki et al., 2021). Tercero, los conjuntos CEC2017 y CEC2022 (Awad et al., 2016; Kumar et al., 2021). Cuarto, versiones rotadas de las funciones matemáticas y desplazadas. Quinto, conjuntos desplazados con los límites también movidos. Sexto, otros tamaños de memoria H, un control sin selección para la deriva ascendente de la memoria, y una variante que combine el movimiento propio de GWO con el calendario logarítmico. Una réplica preregistrada de las Secciones 5 y 6 también sería necesaria para pasar cualquier hallazgo de exploratorio a confirmado.

## 5. Resultados: ILSMGWO vs GWO

Esta sección compara ILSMGWO con GWO (con reemplazo voraz) con un presupuesto igual de 50000 evaluaciones, una suite y una dimensión a la vez, y responde RQ1 y RQ2. Las pruebas, la convención W/T/L y el tamaño del efecto se definen en la Sección 4.5, y los conteos se toman desde el lado de ILSMGWO. La comparación tiene 4430 pruebas: 66 problemas desplazados, 150 problemas de CEC2014, 207 celdas función–dimensión no desplazadas y 20 problemas de ingeniería, cada uno en diez perfiles. Los análisis son exploratorios (Sección 4.6), por lo que una celda aislada es evidencia débil. Las tablas no llevan negrita; el Apéndice A presenta los resultados por problema, con los ganadores significativos en negrita.

### 5.1 Funciones desplazadas

La suite desplazada se presenta primero porque elimina el óptimo del origen. Las Tablas 9 y 10 dan los conteos W/T/L por dimensión en los diez perfiles, separados por perfil únicamente por razones de ancho.

**Tabla 9.** Funciones desplazadas, ILSMGWO vs GWO: W/T/L por dimensión en los cinco perfiles con menos épocas (11 funciones por dimensión). La última fila es un resumen sobre dimensiones, no una prueba.

| D | 10 × 5000 | 25 × 2000 | 50 × 1000 | 100 × 500 | 200 × 250 |
|---|---|---|---|---|---|
| 10 | 10/1/0 | 10/1/0 | 11/0/0 | 11/0/0 | 11/0/0 |
| 20 | 4/7/0 | 10/1/0 | 10/1/0 | 11/0/0 | 11/0/0 |
| 30 | 1/8/2 | 10/0/1 | 9/1/1 | 8/3/0 | 9/2/0 |
| 50 | 1/2/8 | 6/4/1 | 8/2/1 | 8/1/2 | 8/1/2 |
| 80 | 2/1/8 | 0/6/5 | 6/3/2 | 7/1/3 | 7/1/3 |
| 120 | 1/1/9 | 0/2/9 | 0/6/5 | 7/0/4 | 7/1/3 |
| Todas las D (resumen) | 19/20/27 | 36/14/16 | 44/13/9 | 52/5/9 | 53/5/8 |

**Tabla 10.** Funciones desplazadas, ILSMGWO vs GWO: W/T/L por dimensión en los cinco perfiles con más épocas (11 funciones por dimensión). La última fila es un resumen sobre dimensiones, no una prueba.

| D | 250 × 200 | 500 × 100 | 1000 × 50 | 2000 × 25 | 5000 × 10 |
|---|---|---|---|---|---|
| 10 | 11/0/0 | 8/3/0 | 6/5/0 | 6/4/1 | 7/0/4 |
| 20 | 10/1/0 | 11/0/0 | 8/3/0 | 7/2/2 | 7/2/2 |
| 30 | 9/2/0 | 8/3/0 | 7/3/1 | 7/1/3 | 8/0/3 |
| 50 | 8/0/3 | 7/1/3 | 7/1/3 | 7/0/4 | 7/0/4 |
| 80 | 8/1/2 | 7/1/3 | 7/0/4 | 7/0/4 | 7/0/4 |
| 120 | 7/0/4 | 7/0/4 | 7/0/4 | 7/0/4 | 7/0/4 |
| Todas las D (resumen) | 53/4/9 | 48/8/10 | 42/12/12 | 41/7/18 | 43/2/21 |

ILSMGWO gana más funciones de las que pierde en la mayoría de las celdas dimensión–perfil, y en 10 y 20 dimensiones en todos los perfiles. Las pérdidas se concentran en alta dimensión con pocas épocas. En 10 × 5000 los conteos son 1/2/8 en D = 50, 2/1/8 en D = 80 y 1/1/9 en D = 120, y la suma sobre dimensiones es 19/20/27 . En 25 × 2000 aparece el mismo patrón en D = 80 y D = 120 (0/6/5 y 0/2/9 ), y en 50 × 1000 solo en D = 120. A partir de 100 × 500, ILSMGWO tiene más victorias que derrotas en cada dimensión. En el extremo de muchas épocas vuelve a perder cuatro funciones en cada uno de D = 50, 80 y 120 en 5000 × 10 (7/0/4 ); las Tablas A1–A60 muestran cuáles. Sobre todas las dimensiones y perfiles, el resumen es 431/90/139 , con una Â₁₂ media de 0.712 .

Los empates son raros en la suite desplazada: solo 1 de 90 celdas empatadas tiene ambos brazos en f^\* en todas las corridas, de modo que casi todos los empates desplazados son no concluyentes y no saturados.

### 5.2 CEC2014

Las Tablas 11 y 12 siguen la disposición de la Sección 5.1 para las 30 funciones de CEC2014 en cada una de cinco dimensiones.

**Tabla 11.** CEC2014, ILSMGWO vs GWO: W/T/L por dimensión en los cinco perfiles con menos épocas (30 funciones por dimensión). La última fila es un resumen sobre dimensiones, no una prueba.

| D | 10 × 5000 | 25 × 2000 | 50 × 1000 | 100 × 500 | 200 × 250 |
|---|---|---|---|---|---|
| 10 | 10/19/1 | 11/19/0 | 12/16/2 | 14/15/1 | 15/13/2 |
| 20 | 12/14/4 | 14/14/2 | 15/11/4 | 13/14/3 | 15/10/5 |
| 30 | 10/17/3 | 11/15/4 | 15/9/6 | 16/7/7 | 16/8/6 |
| 50 | 7/14/9 | 12/11/7 | 14/10/6 | 14/9/7 | 16/8/6 |
| 100 | 2/14/14 | 5/14/11 | 11/10/9 | 14/8/8 | 17/4/9 |
| Todas las D (resumen) | 41/78/31 | 53/73/24 | 67/56/27 | 71/53/26 | 79/43/28 |

**Tabla 12.** CEC2014, ILSMGWO vs GWO: W/T/L por dimensión en los cinco perfiles con más épocas (30 funciones por dimensión). La última fila es un resumen sobre dimensiones, no una prueba.

| D | 250 × 200 | 500 × 100 | 1000 × 50 | 2000 × 25 | 5000 × 10 |
|---|---|---|---|---|---|
| 10 | 13/14/3 | 11/15/4 | 9/17/4 | 11/13/6 | 8/14/8 |
| 20 | 14/12/4 | 16/9/5 | 15/10/5 | 15/10/5 | 14/7/9 |
| 30 | 16/9/5 | 16/9/5 | 15/9/6 | 14/11/5 | 14/8/8 |
| 50 | 16/8/6 | 15/9/6 | 16/7/7 | 16/8/6 | 15/8/7 |
| 100 | 18/4/8 | 18/4/8 | 17/4/9 | 17/5/8 | 16/5/9 |
| Todas las D (resumen) | 77/47/26 | 76/46/28 | 72/47/31 | 73/47/30 | 67/42/41 |

Como en la suite desplazada, ILSMGWO tiene más victorias que derrotas en la mayoría de las celdas, y las excepciones se dan en la dimensión más alta con pocas épocas: en D = 100 los conteos son 2/14/14 en 10 × 5000 y 5/14/11 en 25 × 2000, y en D = 50 con 10 × 5000 son 7/14/9 . En 5000 × 10 victorias y derrotas son iguales en D = 10 (8/14/8 ), y el margen se estrecha en D = 20 y D = 30 (14/7/9 y 14/8/8 ). La suma sobre todas las dimensiones y perfiles es 676/532/292 (Â₁₂ media 0.611 ). CEC2014 tiene muchos empates, y ninguno tiene ambos brazos en f^\* en todas las corridas (0 de 532 ), así que todos son no concluyentes. Los resultados por función están en las Tablas A61–A110.

### 5.3 Matemáticas no desplazadas, según la ubicación del óptimo

La suite matemática no desplazada se divide según la ubicación del óptimo (Sección 4.1.3): en el origen, fuera del origen con un óptimo verificado, o con un f^\* declarado que no pudo confirmarse. Las Tablas 13 a 15 dan cada grupo en cuatro perfiles. Sobre todas las dimensiones y perfiles, las sumas por grupo son 87/443/590 para el grupo del origen, 304/97/139 fuera del origen y 183/186/41 para óptimos no verificados, y 574/726/770 para la suite completa.

**Tabla 13.** Matemáticas no desplazadas, grupo centrado en el origen, ILSMGWO vs GWO: W/T/L por dimensión en cuatro perfiles. La última fila es un resumen sobre dimensiones, no una prueba.

| D | 10 × 5000 | 100 × 500 | 1000 × 50 | 5000 × 10 |
|---|---|---|---|---|
| 10 | 0/19/0 | 1/17/1 | 2/13/4 | 2/11/6 |
| 20 | 3/12/4 | 1/11/7 | 2/9/8 | 2/8/9 |
| 30 | 2/10/7 | 1/10/8 | 2/9/8 | 1/9/9 |
| 50 | 2/4/13 | 2/3/14 | 1/7/11 | 1/3/15 |
| 80 | 1/4/13 | 0/2/16 | 1/3/14 | 2/1/15 |
| 120 | 2/5/11 | 0/2/16 | 1/2/15 | 2/1/15 |
| Todas las D (resumen) | 10/54/48 | 5/45/62 | 9/43/60 | 10/33/69 |

**Tabla 14.** Matemáticas no desplazadas, grupo fuera del origen (óptimo verificado), ILSMGWO vs GWO: W/T/L por dimensión en cuatro perfiles. La última fila es un resumen sobre dimensiones, no una prueba.

| D | 10 × 5000 | 100 × 500 | 1000 × 50 | 5000 × 10 |
|---|---|---|---|---|
| 10 | 1/8/0 | 5/4/0 | 4/3/2 | 3/4/2 |
| 20 | 5/2/2 | 6/3/0 | 7/1/1 | 6/2/1 |
| 30 | 5/1/3 | 6/1/2 | 6/2/1 | 6/2/1 |
| 50 | 4/0/5 | 6/1/2 | 6/1/2 | 3/4/2 |
| 80 | 4/1/4 | 5/0/4 | 6/1/2 | 4/0/5 |
| 120 | 4/1/4 | 4/0/5 | 4/0/5 | 4/0/5 |
| Todas las D (resumen) | 23/13/18 | 32/9/13 | 33/8/13 | 26/12/16 |

**Tabla 15.** Matemáticas no desplazadas, grupo con un f^\* declarado no confirmado, ILSMGWO vs GWO: W/T/L por dimensión en cuatro perfiles. La última fila es un resumen sobre dimensiones, no una prueba.

| D | 10 × 5000 | 100 × 500 | 1000 × 50 | 5000 × 10 |
|---|---|---|---|---|
| 10 | 2/6/0 | 3/5/0 | 4/3/1 | 3/3/2 |
| 20 | 1/6/1 | 2/4/2 | 3/2/3 | 3/2/3 |
| 30 | 3/4/0 | 3/3/1 | 3/3/1 | 4/1/2 |
| 50 | 3/4/0 | 2/4/1 | 3/4/0 | 3/3/1 |
| 80 | 3/3/0 | 3/3/0 | 4/2/0 | 4/2/0 |
| 120 | 3/2/0 | 4/1/0 | 4/1/0 | 4/1/0 |
| Todas las D (resumen) | 15/25/1 | 17/20/4 | 21/15/5 | 21/12/8 |

Las pérdidas se concentran en el grupo del origen. En 100 × 500 y D = 50, el grupo del origen tiene 2/3/14 , el grupo fuera del origen 6/1/2 y el grupo no verificado 2/4/1 . ILSMGWO tiene más victorias que derrotas en la mayoría de las celdas fuera del origen y no verificadas, y menos en casi todas las celdas del origen. La Â₁₂ media es 0.284 para el grupo del origen y 0.674 fuera del origen (descriptiva).

Las tasas de acierto exacto, es decir, el porcentaje medio de corridas dentro de 10⁻⁸ de f^\* sobre las celdas de un grupo, muestran la misma división (Tabla 16). Sobre todas las dimensiones y perfiles, GWO alcanza el óptimo del origen en 51.547 % de las corridas e ILSMGWO en 34.431 % , y fuera del origen el orden se invierte (GWO 3.790 % , ILSMGWO 28.062 % ). En 10 × 5000 los dos están cerca en el grupo del origen (10.943 % y 11.478 % ), y la ventaja de GWO crece con el número de épocas.

**Tabla 16.** Tasa de acierto exacto (porcentaje medio de corridas dentro de 10⁻⁸ de f^\*) en las celdas de matemáticas no desplazadas con óptimo verificado, por grupo y perfil. El grupo no verificado no se incluye, porque su f^\* declarado no pudo confirmarse.

| Grupo | Algoritmo | 10 × 5000 | 100 × 500 | 1000 × 50 | 5000 × 10 | Todos los perfiles |
|---|---|---|---|---|---|---|
| Origen | GWO | 10.943 | 40.912 | 73.145 | 77.799 | 51.547 |
| Origen | ILSMGWO | 11.478 | 33.428 | 46.384 | 40.252 | 34.431 |
| Fuera del origen | GWO | 3.642 | 3.889 | 3.765 | 4.012 | 3.790 |
| Fuera del origen | ILSMGWO | 4.074 | 25.309 | 39.506 | 33.704 | 28.062 |

Muchos empates del origen están saturados: de los empates del origen sobre todos los perfiles, 228 de 443 tienen ambos brazos en f^\* en todas las corridas, frente a 18 de 97 fuera del origen y 0 de 186 para óptimos no verificados. Una diferencia en W/T/L entre el grupo del origen y los demás es, por tanto, en parte una diferencia en la frecuencia con que ambos algoritmos resuelven el problema.

*¿Depende el resultado de dónde se ubica el óptimo (RQ2)?* En funciones desplazadas, CEC2014 y los grupos matemáticos fuera del origen y no verificados, ILSMGWO gana más de lo que pierde, y en el grupo del origen pierde. La explicación por el paso residual de la ventaja de GWO en el origen se deriva en la Sección 3.4 y se discute en la Sección 7.3. El contraste invariante, que cambia únicamente el término de distancia bajo el calendario lineal de GWO y f = 0.5, es una primera comprobación de ella. Sumado sobre perfiles, pierde en el grupo fuera del origen (150/115/275 ), pero la suma oculta el perfil. Desde 200 × 250 hasta 1000 × 50 queda igualado o por delante (25/8/21 en 200 × 250, 25/10/19 en 500 × 100 y 23/8/23 en 1000 × 50), y sus pérdidas provienen de los perfiles cortos (0/21/33 en 10 × 5000) y de 5000 × 10 (0/0/54 ). El cambio del término de distancia explica, por tanto, parte del resultado fuera del origen en perfiles intermedios, y las victorias del algoritmo completo en los demás perfiles requieren componentes que este contraste no tiene. Ningún brazo combina el movimiento de GWO con el calendario logarítmico, así que el calendario y el movimiento no pueden separarse aquí. La Sección 6 examina los componentes.

### 5.4 Problemas de ingeniería

La suite de ingeniería tiene 20 problemas distintos, cada uno con su propia dimensión (Sección 4.1.4). En la regla de ranking de estas pruebas, la factibilidad va primero (Sección 4.5); es una regla de análisis, y la búsqueda minimiza la función objetivo penalizada de la biblioteca.

Cinco de los 20 problemas probados, BPSP, HENDC1P, HENDC2P, PINBNSP y SCPP, no tuvieron ninguna corrida factible para ninguno de los dos algoritmos en ningún perfil . Estos no son empates: cuando ningún brazo es factible, los dos se ordenan por violación de restricciones y los rangos pareados se prueban, de modo que un problema nunca factible puede ser una victoria o una derrota. Los otros 15 problemas tuvieron una corrida factible en algún perfil, aunque en un perfil individual algunos de ellos tampoco tienen una (HPP en 10 × 5000 ). La Tabla 17 separa, por tanto, los conteos en los 15 problemas con una corrida factible y los 5 problemas nunca factibles. PDP, PFSP y TRP no se ejecutaron, porque corridas anteriores no encontraron ningún punto factible en ellos, y el duplicado RobotGripperProblem se excluye de todas las pruebas .

**Tabla 17.** Problemas de ingeniería, ILSMGWO vs GWO: W/T/L por perfil sobre los 20 problemas, sobre los 15 problemas con una corrida factible en algún perfil (factibilidad primero en el ranking) y sobre los 5 problemas nunca factibles (decididos por el rango de violación), y la tasa media de factibilidad sobre los 20 problemas. Las sumas W/T/L son resúmenes, no pruebas; las tasas de factibilidad son descriptivas.

| Perfil | Los 20 problemas | 15 problemas con corrida factible | 5 problemas nunca factibles | Factibilidad media, ILSMGWO (%) | Factibilidad media, GWO (%) |
|---|---|---|---|---|---|
| 10 × 5000 | 9/7/4 | 6/7/2 | 3/0/2 | 57.2 | 57.5 |
| 25 × 2000 | 7/10/3 | 5/8/2 | 2/2/1 | 59.3 | 59.0 |
| 50 × 1000 | 7/8/5 | 5/6/4 | 2/2/1 | 60.3 | 58.2 |
| 100 × 500 | 8/8/4 | 5/7/3 | 3/1/1 | 59.8 | 59.3 |
| 200 × 250 | 8/7/5 | 5/6/4 | 3/1/1 | 60.3 | 59.7 |
| 250 × 200 | 8/6/6 | 5/5/5 | 3/1/1 | 60.0 | 59.3 |
| 500 × 100 | 7/6/7 | 4/5/6 | 3/1/1 | 59.5 | 59.3 |
| 1000 × 50 | 7/5/8 | 4/4/7 | 3/1/1 | 59.3 | 59.2 |
| 2000 × 25 | 6/5/9 | 2/5/8 | 4/0/1 | 57.5 | 58.2 |
| 5000 × 10 | 3/5/12 | 1/4/10 | 2/1/2 | 56.3 | 57.0 |
| Todos los perfiles (resumen) | 70/67/63 | 42/57/51 | 28/10/12 | | |

El resultado depende del perfil, y un promedio sobre perfiles no tiene sentido sin él. En los 15 problemas con corrida factible, ILSMGWO lidera en 10 × 5000 (6/7/2 ) y 25 × 2000 (5/8/2 ), los dos están igualados en 250 × 200 (5/5/5 ), y en 5000 × 10 ILSMGWO queda detrás (1/4/10 ). En los cinco problemas nunca factibles los conteos son 3/0/2 en 10 × 5000 y 2/1/2 en 5000 × 10, y 28/10/12 sobre todos los perfiles; indican cuál brazo termina con menor violación, no cuál encuentra una buena solución factible. Sobre los 20 problemas y todos los perfiles, la suma es 70/67/63 (Â₁₂ media 0.541 ). Las tasas medias de factibilidad son cercanas en cada perfil (57.2 % frente a 57.5 % en 10 × 5000, y 56.3 % frente a 57.0 % en 5000 × 10) y no separan a los brazos. Con 20 pruebas por perfil, cada conteo corresponde a un solo problema.

### 5.5 Convergencia y el mapa de calor general

La Figura 3 muestra el error mediano frente a las evaluaciones para cuatro problemas con D = 30, en dos perfiles. Los paneles provienen de una lista fija (Sección 4.4); son ilustrativos y no muestrean, y las tablas sostienen las afirmaciones.

*[Figura 3 — figures/fig_convergence_ilsm.png, en el repositorio y el PDF]*

*Figura 3.* Mediana sobre 30 corridas del error f − f^\* frente a las evaluaciones (escala logarítmica) para ILSMGWO (continua) y GWO (discontinua) en Ackley01 desplazada, Rastrigin desplazada, CEC2014 F1 y CEC2014 F10, todas con D = 30. Fila superior: 100 × 500. Fila inferior: 1000 × 50. Los cuatro paneles son ilustrativos, no representativos.

En 100 × 500, ILSMGWO desciende antes que GWO en los tres paneles distintos de CEC2014 F10 y termina más bajo en CEC2014 F1; en Ackley01 y Rastrigin desplazadas, GWO cierra la mayor parte de la brecha en el último quinto del presupuesto, y en F10 GWO termina por debajo de ILSMGWO. En 1000 × 50, ILSMGWO desciende claramente por delante en los cuatro problemas. En Ackley01 desplazada, Rastrigin desplazada y F10, su curva se aplana y la mediana de GWO queda por debajo cerca del final, mientras que en F1 ILSMGWO se mantiene por debajo durante todo el recorrido. La meseta es consistente con una pérdida de progreso tarde en la ejecución con poblaciones pequeñas (Sección 6.3), pero la figura no prueba esa lectura.

La Figura 4 resume las tablas W/T/L de las Secciones 5.1 a 5.4, con cada celda coloreada por (W − L)/(W + T + L).

*[Figura 4 — figures/fig_wtl_heatmap.png, en el repositorio y el PDF]*

*Figura 4.* Resumen del contraste principal: W/T/L por dimensión (filas) y perfil (columnas) para las cuatro suites. El color es (W − L)/(W + T + L): azul donde ILSMGWO es mejor, naranja donde GWO es mejor. Ingeniería tiene una sola fila, ya que cada problema tiene su propia dimensión.

En el panel desplazado, el azul es más intenso en dimensiones bajas y perfiles intermedios, y las celdas naranjas se sitúan en dimensiones altas y con pocas épocas. El panel de CEC2014 es mayormente azul claro, con celdas naranjas en la fila de 100 dimensiones en los perfiles más cortos. El panel de matemáticas no desplazadas es azul claro en dimensiones bajas y pasa a naranja a partir de 50 dimensiones. El panel de ingeniería tiene columnas azules en perfiles de pocas épocas y naranjas en el extremo de muchas épocas. Ningún perfil único favorece a ILSMGWO en todas las suites.

### 5.6 Tiempo de ejecución

Los tiempos medios por corrida en segundos son descriptivos y no se prueban. Los dos algoritmos toman tiempos similares en la mayoría de los perfiles, y ILSMGWO es más lenta en el extremo de muchas épocas de la malla. La Sección 3.7 da valores representativos y el costo por época, y las medias para cada suite y perfil están en el registro de afirmaciones que acompaña al artículo. No perfilamos el código, así que la causa de la diferencia no está establecida.

### 5.7 Dónde encontrar los resultados completos

El Apéndice A presenta los resultados por problema del contraste principal, una tabla por suite, dimensión y perfil: Tablas A1–A60 para la suite desplazada, A61–A110 para CEC2014, A111–A170 para la suite matemática no desplazada y A171–A180 para ingeniería. Las tablas de las tres primeras suites listan el mejor, la mediana, la media y la desviación estándar del error, el valor p ajustado por Holm y el resultado, con el ganador significativo en negrita. Las tablas de ingeniería listan la tasa de factibilidad, la violación de restricciones y el objetivo factible mediano de cada brazo, el valor p ajustado y el resultado. El archivo suplementario S1 lista cada prueba pareada de cada contraste, con Â₁₂. La Sección 6 aborda la contribución de cada componente.

## 6. Ablación y dinámica de la memoria

Esta sección responde RQ3 (qué aporta cada componente) y RQ4 (cómo se comporta la memoria durante una ejecución). La ablación usa el presupuesto, las semillas, los perfiles, las suites y las estadísticas de la Sección 5. Cada contraste es su propia familia de Holm, por lo que la advertencia exploratoria aplica con más fuerza, y las afirmaciones se atan a un perfil nombrado o a una tabla por dimensión.

### 6.1 Diseño de la ablación

ILSMGWO tiene tres componentes que GWO (con reemplazo voraz) no tiene: un término de distancia invariante a traslaciones, un calendario logarítmico y una memoria de historial de éxitos con muestreo de Cauchy. La ablación elimina o reemplaza uno a la vez (la Tabla 6 define las variantes y la Tabla 7 los siete contrastes, contados desde el lado del primer brazo). Los tres contrastes de memoria forman una cadena, por lo que sus conteos no son aditivos, y las pruebas pareadas comparten brazos, de modo que los contrastes no son independientes. La comparación de ILSM-full con GWO en la corrida de ablación es una comprobación de reproducibilidad y no un contraste: coincide con el resultado de la Sección 5 en 4430 de 4430 celdas.

### 6.2 Resultados por contraste

Las Tablas 18, 19 y 21 a 25 dan cada contraste como W/T/L por suite y perfil, sumado sobre dimensiones, y las Tablas 20 y 26 dan la suite desplazada por dimensión cuando una afirmación depende de ello. La Figura 5 ofrece una vista general de las ocho comparaciones agrupadas sobre dimensiones y perfiles; la agrupación oculta la dependencia del perfil, que es lo más importante, así que las afirmaciones descansan en las tablas.

*[Figura 5 — figures/fig_ablation.png, en el repositorio y el PDF]*

*Figura 5.* Proporción de pruebas en las que el primer brazo nombrado es significativamente mejor (W, derecha, azul) o significativamente peor (L, izquierda, naranja), para el contraste principal y los siete contrastes de ablación, por suite, agrupadas sobre dimensiones y perfiles.

*El movimiento invariante más el calendario logarítmico (schedule_only).* En perfiles cortos e intermedios este brazo lleva la mayor parte de la ganancia de ILSMGWO sobre GWO en la suite desplazada: desde 25 × 2000 hasta 200 × 250 sus conteos van de 46/17/3 a 63/0/3 . Lo mismo ocurre en CEC2014 (80/62/8 en 100 × 500). En perfiles de muchas épocas se desmorona: en 5000 × 10 el conteo desplazado es 0/0/66 , con cada función desplazada perdida en cada dimensión, y el conteo de CEC2014 es 3/17/130 . En 2000 × 25 ya es mixto (23/25/18 ). En matemáticas no desplazadas pierde en conjunto (500/757/813 ), impulsado por el grupo del origen (46/463/611 frente a 262/113/165 fuera del origen).

**Tabla 18.** schedule_only (ILSM-noMem vs GWO): W/T/L por suite y perfil, sumado sobre dimensiones (resumen, no una prueba).

| Perfil | Desplazadas | CEC2014 | Matemáticas no desplazadas | Ingeniería |
|---|---|---|---|---|
| 10 × 5000 | 26/40/0 | 28/116/6 | 15/130/62 | 8/11/1 |
| 25 × 2000 | 46/17/3 | 55/86/9 | 57/81/69 | 8/9/3 |
| 50 × 1000 | 62/1/3 | 78/62/10 | 65/74/68 | 10/6/4 |
| 100 × 500 | 62/1/3 | 80/62/8 | 63/79/65 | 9/6/5 |
| 200 × 250 | 63/0/3 | 86/54/10 | 63/78/66 | 8/7/5 |
| 250 × 200 | 62/2/2 | 85/54/11 | 64/80/63 | 8/6/6 |
| 500 × 100 | 61/2/3 | 72/65/13 | 58/81/68 | 8/5/7 |
| 1000 × 50 | 51/10/5 | 61/68/21 | 56/72/79 | 6/5/9 |
| 2000 × 25 | 23/25/18 | 29/75/46 | 45/50/112 | 4/3/13 |
| 5000 × 10 | 0/0/66 | 3/17/130 | 14/32/161 | 0/2/18 |
| Todos los perfiles (resumen) | 456/98/106 | 577/659/264 | 500/757/813 | 69/60/71 |

*El bloque de memoria (memory_total).* La memoria es perjudicial en perfiles cortos e intermedios en la suite desplazada, y sostiene el resultado en perfiles de muchas épocas. En funciones desplazadas el conteo es 1/19/46 en 50 × 1000 y 0/26/40 en 100 × 500, con derrotas que superan a las victorias en cada dimensión en 50 × 1000 (Tabla 20). En 5000 × 10 el cuadro se invierte (57/9/0 ), con victorias en cada dimensión. CEC2014 sigue el mismo patrón (17/97/36 en 10 × 5000 y 111/32/7 en 5000 × 10), y también las matemáticas no desplazadas en 5000 × 10 (157/48/2 ).

**Tabla 19.** memory_total (ILSM-full vs ILSM-noMem): W/T/L por suite y perfil, sumado sobre dimensiones (resumen, no una prueba).

| Perfil | Desplazadas | CEC2014 | Matemáticas no desplazadas | Ingeniería |
|---|---|---|---|---|
| 10 × 5000 | 5/20/41 | 17/97/36 | 51/119/37 | 1/17/2 |
| 25 × 2000 | 2/26/38 | 16/103/31 | 50/122/35 | 0/15/5 |
| 50 × 1000 | 1/19/46 | 17/96/37 | 33/121/53 | 0/15/5 |
| 100 × 500 | 0/26/40 | 21/86/43 | 25/118/64 | 0/17/3 |
| 200 × 250 | 1/36/29 | 24/85/41 | 27/121/59 | 1/15/4 |
| 250 × 200 | 2/38/26 | 20/93/37 | 27/128/52 | 1/15/4 |
| 500 × 100 | 9/36/21 | 36/86/28 | 31/142/34 | 0/17/3 |
| 1000 × 50 | 24/25/17 | 41/84/25 | 71/107/29 | 2/16/2 |
| 2000 × 25 | 37/17/12 | 70/66/14 | 106/84/17 | 6/12/2 |
| 5000 × 10 | 57/9/0 | 111/32/7 | 157/48/2 | 11/9/0 |
| Todos los perfiles (resumen) | 138/252/270 | 373/828/299 | 578/1110/382 | 22/148/30 |

Los dos contrastes se separan en 10 × 5000 en alta dimensión. En funciones desplazadas con D = 120, el movimiento invariante más el calendario logarítmico tiene 1/10/0 mientras que el bloque de memoria tiene 1/1/9 , y en CEC2014 con D = 100 los dos son 1/26/3 y 3/14/13 . Con nueve épocas los brazos sí se separan, y las pérdidas de ILSMGWO en alta dimensión en este perfil siguen al bloque de memoria.

**Tabla 20.** Funciones desplazadas, por dimensión: schedule_only (ILSM-noMem vs GWO) y memory_total (ILSM-full vs ILSM-noMem) en tres perfiles (11 funciones por dimensión). La última fila es un resumen sobre dimensiones, no una prueba.

| D | 10 × 5000: schedule_only | 10 × 5000: memory_total | 50 × 1000: schedule_only | 50 × 1000: memory_total | 5000 × 10: schedule_only | 5000 × 10: memory_total |
|---|---|---|---|---|---|---|
| 10 | 10/1/0 | 0/10/1 | 11/0/0 | 0/7/4 | 0/0/11 | 9/2/0 |
| 20 | 9/2/0 | 0/6/5 | 11/0/0 | 0/8/3 | 0/0/11 | 10/1/0 |
| 30 | 4/7/0 | 1/2/8 | 10/1/0 | 1/2/8 | 0/0/11 | 8/3/0 |
| 50 | 1/10/0 | 1/1/9 | 10/0/1 | 0/1/10 | 0/0/11 | 10/1/0 |
| 80 | 1/10/0 | 2/0/9 | 10/0/1 | 0/0/11 | 0/0/11 | 10/1/0 |
| 120 | 1/10/0 | 1/1/9 | 10/0/1 | 0/1/10 | 0/0/11 | 10/1/0 |
| Todas las D (resumen) | 26/40/0 | 5/20/41 | 62/1/3 | 1/19/46 | 0/0/66 | 57/9/0 |

*Complementariedad entre perfiles de presupuesto.* Los dos contrastes anteriores son el hallazgo principal de la ablación. El movimiento invariante más el calendario logarítmico es fuerte donde la corrida es corta en épocas y se desmorona donde es larga, y el bloque de memoria perjudica en perfiles cortos e intermedios y decide el resultado en los largos. ILSMGWO combina ambos, de modo que cede parte de la ventaja del primer componente a cambio de la del segundo. En funciones desplazadas en 100 × 500, su conteo principal es 52/5/9 frente a 62/1/3 del movimiento invariante más el calendario logarítmico, y en CEC2014 71/53/26 frente a 80/62/8 . A cambio, mantiene el rendimiento en 5000 × 10 (43/2/21 en funciones desplazadas y 67/42/41 en CEC2014). Estos son conteos, y los mecanismos no se prueban aquí (Sección 7).

*Muestreo de Cauchy y adaptación (cauchy, adaptation).* El bloque de memoria tiene dos partes, y los dos contrastes tiran en direcciones distintas. La adaptación es positiva en conjunto (371/260/29 en funciones desplazadas, 425/1022/53 en CEC2014). El muestreo de Cauchy alrededor de 0.5 sin adaptación perjudica con menos de 2000 épocas en funciones desplazadas (4/18/44 en 10 × 5000) y en CEC2014, y ayuda en 5000 × 10 en todas las suites (desplazadas 46/18/2 , CEC2014 89/53/8 ). Las excepciones son las matemáticas no desplazadas en 10 × 5000, donde ya ayuda (54/114/39 ), y las funciones desplazadas en 2000 × 25, donde la ganancia es modesta (33/11/22 ). La adaptación recupera parte del daño que el muestreo de Cauchy causa en perfiles cortos e intermedios. En funciones desplazadas en 25 × 2000 el conteo de cauchy es 2/17/47 y el de adaptación 36/24/6 , pero el contraste de memoria sigue siendo 2/26/38 , así que la reparación es parcial. En 10 × 5000 el conteo de adaptación es 4/62/0 , casi todo empates, y no aparece ninguna reparación. Estas lecturas usan la cadena de contrastes y son exploratorias.

**Tabla 21.** adaptation (ILSM-full vs ILSM-noUpd): W/T/L por suite y perfil, sumado sobre dimensiones (resumen, no una prueba).

| Perfil | Desplazadas | CEC2014 | Matemáticas no desplazadas | Ingeniería |
|---|---|---|---|---|
| 10 × 5000 | 4/62/0 | 2/147/1 | 28/179/0 | 0/19/1 |
| 25 × 2000 | 36/24/6 | 20/127/3 | 47/145/15 | 2/14/4 |
| 50 × 1000 | 39/21/6 | 21/118/11 | 63/121/23 | 1/17/2 |
| 100 × 500 | 36/25/5 | 31/105/14 | 64/121/22 | 2/16/2 |
| 200 × 250 | 38/26/2 | 36/108/6 | 67/127/13 | 1/18/1 |
| 250 × 200 | 35/29/2 | 35/109/6 | 66/129/12 | 1/18/1 |
| 500 × 100 | 36/27/3 | 44/102/4 | 74/118/15 | 4/14/2 |
| 1000 × 50 | 39/24/3 | 62/83/5 | 71/125/11 | 3/15/2 |
| 2000 × 25 | 44/20/2 | 73/74/3 | 82/117/8 | 6/13/1 |
| 5000 × 10 | 64/2/0 | 101/49/0 | 118/84/5 | 10/10/0 |
| Todos los perfiles (resumen) | 371/260/29 | 425/1022/53 | 680/1266/124 | 30/154/16 |

**Tabla 22.** cauchy (ILSM-noUpd vs ILSM-noMem): W/T/L por suite y perfil, sumado sobre dimensiones (resumen, no una prueba).

| Perfil | Desplazadas | CEC2014 | Matemáticas no desplazadas | Ingeniería |
|---|---|---|---|---|
| 10 × 5000 | 4/18/44 | 13/93/44 | 54/114/39 | 2/17/1 |
| 25 × 2000 | 2/17/47 | 12/96/42 | 48/103/56 | 5/12/3 |
| 50 × 1000 | 1/21/44 | 18/92/40 | 41/91/75 | 1/14/5 |
| 100 × 500 | 1/23/42 | 15/90/45 | 32/98/77 | 1/14/5 |
| 200 × 250 | 2/20/44 | 19/79/52 | 31/93/83 | 1/12/7 |
| 250 × 200 | 2/23/41 | 9/97/44 | 28/98/81 | 1/15/4 |
| 500 × 100 | 1/19/46 | 14/90/46 | 24/112/71 | 0/17/3 |
| 1000 × 50 | 3/35/28 | 14/103/33 | 29/138/40 | 0/18/2 |
| 2000 × 25 | 33/11/22 | 50/81/19 | 100/87/20 | 1/17/2 |
| 5000 × 10 | 46/18/2 | 89/53/8 | 148/56/3 | 4/15/1 |
| Todos los perfiles (resumen) | 95/205/360 | 253/874/373 | 535/990/545 | 16/151/33 |

*Logarítmico frente a lineal (schedule_mem, schedule_nomem).* El calendario logarítmico gana en funciones desplazadas, CEC2014 y matemáticas no desplazadas, con pocas pérdidas, con memoria (276/372/12 en funciones desplazadas) y sin ella (447/207/6 ). En problemas de ingeniería empata con memoria (13/177/10 ) y va por delante sin ella (44/148/8 ). Con memoria la ventaja se reduce a medida que crecen las épocas (desplazadas 42/24/0 en 10 × 5000, 10/56/0 en 5000 × 10), y sin memoria se mantiene grande hasta 2000 × 25 y cae en 5000 × 10 (5/61/0 ). La forma del calendario logarítmico depende de T (Sección 3.5), así que este contraste mezcla el efecto del exponente con el del horizonte.

**Tabla 23.** schedule_mem (ILSM-full vs ILSM-lin): W/T/L por suite y perfil, sumado sobre dimensiones (resumen, no una prueba).

| Perfil | Desplazadas | CEC2014 | Matemáticas no desplazadas | Ingeniería |
|---|---|---|---|---|
| 10 × 5000 | 42/24/0 | 52/98/0 | 97/108/2 | 0/18/2 |
| 25 × 2000 | 46/14/6 | 40/109/1 | 98/98/11 | 4/12/4 |
| 50 × 1000 | 42/19/5 | 38/106/6 | 87/110/10 | 3/17/0 |
| 100 × 500 | 34/31/1 | 31/117/2 | 68/130/9 | 1/19/0 |
| 200 × 250 | 25/41/0 | 29/120/1 | 54/145/8 | 0/19/1 |
| 250 × 200 | 28/38/0 | 32/117/1 | 54/149/4 | 2/17/1 |
| 500 × 100 | 21/45/0 | 27/123/0 | 30/177/0 | 0/19/1 |
| 1000 × 50 | 11/55/0 | 29/120/1 | 23/184/0 | 0/19/1 |
| 2000 × 25 | 17/49/0 | 27/123/0 | 24/183/0 | 2/18/0 |
| 5000 × 10 | 10/56/0 | 23/127/0 | 13/194/0 | 1/19/0 |
| Todos los perfiles (resumen) | 276/372/12 | 328/1160/12 | 548/1478/44 | 13/177/10 |

**Tabla 24.** schedule_nomem (ILSM-noMem vs ILSM-lin-noMem): W/T/L por suite y perfil, sumado sobre dimensiones (resumen, no una prueba).

| Perfil | Desplazadas | CEC2014 | Matemáticas no desplazadas | Ingeniería |
|---|---|---|---|---|
| 10 × 5000 | 55/11/0 | 68/81/1 | 108/94/5 | 3/15/2 |
| 25 × 2000 | 52/14/0 | 74/76/0 | 118/79/10 | 4/14/2 |
| 50 × 1000 | 52/12/2 | 66/82/2 | 124/72/11 | 5/15/0 |
| 100 × 500 | 51/13/2 | 72/76/2 | 117/81/9 | 5/15/0 |
| 200 × 250 | 44/21/1 | 79/69/2 | 113/85/9 | 7/13/0 |
| 250 × 200 | 45/20/1 | 69/77/4 | 116/81/10 | 6/14/0 |
| 500 × 100 | 47/19/0 | 68/81/1 | 113/85/9 | 6/13/1 |
| 1000 × 50 | 46/20/0 | 76/74/0 | 114/85/8 | 5/13/2 |
| 2000 × 25 | 50/16/0 | 74/76/0 | 109/89/9 | 3/16/1 |
| 5000 × 10 | 5/61/0 | 10/140/0 | 8/188/11 | 0/20/0 |
| Todos los perfiles (resumen) | 447/207/6 | 656/832/12 | 1040/939/91 | 44/148/8 |

*El cambio del término de distancia bajo el calendario lineal de GWO (invariant).* Este contraste pierde frente a GWO en conjunto: 231/139/290 en funciones desplazadas, 234/810/456 en CEC2014, 367/616/1087 en matemáticas no desplazadas y 57/64/79 en problemas de ingeniería. En funciones desplazadas depende de la dimensión y del perfil (Tabla 26). Gana en perfiles intermedios y dimensiones bajas (11/0/0 con D = 20 y en 50 × 1000); con D = 50 gana solo en 100 × 500 y 1000 × 50 (4/5/2 y 3/6/2 ), y con 80 y 120 dimensiones no tiene ninguna victoria en 100 × 500 (0/0/11 en ambos casos). Pierde en 5000 × 10 en todas las dimensiones (0/0/66 en suma). En matemáticas no desplazadas pierde fuera del origen (150/115/275 , con el patrón por perfil de la Sección 5.3), pierde con más fuerza en el origen (70/285/765 ) y va por delante en funciones no verificadas (147/216/47 ).

**Tabla 25.** invariant (ILSM-lin-noMem vs GWO): W/T/L por suite y perfil, sumado sobre dimensiones (resumen, no una prueba).

| Perfil | Desplazadas | CEC2014 | Matemáticas no desplazadas | Ingeniería |
|---|---|---|---|---|
| 10 × 5000 | 7/21/38 | 10/100/40 | 9/92/106 | 8/8/4 |
| 25 × 2000 | 22/11/33 | 24/86/40 | 14/83/110 | 7/8/5 |
| 50 × 1000 | 29/11/26 | 27/95/28 | 32/69/106 | 7/9/4 |
| 100 × 500 | 35/7/24 | 28/96/26 | 41/70/96 | 7/8/5 |
| 200 × 250 | 39/13/14 | 36/91/23 | 52/59/96 | 8/6/6 |
| 250 × 200 | 34/17/15 | 39/81/30 | 55/58/94 | 8/6/6 |
| 500 × 100 | 34/16/16 | 34/90/26 | 51/64/92 | 5/8/7 |
| 1000 × 50 | 23/25/18 | 22/88/40 | 51/50/106 | 4/5/11 |
| 2000 × 25 | 8/18/40 | 11/69/70 | 40/48/119 | 3/4/13 |
| 5000 × 10 | 0/0/66 | 3/14/133 | 22/23/162 | 0/2/18 |
| Todos los perfiles (resumen) | 231/139/290 | 234/810/456 | 367/616/1087 | 57/64/79 |

**Tabla 26.** invariant, funciones desplazadas: W/T/L por dimensión en cinco perfiles (11 funciones por dimensión). La última fila es un resumen sobre dimensiones, no una prueba.

| D | 10 × 5000 | 50 × 1000 | 100 × 500 | 1000 × 50 | 5000 × 10 |
|---|---|---|---|---|---|
| 10 | 7/4/0 | 11/0/0 | 11/0/0 | 7/4/0 | 0/0/11 |
| 20 | 0/11/0 | 11/0/0 | 10/1/0 | 6/5/0 | 0/0/11 |
| 30 | 0/2/9 | 7/4/0 | 10/1/0 | 7/4/0 | 0/0/11 |
| 50 | 0/3/8 | 0/7/4 | 4/5/2 | 3/6/2 | 0/0/11 |
| 80 | 0/0/11 | 0/0/11 | 0/0/11 | 0/6/5 | 0/0/11 |
| 120 | 0/1/10 | 0/0/11 | 0/0/11 | 0/0/11 | 0/0/11 |
| Todas las D (resumen) | 7/21/38 | 29/11/26 | 35/7/24 | 23/25/18 | 0/0/66 |

Una explicación candidata de las pérdidas tardías, no probada, es que el paso invariante es exactamente cero cuando un lobo coincide con un líder, de modo que una población pequeña puede dejar de moverse tarde en la ejecución. La caída de la tasa de éxito tardía a cero bajo el calendario lineal (Sección 6.3) es consistente con ello, pero esa traza pertenece a ILSM-lin, que tiene memoria, y no a ILSM-lin-noMem, así que la evidencia es indirecta. El contraste muestra que el cambio del término de distancia bajo un calendario lineal no produce por sí solo la ganancia sobre GWO, y con el patrón por perfil de sus pérdidas fuera del origen es consistente con que el calendario y la memoria carguen parte de las victorias fuera del origen de la Sección 5.3. Ningún brazo combina el movimiento de GWO con el calendario logarítmico, así que el calendario y el movimiento no pueden separarse en este diseño.

### 6.3 Dinámica de la memoria

Las trazas (Sección 4.4) cubren ILSM-full, ILSM-lin e ILSM-noUpd, y sus valores son promedios sobre las cuatro suites salvo que se indique otra cosa. Un movimiento tiene éxito cuando el hijo reemplaza a su padre. Como f_A y f_C se extraen alrededor de la misma ranura, sus medias son casi idénticas (0.630 y 0.630 en la última fase con 10 × 5000), y reportamos M_f solo.

*El valor de la memoria.* La Figura 6 y la Tabla 27 muestran M_f por perfil y fase. En los perfiles de épocas cortas sube de alrededor de 0.51–0.58 a alrededor de 0.63–0.70 a lo largo de la corrida: de 0.511 a 0.629 en 10 × 5000 y de 0.554 a 0.700 en 50 × 1000. En los perfiles con 200 épocas o más empieza en alrededor de 0.57–0.59, baja a mitad de la corrida y vuelve a subir en el último quinto (en 5000 × 10, 0.592 , 0.564 y 0.614 en la primera, tercera y última fase). El valor de la última fase es similar entre suites (0.659 en desplazadas, 0.664 en CEC2014, 0.669 en matemáticas, 0.620 en ingeniería). Bajo el calendario lineal, M_f sube de forma más constante, hasta alrededor de 0.80 (0.815 en 200 × 250).

*[Figura 6 — figures/fig_memory.png, en el repositorio y el PDF]*

*Figura 6.* Valor medio de la memoria M_f de ILSM-full (izquierda) e ILSM-lin (derecha) a lo largo de cinco fases de la corrida, una línea por perfil, promediado sobre las cuatro suites.

**Tabla 27.** Valor medio de la memoria M_f de ILSM-full por perfil y fase de la corrida (proporción de la corrida; promediado sobre las cuatro suites).

| Perfil | 0–20 % | 20–40 % | 40–60 % | 60–80 % | 80–100 % |
|---|---|---|---|---|---|
| 10 × 5000 | 0.511 | 0.530 | 0.560 | 0.597 | 0.629 |
| 25 × 2000 | 0.528 | 0.581 | 0.613 | 0.641 | 0.686 |
| 50 × 1000 | 0.554 | 0.610 | 0.627 | 0.647 | 0.700 |
| 100 × 500 | 0.581 | 0.615 | 0.611 | 0.618 | 0.687 |
| 200 × 250 | 0.593 | 0.589 | 0.577 | 0.592 | 0.679 |
| 250 × 200 | 0.591 | 0.578 | 0.570 | 0.583 | 0.672 |
| 500 × 100 | 0.578 | 0.561 | 0.552 | 0.561 | 0.647 |
| 1000 × 50 | 0.572 | 0.557 | 0.544 | 0.548 | 0.616 |
| 2000 × 25 | 0.575 | 0.556 | 0.540 | 0.541 | 0.599 |
| 5000 × 10 | 0.592 | 0.574 | 0.564 | 0.564 | 0.614 |

*La tasa de éxito.* La Figura 7 y la Tabla 28 dan la tasa de éxito. Para ILSM-full cae a lo largo de la primera parte de la corrida y se recupera en el último quinto en todos los perfiles excepto 5000 × 10, donde sigue cayendo (de 0.181 a 0.174 ). En 5000 × 10 la tasa de la última fase es 0.000 para ILSM-lin (calendario lineal con memoria), 0.038 para ILSM-noUpd (calendario logarítmico, muestreo de Cauchy sin adaptación) y 0.174 para ILSM-full. En 2000 × 25 los valores son 0.019 , 0.195 y 0.216 , de modo que ILSM-noUpd falla solo en el horizonte más largo.

Lo que las trazas pueden atribuir depende de lo que cada comparación mantiene fijo. ILSM-noUpd e ILSM-full comparten el calendario logarítmico, y su a en el último quinto es el mismo (1.030 y 1.030 ), así que entre las tres variantes trazadas solo este par aísla las actualizaciones de memoria, que se asocian con la mayor tasa de éxito tardía. ILSM-lin difiere de ILSM-full en el calendario, y su a en el último quinto es 0.192 frente a 1.030, así que ese contraste está confundido con la amplitud del paso. Multiplicadores mayores por sí solos no impiden el estancamiento: ILSM-lin tiene un M_f más alto (0.700 ) que ILSM-full (0.614 ) en el último quinto con 5000 × 10 y aun así tiene cero éxitos. No hay trazas de ILSM-noMem ni de ILSM-lin-noMem, así que el calendario y la memoria no pueden separarse más.

*[Figura 7 — figures/fig_success_phase.png, en el repositorio y el PDF]*

*Figura 7.* Tasa de éxito (fracción de movimientos en los que el hijo reemplaza a su padre) a lo largo de cinco fases de la corrida para ILSM-full, ILSM-lin e ILSM-noUpd, una línea por perfil, promediada sobre las cuatro suites.

**Tabla 28.** Tasa de éxito en el último quinto de la corrida (80–100 %) por perfil para las tres variantes trazadas, promediada sobre las cuatro suites.

| Perfil | ILSM-full | ILSM-lin | ILSM-noUpd |
|---|---|---|---|
| 10 × 5000 | 0.811 | 0.826 | 0.820 |
| 25 × 2000 | 0.675 | 0.742 | 0.722 |
| 50 × 1000 | 0.603 | 0.686 | 0.658 |
| 100 × 500 | 0.535 | 0.627 | 0.574 |
| 200 × 250 | 0.436 | 0.518 | 0.504 |
| 250 × 200 | 0.403 | 0.456 | 0.479 |
| 500 × 100 | 0.326 | 0.256 | 0.390 |
| 1000 × 50 | 0.259 | 0.099 | 0.292 |
| 2000 × 25 | 0.216 | 0.019 | 0.195 |
| 5000 × 10 | 0.174 | 0.000 | 0.038 |

*Dos fuentes de deriva ascendente en los factores muestreados.* La media de Lehmer ponderada que actualiza la memoria está sesgada hacia arriba respecto de la media aritmética ponderada, incluso cuando los pesos no llevan información sobre qué muestras tuvieron éxito. El truncamiento de la extracción de Cauchy es una segunda fuente: ILSM-noUpd nunca actualiza su memoria y no actúa ninguna selección sobre sus valores, y aun así su media de f_A muestreada en el último quinto con 5000 × 10 es 0.534 , por encima de su ubicación de 0.5. Parte del aumento de M_f en la Figura 6 puede, por tanto, ser deriva y no aprendizaje, y sin un control sin selección no podemos decir cuánto. La ablación muestra que el bloque de memoria afecta el desempeño, pero las trazas no muestran que M_f siga un factor útil.

### 6.4 Dónde encontrar la ablación completa

El Apéndice B da, para cada contraste, suite y dimensión, los conteos W/T/L y la media de Â_12 por perfil, no resultados por problema: Tablas B1–B18 para schedule_only, B19–B36 para memory_total, B37–B54 para adaptation, B55–B72 para cauchy, B73–B90 para schedule_mem, B91–B108 para schedule_nomem y B109–B126 para invariant. Dentro de cada contraste, las tablas recorren las seis dimensiones desplazadas, las cinco dimensiones de CEC2014, las seis dimensiones matemáticas y la ingeniería. Los resultados por problema de cada contraste, con el valor p, el valor p ajustado por Holm, A_12 y el resultado de cada prueba pareada, están en el archivo suplementario S1. La Sección 7 discute los mecanismos como explicaciones candidatas.

## 7. Discusión

Esta sección separa lo que muestran las Secciones 5 y 6 de lo que sospechamos. Ofrecemos cinco explicaciones candidatas, E1 a E5, y para cada una exponemos la evidencia a favor, la evidencia en contra y una prueba que podría zanjarla. Ninguna de las pruebas se ejecutó. El estudio es exploratorio (Sección 4.6), así que los patrones son patrones en estos datos y necesitan una réplica registrada.

### 7.1 El movimiento invariante más el calendario logarítmico: fuerte en perfiles cortos y medios, se rompe en los largos

El movimiento invariante más el calendario logarítmico (ILSM-noMem frente a GWO) gana 62/1/3 en funciones desplazadas con 100 × 500 y pierde todas las pruebas desplazadas con 5000 × 10 (0/0/66). En CEC2014 es 80/62/8 con 100 × 500 y 3/17/130 con 5000 × 10.

**E1 (por qué ayuda en perfiles cortos y medios).** El paso A C |X_j − x| es proporcional a la distancia entre un miembro y un líder, de modo que se encoge conforme la población se contrae, sea cual sea el valor de a. El paso de GWO conserva en la coincidencia un residuo |(C−1)X_j| (Sección 3.4), que no se encoge con la población. En horizontes largos el calendario logarítmico mantiene a cerca de 2 durante la mayor parte de la corrida (Figura 1), de modo que la parte temprana e intermedia usa pasos grandes que escalan con la distancia y no pueden oscilar alrededor de un líder fuera del origen, lo que permitiría que la búsqueda explore ampliamente y aun así se contraiga. Una meseta no puede ser toda la explicación, porque la ganancia también aparece en el perfil más corto, donde a vale 1.564 en el primer quinto de la corrida y 1.590 en el segundo, subiendo antes de bajar (Sección 3.5), y el contraste sigue siendo 26/40/0 en funciones desplazadas. Así que E1 como historia sobre un a grande se aplica como mucho a horizontes más largos, y con 10 × 5000 el movimiento proporcional a la distancia o la forma del calendario deben cargar el efecto. La evidencia para E1 es circunstancial: el contraste gana en perfiles medios en funciones desplazadas y en CEC2014, y las curvas de convergencia de la Sección 5.5 muestran que ILSMGWO desciende antes. En contra de una lectura de un solo factor, el contraste cambia el movimiento y el calendario a la vez, ningún brazo combina el movimiento propio de GWO con el calendario logarítmico, y el contraste invariante no gana en conjunto (Sección 6.2). Una prueba directa ejecutaría el calendario logarítmico con el movimiento de GWO y registraría la distancia media de los miembros a los líderes a lo largo de la corrida. Si E1 se sostiene, esa variante debería recuperar solo parte de la ganancia.

**E2 (por qué se rompe en perfiles de épocas largas).** Con 5000 × 10 la población tiene diez miembros y la corrida 5000 épocas. Un paso proporcional a la distancia a los líderes contrae la población geométricamente una vez que se ha agrupado, y es exactamente cero en la coincidencia. Mantener a cerca de 2 no ayuda, porque a multiplica una distancia que ya es pequeña, así que una población pequeña podría congelarse antes de agotar el presupuesto. Dos observaciones encajan con esta lectura: la tasa de éxito tardía de las variantes trazadas sin la combinación completa es cercana a cero con 5000 × 10 (0.000 para ILSM-lin, 0.038 para ILSM-noUpd; Figura 7), y el contraste invariante pierde todas las pruebas desplazadas allí (0/0/66). En contra, las trazas cubren ILSM-lin e ILSM-noUpd y no ILSM-noMem, cuya ruptura queremos explicar; una tasa de éxito baja significa que los movimientos se rechazan, no que la población dejó de moverse; y los datos no contienen medición del diámetro de la población. La prueba es barata: registrar la distancia media a los líderes y la fracción de miembros con desplazamiento nulo para ILSM-noMem con 10 × 5000 y 5000 × 10, y añadir una variante con una pequeña perturbación aditiva en la coincidencia. Si E2 se sostiene, el diámetro debería caer cerca de cero bien antes del final de la corrida, y la perturbación debería eliminar la mayor parte de la pérdida.

### 7.2 La memoria: sostiene el resultado en perfiles de épocas largas, costosa en los cortos y medios

El bloque de memoria invierte el signo del contraste anterior. En funciones desplazadas pierde con 50 × 1000 (1/19/46) y 100 × 500 (0/26/40) y gana con 5000 × 10 (57/9/0), y el cruce se sitúa entre 500 × 100 (9/36/21) y 1000 × 50 (24/25/17). El mismo cambio de signo se da en CEC2014 y en funciones matemáticas no desplazadas (Sección 6.2). ILSMGWO cambia parte de un componente que ayuda cuando las épocas son pocas por uno que ayuda cuando son muchas, y no afirmamos que sea la mejor combinación: la ablación tiene un tamaño de memoria, una escala de Cauchy y un calendario.

**E3 (por qué la memoria importa sobre todo en perfiles de épocas largas).** Los factores f_A y f_C escalan la amplitud de A y el rango de C, de modo que valores por encima de 0.5 agrandan los pasos. La explicación candidata es que los multiplicadores mayores producidos por la memoria evitan que el paso se anule cuando la población se contrae (E2). A favor: la variante completa y ILSM-noUpd comparten el calendario logarítmico y el a del último quinto (Sección 6.3), y la variante completa tiene la tasa de éxito tardía más alta (0.174 frente a 0.038) y la media muestreada de f_A más alta (0.629 frente a 0.534). En contra, en dos partes. Primero, los multiplicadores más grandes por sí solos no impiden el estancamiento: ILSM-lin tiene un M_f mayor (0.700 frente a 0.614) que ILSM-full en el último quinto con 5000 × 10 y aun así tiene éxito nulo, y esa comparación está confundida por el calendario (a del último quinto de 0.192 frente a 1.030). Segundo, los factores derivan hacia arriba sin selección, por el sesgo de Lehmer (Sección 3.6) y por el truncamiento del sorteo de Cauchy, que eleva la media muestreada de f_A de ILSM-noUpd a 0.534 aunque no tiene actualización de memoria. Parte del aumento de M_f (de 0.592 a 0.614 con 5000 × 10) puede entonces ser deriva y no información sobre lo que tiene éxito. Un control sin selección, con la memoria actualizada a partir de muestras elegidas al azar, mostraría cuánto del aumento tardío es deriva. Una variante con f fijo por encima de 0.5 y sin memoria mostraría si los multiplicadores mayores por sí solos recuperan el desempeño en perfiles largos; si un f fijo cercano a 0.6 lo logra, la memoria es una forma de hallar una constante y no un mecanismo adaptativo.

**E4 (por qué el bloque de memoria cuesta en perfiles cortos y medios).** El muestreo de Cauchy alrededor de 0.5, sin adaptación, ya pierde en funciones desplazadas con 10 × 5000 (4/18/44) y 25 × 2000 (2/17/47), y la adaptación recupera solo parte de esa pérdida (el contraste de memoria es 2/26/38 con 25 × 2000). Con 10 × 5000 la adaptación no la repara en absoluto (4/62/0, casi todos empates), y el contraste de memoria sigue negativo (5/20/41). La explicación candidata tiene dos partes. La cola pesada del sorteo de Cauchy añade varianza a los multiplicadores del paso, lo que en funciones que un f = 0.5 fijo resuelve bien bajo el calendario logarítmico es un costo sin un beneficio equivalente. Y los factores muestreados derivan por encima de 0.5 desde el inicio sin que actúe ninguna selección: la media muestreada de f_A de ILSM-noUpd ya es 0.533 en el primer quinto con 10 × 5000. La memoria añade luego un aumento adicional (M_f cerca de 0.70 con 50 × 1000, Figura 6), que agranda los pasos cuando la variante de f fijo ya se contrae sobre el óptimo. Esto guarda relación con las pérdidas de alta dimensión con 10 × 5000, donde los brazos sí se separan: en funciones desplazadas con D = 120 el movimiento invariante más el calendario logarítmico es 1/10/0 y el bloque de memoria 1/1/9, y en CEC2014 con D = 100 los dos son 1/26/3 y 3/14/13. Las pérdidas del algoritmo completo siguen al bloque de memoria, y en los conteos del resumen es el contraste de Cauchy, y no la adaptación, el que las carga. Todo esto no se ha probado. La prueba es una variante con la memoria pero con una escala de Cauchy más estrecha y otra con un sorteo acotado; si E4 se sostiene, la pérdida en perfiles cortos y medios debería reducirse con la escala mientras la ganancia en perfiles largos permanece.

### 7.3 Ubicación del óptimo (RQ2)

En funciones matemáticas no desplazadas las pérdidas se concentran en el grupo de origen (87/443/590) y las victorias en el grupo fuera del origen (304/97/139), y las tasas de acierto exacto coinciden (Tabla 16). La explicación del paso residual de la Sección 3.4, junto con la degradación de GWO con óptimos desplazados reportada por Niu et al. (2019), predice esta división.

**E5 (el paso residual es parte de la historia, no toda).** El contraste invariante elimina el residuo y mantiene el calendario y los factores en los valores de GWO. Si el residuo solo explicara las victorias fuera del origen, debería ganar en el grupo fuera del origen. Sumado por perfiles no lo hace (150/115/275), pero está igualado o adelante desde 200 × 250 hasta 1000 × 50 (25/8/21 con 200 × 250, 23/8/23 con 1000 × 50), y sus pérdidas provienen de los perfiles cortos (0/21/33 con 10 × 5000) y de 5000 × 10 (0/0/54), donde todos los contrastes invariantes se rompen (E2). Así que el cambio en el término de distancia es compatible con parte de la ventaja fuera del origen en perfiles medios, y las victorias fuera del origen del algoritmo completo en perfiles cortos y largos necesitan el calendario o la memoria. Ningún brazo combina el movimiento de GWO con el calendario logarítmico, así que ambos efectos no pueden separarse. En el origen el contraste invariante pierde (70/285/765), lo que la explicación residual no explica por sí sola. Tres advertencias aplican. Muchos empates en el origen están saturados (228 de 443 tienen ambos brazos en f^\* en todas las corridas), así que la división W/T/L entre grupos es en parte una división de con qué frecuencia ambos algoritmos resuelven el problema. Los grupos son conjuntos de funciones distintas, así que la identidad de grupo y la de función están confundidas. Y siete de las once bases de la suite desplazada (Ackley01, Alpine01, ChungReynolds, Csendes, Griewank, Salomon, Zacharov) son en sí mismas funciones del grupo de origen (Tabla 4), así que el artículo contiene ambas versiones de estas funciones con las mismas dimensiones y no las compara. Una comparación dentro de la misma función separaría ubicación de identidad de función: . Otras pruebas añadirían versiones desplazadas de las funciones del grupo de origen con los límites también movidos, de modo que el origen, el centro de la caja y el óptimo puedan separarse (Sección 4.8), y una variante de GWO cuya distancia se escriba como |X_j − x| bajo su propio calendario.

### 7.4 Lo que no puede concluirse

La Sección 4.7 enumera una vez las amenazas a la validez. Aquí indicamos cómo limitan las lecturas anteriores.

*Deriva ascendente en los factores muestreados.* La media de Lehmer y el truncamiento del sorteo de Cauchy empujan ambos los factores por encima de 0.5 sin selección (Secciones 3.6 y 6.3), y no se ejecutó ningún control sin selección. El aumento de M_f en la Figura 6 no es, por tanto, evidencia de que la memoria aprenda un valor útil, y E3 y E4 dependen de ello.

*Suite desplazada e invarianza.* La suite prueba sensibilidad a la ubicación del óptimo, que es lo que pregunta RQ2, y no invarianza a la traslación, que se sostiene analíticamente bajo condiciones indicadas (Sección 3.4) y no tiene prueba empírica aquí. Hay un vector de desplazamiento por función y dimensión.

*Sin comparador del estado del arte, sin prueba de rotación.* El único comparador es GWO (con reemplazo voraz), cuyos coeficientes fijos y calendario lineal lo hacen una línea base débil según los estándares de CEC, e ILSMGWO toma su memoria de SHADE (Tanabe y Fukunaga, 2013, 2014); si compite con la evolución diferencial de la familia SHADE está abierto. Ningún movimiento es invariante a la rotación, las suites desplazada y matemática no están rotadas, y el patrón en la suite rotada CEC2014 (más victorias que derrotas en perfiles medios, con muchos empates no concluyentes) es más débil que en la suite desplazada.

*Presupuesto.* El presupuesto de 50,000 evaluaciones es menor que 10^4 D de CEC en cada dimensión probada, así que los resultados describen la parte temprana de la búsqueda en D alto y no pueden compararse con tablas publicadas de CEC2014. Con 10 × 5000 las pérdidas de alta dimensión no son simplemente consecuencia de que nueve épocas sean pocas para cualquier método: en funciones desplazadas y CEC2014 el movimiento invariante más el calendario logarítmico no pierde allí con D alto, y las pérdidas siguen al bloque de memoria (Sección 6.2).

*Ingeniería.* La búsqueda penaliza las violaciones con una tolerancia de igualdad de 10^-4 y el análisis cuenta una corrida como factible con 10^-6, así que el signo de una diferencia pequeña puede depender de esa discordancia, y con 20 problemas por perfil cada conteo equivale a un problema. Leemos la tendencia por perfil en los 15 problemas con una corrida factible (6/7/2 con 10 × 5000 y 1/4/10 con 5000 × 10) como un patrón a examinar y no como un resultado. Los cinco problemas nunca factibles se deciden por violación y no dicen nada sobre la calidad factible.

*Multiplicidad y diseño.* De las 4430 pruebas por contraste, algunas celdas significativas se esperan por azar, y los contrastes y tolerancias se eligieron después de haber visto los datos. Leemos patrones que se repiten a través de dimensiones y perfiles vecinos, como el cambio de signo de la memoria entre 500 y 1000 épocas, y no ordenamos celda alguna por rango. Tales patrones merecen más peso que una celda, y aun así necesitan réplica.

### 7.5 La crítica a los algoritmos basados en metáforas

Camacho Villalón et al. (2020) y Camacho-Villalón et al. (2022) sostienen que GWO combina operadores conocidos y los presenta bajo una metáfora animal, y Camacho-Villalón et al. (2026) extienden el argumento al papel de la metáfora en el diseño de algoritmos. Lo que en este artículo responde a ello es la forma en que se especifica y examina ILSMGWO. La Sección 3 lo define por sus operadores, y la ablación de la Sección 6 prueba cada uno por separado en cada perfil. Esa es la lectura a nivel de operadores que exige la crítica, y respalda la afirmación de que el componente que impulsa la ganancia en épocas cortas no es el que la impulsa en épocas largas. No afirmamos novedad conceptual: los ingredientes son conocidos, y la memoria es la de SHADE.

Lo que no responde es la comparación ausente con métodos que tienen los mismos operadores en otra familia. Hemos mostrado que ILSMGWO difiere de GWO (con reemplazo voraz) en formas medibles. No hemos mostrado que difiera de, ni que mejore a, un algoritmo de evolución diferencial con una memoria de historial de éxitos, y su promedio de tres atracciones hacia líderes podría estar cerca de una mutación de DE conocida. Una comparación a nivel de operadores con esa familia y una ejecución directa contra L-SHADE y jSO con presupuestos CEC lo resolvería. Hasta entonces, la afirmación se limita a una comparación dentro de la familia GWO bajo las condiciones indicadas. La orientación práctica que se deriva de las tablas está en la Sección 8.

## 8. Conclusiones

Propusimos ILSMGWO, una variante de GWO (con reemplazo voraz) con tres cambios: un término de distancia A C |X_j − x| invariante a la traslación, un calendario logarítmico para la amplitud a, y una memoria de historial de éxitos de dos factores de escala con muestreo de Cauchy. Lo comparamos con GWO (con reemplazo voraz) con un presupuesto igual de 50000 evaluaciones, con 30 corridas por brazo, 10 perfiles de presupuesto y 4430 pruebas pareadas por contraste, una dimensión a la vez. El diseño es exploratorio, porque ILSMGWO pasó a ser el tema del artículo después de que se vieran sus resultados, así que cada hallazgo que sigue es un patrón en estos datos y no un efecto confirmado.

**Hallazgos y sus condiciones.**

1. *Funciones desplazadas y CEC2014 (RQ1).* ILSMGWO tiene más victorias que derrotas en la mayoría de las celdas de dimensión y perfil. Los resúmenes sobre todas las dimensiones y perfiles son 431/90/139 en la batería desplazada y 676/532/292 en CEC2014, y muchos empates en CEC2014 no son concluyentes. Las derrotas se dan en alta dimensión con pocas épocas: funciones desplazadas de 50 a 120 dimensiones con 10 × 5000, y CEC2014 con 100 dimensiones con 10 × 5000 y 25 × 2000 (Secciones 5.1 y 5.2).
2. *Matemáticas no desplazadas, según la ubicación del óptimo (RQ2).* La batería es mixta a peor en conjunto (574/726/770 ). Las derrotas están en el grupo centrado en el origen (87/443/590 ) y las victorias en el grupo fuera del origen (304/97/139 ). Las tasas de acierto exacto coinciden: 51.547 % para GWO frente a 34.431 % para ILSMGWO en el origen, y 3.790 % frente a 28.062 % fuera del origen. Un paso residual en el movimiento de GWO es consistente con esto. El contraste invariante, que cambia solo el término de distancia bajo un calendario lineal, está en empate o por delante en el grupo fuera del origen desde 200 × 250 hasta 1000 × 50 (25/8/21 en 200 × 250) y pierde en los perfiles cortos y en 5000 × 10 (0/0/54 ), así que el paso residual es parte de la explicación y no toda ella. Ningún brazo combina el movimiento de GWO con el calendario logarítmico, así que el calendario y el movimiento no están separados.
3. *Problemas de ingeniería.* En los 15 problemas en los que hubo alguna corrida factible en algún perfil, ILSMGWO lidera con 10 × 5000 (6/7/2 ) y queda detrás con 5000 × 10 (1/4/10 ). Los cinco problemas de prueba que nunca fueron factibles se deciden por rango de violación (28/10/12 en todos los perfiles), no quedan empatados. Las tasas de factibilidad son cercanas para los dos métodos en todos los perfiles.
4. *Ablación (RQ3).* Los componentes son complementarios entre perfiles de presupuesto. El movimiento invariante más el calendario logarítmico aporta la mayor parte de la ganancia sobre GWO en perfiles cortos e intermedios en funciones desplazadas (62/1/3 en 100 × 500) y pierde todas las pruebas desplazadas en 5000 × 10 (0/0/66 ). El bloque de memoria es perjudicial en perfiles cortos e intermedios en funciones desplazadas (0/26/40 en 100 × 500) y va por delante en 5000 × 10 (57/9/0 ). En 10 × 5000 y en alta dimensión los brazos se separan, y las derrotas de ILSMGWO siguen al bloque de memoria (desplazadas, D = 120: 1/10/0 para el movimiento invariante más el calendario logarítmico frente a 1/1/9 para el bloque de memoria). El cambio en el término de distancia bajo un calendario lineal y f = 0.5 no supera a GWO en conjunto.
5. *Dinámica (RQ4).* El valor de la memoria M_f sube a lo largo de la corrida en los perfiles de pocas épocas, y baja y vuelve a subir en los largos. Entre las tres variantes trazadas, la tasa de éxito tardía en 5000 × 10 se mantiene solo para el calendario logarítmico con memoria (0.174 ) y cae a cero con el calendario lineal (0.000 ) o sin adaptación (0.038 ). Solo la comparación con ILSM-noUpd mantiene fijo el calendario, y un M_f más alto no impide por sí mismo el estancamiento (ILSM-lin: 0.700 frente a 0.614 para ILSM-full). Parte del aumento de M_f puede ser deriva hacia arriba, originada en la media de Lehmer y en el truncamiento del muestreo de Cauchy, y no aprendizaje.

**Orientación práctica.** La orientación siguiente se deriva de las tablas, se sostiene solo bajo las condiciones indicadas y no es una recomendación para reemplazar a GWO.

- *Funciones desplazadas y CEC2014 con un presupuesto del orden de 50,000 evaluaciones.* Desde 100 × 500 en adelante ILSMGWO tiene más victorias que derrotas en cada dimensión de 10 a 120 en funciones desplazadas (52/5/9 en suma en 100 × 500). Con 10 × 5000, GWO tiene más victorias en funciones desplazadas desde D = 50 (1/2/8 en D = 50) y en CEC2014 con D = 100 (2/14/14 ), y allí el bloque de memoria es el costo: la variante sin memoria tiene 1/10/0 en funciones desplazadas con D = 120 y 1/26/3 en CEC2014 con D = 100. Con pocas épocas y una población grande, ILSMGWO no es una buena opción por defecto en alta D con estas baterías.
- *Funciones desplazadas con 100 a 500 épocas.* La variante sin memoria (ILSM-noMem) supera a la variante completa (el contraste de memoria es 0/26/40 en 100 × 500), y también supera a GWO en este rango (62/1/3 en 100 × 500). Esta orientación no se extiende a las matemáticas no desplazadas, donde el movimiento invariante más el calendario logarítmico pierde en conjunto (500/757/813 ), ni a horizontes largos, donde es mixta con 2000 épocas (23/25/18 ) y pierde con 5000 épocas.
- *Horizontes largos, con 2000 épocas o más, y poblaciones pequeñas.* Use el algoritmo completo, no la variante sin memoria. En 5000 × 10 el conteo de funciones desplazadas frente a GWO es 43/2/21 . En los 15 problemas de ingeniería con una corrida factible en este perfil GWO está por delante (1/4/10 ), así que no usaríamos ILSMGWO allí sin una verificación del problema en cuestión.
- *Óptimos centrados en el origen.* GWO (con reemplazo voraz) está por delante en el grupo del origen de la batería de matemáticas no desplazadas (87/443/590 ). Si se sabe o se sospecha que el óptimo se encuentra en el centro de la caja o cerca de él, ILSMGWO no es una buena opción por defecto.
- *Problemas de ingeniería con restricciones.* Las tasas de factibilidad son cercanas para los dos métodos en todos los perfiles (Sección 5.4), y la comparación de la función objetivo depende del perfil. La batería no es base para una recomendación general.

Ninguna de estas orientaciones aplica fuera del presupuesto, de las particiones épocas-población y de las baterías estudiadas, y ninguna cubre la comparación con métodos de la familia SHADE o con CMA-ES, que no ejecutamos.

**Límites.** El único comparador es GWO (con reemplazo voraz). ILSMGWO toma la memoria de SHADE, y si compite con la evolución diferencial de la familia SHADE está abierto. El presupuesto no es el 10^4 D de CEC. La batería desplazada no desplaza los límites, así que la invarianza se muestra solo analíticamente, y no se realizó ninguna prueba de rotación. El análisis de ingeniería usa una tolerancia de igualdad distinta de la de la búsqueda. Los contrastes de la ablación no están corregidos por multiplicidad entre contrastes, y el diseño se eligió después de haber visto los datos. Las explicaciones E1 a E5 de la Sección 7 son candidatas, no hallazgos. La Sección 4.7 ofrece la lista completa.

**Trabajo futuro, no ejecutado.** (i) Las baterías CEC2017 y CEC2022. (ii) Comparadores del estado del arte, a saber L-SHADE, jSO, NL-SHADE-RSP y CMA-ES, con presupuestos de CEC. (iii) Pruebas de rotación. (iv) Baterías desplazadas en las que los límites se mueven con el óptimo, para probar la invarianza de forma directa. (v) Sensibilidad al tamaño de la memoria H. (vi) Un control sin selección para la deriva hacia arriba de la memoria. (vii) Una variante que combine el movimiento de GWO con el calendario logarítmico, y una comparación dentro de cada función entre las versiones no desplazada y desplazada de las siete bases compartidas. (viii) Una réplica registrada de los hallazgos anteriores, con los perfiles y contrastes fijados de antemano.

### Disponibilidad de datos y código

. Los scripts de análisis, el registro de afirmaciones y las tablas generadas acompañan al artículo, y el archivo suplementario S1 enumera cada prueba pareada de cada contraste.
