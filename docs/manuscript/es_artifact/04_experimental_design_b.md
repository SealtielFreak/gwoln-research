### 4.2 Algoritmos y variantes de la ablación

La Sección 3 presenta ambos algoritmos por completo. GWO (con reemplazo voraz) no es el original, porque Mirjalili et al. (2014) reemplazan a cada lobo de forma incondicional. LCGWO también usa reemplazo voraz, de modo que la comparación aísla el movimiento, el calendario y la memoria, y no la regla de reemplazo. La ablación usa cinco variantes que se ejecutan por una misma ruta de código y que difieren en un solo ajuste cada una (Tabla 6).

**Tabla 6.** Variantes de ablación de LCGWO. f_A, f_C son las escalas de A y C; "randc" es el muestreo de Cauchy truncado de la Sección 3.3.

| Variante | f_A, f_C | Actualización de memoria | Calendario |
|---|---|---|---|
| LC-full | randc(M_f) | sí | logarítmico |
| LC-noUpd | randc(0.5) | nunca | logarítmico |
| LC-noMem | 0.5 fijo | ninguna | logarítmico |
| LC-lin | randc(M_f) | sí | lineal, 2 − 2t/T |
| LC-lin-noMem | 0.5 fijo | ninguna | lineal |

LC-full repite exactamente los pasos y los sorteos aleatorios de LCGWO, y da el mismo resultado de victoria-empate-derrota que LCGWO en la corrida principal en 4430 de 4430 pruebas. Llamamos a esta comparación `full_check`. Es una verificación de reproducibilidad y no un contraste.

La ablación tiene siete contrastes (Tabla 7), cada uno con el primer brazo frente al segundo brazo, con conteos desde el lado del primer brazo y 4430 pruebas. El identificador de la primera columna es el que se usa en el registro y en el apéndice.

**Tabla 7.** Los siete contrastes de la ablación. Las filas 1 a 3 aíslan la memoria, las filas 4 y 5 comparan calendarios, y las filas 6 y 7 comparan una variante con GWO.

| Identificador | Primer brazo vs segundo brazo | Qué compara |
|---|---|---|
| `memory_total` | LC-full vs LC-noMem | El bloque completo de memoria (muestreo de Cauchy más adaptación) frente a f = 0.5 fijo. |
| `adaptation` | LC-full vs LC-noUpd | Actualizaciones de memoria frente a muestreo de Cauchy alrededor de 0.5 fijo. |
| `cauchy` | LC-noUpd vs LC-noMem | Muestreo de Cauchy alrededor de 0.5, sin adaptación, frente a 0.5 fijo. |
| `schedule_mem` | LC-full vs LC-lin | Calendario logarítmico frente a lineal, con memoria. |
| `schedule_nomem` | LC-noMem vs LC-lin-noMem | Calendario logarítmico frente a lineal, sin memoria. |
| `schedule_only` | LC-noMem vs GWO | El movimiento invariante más el calendario logarítmico, frente a GWO. Cambia a la vez el término de distancia y el calendario, con f = 0.5 fijo y sin memoria. |
| `invariant` | LC-lin-noMem vs GWO | El cambio del término de distancia bajo el calendario lineal de GWO y f = 0.5. |

En `invariant`, los dos brazos comparten la inicialización, el calendario lineal, las distribuciones de A y C, el recorte, el reemplazo voraz y el flujo de números aleatorios (LC-lin-noMem no hace sorteos randc). La única diferencia es el término de distancia, A C |X_j − x| frente al A |C X_j − x| de GWO, de modo que C pasa del líder a la distancia. Este es el contraste más limpio del estudio. `schedule_only` cambia el término de distancia y el calendario juntos, por lo que siempre lo describimos como el movimiento invariante más el calendario logarítmico. Ningún brazo combina el movimiento propio de GWO con el calendario logarítmico, así que el calendario y el movimiento no pueden separarse en este diseño.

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

LCGWO y GWO provienen de la corrida principal, commit `2145c99` de cmenlab, y las cinco variantes de la ablación provienen de la corrida de ablación, commit `d69111f`, que tiene el mismo diseño, conjuntos, perfiles, semillas y semilla de desplazamiento. Ambas corridas usaron Python 3.13.15, cmenpy 2026b2, cmenlab 2026a0, opfunu-core 2026.0, enoppy-core 0.1.2.1 y NumPy 2.5.4.

### 4.4 Medidas

*Error y éxito.* Para los conjuntos shifted, CEC2014 y matemático, el error de una corrida es e = f(x_best) − f^\* con el f^\* declarado. Los valores a menos de 10^−8 de f^\* se fijan en f^\*, la convención CEC (Liang et al., 2013), antes de tomar cualquier estadístico, y una corrida tiene éxito cuando e ≤ 10^−8. La tasa de acierto exacto de un grupo (Sección 4.1.3) es la media, sobre sus celdas, del porcentaje de corridas que tienen éxito. En el grupo no verificado el f^\* declarado no está confirmado, por lo que el error y el éxito allí son relativos a un valor que el óptimo quizá no alcance, y la tasa de acierto exacto no se informa para ese grupo.

*Ingeniería.* No hay f^\* disponible (Tabla 5), por lo que las medidas son la proporción de las 30 corridas que terminan factibles, la violación de restricciones de la solución final (Sección 4.1.4) y la mediana del objetivo penalizado sobre las corridas factibles. Un problema sin ninguna corrida factible no tiene mediana objetivo.

*Tiempo de ejecución.* El tiempo medio en segundos por corrida, a partir de la corrida principal, es solo descriptivo y no se prueba (Sección 3.7). Las corridas usaron un Intel Core i5-12600KF, 16 CPUs lógicas, 31 GB de RAM; 16 trabajadores en paralelo (n_jobs=-1), de modo que los tiempos incluyen contención.

*Trazas.* Para LC-full, LC-noUpd y LC-lin, la corrida de ablación registra por época el valor del calendario a, la tasa de éxito (la proporción de lobos cuyo hijo mejoró), las medias de f_A y f_C muestreadas, y la media, la desviación estándar y el puntero de escritura de M_f (cada época hasta 100 épocas, y luego unas 100 épocas equiespaciadas). Resumimos cada corrida en cinco fases (0 a 20 %, hasta 80 a 100 %), promediadas sobre corridas y, cuando se indica, sobre conjuntos. Las trazas responden a RQ4 y son descriptivas.

*Curvas de convergencia.* La Figura 3 muestra la mediana, sobre las 30 corridas, del error del mejor hasta el momento frente a las evaluaciones, a partir de las trayectorias almacenadas. Sus cuatro paneles provienen de una lista fija en el script de la figura: Ackley01 desplazada y Rastrigin, y CEC2014 F1 y F10, todas con D = 30, en los perfiles 100 × 500 y 1000 × 50. La lista se fijó al escribir el script, antes de graficar cualquier curva de convergencia, pero después de conocer los conteos de victorias, empates y derrotas. Los paneles son ilustrativos y no representativos de los conjuntos.

El análisis es de presupuesto fijo: todas las pruebas usan el valor final de cada corrida. No analizamos las evaluaciones hasta alcanzar un objetivo, porque eso depende de un umbral que no fijamos.

### 4.5 Protocolo estadístico

Un *bloque* es un contraste, un conjunto, una dimensión y un perfil; ingeniería tiene un bloque por perfil. Cada prueba usa solo los dos brazos de su contraste. El protocolo sigue la práctica no paramétrica habitual (García et al., 2009; Derrac et al., 2011; Carrasco et al., 2020).

*Prueba por pares.* Para cada celda y perfil comparamos los 30 valores finales, emparejados por semilla, con una prueba de rangos con signo de Wilcoxon de dos colas (Wilcoxon, 1945) con α = 0.05 (valores por defecto de SciPy). Las diferencias nulas se descartan, y si todas las diferencias son nulas el par es un empate con p = 1.

*Multiplicidad.* El procedimiento de Holm (Holm, 1979) se aplica dentro de un bloque, a través de sus celdas. Los tamaños de familia son 11 para el conjunto desplazado, 30 para CEC2014, 32 a 36 para el conjunto matemático, y 20 para el conjunto de ingeniería. Los tres grupos de ubicación del óptimo del conjunto matemático son estratos de reporte y no familias separadas, por lo que las celdas no verificadas y los cinco problemas de ingeniería nunca factibles están dentro de la familia de Holm de su bloque. No hay corrección entre contrastes, conjuntos, dimensiones o perfiles, así que cada contraste de la ablación es su propia familia (Sección 4.7).

*Victoria, empate, derrota.* Desde el lado del primer brazo, una celda es un empate si el p ajustado por Holm es ≥ 0.05, y en otro caso una victoria o una derrota según el signo de la suma de rangos con signo. Los empates en los que ambos brazos alcanzan f^\* en las 30 corridas (*empates de techo*) se informan por separado de los empates no concluyentes. Una suma de victorias, empates y derrotas sobre dimensiones, perfiles o ambos es un resumen de pruebas por dimensión y no una prueba; lo indicamos aquí y en los títulos de tales sumas, y damos los conteos por dimensión donde una afirmación depende de la dimensión.

*Tamaño del efecto.* Para cada celda calculamos el A12 de Vargha-Delaney (Vargha & Delaney, 2000) como P(primero mejor) + ½P(empate) sobre todos los 30 × 30 pares de corridas, con los mismos valores que usa la prueba. Es no emparejado, por lo que no usa el emparejamiento por semilla, y los valores por encima de 0.5 favorecen al primer brazo. Informamos la media de A12 sobre las celdas de un conjunto o grupo, y el Apéndice B la imprime por contraste, conjunto, dimensión y perfil. Una media de A12 es solo descriptiva.

*Factibilidad primero.* Para los problemas de ingeniería, las 60 corridas de los dos brazos se ordenan conjuntamente según las reglas de factibilidad de Deb [[NEEDS-REF: Deb 2000 constraint handling]]: una corrida factible vence a una infactible, dos corridas factibles se comparan por objetivo, y dos infactibles se comparan por violación. Los empates reciben rangos promedio. La prueba de Wilcoxon se aplica luego a los rangos emparejados. Un problema en el que ningún brazo alcanza nunca un punto factible se decide, por tanto, por violación y no como empate. Esta es una regla de análisis y no una regla de selección: los algoritmos seleccionan solo por el objetivo penalizado (Sección 4.1.4).

*Cómo leer las tablas.* La negrita marca solo al ganador significativo según Holm de un contraste. El Apéndice A da cada prueba del contraste principal, y el archivo suplementario S1 cada prueba por pares de cada contraste, con A12 y el valor p ajustado.

### 4.6 Estado exploratorio y alcance

LCGWO se convirtió en el foco de este artículo después de que la corrida principal lo mostrara como el más fuerte de los algoritmos ejecutados. No se registró ninguna hipótesis sobre LCGWO ni ningún perfil confirmatorio para estos datos, y la ablación se añadió después. Por tanto, todo análisis de este artículo es exploratorio. Planteamos las cuatro preguntas de investigación de la Sección 1 y no hipótesis, no llamamos primario ni confirmatorio a ningún perfil, y los diez se informan por igual. Una variante anterior de los autores, con un calendario de tipo logarítmico estrechamente relacionado, un movimiento no invariante y C = a r_2, se evaluó en las mismas corridas, fue objeto de un preregistro anterior, y no se arrastra a este artículo. El comparador de este artículo es GWO con reemplazo voraz, y nada más se compara con LCGWO fuera de la ablación.

### 4.7 Amenazas a la validez

Esta es la única lista completa de limitaciones; otras secciones remiten a ella.

*Sin comparadores del estado del arte.* El único comparador es GWO. LCGWO toma prestada la memoria de SHADE (Sección 2.3), por lo que no se responde si un método de la familia GWO con una memoria de historial de éxitos compite con la DE de la familia SHADE. No se ejecutaron L-SHADE, jSO, NL-SHADE-RSP ni CMA-ES.

*Presupuesto.* El presupuesto es de 50,000 evaluaciones en cada dimensión, frente a 10^4 D en el protocolo CEC (10^6 en D = 100). Los resultados describen un presupuesto restringido, y en dimensiones altas la parte temprana de la búsqueda, y no pueden compararse con las tablas CEC2014 publicadas. Los perfiles con una población muy grande, como 10 × 5000, evolucionan solo 9 épocas. El calendario logarítmico depende de t y T, de modo que una diferencia entre perfiles es a la vez una diferencia en el reparto del presupuesto y en la forma de a(t).

*Conjunto desplazado.* Hay un vector de desplazamiento por función y dimensión, por lo que un resultado sobre una función es un resultado para una ubicación del óptimo. Los límites no se mueven, por lo que el origen, el centro de la caja y la media de una población inicial uniforme siguen coincidiendo, y el conjunto prueba la sensibilidad a la ubicación del óptimo, no la invariancia. Siete de sus once funciones base (Ackley01, Alpine01, ChungReynolds, Csendes, Griewank, Salomon, Zacharov) son funciones del grupo origen del conjunto matemático (Tabla 4).

*Rotación.* No hacemos ninguna prueba de rotación. El movimiento de LCGWO es invariante a la traslación bajo las condiciones de la Sección 3.4. Ambos movimientos son invariantes al escalado positivo por coordenada, y ninguno es invariante a la rotación. Los conjuntos matemático y desplazado no están rotados y pueden favorecer la búsqueda coordenada a coordenada; solo CEC2014 contiene funciones rotadas.

*Diseño exploratorio.* El estudio se diseñó después de la corrida principal (Sección 4.6). Los contrastes, la tolerancia de 10^−8 y la agrupación de las funciones matemáticas las fijamos nosotros, y cualquier patrón que reportemos necesita una réplica preregistrada antes de considerarse confirmado.

*Multiplicidad.* La corrección de Holm se aplica dentro de un bloque y no entre los siete contrastes, los diez perfiles, los conjuntos o las dimensiones. Cada contraste tiene 4430 pruebas, así que algunas celdas significativas se esperan por azar, y leemos patrones a través de perfiles y dimensiones, no celdas aisladas.

*Memoria.* No probamos ningún tamaño de memoria distinto de H = 6. La media de Lehmer y el truncamiento del sorteo de Cauchy empujan hacia arriba los factores muestreados incluso cuando no actúa ninguna selección (Sección 3.6), por lo que parte de cualquier aumento de M_f puede ser deriva y no aprendizaje, y no se ejecutó ningún control sin selección.

*Estadística.* Con 30 corridas, la potencia para detectar efectos pequeños es limitada. A12 es no emparejado y no tiene intervalo de confianza. Las funciones de un conjunto no son muestras independientes de una población de problemas, por lo que los conteos describen solo este conjunto, y los tamaños de familia difieren según el conjunto. Los contrastes que emparejan un brazo de la ablación con GWO de la corrida principal dependen de semillas y poblaciones iniciales compartidas (Sección 4.3).

*Conjunto matemático.* Las celdas no utilizables se dejan fuera (Sección 4.1.3). El grupo no verificado tiene un f^\* declarado que el propio óptimo de la biblioteca no reproduce, y los grupos de ubicación del óptimo son conjuntos de funciones distintas, por lo que las diferencias entre grupos están confundidas con la identidad de las funciones.

*Ingeniería.* La búsqueda y el análisis usan tolerancias de igualdad distintas (10^−4 y 10^−6), por lo que una corrida puede minimizar el objetivo penalizado y aun así considerarse infactible, y una corrida contada como factible puede llevar una penalización residual pequeña. No se ejecutó ningún análisis de sensibilidad a la tolerancia. La penalización es estática y la factibilidad entra solo en el análisis, por lo que los resultados describen los algoritmos bajo esta penalización y no su manejo de restricciones. Cinco de los 20 problemas nunca alcanzaron un punto factible (Sección 4.1.4), y los tres problemas no ejecutados (PDP, PFSP, TRP) no dieron ningún punto factible en ejecuciones previas. PGTDOP y el par SCPP se ejecutan con versiones reparadas. [[NEEDS-CHECK: whether the truncation of integer variables inside the library's evaluation writes back into the optimizer's own position array]]

*Implementación.* Un GWO voraz es una línea base más fuerte que el original, y nuestros resultados no describen al original. Los tiempos de ejecución dependen de la máquina.

### 4.8 Trabajo futuro no ejecutado

Nada de lo siguiente se informa. Primero, la comparación con métodos del estado del arte con presupuestos CEC escalados con D: L-SHADE (Tanabe & Fukunaga, 2014), jSO (Brest et al., 2017), NL-SHADE-RSP (Stanovov et al., 2021) y CMA-ES (Hansen & Ostermeier, 2001). Segundo, otras variantes de GWO como mGWO (Mittal et al., 2016), IGWO (Long et al., 2018) e I-GWO (Nadimi-Shahraki et al., 2021). Tercero, los conjuntos CEC2017 y CEC2022 (Awad et al., 2016; Kumar et al., 2021). Cuarto, versiones rotadas de las funciones matemáticas y desplazadas. Quinto, conjuntos desplazados con los límites también movidos. Sexto, otros tamaños de memoria H, un control sin selección para la deriva ascendente de la memoria, y una variante que combine el movimiento propio de GWO con el calendario logarítmico. Una réplica preregistrada de las Secciones 5 y 6 también sería necesaria para pasar cualquier hallazgo de exploratorio a confirmado.
