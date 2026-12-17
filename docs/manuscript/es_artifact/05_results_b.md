### 5.4 Problemas de ingeniería

La suite de ingeniería tiene 20  problemas distintos, cada uno con su propia dimensión (Sección 4.1.4). En la regla de ranking de estas pruebas, la factibilidad va primero (Sección 4.5); es una regla de análisis, y la búsqueda minimiza la función objetivo penalizada de la biblioteca.

Cinco  de los 20 problemas probados, BPSP, HENDC1P, HENDC2P, PINBNSP y SCPP, no tuvieron ninguna corrida factible para ninguno de los dos algoritmos en ningún perfil . Estos no son empates: cuando ningún brazo es factible, los dos se ordenan por violación de restricciones y los rangos pareados se prueban, de modo que un problema nunca factible puede ser una victoria o una derrota. Los otros 15 problemas tuvieron una corrida factible en algún perfil, aunque en un perfil individual algunos de ellos tampoco tienen una (HPP en 10 × 5000 ). La Tabla 17 separa, por tanto, los conteos en los 15 problemas con una corrida factible y los 5 problemas nunca factibles. PDP, PFSP y TRP no se ejecutaron, porque corridas anteriores no encontraron ningún punto factible en ellos, y el duplicado RobotGripperProblem se excluye de todas las pruebas .

**Tabla 17.** Problemas de ingeniería, LCGWO vs GWO: W/T/L por perfil sobre los 20 problemas, sobre los 15 problemas con una corrida factible en algún perfil (factibilidad primero en el ranking) y sobre los 5 problemas nunca factibles (decididos por el rango de violación), y la tasa media de factibilidad sobre los 20 problemas. Las sumas W/T/L son resúmenes, no pruebas; las tasas de factibilidad son descriptivas.

| Perfil | Los 20 problemas | 15 problemas con corrida factible | 5 problemas nunca factibles | Factibilidad media, LCGWO (%) | Factibilidad media, GWO (%) |
|---|---|---|---|---|---|
| 10 × 5000 | 9/7/4  | 6/7/2  | 3/0/2  | 57.2  | 57.5  |
| 25 × 2000 | 7/10/3  | 5/8/2  | 2/2/1  | 59.3  | 59.0  |
| 50 × 1000 | 7/8/5  | 5/6/4  | 2/2/1  | 60.3  | 58.2  |
| 100 × 500 | 8/8/4  | 5/7/3  | 3/1/1  | 59.8  | 59.3  |
| 200 × 250 | 8/7/5  | 5/6/4  | 3/1/1  | 60.3  | 59.7  |
| 250 × 200 | 8/6/6  | 5/5/5  | 3/1/1  | 60.0  | 59.3  |
| 500 × 100 | 7/6/7  | 4/5/6  | 3/1/1  | 59.5  | 59.3  |
| 1000 × 50 | 7/5/8  | 4/4/7  | 3/1/1  | 59.3  | 59.2  |
| 2000 × 25 | 6/5/9  | 2/5/8  | 4/0/1  | 57.5  | 58.2  |
| 5000 × 10 | 3/5/12  | 1/4/10  | 2/1/2  | 56.3  | 57.0  |
| Todos los perfiles (resumen) | 70/67/63  | 42/57/51  | 28/10/12  |  |  |

El resultado depende del perfil, y un promedio sobre perfiles no tiene sentido sin él. En los 15 problemas con corrida factible, LCGWO lidera en 10 × 5000 (6/7/2 ) y 25 × 2000 (5/8/2 ), los dos están igualados en 250 × 200 (5/5/5 ), y en 5000 × 10 LCGWO queda detrás (1/4/10 ). En los cinco problemas nunca factibles los conteos son 3/0/2  en 10 × 5000 y 2/1/2  en 5000 × 10, y 28/10/12  sobre todos los perfiles; indican cuál brazo termina con menor violación, no cuál encuentra una buena solución factible. Sobre los 20 problemas y todos los perfiles, la suma es 70/67/63  (Â₁₂ media 0.541 ). Las tasas medias de factibilidad son cercanas en cada perfil (57.2  % frente a 57.5  % en 10 × 5000, y 56.3  % frente a 57.0  % en 5000 × 10) y no separan a los brazos. Con 20 pruebas por perfil, cada conteo corresponde a un solo problema.

### 5.5 Convergencia y el mapa de calor general

La Figura 3 muestra el error mediano frente a las evaluaciones para cuatro problemas con D = 30, en dos perfiles. Los paneles provienen de una lista fija (Sección 4.4); son ilustrativos y no muestrean, y las tablas sostienen las afirmaciones.

*[Figura 3 — figures/fig_convergence_ilsm.png, en el repositorio y el PDF]*

*Figura 3.* Mediana sobre 30 corridas del error f − f^\* frente a las evaluaciones (escala logarítmica) para LCGWO (continua) y GWO (discontinua) en Ackley01 desplazada, Rastrigin desplazada, CEC2014 F1 y CEC2014 F10, todas con D = 30. Fila superior: 100 × 500. Fila inferior: 1000 × 50. Los cuatro paneles son ilustrativos, no representativos.

En 100 × 500, LCGWO desciende antes que GWO en los tres paneles distintos de CEC2014 F10 y termina más bajo en CEC2014 F1; en Ackley01 y Rastrigin desplazadas, GWO cierra la mayor parte de la brecha en el último quinto del presupuesto, y en F10 GWO termina por debajo de LCGWO. En 1000 × 50, LCGWO desciende claramente por delante en los cuatro problemas. En Ackley01 desplazada, Rastrigin desplazada y F10, su curva se aplana y la mediana de GWO queda por debajo cerca del final, mientras que en F1 LCGWO se mantiene por debajo durante todo el recorrido. La meseta es consistente con una pérdida de progreso tarde en la ejecución con poblaciones pequeñas (Sección 6.3), pero la figura no prueba esa lectura.

La Figura 4 resume las tablas W/T/L de las Secciones 5.1 a 5.4, con cada celda coloreada por (W − L)/(W + T + L).

*[Figura 4 — figures/fig_wtl_heatmap.png, en el repositorio y el PDF]*

*Figura 4.* Resumen del contraste principal: W/T/L por dimensión (filas) y perfil (columnas) para las cuatro suites. El color es (W − L)/(W + T + L): azul donde LCGWO es mejor, naranja donde GWO es mejor. Ingeniería tiene una sola fila, ya que cada problema tiene su propia dimensión.

En el panel desplazado, el azul es más intenso en dimensiones bajas y perfiles intermedios, y las celdas naranjas se sitúan en dimensiones altas y con pocas épocas. El panel de CEC2014 es mayormente azul claro, con celdas naranjas en la fila de 100 dimensiones en los perfiles más cortos. El panel de matemáticas no desplazadas es azul claro en dimensiones bajas y pasa a naranja a partir de 50 dimensiones. El panel de ingeniería tiene columnas azules en perfiles de pocas épocas y naranjas en el extremo de muchas épocas. Ningún perfil único favorece a LCGWO en todas las suites.

### 5.6 Tiempo de ejecución

Los tiempos medios por corrida en segundos son descriptivos y no se prueban. Los dos algoritmos toman tiempos similares en la mayoría de los perfiles, y LCGWO es más lenta en el extremo de muchas épocas de la malla. La Sección 3.7 da valores representativos y el costo por época, y las medias para cada suite y perfil están en el registro de afirmaciones que acompaña al artículo. No perfilamos el código, así que la causa de la diferencia no está establecida.

### 5.7 Dónde encontrar los resultados completos

El Apéndice A presenta los resultados por problema del contraste principal, una tabla por suite, dimensión y perfil: Tablas A1–A60 para la suite desplazada, A61–A110 para CEC2014, A111–A170 para la suite matemática no desplazada y A171–A180 para ingeniería. Las tablas de las tres primeras suites listan el mejor, la mediana, la media y la desviación estándar del error, el valor p ajustado por Holm y el resultado, con el ganador significativo en negrita. Las tablas de ingeniería listan la tasa de factibilidad, la violación de restricciones y el objetivo factible mediano de cada brazo, el valor p ajustado y el resultado. El archivo suplementario S1 lista cada prueba pareada de cada contraste, con Â₁₂. La Sección 6 aborda la contribución de cada componente.
