### 5.3 CEC2014

CEC2014 tiene 30 funciones en cinco dimensiones, 150 celdas. Las funciones están desplazadas, y la mayoría también rotadas. La Tabla 17 muestra el perfil confirmatorio.

**Tabla 17.** CEC2014 en 5000 × 10, LN vs GWO: W/T/L por dimensión (30 funciones).

| D | LN vs GWO |
|---|---|
| 10 | 0/26/4 |
| 20 | 0/29/1 |
| 30 | 1/26/3 |
| 50 | 1/25/4 |
| 100 | 0/23/7 |

En 5000 × 10, LN tiene dos victorias contra GWO en todo el conjunto: una en D = 30 y otra en D = 50. Pierde en 1 a 7 funciones por dimensión, la mayor cantidad en D = 100 (0/23/7).

En los perfiles exploratorios (Tabla 18), las victorias de LN son pocas. La mayor cantidad es 3 funciones, en D = 30 y 25 × 2000, y en D = 100 en 10 × 5000 y 25 × 2000. En D = 100 pierde en 7 a 12 funciones desde 100 × 500 en adelante (por ejemplo 1/17/12 en 200 × 250).

**Tabla 18.** CEC2014, LN vs GWO: W/T/L por dimensión en los diez perfiles.

| D | 10 × 5000 | 25 × 2000 | 50 × 1000 | 100 × 500 | 200 × 250 | 250 × 200 | 500 × 100 | 1000 × 50 | 2000 × 25 | 5000 × 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| 10 | 0/27/3 | 0/25/5 | 1/24/5 | 0/27/3 | 0/27/3 | 0/28/2 | 0/29/1 | 0/28/2 | 0/29/1 | 0/26/4 |
| 20 | 0/26/4 | 1/25/4 | 0/26/4 | 1/22/7 | 1/24/5 | 0/25/5 | 0/26/4 | 0/27/3 | 0/28/2 | 0/29/1 |
| 30 | 1/27/2 | 3/23/4 | 1/26/3 | 1/24/5 | 0/26/4 | 0/28/2 | 0/28/2 | 0/28/2 | 0/28/2 | 1/26/3 |
| 50 | 1/27/2 | 2/24/4 | 1/21/8 | 1/22/7 | 1/25/4 | 0/28/2 | 0/26/4 | 0/27/3 | 0/26/4 | 1/25/4 |
| 100 | 3/26/1 | 3/23/4 | 2/22/6 | 1/18/11 | 1/17/12 | 1/17/12 | 1/19/10 | 1/20/9 | 0/22/8 | 0/23/7 |

### 5.4 Problemas de ingeniería

El conjunto de ingeniería tiene 20 problemas, cada uno con una dimensión fija, por lo que hay un bloque por perfil y ninguna tabla por dimensión. Como se describe en la Sección 4.1.4, los 20 se dividen tras el barrido en 15 problemas resolubles y 5 que nunca fueron factibles para ninguno de los dos algoritmos en ningún perfil: BPSP_38D, HENDC1P_9D, HENDC2P_11D, PINBNSP_48D, SCPP_5D. Un problema resoluble tiene al menos una corrida factible en algún lugar, y aun así puede ser no factible para ambos algoritmos en un perfil dado. Los pares con una corrida no factible se comparan mediante la prueba exacta del signo sobre comparaciones lexicográficas por semilla (factible antes que no factible, luego objetivo, luego violación). Los cinco problemas nunca factibles se comparan solo por violación. La Sección 5.7 da la sensibilidad de estos resultados a la tolerancia para restricciones de igualdad.

*Los 15 problemas resolubles.* La Tabla 19 enumera cada problema en 5000 × 10 con la tasa de factibilidad de cada algoritmo y el resultado de LN vs GWO. La Tabla 20 da los W/T/L sobre los 15 y sobre los 5 para todos los perfiles.

**Tabla 19.** Problemas de ingeniería en 5000 × 10: tasa de factibilidad (%) de LN y GWO, y resultado de LN vs GWO (W, T o L, lado de LN). Las primeras 15 filas son problemas resolubles; las últimas 5 son nunca factibles (las tasas son 0 por definición, y los resultados allí comparan solo la violación).

| Problema, D | Factib. LN | Factib. GWO | LN vs GWO |
|---|---|---|---|
| CCSDP 3D | 100.0 | 100.0 | L |
| HPP 9D | 6.7 | 0.0 | T |
| MDCBDP 5D | 100.0 | 100.0 | L |
| MPBP 10D | 100.0 | 100.0 | T |
| ODIRSP 14D | 93.3 | 80.0 | T |
| OOAUP 7D | 20.0 | 46.7 | T |
| PGTDOP 9D | 100.0 | 100.0 | T |
| PS01P 2D | 100.0 | 100.0 | L |
| PS02P 7D | 100.0 | 100.0 | T |
| PSADP 3D | 0.0 | 0.0 | T |
| PVDP 4D | 100.0 | 100.0 | T |
| RNDP 6D | 6.7 | 0.0 | T |
| TBTDP 2D | 100.0 | 100.0 | L |
| WBDP 4D | 100.0 | 100.0 | L |
| WMSRP 7D | 100.0 | 100.0 | L |
| BPSP 38D | 0.0 | 0.0 | T |
| HENDC1P 9D | 0.0 | 0.0 | T |
| HENDC2P 11D | 0.0 | 0.0 | L |
| PINBNSP 48D | 0.0 | 0.0 | T |
| SCPP 5D | 0.0 | 0.0 | T |

**Tabla 20.** Ingeniería en los diez perfiles: W/T/L sobre los 15 problemas resolubles y sobre los 5 problemas nunca factibles, para LN vs GWO. Los problemas nunca factibles se comparan por violación.

| Perfil | 15 resolubles: LN vs GWO | 5 nunca factibles: LN vs GWO |
|---|---|---|
| 10 × 5000 | 0/9/6 | 0/3/2 |
| 25 × 2000 | 0/9/6 | 0/3/2 |
| 50 × 1000 | 0/10/5 | 0/3/2 |
| 100 × 500 | 0/10/5 | 0/3/2 |
| 200 × 250 | 0/7/8 | 0/2/3 |
| 250 × 200 | 0/9/6 | 0/3/2 |
| 500 × 100 | 0/10/5 | 0/3/2 |
| 1000 × 50 | 0/8/7 | 0/3/2 |
| 2000 × 25 | 0/9/6 | 0/4/1 |
| 5000 × 10 | 0/9/6 | 0/4/1 |

LN no tiene ninguna victoria contra GWO en ningún perfil, ni en los problemas resolubles ni en los nunca factibles (Tabla 20). En los problemas resolubles pierde en 5 a 8 problemas por perfil, y 0/9/6 en 5000 × 10. En el perfil confirmatorio, las seis derrotas son CCSDP, MDCBDP, PS01P, TBTDP, WBDP y WMSRP (los resultados de la Tabla 19), y los seis tienen una tasa de factibilidad de 100 para ambos algoritmos, por lo que en este perfil las derrotas son diferencias en el objetivo. En otros perfiles una derrota también puede venir de la factibilidad: ODIRSP en 50 × 1000 es una derrota con una tasa de factibilidad de 80.0% para LN frente a 86.7% para GWO. Son de magnitud pequeña: por ejemplo, el valor penalizado mediano de WBDP es 1.679 para LN y 1.672 para GWO, y para CCSDP 0.01276 y 0.01272. La Â_12 mediana de LN frente a GWO en los problemas resolubles es 0.24 en 5000 × 10 y 0.23 en 10 × 5000. En los problemas nunca factibles, LN pierde en 1 a 3 problemas por perfil. LN no tiene ninguna victoria en ellos en ningún perfil.

*Tasas de factibilidad.* La Tabla 21 da la tasa media de factibilidad sobre los 15 problemas resolubles, por algoritmo y perfil. Las tasas difieren por algunos puntos. En 5000 × 10, LN y GWO tienen la misma tasa (75.1% y 75.1%). La tasa de LN está por debajo de la de GWO en siete perfiles y por encima en dos (200 × 250 y 500 × 100). Las tasas son descriptivas y no probadas. En 5000 × 10, las diferencias LN-GWO de la Tabla 20 provienen, por tanto, de los valores objetivo en problemas que ambos algoritmos resuelven, y la tasa media de factibilidad no las explica. A nivel de problema, las tasas sí difieren en 5000 × 10: ODIRSP es 93.3% para LN y 80.0% para GWO, y OOAUP es 20.0% frente a 46.7%. HPP y RNDP son factibles solo para LN (6.7% para LN frente a 0.0% para GWO en HPP), y PSADP es no factible para ambos.

**Tabla 21.** Tasa media de factibilidad (%) sobre los 15 problemas resolubles, por algoritmo y perfil.

| Perfil | LN | GWO |
|---|---|---|
| 10 × 5000 | 74.2 | 76.4 |
| 25 × 2000 | 75.6 | 77.8 |
| 50 × 1000 | 76.9 | 78.7 |
| 100 × 500 | 74.7 | 78.2 |
| 200 × 250 | 78.7 | 77.3 |
| 250 × 200 | 77.3 | 78.2 |
| 500 × 100 | 80.9 | 78.2 |
| 1000 × 50 | 77.3 | 78.7 |
| 2000 × 25 | 77.3 | 79.6 |
| 5000 × 10 | 75.1 | 75.1 |

### 5.5 Panorama de LN contra GWO

La Figura 3 pone lado a lado los resultados de LN contra GWO de las Secciones 5.1 a 5.4, una dimensión y un perfil por celda.

*[Figura 3 — figures/fig_outcomes.png, en el repositorio y el PDF]*

**Figura 3.** Resultados de LN contra GWO. Las marcas horizontales dan el perfil como E × N (épocas × población); la columna confirmatoria 5000 × 10 está delineada. Un "=" rayado marca una celda en la que todos los problemas son empates, y un 0 impreso marca una celda en la que victorias y derrotas se equilibran. Los grupos no verificados, ruidosos y degenerados, y los cinco problemas de ingeniería nunca factibles, no se muestran. El azul marca el grupo origen en los perfiles con pocas épocas, en cada dimensión (+2 a +4 en D = 10, más en D ≥ 20). El azul también aparece en el grupo fuera del origen en D ≥ 80 con pocas épocas, en el conjunto desplazado en D = 120 y 25 × 2000 (+4), y en CEC2014 en D = 100 y 10 × 5000 (+2). El rojo cubre la mayoría de las celdas restantes y todo el panel de ingeniería.

En los diez perfiles, LN contra GWO tiene 214/792/114 en funciones de origen, 49/357/134 fuera del origen, 8/521/131 en funciones desplazadas, 31/1250/219 en CEC2014 y 0/90/60 en los problemas de ingeniería resolubles (la Tabla suplementaria S1 da cada perfil).

### 5.6 Convergencia

La Figura 4 muestra el error mejor medio sobre las 15 corridas en D = 30 y 5000 × 10, para cuatro celdas: Ackley01 sin desplazar y desplazada, Rastrigin desplazada y CEC2014 F10 (Schwefel desplazada). Son medias porque el barrido solo guarda medias por época (Sección 4.4). Las curvas, por tanto, no son medianas, y una media puede diferir de lo que ven las pruebas basadas en medianas.

*[Figura 4 — figures/fig_convergence.png, en el repositorio y el PDF]*

**Figura 4.** Curvas de convergencia. Son medias. Los resultados de Holm de LN vs GWO en las cuatro celdas son: Ackley01 sin desplazar T; Ackley01 desplazada T; Rastrigin desplazada L; CEC2014 F10 T. Una W significa que gana LN.

En Ackley01 sin desplazar, LN y GWO caen por debajo del umbral de éxito en las primeras pocas miles de evaluaciones (las curvas de medias llegan a alrededor de 1e-15, 1.776e-15 para LN, antes de que se aplique el piso de la Sección 4.4) y sus curvas coinciden: ambos tienen una tasa de éxito de 100.0% y 100.0%, y el par es un empate. En las otras tres celdas ningún algoritmo alcanza el umbral en ninguna corrida (tasa de éxito 0.0% para GWO en Ackley01 desplazada). La curva media de LN termina por debajo de la de GWO en Ackley01 desplazada y por encima en Rastrigin desplazada y en F10, mientras que las pruebas dan T para Ackley01 desplazada y F10, y L para Rastrigin. En F10, la curva media de GWO termina visiblemente por debajo de la de LN, y aun así el resultado de Holm es un empate; los errores finales medianos son 2922.0 para LN y 2235.0 para GWO. La familia de Holm de este bloque tiene 30 funciones, así que el umbral para una sola función es estricto, y 15 corridas tienen potencia limitada.

### 5.7 Clases de empates y sensibilidad a la tolerancia

*Clases de empates.* Un empate en LN vs GWO se clasifica como empate de techo cuando ambos algoritmos alcanzan f^\* en las 15 corridas (100% de éxito), como tipo piso cuando ambos tienen 0% de éxito y la Â_12 del par está a menos de 0.1 de 0.5, y como no resuelto en otro caso. Tipo piso es un indicador indirecto: dice que ambos algoritmos terminan lejos de f^\* en un nivel similar, y la regla de piso registrada de la réplica comparó los errores finales con el mejor valor de la población inicial y no clasificó ningún empate como piso, por lo que no resuelve la cuestión (Sección 5.8). La Tabla 22 da las clases en los dos perfiles extremos.

**Tabla 22.** Clases de empates de LN vs GWO (de techo / tipo piso / no resueltos de los empates) en 10 × 5000 y en 5000 × 10, por grupo.

| Grupo | 10 × 5000 | 5000 × 10 |
|---|---|---|
| Origen | 7 de techo / 14 tipo piso / 27 no resueltos de 48 empates | 68 de techo / 5 tipo piso / 29 no resueltos de 102 empates |
| Fuera del origen | 1 de techo / 11 tipo piso / 16 no resueltos de 28 empates | 2 de techo / 13 tipo piso / 31 no resueltos de 46 empates |
| Desplazada | 1 de techo / 34 tipo piso / 23 no resueltos de 58 empates | 0 de techo / 30 tipo piso / 30 no resueltos de 60 empates |
| CEC2014 | 0 de techo / 68 tipo piso / 65 no resueltos de 133 empates | 0 de techo / 50 tipo piso / 79 no resueltos de 129 empates |

En 5000 × 10, el grupo origen tiene 68 de los 102 empates como empates de techo, y el conjunto desplazado y CEC2014 no tienen ninguno (0 de techo / 30 tipo piso / 30 no resueltos de 60 empates). En el conjunto desplazado en 10 × 5000, 1 de techo / 34 tipo piso / 23 no resueltos de 58 empates. Sobre los cuatro grupos, todos los perfiles y todas las dimensiones, los empates de techo son 460 de 2920 empates. El conteo que incluye los grupos no verificados, ruidosos y degenerados es 495 de 3362 empates.

*Tolerancia para restricciones de igualdad.* El análisis considera factible una corrida con una violación de a lo sumo 1e-6, mientras que la tolerancia de búsqueda para las igualdades es 1e-4 (Sección 4.6). Recalcular la factibilidad con 1e-4 cambia 0 de 200 resultados de ingeniería de LN contra GWO. LN contra GWO en todos los perfiles queda entonces en 0/121/79, idéntico al análisis principal. El conjunto nunca factible de los dos algoritmos con esta tolerancia es BPSP_38D, HENDC1P_9D, HENDC2P_11D, PINBNSP_48D, porque SCPP se vuelve resoluble. La división de la Sección 4.1.4 depende, por tanto, de la tolerancia. Lo reportamos como amenaza a la validez (Sección 6.6), junto con el cambio de la prueba de Wilcoxon a la prueba del signo para los pares con una corrida no factible (Sección 4.5).

### 5.8 Réplica preregistrada (v3, Parte A)

La Parte A del registro de la Sección 4.7 repite la comparación pareada sobre las 8 funciones en seis dimensiones, lo que da 48 celdas por versión, en tres versiones: sin desplazar; desplazada con vectores de desplazamiento y semillas nuevos; y sin desplazar con la caja trasladada 0.3 de su ancho (límites desplazados). Se ejecuta en 10 × 5000 (primario), 100 × 500 y 5000 × 10 con 30 corridas por celda, donde el barrido tenía 15. Las familias de Holm tienen 8 funciones por lado, frente a 11 a 38 en el barrido, por lo que los conteos W/T/L de esta sección no se comparan con los de las Secciones 5.1 a 5.4. El contraste registrado es Δ, la Â_12 de LN contra GWO en la versión sin desplazar menos el mismo valor en la otra versión, por celda. La Tabla 23 da las pruebas registradas.

**Tabla 23.** Pruebas registradas de la Parte A (LN vs GWO). P1 y S1 son pruebas unilaterales del signo de Δ > 0 (sin desplazar menos desplazada) sobre 48 celdas, descartando los ceros, y S1 tiene corrección de Holm sobre sus dos perfiles. S2 es una prueba bilateral del signo de Δ' (sin desplazar menos límites desplazados).

| Prueba | Perfil | Resultado |
|---|---|---|
| P1 (primaria) | 10 × 5000 | Δ > 0 en 48 de 48 celdas, mediana de Δ 0.448, valor p unilateral = 3.55e-15 |
| S1 | 100 × 500 | Δ > 0 en 41 de 48 celdas, valor p ajustado por Holm = 6.24e-07 |
| S1 | 5000 × 10 | Δ > 0 en 27 de 48 celdas, p = 0.235 |
| S2 (límites desplazados) | 10 × 5000 | Δ′ > 0 en 44 de 48 celdas, 2 negativas y 2 nulas, mediana de Δ′ 0.145, valor p bilateral = 3.08e-11 |

*P1.* La prueba primaria rechaza H0 (Tabla 23). La ventaja de LN sobre GWO es mayor en la versión sin desplazar que en la desplazada en cada una de las 48 celdas, por lo que la caída al desplazar se confirma con vectores de desplazamiento nuevos, semillas nuevas y 30 corridas.

*S1.* En 100 × 500 la prueba rechaza tras la corrección de Holm (Tabla 23). S1 no rechaza en 5000 × 10 (descriptivamente, no hay ganancia en ese perfil: 3/40/5, mediana Â_12 0.5, así que no hay nada que perder al desplazar).

*S2.* El registro declaraba: "Δ' > 0, es decir, la ganancia desaparece: la ganancia sigue al centro de la caja y a la media de la población inicial." S2 rechaza con Δ' > 0; la lectura registrada para esta dirección es que la ganancia sigue al centro de la caja y a la media de la población inicial. (Post hoc: la ganancia se reduce, no desaparece — 36/9/3 frente a 39/9/0, mediana Â_12 0.75 frente a 0.92 — un caso que las lecturas registradas, "persiste" o "desaparece", no anticiparon.) La Tabla 24 da las cifras. Como interpretación, no elegimos entre las dos explicaciones.

*Verificación exploratoria de distancia (post hoc, no registrada).* La distancia media por coordenada del óptimo al centro de la caja, como fracción del ancho, es 0.318 para la versión de límites desplazados y 0.199 para la versión desplazada. El óptimo trasladado está más lejos del centro pero conserva la mayor parte de la ganancia, por lo que la distancia al centro por sí sola no puede explicar la caída al desplazar. Esto es consistente con el término de origen de coordenadas de la ecuación (11) (Sección 3), que no está probado porque no se ejecutó ninguna ablación.

El script de análisis está congelado mediante una cadena de hashes de tres versiones (la original, una con los pares de mGWO eliminados según la Enmienda 2, y una con una corrección de formato solo de visualización), registrada en `analyze_v3.sha256` y documentada en las notas posteriores a los datos. Ninguna prueba ni regla cambió entre ellas.

**Tabla 24.** LN vs GWO en la Parte A, por versión y perfil: W/T/L sumados sobre las seis dimensiones (Holm sobre las 8 funciones), mediana de Â_12 sobre las 48 celdas, número de celdas cuyo intervalo de confianza bootstrap del 95% de Â_12 excluye 0.5, y clases de empates (de techo / piso / no resueltos). La Tabla suplementaria S2 da los conteos por dimensión.

| Versión | Perfil | W/T/L | Mediana Â_12 | IC excluye 0.5 | Empates: de techo / piso / no resueltos |
|---|---|---|---|---|---|
| Sin desplazar | 10 × 5000 | 39/9/0 | 0.92 | 41 de 48 | 1 de techo / 0 piso / 8 no resueltos de 9 empates |
| Sin desplazar | 100 × 500 | 21/22/5 | 0.62 | 28 de 48 | 11 de techo / 0 piso / 11 no resueltos de 22 empates |
| Sin desplazar | 5000 × 10 | 3/40/5 | 0.5 | 11 de 48 | 22 de techo / 0 piso / 18 no resueltos de 40 empates |
| Desplazada | 10 × 5000 | 4/34/10 | 0.44 | 14 de 48 | 0 de techo / 0 piso / 34 no resueltos de 34 empates |
| Desplazada | 100 × 500 | 1/18/29 | 0.27 | 37 de 48 | 0 de techo / 0 piso / 18 no resueltos de 18 empates |
| Desplazada | 5000 × 10 | 0/44/4 | 0.46 | 7 de 48 | 0 de techo / 0 piso / 44 no resueltos de 44 empates |
| Límites desplazados | 10 × 5000 | 36/9/3 | 0.75 | 37 de 48 | 1 de techo / 0 piso / 8 no resueltos de 9 empates |
| Límites desplazados | 100 × 500 | 23/20/5 | 0.62 | 29 de 48 | 12 de techo / 0 piso / 8 no resueltos de 20 empates |
| Límites desplazados | 5000 × 10 | 3/40/5 | 0.5 | 12 de 48 | 17 de techo / 0 piso / 23 no resueltos de 40 empates |

*Empates.* En 5000 × 10, la versión sin desplazar tiene 22 de techo / 0 piso / 18 no resueltos de 40 empates, y la versión de límites desplazados 17 de techo / 0 piso / 23 no resueltos de 40 empates, mientras que la versión desplazada tiene 0 de techo / 0 piso / 44 no resueltos de 44 empates. La regla registrada de piso no clasificó ningún empate como piso. No es informativa por construcción bajo reemplazo voraz: solo puede activarse si al menos la mitad de las corridas nunca mejoran, y todas las corridas terminan estrictamente por debajo de su mejor valor inicial. No prueba la preocupación por el piso, que sigue abierta (Sección 5.7).

El signo del resultado de un análisis registrado sigue la mediana de la diferencia pareada, y cuando esa mediana es 0 y la prueba es significativa, sigue a Â_12. Esta regla no estaba especificada en el registro. En las 196 celdas LN–GWO significativas, la mediana de la diferencia pareada nunca es 0, por lo que la regla de respaldo a Â_12 nunca se usa en las tablas de este artículo.

### 5.9 Resultados de las hipótesis

La Tabla 25 indica qué recibe cada hipótesis de la Tabla 1 de la evidencia anterior.

**Tabla 25.** Resultados de las hipótesis de la Tabla 1 y de la expectativa de diseño.

| Hipótesis | Resultado | Base |
|---|---|---|
| Expectativa de diseño: GWO_LN reduce el error final de GWO | No respaldada en el perfil confirmatorio: ninguna victoria significativa en ningún conjunto para ningún D, salvo dos celdas de CEC2014, y ninguna victoria tras la corrección de Holm global (0/373/24 de 397) | Tablas 10 a 18, introducción de la Sección 5 |
| H1: LN cambia el error final respecto de GWO | Respaldada: en 5000 × 10 casi todas las diferencias significativas van en contra de GWO_LN; a lo largo de los perfiles exploratorios van en ambos sentidos; la parte de temporización y explotación tardía no está probada | Tablas 10 a 18, S1 |
| H2: las ganancias de LN persisten cuando el óptimo se desplaza | No respaldada (exploratoria en el barrido; confirmada en 10 × 5000 y 100 × 500 por la réplica preregistrada, P1 y S1). S1 no rechaza en 5000 × 10 (descriptivamente, no hay ganancia en ese perfil: 3/40/5, mediana Â_12 0.5). En el barrido, grupo origen 59/48/5 frente a conjunto desplazado 1/58/7 en 10 × 5000. S2 rechaza con Δ' > 0; la lectura registrada para esta dirección es que la ganancia sigue al centro de la caja y a la media de la población inicial. (Post hoc: la ganancia se reduce, no desaparece — 36/9/3 frente a 39/9/0, mediana Â_12 0.75 frente a 0.92 — un caso que las lecturas registradas, "persiste" o "desaparece", no anticiparon.) Como interpretación, el control no identifica la causa | Tablas 8, 9, 11, 23 y 24, Figura 3 |
| H3: la dirección y el tamaño dependen del perfil y de D | Consistente con los datos (descriptiva; sin prueba perfil × algoritmo; exploratoria) | Tablas 11, 13, 15 y 18, Figura 3 |
| H4: en los problemas de ingeniería LN difiere de GWO | Respaldada, en contra de LN: ninguna victoria en ningún perfil y varias derrotas. En 5000 × 10 las diferencias están en el objetivo y la factibilidad media es igual | Tablas 19 a 21, Sección 5.7 |
