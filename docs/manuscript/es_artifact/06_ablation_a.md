## 6. Ablación y dinámica de la memoria

Esta sección responde RQ3 (qué aporta cada componente) y RQ4 (cómo se comporta la memoria durante una ejecución). La ablación usa el presupuesto, las semillas, los perfiles, las suites y las estadísticas de la Sección 5. Cada contraste es su propia familia de Holm, por lo que la advertencia exploratoria aplica con más fuerza, y las afirmaciones se atan a un perfil nombrado o a una tabla por dimensión.

### 6.1 Diseño de la ablación

LCGWO tiene tres componentes que GWO (con reemplazo voraz) no tiene: un término de distancia invariante a traslaciones, un calendario logarítmico y una memoria de historial de éxitos con muestreo de Cauchy. La ablación elimina o reemplaza uno a la vez (la Tabla 6 define las variantes y la Tabla 7 los siete contrastes, contados desde el lado del primer brazo). Los tres contrastes de memoria forman una cadena, por lo que sus conteos no son aditivos, y las pruebas pareadas comparten brazos, de modo que los contrastes no son independientes. La comparación de LC-full con GWO en la corrida de ablación es una comprobación de reproducibilidad y no un contraste: coincide con el resultado de la Sección 5 en 4430 de 4430  celdas.

### 6.2 Resultados por contraste

Las Tablas 18, 19 y 21 a 25 dan cada contraste como W/T/L por suite y perfil, sumado sobre dimensiones, y las Tablas 20 y 26 dan la suite desplazada por dimensión cuando una afirmación depende de ello. La Figura 5 ofrece una vista general de las ocho comparaciones agrupadas sobre dimensiones y perfiles; la agrupación oculta la dependencia del perfil, que es lo más importante, así que las afirmaciones descansan en las tablas.

*[Figura 5 — figures/fig_ablation.png, en el repositorio y el PDF]*

*Figura 5.* Proporción de pruebas en las que el primer brazo nombrado es significativamente mejor (W, derecha, azul) o significativamente peor (L, izquierda, naranja), para el contraste principal y los siete contrastes de ablación, por suite, agrupadas sobre dimensiones y perfiles.

*El movimiento invariante más el calendario logarítmico (schedule_only).* En perfiles cortos e intermedios este brazo lleva la mayor parte de la ganancia de LCGWO sobre GWO en la suite desplazada: desde 25 × 2000 hasta 200 × 250 sus conteos van de 46/17/3  a 63/0/3 . Lo mismo ocurre en CEC2014 (80/62/8  en 100 × 500). En perfiles de muchas épocas se desmorona: en 5000 × 10 el conteo desplazado es 0/0/66 , con cada función desplazada perdida en cada dimensión, y el conteo de CEC2014 es 3/17/130 . En 2000 × 25 ya es mixto (23/25/18 ). En matemáticas no desplazadas pierde en conjunto (500/757/813 ), impulsado por el grupo del origen (46/463/611  frente a 262/113/165  fuera del origen).

**Tabla 18.** schedule_only (LC-noMem vs GWO): W/T/L por suite y perfil, sumado sobre dimensiones (resumen, no una prueba).

| Perfil | Desplazadas | CEC2014 | Matemáticas no desplazadas | Ingeniería |
|---|---|---|---|---|
| 10 × 5000 | 26/40/0  | 28/116/6  | 15/130/62  | 8/11/1  |
| 25 × 2000 | 46/17/3  | 55/86/9  | 57/81/69  | 8/9/3  |
| 50 × 1000 | 62/1/3  | 78/62/10  | 65/74/68  | 10/6/4  |
| 100 × 500 | 62/1/3  | 80/62/8  | 63/79/65  | 9/6/5  |
| 200 × 250 | 63/0/3  | 86/54/10  | 63/78/66  | 8/7/5  |
| 250 × 200 | 62/2/2  | 85/54/11  | 64/80/63  | 8/6/6  |
| 500 × 100 | 61/2/3  | 72/65/13  | 58/81/68  | 8/5/7  |
| 1000 × 50 | 51/10/5  | 61/68/21  | 56/72/79  | 6/5/9  |
| 2000 × 25 | 23/25/18  | 29/75/46  | 45/50/112  | 4/3/13  |
| 5000 × 10 | 0/0/66  | 3/17/130  | 14/32/161  | 0/2/18  |
| Todos los perfiles (resumen) | 456/98/106  | 577/659/264  | 500/757/813  | 69/60/71  |

*El bloque de memoria (memory_total).* La memoria es perjudicial en perfiles cortos e intermedios en la suite desplazada, y sostiene el resultado en perfiles de muchas épocas. En funciones desplazadas el conteo es 1/19/46  en 50 × 1000 y 0/26/40  en 100 × 500, con derrotas que superan a las victorias en cada dimensión en 50 × 1000 (Tabla 20). En 5000 × 10 el cuadro se invierte (57/9/0 ), con victorias en cada dimensión. CEC2014 sigue el mismo patrón (17/97/36  en 10 × 5000 y 111/32/7  en 5000 × 10), y también las matemáticas no desplazadas en 5000 × 10 (157/48/2 ).

**Tabla 19.** memory_total (LC-full vs LC-noMem): W/T/L por suite y perfil, sumado sobre dimensiones (resumen, no una prueba).

| Perfil | Desplazadas | CEC2014 | Matemáticas no desplazadas | Ingeniería |
|---|---|---|---|---|
| 10 × 5000 | 5/20/41  | 17/97/36  | 51/119/37  | 1/17/2  |
| 25 × 2000 | 2/26/38  | 16/103/31  | 50/122/35  | 0/15/5  |
| 50 × 1000 | 1/19/46  | 17/96/37  | 33/121/53  | 0/15/5  |
| 100 × 500 | 0/26/40  | 21/86/43  | 25/118/64  | 0/17/3  |
| 200 × 250 | 1/36/29  | 24/85/41  | 27/121/59  | 1/15/4  |
| 250 × 200 | 2/38/26  | 20/93/37  | 27/128/52  | 1/15/4  |
| 500 × 100 | 9/36/21  | 36/86/28  | 31/142/34  | 0/17/3  |
| 1000 × 50 | 24/25/17  | 41/84/25  | 71/107/29  | 2/16/2  |
| 2000 × 25 | 37/17/12  | 70/66/14  | 106/84/17  | 6/12/2  |
| 5000 × 10 | 57/9/0  | 111/32/7  | 157/48/2  | 11/9/0  |
| Todos los perfiles (resumen) | 138/252/270  | 373/828/299  | 578/1110/382  | 22/148/30  |

Los dos contrastes se separan en 10 × 5000 en alta dimensión. En funciones desplazadas con D = 120, el movimiento invariante más el calendario logarítmico tiene 1/10/0  mientras que el bloque de memoria tiene 1/1/9 , y en CEC2014 con D = 100 los dos son 1/26/3  y 3/14/13 . Con nueve épocas los brazos sí se separan, y las pérdidas de LCGWO en alta dimensión en este perfil siguen al bloque de memoria.

**Tabla 20.** Funciones desplazadas, por dimensión: schedule_only (LC-noMem vs GWO) y memory_total (LC-full vs LC-noMem) en tres perfiles (11 funciones por dimensión). La última fila es un resumen sobre dimensiones, no una prueba.

| D | 10 × 5000: schedule_only | 10 × 5000: memory_total | 50 × 1000: schedule_only | 50 × 1000: memory_total | 5000 × 10: schedule_only | 5000 × 10: memory_total |
|---|---|---|---|---|---|---|
| 10 | 10/1/0  | 0/10/1  | 11/0/0  | 0/7/4  | 0/0/11  | 9/2/0  |
| 20 | 9/2/0  | 0/6/5  | 11/0/0  | 0/8/3  | 0/0/11  | 10/1/0  |
| 30 | 4/7/0  | 1/2/8  | 10/1/0  | 1/2/8  | 0/0/11  | 8/3/0  |
| 50 | 1/10/0  | 1/1/9  | 10/0/1  | 0/1/10  | 0/0/11  | 10/1/0  |
| 80 | 1/10/0  | 2/0/9  | 10/0/1  | 0/0/11  | 0/0/11  | 10/1/0  |
| 120 | 1/10/0  | 1/1/9  | 10/0/1  | 0/1/10  | 0/0/11  | 10/1/0  |
| Todas las D (resumen) | 26/40/0  | 5/20/41  | 62/1/3  | 1/19/46  | 0/0/66  | 57/9/0  |

*Complementariedad entre perfiles de presupuesto.* Los dos contrastes anteriores son el hallazgo principal de la ablación. El movimiento invariante más el calendario logarítmico es fuerte donde la corrida es corta en épocas y se desmorona donde es larga, y el bloque de memoria perjudica en perfiles cortos e intermedios y decide el resultado en los largos. LCGWO combina ambos, de modo que cede parte de la ventaja del primer componente a cambio de la del segundo. En funciones desplazadas en 100 × 500, su conteo principal es 52/5/9  frente a 62/1/3  del movimiento invariante más el calendario logarítmico, y en CEC2014 71/53/26  frente a 80/62/8 . A cambio, mantiene el rendimiento en 5000 × 10 (43/2/21  en funciones desplazadas y 67/42/41  en CEC2014). Estos son conteos, y los mecanismos no se prueban aquí (Sección 7).

*Muestreo de Cauchy y adaptación (cauchy, adaptation).* El bloque de memoria tiene dos partes, y los dos contrastes tiran en direcciones distintas. La adaptación es positiva en conjunto (371/260/29  en funciones desplazadas, 425/1022/53  en CEC2014). El muestreo de Cauchy alrededor de 0.5 sin adaptación perjudica con menos de 2000 épocas en funciones desplazadas (4/18/44  en 10 × 5000) y en CEC2014, y ayuda en 5000 × 10 en todas las suites (desplazadas 46/18/2 , CEC2014 89/53/8 ). Las excepciones son las matemáticas no desplazadas en 10 × 5000, donde ya ayuda (54/114/39 ), y las funciones desplazadas en 2000 × 25, donde la ganancia es modesta (33/11/22 ). La adaptación recupera parte del daño que el muestreo de Cauchy causa en perfiles cortos e intermedios. En funciones desplazadas en 25 × 2000 el conteo de cauchy es 2/17/47  y el de adaptación 36/24/6 , pero el contraste de memoria sigue siendo 2/26/38 , así que la reparación es parcial. En 10 × 5000 el conteo de adaptación es 4/62/0 , casi todo empates, y no aparece ninguna reparación. Estas lecturas usan la cadena de contrastes y son exploratorias.

**Tabla 21.** adaptation (LC-full vs LC-noUpd): W/T/L por suite y perfil, sumado sobre dimensiones (resumen, no una prueba).

| Perfil | Desplazadas | CEC2014 | Matemáticas no desplazadas | Ingeniería |
|---|---|---|---|---|
| 10 × 5000 | 4/62/0  | 2/147/1  | 28/179/0  | 0/19/1  |
| 25 × 2000 | 36/24/6  | 20/127/3  | 47/145/15  | 2/14/4  |
| 50 × 1000 | 39/21/6  | 21/118/11  | 63/121/23  | 1/17/2  |
| 100 × 500 | 36/25/5  | 31/105/14  | 64/121/22  | 2/16/2  |
| 200 × 250 | 38/26/2  | 36/108/6  | 67/127/13  | 1/18/1  |
| 250 × 200 | 35/29/2  | 35/109/6  | 66/129/12  | 1/18/1  |
| 500 × 100 | 36/27/3  | 44/102/4  | 74/118/15  | 4/14/2  |
| 1000 × 50 | 39/24/3  | 62/83/5  | 71/125/11  | 3/15/2  |
| 2000 × 25 | 44/20/2  | 73/74/3  | 82/117/8  | 6/13/1  |
| 5000 × 10 | 64/2/0  | 101/49/0  | 118/84/5  | 10/10/0  |
| Todos los perfiles (resumen) | 371/260/29  | 425/1022/53  | 680/1266/124  | 30/154/16  |

**Tabla 22.** cauchy (LC-noUpd vs LC-noMem): W/T/L por suite y perfil, sumado sobre dimensiones (resumen, no una prueba).

| Perfil | Desplazadas | CEC2014 | Matemáticas no desplazadas | Ingeniería |
|---|---|---|---|---|
| 10 × 5000 | 4/18/44  | 13/93/44  | 54/114/39  | 2/17/1  |
| 25 × 2000 | 2/17/47  | 12/96/42  | 48/103/56  | 5/12/3  |
| 50 × 1000 | 1/21/44  | 18/92/40  | 41/91/75  | 1/14/5  |
| 100 × 500 | 1/23/42  | 15/90/45  | 32/98/77  | 1/14/5  |
| 200 × 250 | 2/20/44  | 19/79/52  | 31/93/83  | 1/12/7  |
| 250 × 200 | 2/23/41  | 9/97/44  | 28/98/81  | 1/15/4  |
| 500 × 100 | 1/19/46  | 14/90/46  | 24/112/71  | 0/17/3  |
| 1000 × 50 | 3/35/28  | 14/103/33  | 29/138/40  | 0/18/2  |
| 2000 × 25 | 33/11/22  | 50/81/19  | 100/87/20  | 1/17/2  |
| 5000 × 10 | 46/18/2  | 89/53/8  | 148/56/3  | 4/15/1  |
| Todos los perfiles (resumen) | 95/205/360  | 253/874/373  | 535/990/545  | 16/151/33  |

*Logarítmico frente a lineal (schedule_mem, schedule_nomem).* El calendario logarítmico gana en funciones desplazadas, CEC2014 y matemáticas no desplazadas, con pocas pérdidas, con memoria (276/372/12  en funciones desplazadas) y sin ella (447/207/6 ). En problemas de ingeniería empata con memoria (13/177/10 ) y va por delante sin ella (44/148/8 ). Con memoria la ventaja se reduce a medida que crecen las épocas (desplazadas 42/24/0  en 10 × 5000, 10/56/0  en 5000 × 10), y sin memoria se mantiene grande hasta 2000 × 25 y cae en 5000 × 10 (5/61/0 ). La forma del calendario logarítmico depende de T (Sección 3.5), así que este contraste mezcla el efecto del exponente con el del horizonte.

**Tabla 23.** schedule_mem (LC-full vs LC-lin): W/T/L por suite y perfil, sumado sobre dimensiones (resumen, no una prueba).

| Perfil | Desplazadas | CEC2014 | Matemáticas no desplazadas | Ingeniería |
|---|---|---|---|---|
| 10 × 5000 | 42/24/0  | 52/98/0  | 97/108/2  | 0/18/2  |
| 25 × 2000 | 46/14/6  | 40/109/1  | 98/98/11  | 4/12/4  |
| 50 × 1000 | 42/19/5  | 38/106/6  | 87/110/10  | 3/17/0  |
| 100 × 500 | 34/31/1  | 31/117/2  | 68/130/9  | 1/19/0  |
| 200 × 250 | 25/41/0  | 29/120/1  | 54/145/8  | 0/19/1  |
| 250 × 200 | 28/38/0  | 32/117/1  | 54/149/4  | 2/17/1  |
| 500 × 100 | 21/45/0  | 27/123/0  | 30/177/0  | 0/19/1  |
| 1000 × 50 | 11/55/0  | 29/120/1  | 23/184/0  | 0/19/1  |
| 2000 × 25 | 17/49/0  | 27/123/0  | 24/183/0  | 2/18/0  |
| 5000 × 10 | 10/56/0  | 23/127/0  | 13/194/0  | 1/19/0  |
| Todos los perfiles (resumen) | 276/372/12  | 328/1160/12  | 548/1478/44  | 13/177/10  |

**Tabla 24.** schedule_nomem (LC-noMem vs LC-lin-noMem): W/T/L por suite y perfil, sumado sobre dimensiones (resumen, no una prueba).

| Perfil | Desplazadas | CEC2014 | Matemáticas no desplazadas | Ingeniería |
|---|---|---|---|---|
| 10 × 5000 | 55/11/0  | 68/81/1  | 108/94/5  | 3/15/2  |
| 25 × 2000 | 52/14/0  | 74/76/0  | 118/79/10  | 4/14/2  |
| 50 × 1000 | 52/12/2  | 66/82/2  | 124/72/11  | 5/15/0  |
| 100 × 500 | 51/13/2  | 72/76/2  | 117/81/9  | 5/15/0  |
| 200 × 250 | 44/21/1  | 79/69/2  | 113/85/9  | 7/13/0  |
| 250 × 200 | 45/20/1  | 69/77/4  | 116/81/10  | 6/14/0  |
| 500 × 100 | 47/19/0  | 68/81/1  | 113/85/9  | 6/13/1  |
| 1000 × 50 | 46/20/0  | 76/74/0  | 114/85/8  | 5/13/2  |
| 2000 × 25 | 50/16/0  | 74/76/0  | 109/89/9  | 3/16/1  |
| 5000 × 10 | 5/61/0  | 10/140/0  | 8/188/11  | 0/20/0  |
| Todos los perfiles (resumen) | 447/207/6  | 656/832/12  | 1040/939/91  | 44/148/8  |

*El cambio del término de distancia bajo el calendario lineal de GWO (invariant).* Este contraste pierde frente a GWO en conjunto: 231/139/290  en funciones desplazadas, 234/810/456  en CEC2014, 367/616/1087  en matemáticas no desplazadas y 57/64/79  en problemas de ingeniería. En funciones desplazadas depende de la dimensión y del perfil (Tabla 26). Gana en perfiles intermedios y dimensiones bajas (11/0/0  con D = 20 y en 50 × 1000); con D = 50 gana solo en 100 × 500 y 1000 × 50 (4/5/2  y 3/6/2 ), y con 80 y 120 dimensiones no tiene ninguna victoria en 100 × 500 (0/0/11  en ambos casos). Pierde en 5000 × 10 en todas las dimensiones (0/0/66  en suma). En matemáticas no desplazadas pierde fuera del origen (150/115/275 , con el patrón por perfil de la Sección 5.3), pierde con más fuerza en el origen (70/285/765 ) y va por delante en funciones no verificadas (147/216/47 ).

**Tabla 25.** invariant (LC-lin-noMem vs GWO): W/T/L por suite y perfil, sumado sobre dimensiones (resumen, no una prueba).

| Perfil | Desplazadas | CEC2014 | Matemáticas no desplazadas | Ingeniería |
|---|---|---|---|---|
| 10 × 5000 | 7/21/38  | 10/100/40  | 9/92/106  | 8/8/4  |
| 25 × 2000 | 22/11/33  | 24/86/40  | 14/83/110  | 7/8/5  |
| 50 × 1000 | 29/11/26  | 27/95/28  | 32/69/106  | 7/9/4  |
| 100 × 500 | 35/7/24  | 28/96/26  | 41/70/96  | 7/8/5  |
| 200 × 250 | 39/13/14  | 36/91/23  | 52/59/96  | 8/6/6  |
| 250 × 200 | 34/17/15  | 39/81/30  | 55/58/94  | 8/6/6  |
| 500 × 100 | 34/16/16  | 34/90/26  | 51/64/92  | 5/8/7  |
| 1000 × 50 | 23/25/18  | 22/88/40  | 51/50/106  | 4/5/11  |
| 2000 × 25 | 8/18/40  | 11/69/70  | 40/48/119  | 3/4/13  |
| 5000 × 10 | 0/0/66  | 3/14/133  | 22/23/162  | 0/2/18  |
| Todos los perfiles (resumen) | 231/139/290  | 234/810/456  | 367/616/1087  | 57/64/79  |

**Tabla 26.** invariant, funciones desplazadas: W/T/L por dimensión en cinco perfiles (11 funciones por dimensión). La última fila es un resumen sobre dimensiones, no una prueba.

| D | 10 × 5000 | 50 × 1000 | 100 × 500 | 1000 × 50 | 5000 × 10 |
|---|---|---|---|---|---|
| 10 | 7/4/0  | 11/0/0  | 11/0/0  | 7/4/0  | 0/0/11  |
| 20 | 0/11/0  | 11/0/0  | 10/1/0  | 6/5/0  | 0/0/11  |
| 30 | 0/2/9  | 7/4/0  | 10/1/0  | 7/4/0  | 0/0/11  |
| 50 | 0/3/8  | 0/7/4  | 4/5/2  | 3/6/2  | 0/0/11  |
| 80 | 0/0/11  | 0/0/11  | 0/0/11  | 0/6/5  | 0/0/11  |
| 120 | 0/1/10  | 0/0/11  | 0/0/11  | 0/0/11  | 0/0/11  |
| Todas las D (resumen) | 7/21/38  | 29/11/26  | 35/7/24  | 23/25/18  | 0/0/66  |

Una explicación candidata de las pérdidas tardías, no probada, es que el paso invariante es exactamente cero cuando un lobo coincide con un líder, de modo que una población pequeña puede dejar de moverse tarde en la ejecución. La caída de la tasa de éxito tardía a cero bajo el calendario lineal (Sección 6.3) es consistente con ello, pero esa traza pertenece a LC-lin, que tiene memoria, y no a LC-lin-noMem, así que la evidencia es indirecta. El contraste muestra que el cambio del término de distancia bajo un calendario lineal no produce por sí solo la ganancia sobre GWO, y con el patrón por perfil de sus pérdidas fuera del origen es consistente con que el calendario y la memoria carguen parte de las victorias fuera del origen de la Sección 5.3. Ningún brazo combina el movimiento de GWO con el calendario logarítmico, así que el calendario y el movimiento no pueden separarse en este diseño.
