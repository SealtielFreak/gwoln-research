## 5. Resultados: LCGWO vs GWO

Esta sección compara LCGWO con GWO (con reemplazo voraz) con un presupuesto igual de 50000  evaluaciones, una suite y una dimensión a la vez, y responde RQ1 y RQ2. Las pruebas, la convención W/T/L y el tamaño del efecto se definen en la Sección 4.5, y los conteos se toman desde el lado de LCGWO. La comparación tiene 4430  pruebas: 66  problemas desplazados, 150  problemas de CEC2014, 207  celdas función–dimensión no desplazadas y 20  problemas de ingeniería, cada uno en diez perfiles. Los análisis son exploratorios (Sección 4.6), por lo que una celda aislada es evidencia débil. Las tablas no llevan negrita; el Apéndice A presenta los resultados por problema, con los ganadores significativos en negrita.

### 5.1 Funciones desplazadas

La suite desplazada se presenta primero porque elimina el óptimo del origen. Las Tablas 9 y 10 dan los conteos W/T/L por dimensión en los diez perfiles, separados por perfil únicamente por razones de ancho.

**Tabla 9.** Funciones desplazadas, LCGWO vs GWO: W/T/L por dimensión en los cinco perfiles con menos épocas (11 funciones por dimensión). La última fila es un resumen sobre dimensiones, no una prueba.

| D | 10 × 5000 | 25 × 2000 | 50 × 1000 | 100 × 500 | 200 × 250 |
|---|---|---|---|---|---|
| 10 | 10/1/0  | 10/1/0  | 11/0/0  | 11/0/0  | 11/0/0  |
| 20 | 4/7/0  | 10/1/0  | 10/1/0  | 11/0/0  | 11/0/0  |
| 30 | 1/8/2  | 10/0/1  | 9/1/1  | 8/3/0  | 9/2/0  |
| 50 | 1/2/8  | 6/4/1  | 8/2/1  | 8/1/2  | 8/1/2  |
| 80 | 2/1/8  | 0/6/5  | 6/3/2  | 7/1/3  | 7/1/3  |
| 120 | 1/1/9  | 0/2/9  | 0/6/5  | 7/0/4  | 7/1/3  |
| Todas las D (resumen) | 19/20/27  | 36/14/16  | 44/13/9  | 52/5/9  | 53/5/8  |

**Tabla 10.** Funciones desplazadas, LCGWO vs GWO: W/T/L por dimensión en los cinco perfiles con más épocas (11 funciones por dimensión). La última fila es un resumen sobre dimensiones, no una prueba.

| D | 250 × 200 | 500 × 100 | 1000 × 50 | 2000 × 25 | 5000 × 10 |
|---|---|---|---|---|---|
| 10 | 11/0/0  | 8/3/0  | 6/5/0  | 6/4/1  | 7/0/4  |
| 20 | 10/1/0  | 11/0/0  | 8/3/0  | 7/2/2  | 7/2/2  |
| 30 | 9/2/0  | 8/3/0  | 7/3/1  | 7/1/3  | 8/0/3  |
| 50 | 8/0/3  | 7/1/3  | 7/1/3  | 7/0/4  | 7/0/4  |
| 80 | 8/1/2  | 7/1/3  | 7/0/4  | 7/0/4  | 7/0/4  |
| 120 | 7/0/4  | 7/0/4  | 7/0/4  | 7/0/4  | 7/0/4  |
| Todas las D (resumen) | 53/4/9  | 48/8/10  | 42/12/12  | 41/7/18  | 43/2/21  |

LCGWO gana más funciones de las que pierde en la mayoría de las celdas dimensión–perfil, y en 10 y 20 dimensiones en todos los perfiles. Las pérdidas se concentran en alta dimensión con pocas épocas. En 10 × 5000 los conteos son 1/2/8  en D = 50, 2/1/8  en D = 80 y 1/1/9  en D = 120, y la suma sobre dimensiones es 19/20/27 . En 25 × 2000 aparece el mismo patrón en D = 80 y D = 120 (0/6/5  y 0/2/9 ), y en 50 × 1000 solo en D = 120. A partir de 100 × 500, LCGWO tiene más victorias que derrotas en cada dimensión. En el extremo de muchas épocas vuelve a perder cuatro funciones en cada uno de D = 50, 80 y 120 en 5000 × 10 (7/0/4 ); las Tablas A1–A60 muestran cuáles. Sobre todas las dimensiones y perfiles, el resumen es 431/90/139 , con una Â₁₂ media de 0.712 .

Los empates son raros en la suite desplazada: solo 1 de 90  celdas empatadas tiene ambos brazos en f^\* en todas las corridas, de modo que casi todos los empates desplazados son no concluyentes y no saturados.

### 5.2 CEC2014

Las Tablas 11 y 12 siguen la disposición de la Sección 5.1 para las 30 funciones de CEC2014 en cada una de cinco dimensiones.

**Tabla 11.** CEC2014, LCGWO vs GWO: W/T/L por dimensión en los cinco perfiles con menos épocas (30 funciones por dimensión). La última fila es un resumen sobre dimensiones, no una prueba.

| D | 10 × 5000 | 25 × 2000 | 50 × 1000 | 100 × 500 | 200 × 250 |
|---|---|---|---|---|---|
| 10 | 10/19/1  | 11/19/0  | 12/16/2  | 14/15/1  | 15/13/2  |
| 20 | 12/14/4  | 14/14/2  | 15/11/4  | 13/14/3  | 15/10/5  |
| 30 | 10/17/3  | 11/15/4  | 15/9/6  | 16/7/7  | 16/8/6  |
| 50 | 7/14/9  | 12/11/7  | 14/10/6  | 14/9/7  | 16/8/6  |
| 100 | 2/14/14  | 5/14/11  | 11/10/9  | 14/8/8  | 17/4/9  |
| Todas las D (resumen) | 41/78/31  | 53/73/24  | 67/56/27  | 71/53/26  | 79/43/28  |

**Tabla 12.** CEC2014, LCGWO vs GWO: W/T/L por dimensión en los cinco perfiles con más épocas (30 funciones por dimensión). La última fila es un resumen sobre dimensiones, no una prueba.

| D | 250 × 200 | 500 × 100 | 1000 × 50 | 2000 × 25 | 5000 × 10 |
|---|---|---|---|---|---|
| 10 | 13/14/3  | 11/15/4  | 9/17/4  | 11/13/6  | 8/14/8  |
| 20 | 14/12/4  | 16/9/5  | 15/10/5  | 15/10/5  | 14/7/9  |
| 30 | 16/9/5  | 16/9/5  | 15/9/6  | 14/11/5  | 14/8/8  |
| 50 | 16/8/6  | 15/9/6  | 16/7/7  | 16/8/6  | 15/8/7  |
| 100 | 18/4/8  | 18/4/8  | 17/4/9  | 17/5/8  | 16/5/9  |
| Todas las D (resumen) | 77/47/26  | 76/46/28  | 72/47/31  | 73/47/30  | 67/42/41  |

Como en la suite desplazada, LCGWO tiene más victorias que derrotas en la mayoría de las celdas, y las excepciones se dan en la dimensión más alta con pocas épocas: en D = 100 los conteos son 2/14/14  en 10 × 5000 y 5/14/11  en 25 × 2000, y en D = 50 con 10 × 5000 son 7/14/9 . En 5000 × 10 victorias y derrotas son iguales en D = 10 (8/14/8 ), y el margen se estrecha en D = 20 y D = 30 (14/7/9  y 14/8/8 ). La suma sobre todas las dimensiones y perfiles es 676/532/292  (Â₁₂ media 0.611 ). CEC2014 tiene muchos empates, y ninguno tiene ambos brazos en f^\* en todas las corridas (0 de 532 ), así que todos son no concluyentes. Los resultados por función están en las Tablas A61–A110.

### 5.3 Matemáticas no desplazadas, según la ubicación del óptimo

La suite matemática no desplazada se divide según la ubicación del óptimo (Sección 4.1.3): en el origen, fuera del origen con un óptimo verificado, o con un f^\* declarado que no pudo confirmarse. Las Tablas 13 a 15 dan cada grupo en cuatro perfiles. Sobre todas las dimensiones y perfiles, las sumas por grupo son 87/443/590  para el grupo del origen, 304/97/139  fuera del origen y 183/186/41  para óptimos no verificados, y 574/726/770  para la suite completa.

**Tabla 13.** Matemáticas no desplazadas, grupo centrado en el origen, LCGWO vs GWO: W/T/L por dimensión en cuatro perfiles. La última fila es un resumen sobre dimensiones, no una prueba.

| D | 10 × 5000 | 100 × 500 | 1000 × 50 | 5000 × 10 |
|---|---|---|---|---|
| 10 | 0/19/0  | 1/17/1  | 2/13/4  | 2/11/6  |
| 20 | 3/12/4  | 1/11/7  | 2/9/8  | 2/8/9  |
| 30 | 2/10/7  | 1/10/8  | 2/9/8  | 1/9/9  |
| 50 | 2/4/13  | 2/3/14  | 1/7/11  | 1/3/15  |
| 80 | 1/4/13  | 0/2/16  | 1/3/14  | 2/1/15  |
| 120 | 2/5/11  | 0/2/16  | 1/2/15  | 2/1/15  |
| Todas las D (resumen) | 10/54/48  | 5/45/62  | 9/43/60  | 10/33/69  |

**Tabla 14.** Matemáticas no desplazadas, grupo fuera del origen (óptimo verificado), LCGWO vs GWO: W/T/L por dimensión en cuatro perfiles. La última fila es un resumen sobre dimensiones, no una prueba.

| D | 10 × 5000 | 100 × 500 | 1000 × 50 | 5000 × 10 |
|---|---|---|---|---|
| 10 | 1/8/0  | 5/4/0  | 4/3/2  | 3/4/2  |
| 20 | 5/2/2  | 6/3/0  | 7/1/1  | 6/2/1  |
| 30 | 5/1/3  | 6/1/2  | 6/2/1  | 6/2/1  |
| 50 | 4/0/5  | 6/1/2  | 6/1/2  | 3/4/2  |
| 80 | 4/1/4  | 5/0/4  | 6/1/2  | 4/0/5  |
| 120 | 4/1/4  | 4/0/5  | 4/0/5  | 4/0/5  |
| Todas las D (resumen) | 23/13/18  | 32/9/13  | 33/8/13  | 26/12/16  |

**Tabla 15.** Matemáticas no desplazadas, grupo con un f^\* declarado no confirmado, LCGWO vs GWO: W/T/L por dimensión en cuatro perfiles. La última fila es un resumen sobre dimensiones, no una prueba.

| D | 10 × 5000 | 100 × 500 | 1000 × 50 | 5000 × 10 |
|---|---|---|---|---|
| 10 | 2/6/0  | 3/5/0  | 4/3/1  | 3/3/2  |
| 20 | 1/6/1  | 2/4/2  | 3/2/3  | 3/2/3  |
| 30 | 3/4/0  | 3/3/1  | 3/3/1  | 4/1/2  |
| 50 | 3/4/0  | 2/4/1  | 3/4/0  | 3/3/1  |
| 80 | 3/3/0  | 3/3/0  | 4/2/0  | 4/2/0  |
| 120 | 3/2/0  | 4/1/0  | 4/1/0  | 4/1/0  |
| Todas las D (resumen) | 15/25/1  | 17/20/4  | 21/15/5  | 21/12/8  |

Las pérdidas se concentran en el grupo del origen. En 100 × 500 y D = 50, el grupo del origen tiene 2/3/14 , el grupo fuera del origen 6/1/2  y el grupo no verificado 2/4/1 . LCGWO tiene más victorias que derrotas en la mayoría de las celdas fuera del origen y no verificadas, y menos en casi todas las celdas del origen. La Â₁₂ media es 0.284  para el grupo del origen y 0.674  fuera del origen (descriptiva).

Las tasas de acierto exacto, es decir, el porcentaje medio de corridas dentro de 10⁻⁸ de f^\* sobre las celdas de un grupo, muestran la misma división (Tabla 16). Sobre todas las dimensiones y perfiles, GWO alcanza el óptimo del origen en 51.547 %  de las corridas y LCGWO en 34.431 % , y fuera del origen el orden se invierte (GWO 3.790 % , LCGWO 28.062 % ). En 10 × 5000 los dos están cerca en el grupo del origen (10.943 %  y 11.478 % ), y la ventaja de GWO crece con el número de épocas.

**Tabla 16.** Tasa de acierto exacto (porcentaje medio de corridas dentro de 10⁻⁸ de f^\*) en las celdas de matemáticas no desplazadas con óptimo verificado, por grupo y perfil. El grupo no verificado no se incluye, porque su f^\* declarado no pudo confirmarse.

| Grupo | Algoritmo | 10 × 5000 | 100 × 500 | 1000 × 50 | 5000 × 10 | Todos los perfiles |
|---|---|---|---|---|---|---|
| Origen | GWO | 10.943  | 40.912  | 73.145  | 77.799  | 51.547  |
| Origen | LCGWO | 11.478  | 33.428  | 46.384  | 40.252  | 34.431  |
| Fuera del origen | GWO | 3.642  | 3.889  | 3.765  | 4.012  | 3.790  |
| Fuera del origen | LCGWO | 4.074  | 25.309  | 39.506  | 33.704  | 28.062  |

Muchos empates del origen están saturados: de los empates del origen sobre todos los perfiles, 228 de 443  tienen ambos brazos en f^\* en todas las corridas, frente a 18 de 97  fuera del origen y 0 de 186  para óptimos no verificados. Una diferencia en W/T/L entre el grupo del origen y los demás es, por tanto, en parte una diferencia en la frecuencia con que ambos algoritmos resuelven el problema.

*¿Depende el resultado de dónde se ubica el óptimo (RQ2)?* En funciones desplazadas, CEC2014 y los grupos matemáticos fuera del origen y no verificados, LCGWO gana más de lo que pierde, y en el grupo del origen pierde. La explicación por el paso residual de la ventaja de GWO en el origen se deriva en la Sección 3.4 y se discute en la Sección 7.3. El contraste invariante, que cambia únicamente el término de distancia bajo el calendario lineal de GWO y f = 0.5, es una primera comprobación de ella. Sumado sobre perfiles, pierde en el grupo fuera del origen (150/115/275 ), pero la suma oculta el perfil. Desde 200 × 250 hasta 1000 × 50 queda igualado o por delante (25/8/21  en 200 × 250, 25/10/19  en 500 × 100 y 23/8/23  en 1000 × 50), y sus pérdidas provienen de los perfiles cortos (0/21/33  en 10 × 5000) y de 5000 × 10 (0/0/54 ). El cambio del término de distancia explica, por tanto, parte del resultado fuera del origen en perfiles intermedios, y las victorias del algoritmo completo en los demás perfiles requieren componentes que este contraste no tiene. Ningún brazo combina el movimiento de GWO con el calendario logarítmico, así que el calendario y el movimiento no pueden separarse aquí. La Sección 6 examina los componentes.
