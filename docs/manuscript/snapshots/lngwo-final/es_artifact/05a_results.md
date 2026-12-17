## 5. Resultados

Esta sección reporta las victorias, empates y derrotas (W/T/L) de GWO_LN frente a GWO, una dimensión a la vez. Una celda cuenta los problemas de un grupo en una dimensión y un perfil en los que el algoritmo mencionado primero es significativamente mejor (W), no es distinguible (T) o es significativamente peor (L), tras la corrección de Holm de la Sección 4.5. El par es LN vs GWO. Un empate es un resultado de prueba. Con 15 corridas también cubre diferencias que la prueba no puede resolver, y en el grupo origen muchos empates son casos en los que ambos algoritmos alcanzan f^\* en todas las corridas (Sección 5.7). Un conteo dado sin dimensión es un *resumen*: una suma sobre dimensiones que suma celdas de dimensiones distintas. Un resumen no es una prueba, y ninguna afirmación descansa solo en uno. Las familias de Holm tienen entre 11 y 38 problemas, según la suite y la dimensión, y las celdas ruidosas, no verificadas y degeneradas están dentro de ellas (Sección 4.5). El barrido ejecutó 4550 pruebas LN frente a GWO, de las cuales 99 son pruebas exactas de signos sobre pares de ingeniería con al menos una corrida inviable, y cada configuración tiene 15 corridas y 50000 evaluaciones.

Cada subsección abre con el perfil confirmatorio 5000 × 10, que se designó antes de este barrido pero se eligió con datos previos (Sección 4.6), y luego resume los nueve perfiles exploratorios. La corrección de Holm no se aplica entre perfiles, así que las celdas exploratorias aisladas son evidencia débil. Las tablas aquí dan conteos sin negritas. El Apéndice A da las tablas descriptivas con los ganadores en negrita, y los Datos suplementarios D1 cada prueba por pares. La Tabla S1 (Tablas suplementarias) contiene los resúmenes sobre dimensiones de cada perfil, y la Tabla S2 los conteos por dimensión de la replicación de la Sección 5.8.

*El conteo confirmatorio.* A 5000 × 10, GWO_LN no tiene victorias significativas frente a GWO en ninguna suite y en ninguna dimensión, salvo dos celdas de CEC2014 (una en D = 30 y una en D = 50; CEC2014 2/129/19). Una sola corrección de Holm sobre las 397 pruebas LN frente a GWO de los cinco grupos de evidencia en este perfil da 0/373/24 de 397: origen 0/105/7, fuera del origen 0/50/4, desplazada 0/64/2, CEC2014 0/142/8 y problemas de ingeniería resolubles 0/12/3. Este es el conteo confirmatorio: ninguna victoria y 24 derrotas, y las dos victorias de CEC2014 no sobreviven a él. Con el procedimiento de Benjamini–Hochberg sobre las mismas pruebas el conteo es 7/323/67 de 397. Los signos sin corregir de las diferencias pareadas son 92 a favor de LN / 232 a favor de GWO / 73 con diferencia cero. Al sumar los grupos que no sostienen afirmaciones se obtiene 0/434/21 de 455 (Holm) y 7/369/79 de 455 (BH). Las sumas de los resultados de Holm por dimensión (Tabla S1) son 2 victorias y 49 derrotas para los cinco grupos de evidencia. El conteo confirmatorio es el de Holm global.

Hay 11 funciones desplazadas, 8 de las cuales aparecen también sin desplazar en la suite matemática. La Sección 5.1 va primero porque la cuestión del origen es lo primero que debe resolverse (Sección 4.5).

### 5.1 Funciones desplazadas

*La comparación pre-declarada.* La cuestión del origen fue pre-declarada como una comparación del grupo origen de la suite matemática con la suite desplazada, a la misma dimensión y perfil, sin una prueba de interacción (Sección 4.5). La Tabla 8 la da para LN frente a GWO en el perfil con menos épocas y en el perfil confirmatorio. Los dos lados tienen familias de Holm distintas (19 y 11 problemas por dimensión), y el lado del origen contiene funciones que la suite desplazada no tiene.

**Tabla 8.** Grupo origen frente a la suite desplazada, LN vs GWO: W/T/L por dimensión a 10 × 5000 y a 5000 × 10 (confirmatorio). El grupo origen tiene 19 funciones por dimensión (18 en D = 80 y 120) y la suite desplazada 11. La última fila es un resumen.

| D | Origen 10 × 5000 | Desplazada 10 × 5000 | Origen 5000 × 10 | Desplazada 5000 × 10 |
|---|---|---|---|---|
| 10 | 3/15/1 | 0/6/5 | 0/18/1 | 0/9/2 |
| 20 | 9/9/1 | 0/9/2 | 0/19/0 | 0/10/1 |
| 30 | 10/8/1 | 0/11/0 | 0/18/1 | 0/10/1 |
| 50 | 12/5/2 | 0/11/0 | 0/17/2 | 0/11/0 |
| 80 | 13/5/0 | 1/10/0 | 0/15/3 | 0/10/1 |
| 120 | 12/6/0 | 0/11/0 | 0/15/3 | 0/10/1 |
| Todas las D (resumen) | 59/48/5 | 1/58/7 | 0/102/10 | 0/60/6 |

A 10 × 5000, LN supera a GWO en las funciones del origen en todas las dimensiones (59/48/5) y en las desplazadas en una dimensión (1/58/7). Por dimensión, el grupo origen tiene de 9 a 13 victorias para D ≥ 20, por ejemplo 12/5/2 en D = 50, frente a 0/11/0 en la suite desplazada. A 5000 × 10 ninguno de los dos lados tiene victorias: origen 0/102/10, desplazada 0/60/6. La diferencia entre ambos lados a 10 × 5000 es un resultado exploratorio del barrido. La replicación pre-registrada la pone a prueba (Sección 5.8).

*El conjunto emparejado (post hoc).* Ocho funciones existen tanto en la suite matemática como en la suite desplazada: Ackley01, Alpine01, ChungReynolds, Csendes, DixonPrice, Griewank, Salomon y Zacharov, que dan 48 celdas función-dimensión por versión. Este análisis se agregó después de la primera revisión de los datos y es post hoc. Siete de las ocho están en el grupo origen; DixonPrice está en el grupo fuera del origen, así que el lado sin desplazar no está puramente centrado en el origen. Sphere, Rastrigin y Rosenbrock solo existen desplazadas y no forman parte del emparejamiento. Los resultados son los resultados de Holm de los bloques completos de la suite, sin una segunda corrección, así que los bloques sin desplazar (34 a 38 funciones) y los bloques desplazados (11) tienen familias distintas (Sección 4.5). La Tabla 9 muestra la comparación emparejada por dimensión.

**Tabla 9.** Funciones emparejadas (post hoc), LN vs GWO: W/T/L por dimensión sobre las 8 funciones presentes tanto sin desplazar (U) como desplazadas (S), en los cuatro perfiles con menos épocas y en 5000 × 10 (confirmatorio). La última fila es un resumen.

| D | 10 × 5000 U | 10 × 5000 S | 25 × 2000 U | 25 × 2000 S | 50 × 1000 U | 50 × 1000 S | 100 × 500 U | 100 × 500 S | 5000 × 10 U | 5000 × 10 S |
|---|---|---|---|---|---|---|---|---|---|---|
| 10 | 2/6/0 | 0/4/4 | 2/6/0 | 0/2/6 | 1/7/0 | 0/4/4 | 0/7/1 | 0/5/3 | 0/8/0 | 0/7/1 |
| 20 | 6/2/0 | 0/6/2 | 4/4/0 | 0/4/4 | 2/6/0 | 0/5/3 | 1/7/0 | 0/3/5 | 0/8/0 | 0/8/0 |
| 30 | 7/1/0 | 0/8/0 | 6/2/0 | 0/7/1 | 3/4/1 | 0/6/2 | 1/6/1 | 0/5/3 | 0/8/0 | 0/8/0 |
| 50 | 7/1/0 | 0/8/0 | 7/1/0 | 0/7/1 | 5/2/1 | 0/5/3 | 3/4/1 | 0/4/4 | 0/8/0 | 0/8/0 |
| 80 | 7/1/0 | 1/7/0 | 7/1/0 | 0/8/0 | 7/0/1 | 0/7/1 | 4/3/1 | 0/6/2 | 0/7/1 | 0/8/0 |
| 120 | 7/1/0 | 0/8/0 | 7/1/0 | 5/3/0 | 7/0/1 | 1/6/1 | 5/2/1 | 0/6/2 | 0/6/2 | 0/8/0 |
| Todas las D (resumen) | 36/12/0 | 1/41/6 | 33/15/0 | 5/31/12 | 25/19/4 | 1/33/14 | 14/29/5 | 0/29/19 | 0/45/3 | 0/47/1 |

A 10 × 5000 el resumen emparejado es 36/12/0 sin desplazar y 1/41/6 desplazadas. La misma caída aparece en los tres perfiles siguientes: 25 × 2000 pasa de 33/15/0 a 5/31/12, 50 × 1000 de 25/19/4 a 1/33/14 y 100 × 500 de 14/29/5 a 0/29/19. A partir de 200 × 250 la versión sin desplazar tiene pocas victorias (8/35/5 a 200 × 250), y a 5000 × 10 ninguna versión tiene victorias (0/45/3 sin desplazar y 0/47/1 desplazada). Por dimensión (Tabla 9), las versiones desplazadas no tienen victorias en estos cuatro perfiles salvo D = 80 a 10 × 5000 (1), D = 120 a 25 × 2000 (5/3/0) y D = 120 a 50 × 1000 (1/6/1), mientras que las versiones sin desplazar tienen victorias en casi todas las dimensiones (por ejemplo 7/1/0 en D = 50 y 25 × 2000). La excepción mayor es D = 120 a 25 × 2000, desplazada frente a 7/1/0 sin desplazar. Por tanto, las ganancias en gran medida, pero no del todo, no se trasladan a las versiones desplazadas.

*La suite desplazada.* Las 11 funciones desplazadas dan 66 celdas. La Tabla 10 muestra LN frente a GWO en el perfil confirmatorio.

**Tabla 10.** Suite desplazada en el perfil confirmatorio 5000 × 10, LN vs GWO: W/T/L por dimensión (11 funciones cada una).

| D | LN vs GWO |
|---|---|
| 10 | 0/9/2 |
| 20 | 0/10/1 |
| 30 | 0/10/1 |
| 50 | 0/11/0 |
| 80 | 0/10/1 |
| 120 | 0/10/1 |

A 5000 × 10 LN no tiene victorias en ninguna dimensión y pierde en 1 a 2 funciones en cada dimensión, excepto D = 50, donde no pierde ninguna. La mediana de Â_12 de LN frente a GWO en las funciones desplazadas en este perfil está entre 0.35 y 0.55 en las seis dimensiones (ids del registro (ledger) `a12:LN-GWO:shifted:<D>:5000x10`, por ejemplo 0.44 en D = 50).

La Tabla 11 muestra LN frente a GWO en cada perfil. LN no tiene victorias en ninguna dimensión en los siete perfiles desde 100 × 500 hasta 5000 × 10. Las victorias ocurren solo en tres perfiles: una función en D = 80 a 10 × 5000, una en D = 80 y cinco en D = 120 a 25 × 2000, y una en D = 120 a 50 × 1000. En D = 10, LN pierde en al menos 2 funciones en todos los perfiles, y en 7 de 11 a 25 × 2000.

**Tabla 11.** Suite desplazada, LN vs GWO: W/T/L por dimensión en los diez perfiles. La última columna es el perfil confirmatorio.

| D | 10 × 5000 | 25 × 2000 | 50 × 1000 | 100 × 500 | 200 × 250 | 250 × 200 | 500 × 100 | 1000 × 50 | 2000 × 25 | 5000 × 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| 10 | 0/6/5 | 0/4/7 | 0/6/5 | 0/6/5 | 0/7/4 | 0/5/6 | 0/8/3 | 0/7/4 | 0/9/2 | 0/9/2 |
| 20 | 0/9/2 | 0/6/5 | 0/7/4 | 0/5/6 | 0/9/2 | 0/10/1 | 0/10/1 | 0/10/1 | 0/10/1 | 0/10/1 |
| 30 | 0/11/0 | 0/9/2 | 0/9/2 | 0/7/4 | 0/10/1 | 0/10/1 | 0/10/1 | 0/10/1 | 0/11/0 | 0/10/1 |
| 50 | 0/11/0 | 0/9/2 | 0/7/4 | 0/6/5 | 0/8/3 | 0/9/2 | 0/10/1 | 0/10/1 | 0/11/0 | 0/11/0 |
| 80 | 1/10/0 | 1/9/1 | 0/9/2 | 0/8/3 | 0/10/1 | 0/8/3 | 0/9/2 | 0/10/1 | 0/9/2 | 0/10/1 |
| 120 | 0/11/0 | 5/5/1 | 1/8/2 | 0/8/3 | 0/9/2 | 0/8/3 | 0/9/2 | 0/9/2 | 0/10/1 | 0/10/1 |

### 5.2 Funciones matemáticas sin desplazar, por grupo

La suite matemática tiene 219 celdas en cuatro grupos reportados, según la ubicación del óptimo (Sección 4.1.1). Los conteos en el texto excluyen las tres celdas degeneradas de Mishra07.[^deg]

[^deg]: Mishra07 en D = 30, 50 y 80 es el grupo *degenerado*. Su f^\* = 0 es inalcanzable dentro de [-10, 10]^D porque D! > 10^D para D ≥ 25, un criterio adoptado después de calcular las pruebas, que no depende de los resultados (Sección 4.1.1). Las celdas se excluyen de todos los conteos del texto. Para completar, LN vs GWO sobre los diez perfiles y las tres celdas es 0/20/10. Esto no es evidencia de progreso: a D = 30 las corridas quedan muy juntas cerca de (30!)². El Apéndice A las enumera.

#### 5.2.1 Grupo origen

El grupo origen tiene 112 celdas (19 funciones en D ≤ 50, 18 en D = 80 y 120; Tabla 4). La Tabla 12 muestra el perfil confirmatorio.

**Tabla 12.** Grupo origen a 5000 × 10, LN vs GWO: W/T/L por dimensión (19 funciones en D = 10 a 50, 18 en 80 y 120).

| D | LN vs GWO |
|---|---|
| 10 | 0/18/1 |
| 20 | 0/19/0 |
| 30 | 0/18/1 |
| 50 | 0/17/2 |
| 80 | 0/15/3 |
| 120 | 0/15/3 |

A 5000 × 10 LN no tiene victorias frente a GWO en ninguna dimensión. Pierde en 1 función en D = 10 y 30, en ninguna en D = 20, en 2 en D = 50 y en 3 en D = 80 y 120. La mediana de Â_12 es 0.5 en todas las dimensiones (por ejemplo en D = 50), porque la mayoría de las funciones están empatadas.

La Tabla 13 muestra que las victorias de LN sobre GWO en funciones del origen son una propiedad de los perfiles con pocas épocas. A 10 × 5000, LN gana en 9 funciones en D = 20, 10 en D = 30, 12 en D = 50, 13 en D = 80 y 12 en D = 120, y en 3 en D = 10. A 100 × 500 son 8 o menos en todas las dimensiones, y desde 200 × 250 en adelante, como máximo 4. Desde 500 × 100 en adelante son como máximo 1 en cualquier dimensión. La mediana de Â_12 a 10 × 5000 sube con la dimensión, de 0.53 en D = 10 a 0.78 en D = 20 y 0.95 en D = 120. LN también pierde en funciones del origen en los perfiles desde 100 × 500 en adelante, en hasta 5 funciones en una dimensión (1/12/5 en D = 120 a 500 × 100).

**Tabla 13.** Grupo origen, LN vs GWO: W/T/L por dimensión en los diez perfiles.

| D | 10 × 5000 | 25 × 2000 | 50 × 1000 | 100 × 500 | 200 × 250 | 250 × 200 | 500 × 100 | 1000 × 50 | 2000 × 25 | 5000 × 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| 10 | 3/15/1 | 4/15/0 | 3/15/1 | 0/16/3 | 0/18/1 | 0/18/1 | 0/17/2 | 0/18/1 | 0/17/2 | 0/18/1 |
| 20 | 9/9/1 | 8/10/1 | 4/14/1 | 3/15/1 | 1/18/0 | 0/19/0 | 0/18/1 | 0/19/0 | 0/19/0 | 0/19/0 |
| 30 | 10/8/1 | 10/8/1 | 8/9/2 | 3/13/3 | 2/15/2 | 1/16/2 | 0/17/2 | 0/18/1 | 0/18/1 | 0/18/1 |
| 50 | 12/5/2 | 13/5/1 | 8/9/2 | 5/11/3 | 3/13/3 | 0/17/2 | 1/16/2 | 0/17/2 | 0/16/3 | 0/17/2 |
| 80 | 13/5/0 | 11/6/1 | 11/4/3 | 7/8/3 | 3/12/3 | 3/11/4 | 1/13/4 | 1/13/4 | 1/13/4 | 0/15/3 |
| 120 | 12/6/0 | 11/5/2 | 11/4/3 | 8/7/3 | 4/11/3 | 3/12/3 | 1/12/5 | 1/14/3 | 1/13/4 | 0/15/3 |

#### 5.2.2 Grupo fuera del origen

Este grupo tiene 54 celdas (9 funciones en seis dimensiones). Sus óptimos están alejados del origen por sus fórmulas y sin desplazamiento, así que es una prueba débil de la dependencia del origen (Sección 4.1.1). La Tabla 14 muestra el perfil confirmatorio.

**Tabla 14.** Grupo fuera del origen a 5000 × 10, LN vs GWO: W/T/L por dimensión (9 funciones).

| D | LN vs GWO |
|---|---|
| 10 | 0/9/0 |
| 20 | 0/9/0 |
| 30 | 0/7/2 |
| 50 | 0/8/1 |
| 80 | 0/8/1 |
| 120 | 0/5/4 |

LN no tiene victorias frente a GWO a 5000 × 10 en ninguna dimensión, y pierde en 2 funciones en D = 30, 1 en D = 50, 1 en D = 80 y 4 en D = 120. La mediana de Â_12 de LN frente a GWO está por debajo de 0.5 en todas las dimensiones, entre 0.13 en D = 120 y 0.37 en D = 10.

En los perfiles exploratorios LN sí gana en este grupo, pero menos que en el grupo origen (Tabla 15). Hay victorias en los perfiles hasta 100 × 500: a 10 × 5000 en 1 a 4 funciones, a 25 × 2000 en hasta 4, a 50 × 1000 en hasta 4 y a 100 × 500 en hasta 2. Están sobre todo en D ≥ 30. Desde 200 × 250 en adelante hay como máximo 1 victoria por dimensión. LN también pierde en este grupo en muchos pares de perfil y dimensión, por ejemplo 0/4/5 en D = 20 y 100 × 500, y 0/5/4 en D = 120 y 2000 × 25. La mediana de Â_12 a 10 × 5000 es 0.2 en D = 20 y 0.75 en D = 120.

Sumado sobre dimensiones, LN frente a GWO en el grupo fuera del origen es 16/28/10 a 10 × 5000 y 13/31/10 a 25 × 2000, una ganancia neta (victorias menos derrotas) de 6 y 3, frente a 54 y 51 en el grupo origen (59/48/5 y 57/49/6), y la neta es negativa desde 50 × 1000 en adelante. El grupo fuera del origen es, por tanto, una excepción débil al patrón del origen, con pocas victorias. En la suite desplazada y en CEC2014 la neta es negativa en todos los perfiles, y también es negativa en los problemas de ingeniería resolubles (ids del registro (ledger) `wtl-sum:LN-GWO:<group>:<profile>`).

**Tabla 15.** Grupo fuera del origen, LN vs GWO: W/T/L por dimensión en los diez perfiles.

| D | 10 × 5000 | 25 × 2000 | 50 × 1000 | 100 × 500 | 200 × 250 | 250 × 200 | 500 × 100 | 1000 × 50 | 2000 × 25 | 5000 × 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| 10 | 1/7/1 | 0/8/1 | 0/7/2 | 0/7/2 | 0/7/2 | 0/6/3 | 0/6/3 | 0/6/3 | 0/7/2 | 0/9/0 |
| 20 | 2/3/4 | 1/5/3 | 0/5/4 | 0/4/5 | 0/4/5 | 0/5/4 | 0/5/4 | 0/4/5 | 0/8/1 | 0/9/0 |
| 30 | 3/4/2 | 2/6/1 | 1/5/3 | 0/5/4 | 0/6/3 | 0/4/5 | 0/8/1 | 0/7/2 | 0/8/1 | 0/7/2 |
| 50 | 2/6/1 | 4/1/4 | 3/5/1 | 2/6/1 | 0/7/2 | 0/5/4 | 0/8/1 | 0/9/0 | 0/9/0 | 0/8/1 |
| 80 | 4/4/1 | 3/5/1 | 3/4/2 | 2/6/1 | 0/6/3 | 1/5/3 | 0/7/2 | 1/6/2 | 0/8/1 | 0/8/1 |
| 120 | 4/4/1 | 3/6/0 | 4/2/3 | 2/4/3 | 1/6/2 | 0/7/2 | 0/7/2 | 0/6/3 | 0/5/4 | 0/5/4 |

#### 5.2.3 Grupos no verificado y ruidoso

El grupo no verificado (38 celdas sin las degeneradas) es el conjunto de funciones cuyo f^\* declarado no confirma el propio óptimo de la biblioteca. El grupo ruidoso (12 celdas) contiene Quartic y XinSheYang01. Ninguno se usa como evidencia sobre la calidad de la búsqueda; ambos se reportan para que nada quede fuera. La Tabla 16 muestra el perfil confirmatorio.

**Tabla 16.** Grupos no verificado y ruidoso a 5000 × 10, LN vs GWO: W/T/L por dimensión. No verificado tiene 8, 8, 6, 6, 5 y 5 celdas en D = 10 a 120 y ruidoso tiene 2 en cada dimensión. Se excluyen las celdas degeneradas de Mishra07.

| D | no verificado: LN vs GWO | ruidoso: LN vs GWO |
|---|---|---|
| 10 | 0/7/1 | 0/2/0 |
| 20 | 0/7/1 | 0/2/0 |
| 30 | 0/6/0 | 0/2/0 |
| 50 | 0/4/2 | 0/2/0 |
| 80 | 0/4/1 | 0/2/0 |
| 120 | 0/3/2 | 0/2/0 |

En el grupo no verificado LN no tiene victorias en ninguna dimensión ni perfil (ids del registro (ledger) `wtl:LN-GWO:unverified:<D>:<profile>`; ninguna victoria en ningún perfil, por ejemplo 0/36/2 a 10 × 5000 y 0/31/7 a 5000 × 10). En el grupo ruidoso LN frente a GWO tiene victorias en los perfiles con pocas épocas, hasta 50 × 1000 (por ejemplo 2/0/0 en D = 50 y 10 × 5000), y empates o alguna derrota ocasional en el resto. La Sección 6.2 explica por qué este grupo no es evidencia.
