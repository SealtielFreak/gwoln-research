# Revisión ciega de editor asociado — IEEE TEVC

**Manuscritos:** A y B. Los dos tratan ILSMGWO frente a GWO con reemplazo voraz, con ablación, sobre los mismos datos experimentales.
**Base de la revisión:** solo el texto de `manuscrito_A.md` y `manuscrito_B.md`. No hay apéndices.

Ambos manuscritos reportan los mismos datos. Las tablas W/T/L desplazadas del contraste principal coinciden celda por celda, y también `memory_total` en 5000×10. Por eso las diferencias que evalúo están en el análisis, la argumentación y la presentación, no en los resultados.

---

## 1. Manuscrito A

### 1.1 Informe del editor

**Contribución.** A presenta ILSMGWO como una combinación de operadores conocidos aplicada al movimiento de GWO. Esos operadores son tres: un término de distancia A·C·|X_j − x|, un calendario a = 2(1 − (t/T)^{ln(t+1)}) y una memoria de historial de éxitos al estilo SHADE para dos factores de escala. A no reclama novedad conceptual (§1, §2.2). La aportación real es empírica. Hay una comparación pareada con GWO en cuatro suites y diez particiones E × N de 50 000 evaluaciones. Hay además una ablación de siete contrastes cuyo hallazgo central está bien formulado: los componentes son complementarios según el horizonte. El movimiento con el calendario logarítmico gana con pocas e intermedias épocas y se derrumba en 5000×10 (0/0/66). La memoria pierde con horizontes cortos y decide el resultado con horizontes largos (57/9/0). La pregunta es relevante dentro de la familia GWO, pero su alcance es limitado para TEVC.

**Solidez.** El diseño es limpio en varios puntos:
- semillas compartidas y presupuesto exacto;
- `full_check` reproduce el contraste principal en 4430 de 4430 pruebas;
- Holm se aplica dentro de cada bloque;
- se usa A12;
- en ingeniería, la factibilidad entra solo en el análisis y se declara la discordancia de tolerancias (10⁻⁴ frente a 10⁻⁶).

La derivación de invarianza a la traslación (§3.4) enumera sus condiciones. Reconoce que GWO también es invariante al escalado, así que esa propiedad no es una ventaja de ILSMGWO. Y separa con claridad la sensibilidad a la ubicación del óptimo, que es lo que mide la suite desplazada, de la invarianza.

La estadística es el punto débil. No hay ninguna inferencia entre funciones: las sumas W/T/L se declaran «resumen, no prueba», pero el resumen y las conclusiones se apoyan en ellas, por ejemplo «gana más de lo que pierde (431/90/139)». No hay Friedman, ni prueba a nivel de suite, ni intervalos para A12.

Tampoco hay comparadores del estado del arte. El presupuesto no sigue el protocolo CEC. La batería desplazada usa un solo vector de desplazamiento y no mueve los límites. El estudio es exploratorio y *post hoc*, y A lo declara con franqueza (§4.6).

**Presentación.** El texto se lee bien:
- las cuatro preguntas de investigación están bien planteadas;
- la Tabla 1 vincula cada propiedad con sus contrastes;
- la sección de amenazas a la validez es única (§4.7);
- la discusión E1–E5 da para cada explicación la evidencia a favor, la evidencia en contra y una prueba concreta que la resolvería;
- hay una orientación práctica condicionada a las tablas.

Hay restos editoriales sin resolver:
- citas vacías: «de JADE .», «enoppy .», «reglas de factibilidad de Deb :»;
- un espacio sobrante antes de cada paréntesis de cierre en los conteos;
- una prueba vacía en §7.3;
- la línea de disponibilidad de datos está vacía.

El pseudocódigo está en inglés y las ecuaciones aparecen como bloques `latex` sin renderizar. La Tabla 1 titula una columna «Deficiencia» aunque el texto insiste en que el calendario y C son decisiones de diseño, no defectos. Algunas frases se repiten demasiado: «GWO (con reemplazo voraz)» y «ningún brazo combina el movimiento de GWO con el calendario logarítmico», que aparece al menos seis veces.

**Riesgos.**
1. Un revisor de TEVC rechazará cualquier variante de GWO que no se compare con L-SHADE, jSO o CMA-ES con presupuestos CEC.
2. Sin inferencia entre funciones, «ILSMGWO gana» queda como recuento descriptivo.
3. E3 parece comparar valores de perfiles distintos: el «0.629» de ILSM-full parece venir de 10×5000 (Tabla 27) y el «0.534» de ILSM-noUpd viene de 5000×10. Hay que comprobarlo.
4. Remite a los Apéndices A y B y a un suplemento S1 que el lector no tiene.

**Recomendación: major revision.**

### 1.2 Puntuaciones (1–10)

| Eje | A |
|---|---|
| Importancia del problema | 5 |
| Claridad de la contribución | 8 |
| Solidez metodológica | 6 |
| Calidad del análisis estadístico | 5 |
| Honestidad y calibración de las afirmaciones | 8 |
| Legibilidad y estructura | 8 |
| Extensión adecuada | 5 |
| Calidad del español académico | 7 |

### 1.3 Fortalezas y debilidades

**Fortalezas**
1. **El hallazgo de la ablación es claro y está anclado en perfiles concretos** (§6.2, Tablas 18–20; §7.1–7.2). Se ve dónde carga cada componente y en qué horizonte cambia de signo.
2. **La discusión es falsable** (§7, E1–E5). Cada explicación candidata tiene evidencia a favor, evidencia en contra y un experimento barato que la resolvería, por ejemplo un f fijo de 0.6 o un control sin selección para la memoria.
3. **La argumentación formal está bien delimitada** (§3.4, §3.6). Las condiciones de la invarianza son explícitas y se admite que la escala no distingue a los dos algoritmos. Además A identifica que la media de Lehmer y el truncamiento de Cauchy producen una deriva ascendente aunque no haya selección, con un dato de control (ILSM-noUpd: 0.534).

**Debilidades**
1. **No hay inferencia entre funciones** (§4.5, §5.1–5.3). Toda afirmación sobre una suite es un recuento W/T/L, y el resumen y la §8 los usan como conclusión.
2. **El único comparador es GWO, con un presupuesto fuera del protocolo CEC** (§4.7, §7.5). El propio texto admite que GWO es «una línea base débil según los estándares de CEC».
3. **Quedan restos editoriales y artefactos de formato** (§1, §2.3, §2.5, §4.5, §7.3, «Disponibilidad de datos y código»): citas vacías, espacios sobrantes, una prueba vacía y pseudocódigo en inglés.

### 1.4 Pasajes citados

**Mejor escritos**

> «Lo que preguntamos es empírico: bajo qué condiciones esta combinación, aplicada al movimiento de tirón de los líderes de GWO, se comporta de manera distinta a GWO (con reemplazo voraz), y cuáles de sus partes explican la diferencia.» (§1)

Enuncia la contribución en una frase, sin inflarla.

> «Una meseta no puede ser toda la explicación, porque la ganancia también aparece en el perfil más corto, donde a vale 1.564 en el primer quinto de la corrida y 1.590 en el segundo, subiendo antes de bajar (Sección 3.5), y el contraste sigue siendo 26/40/0 en funciones desplazadas.» (§7.1, E1)

El autor usa sus propios datos para refutar su explicación favorita.

> «si un f fijo cercano a 0.6 lo logra, la memoria es una forma de hallar una constante y no un mecanismo adaptativo.» (§7.2, E3)

Propone un experimento decisivo y explica qué significaría cada resultado.

**Peor escritos**

> «Los ingredientes son conocidos: la memoria es la de SHADE (Tanabe & Fukunaga, 2013, 2014) y su muestreo de Cauchy truncado proviene de JADE .» (§1)

La cita a JADE está vacía. El mismo defecto aparece en §2.3, §2.5 y §4.5.

> «Una comparación dentro de la misma función separaría ubicación de identidad de función: .» (§7.3)

La frase anuncia una prueba que nunca llega.

> «ILSMGWO gana más de lo que pierde en funciones desplazadas (431/90/139 ) y en CEC2014 (676/532/292 ), salvo en alta dimensión con pocas épocas.» (Resumen)

Tiene espacios sobrantes y, además, contradice la regla del propio artículo: presenta como resultado del resumen una suma sobre D y perfiles.

---

## 2. Manuscrito B

### 2.1 Informe del editor

**Contribución.** B se presenta como un «estudio exploratorio y *post hoc* de los componentes de una variante no publicada» y renuncia de forma expresa a reclamar novedad algorítmica. Su aportación es metodológica: lee la comparación con GWO en tres niveles (por prueba, por celda y por suite) y hace una ablación por grupo de horizonte. El hallazgo más incómodo para la propuesta lo dice B sin rodeos. Por rango medio de Friedman, ILSM-noMem queda primero en 43 de 60 celdas desplazadas, frente a 14 de ILSMGWO. Esa franqueza tiene un costo: el lector termina sin saber qué se propone ni por qué publicarlo. El resumen ni siquiera da el resultado principal de ILSMGWO frente a GWO, y los primeros conteos que cita son de ILSM-noMem.

**Solidez.** Estadísticamente, B es el más completo de los dos:
- un Wilcoxon a nivel de suite sobre medianas por problema (P3);
- Friedman con la corrección de Iman-Davenport y un post hoc de Holm (P2);
- ECDF/AUC descriptivas (P1), con umbral de empate fijado de antemano;
- etiquetas de efecto para A12;
- una comparación de la misma función sin desplazar y desplazada (E2), que muestra el cambio de signo con más claridad que la agrupación por ubicación del óptimo;
- la derivación del piso de significancia en la suite desplazada (2/2¹¹ × 60 = 0.0586).

Ese último cálculo es correcto, pero revela un fallo de diseño: una familia de Holm de 60 celdas con n = 11 no puede rechazar nunca. El problema no es solo de potencia. Es una elección de análisis que no informa y que debería rediseñarse.

B es demasiado cauteloso con la invarianza. Una equivarianza que se demuestra algebraicamente no necesita una «prueba unitaria de trayectorias» para poder afirmarse. Confundir demostración con verificación del código debilita sin motivo una propiedad que A sí establece.

Hay incoherencias internas:
- §4.2.1 dice que las 11 bases provienen de opfunu, pero §4.5.3 dice que Sphere, Rastrigin y Rosenbrock son clases propias;
- la Tabla 32 declara «Efecto de la planificación demostrado», lo que choca con el carácter *post hoc* que el propio artículo proclama;
- §5.5 se niega a cuantificar las trazas porque promedian sobre D, pero las interpreta cualitativamente igual.

**Presentación.** La estructura de §4 es ordenada: suites, presupuesto, algoritmos, plan estadístico y desviaciones. Los pies de tabla son autocontenidos. Pero el texto es largo y repetitivo: la cautela «resumen de conteo, no prueba» se repite decenas de veces.

La Tabla 1 del trabajo relacionado distingue entre «lo que respalda el registro» y lo que está «pendiente de leer el texto». Es honesto, pero ningún editor aceptaría un artículo que cita trabajos que los autores admiten no haber leído, por ejemplo Tsai y Shi [8], cuyo trabajo podría adelantarse a M1.

Hay muchos marcadores editoriales sin resolver:
- «se marca con y no se atribuye»;
- «::» seguido de una nota interna;
- «El repositorio:: URL del repositorio»;
- «ejecuta el verificador un verificador automático»;
- referencias sin número ([opfunu], [enoppy]);
- tres viñetas de enlaces vacías;
- referencias rotas a la Tabla 3 y la Figura 1.

El texto también incluye rutas de archivos internos y discute la docstring de una clase, lo que es impropio de un artículo. Lleva una declaración de uso de IA generativa que termina en una nota editorial sin resolver.

**Riesgos.**
1. Como en A, no hay comparadores del estado del arte, el presupuesto no es el de CEC y el GWO no es el canónico.
2. La contribución es difusa: un revisor puede concluir que el artículo demuestra que la memoria no compensa en la mayor parte del dominio.
3. El estado de las citas (trabajos no leídos) y los marcadores sin resolver hacen que el manuscrito no esté listo para revisión externa.

**Recomendación: major revision.** Es la más débil de las dos: antes de enviarlo a revisores habría que devolverlo para limpieza editorial y lectura completa de la literatura citada.

### 2.2 Puntuaciones (1–10)

| Eje | B |
|---|---|
| Importancia del problema | 5 |
| Claridad de la contribución | 4 |
| Solidez metodológica | 6 |
| Calidad del análisis estadístico | 8 |
| Honestidad y calibración de las afirmaciones | 7 |
| Legibilidad y estructura | 5 |
| Extensión adecuada | 3 |
| Calidad del español académico | 5 |

### 2.3 Fortalezas y debilidades

**Fortalezas**
1. **El análisis se hace en varios niveles y sin elegir la lectura favorable** (§5.2, Tablas 15–24). La §5.2.3 explica de forma convincente por qué el post hoc de Friedman (28 de 60 celdas a favor) y el nivel de suite (0 de 60) no se contradicen.
2. **La comparación E2, misma función sin desplazar y desplazada** (§5.6, Tabla 30), controla la identidad de la función: 310 de 480 celdas mejoran al desplazar y 6 empeoran. Es la mejor evidencia de los dos manuscritos sobre la dependencia de la ubicación del óptimo.
3. **Reporta con franqueza el resultado adverso** (§5.2.2, §5.8). ILSM-noMem queda primero por rango medio, y B argumenta bien por qué eso no autoriza a sustituir la propuesta.

**Debilidades**
1. **La contribución es difusa** (Resumen, §1.2–1.4, §6.2). No se ve qué gana el lector con ILSMGWO, y el resumen se centra en una variante de ablación.
2. **Hay un diseño estadístico que no puede rechazar nunca, y además un exceso de cautela** (§4.5.3, §5.2.1, §3.6). La familia de Holm con 60 celdas y n = 11 no puede dar significancia por construcción, y una equivarianza demostrable se trata como no afirmable.
3. **No está listo editorialmente** (§2, Tabla 1; §3.3; §3.7; §4.2.2; §4.6; §5.1.3; §5.5; §5.7; «Disponibilidad»; «Agradecimientos»). Hay marcadores sin resolver, citas no leídas, referencias rotas y rutas internas.

### 2.4 Pasajes citados

**Mejor escritos**

> «En desplazadas el resultado de 0 de 60 no es un hallazgo sobre el algoritmo. Con n = 11 problemas el menor $p$ exacto de dos colas es $2/2^{n}$; multiplicado por las 60 celdas de la familia queda 0.0586, mayor que α.» (§5.2.1)

Es preciso, verificable y evita que el lector malinterprete el resultado.

> «Elegir ILSM-noMem después de ver estos resultados sería seleccionar tras observar los datos, y esa variante pierde frente a GWO con E = 5000 en desplazadas.» (§5.8)

Es un razonamiento metodológico correcto, en una frase.

**Peor escritos**

> «Cada trabajo se cita solo por lo que se verificó en su resumen o en su texto; lo que no se pudo verificar se marca con y no se atribuye a la fuente.» (§2)

Le falta una palabra y, además, anuncia que se citan trabajos sin haberlos leído.

> «No se validó contra un código de referencia:: decisión de si se valida el GWO contra código de referencia.» (§3.7)

Es una nota interna que quedó en el texto.

> «W1 es una motivación algebraica de M1 y H2 y H3 son hipótesis de diseño; ninguna se declara como debilidad establecida de GWO.» (§1.3)

La sintaxis es opaca, por la coordinación «M1 y H2 y H3», y depende de siglas que el lector aún no conoce.

> «La 3 da el valor para los 10 perfiles y la 1 muestra las curvas.» (§3.3)

Le faltan los sustantivos: debería decir «la Tabla 3» y «la Figura 1».

---

## 3. Tabla comparativa de puntuaciones

| Eje | A | B |
|---|---|---|
| Importancia del problema | 5 | 5 |
| Claridad de la contribución | 8 | 4 |
| Solidez metodológica | 6 | 6 |
| Calidad del análisis estadístico | 5 | 8 |
| Honestidad y calibración | 8 | 7 |
| Legibilidad y estructura | 8 | 5 |
| Extensión adecuada | 5 | 3 |
| Calidad del español académico | 7 | 5 |
| **Total (sobre 80)** | **52** | **43** |

## 4. Comparación directa

**¿Cuál es mejor artículo?** A. La ventaja de B está en el análisis estadístico, y es real: tiene nivel de suite, Friedman, E2 y AUC, mientras que A no tiene ninguna inferencia entre funciones. Pero un artículo es, ante todo, un argumento. A dice qué se propone y cuál es el hallazgo central, la complementariedad de los componentes según el horizonte. Ofrece explicaciones falsables con pruebas concretas y acaba con una orientación práctica condicionada. B diluye su contribución hasta que no se ve, acumula salvedades que dificultan la lectura y tiene muchos más restos sin resolver. La estadística que le falta a A se puede añadir en una revisión. Lo que le falta a B (una contribución clara, literatura leída y limpieza editorial) es más difícil de arreglar. Ninguno de los dos supera el listón de TEVC sin comparadores del estado del arte.

**Qué debería tomar A de B**
- La prueba a nivel de suite (P3) y Friedman/Iman-Davenport con post hoc, para que «gana más de lo que pierde» tenga una inferencia detrás. A debe diseñar la familia de modo que pueda rechazar, cosa que B no hizo.
- La comparación E2 de la misma función sin desplazar y desplazada. A dice explícitamente que tiene ambas versiones de siete bases y no las compara (§7.3). B muestra que se puede hacer sin nuevas corridas.
- El hallazgo de que ILSM-noMem es el mejor por rango medio en la mayoría de las celdas desplazadas. A lo insinúa en su orientación práctica, pero no lo dice tan directamente.
- La separación entre lo planificado y lo *post hoc*, y las etiquetas de magnitud de A12.

**Qué debería tomar B de A**
- Preguntas de investigación con una contribución enunciada en una frase, y un resumen que dé primero el resultado principal de ILSMGWO frente a GWO.
- La derivación de la invarianza con condiciones explícitas, en lugar de negarse a afirmar una propiedad demostrable.
- La discusión E1–E5, con evidencia a favor, evidencia en contra y una prueba decisiva para cada explicación. Incluye el diagnóstico de la deriva ascendente de la memoria sin selección, con un dato de control.
- La disciplina de una sola sección de amenazas a la validez a la que remiten las demás, en vez de repetir la salvedad en cada párrafo.
- La orientación práctica condicionada a suite, perfil y dimensión.
