# LCGWO frente a GWO: estudio exploratorio bajo distintas particiones de un presupuesto fijo de evaluaciones

**Autores:**

- **Ing. Diego-Sealtiel Valderrama Garcia** *(Propuesta, implementación, pruebas y evaluación)*
- **Dr. Erik Cuevas** *(Supervisión y dirección metodológica)*
- **Dra. Alma Nayeli Rodriguez Vazquez** *(Supervisión y dirección metodológica)*
- **Ing. Carlos Donaldo Hernandez** *(Colaborador activo en conceptualización, análisis y pruebas)*
- **Ariel Alejandro Cazares Ventura** *(Métricas de prueba y benchmarking)*
- **Mtro. Oscar Alan Gonzales** *(Coautor)*
- **Mtro. Fernando Vegas** *(Coautor)*


---

## Resumen

LCGWO es una variante no publicada del Grey Wolf Optimizer (GWO) con selección codiciosa, y la comparamos solo con GWO. El estudio es exploratorio y *post hoc*, sin novedad algorítmica reclamada ni comparación con el estado del arte. Con 50,000 <!-- L:design:nfe --> evaluaciones repartidas en 10 <!-- L:design:profiles --> particiones épocas × población y 30 <!-- L:design:trials --> corridas por algoritmo, usamos la prueba de suma de rangos de Wilcoxon sobre el valor final, bilateral, con Holm dentro de cada bloque suite × D × perfil (en ingeniería, dentro de cada perfil y de cada dimensión del problema) y α = 0.05 <!-- L:design:alpha -->. Como conteo (no una prueba) sobre D y perfiles, LCGWO gana, empata y pierde 437/80/143 <!-- L:rs:sum:shifted --> pruebas en desplazadas, 675/534/291 <!-- L:rs:sum:cec --> en CEC2014 y 687/477/906 <!-- L:rs:sum:math --> en math sin desplazar; por D, en desplazadas va de 100/5/5 <!-- L:rs:d:shifted:10D --> con D = 10 a 49/11/50 <!-- L:rs:d:shifted:120D --> con D = 120 <!-- C:C-60, C-61, C-62 -->. En math por grupo de óptimo, GWO gana más con el óptimo en el origen y D = 120 (8/20/152 <!-- L:rs:d:origin:120D -->), y LCGWO fuera del origen con D ≤ 80 (69/14/7 <!-- L:rs:d:off-origin:20D --> con D = 20) <!-- C:C-64, C-65 -->. En ingeniería suma 115/44/51 <!-- L:rs:sum:eng --> sobre 21 <!-- L:rs:problems:eng --> problemas <!-- C:C-63 -->. Con las 8 <!-- L:rs:e2:functions --> funciones comunes a ambas suites, el resultado mejora al desplazarlas en 305 <!-- L:rs:e2:mejora --> de 480 <!-- L:rs:e2:cells --> celdas <!-- C:C-67 -->. A nivel suite, con el problema como unidad, es significativa en solo 2 <!-- L:sl-sig:cec --> de 50 <!-- L:sl-cells:cec --> celdas de CEC2014 y en ninguna de las 60 <!-- L:sl-cells:math --> de math ni de las 60 <!-- L:sl-cells:shifted --> de desplazadas <!-- C:C-27 -->. Los resultados valen para este diseño y no atribuimos la diferencia a ningún componente.

**Palabras clave:** metaheurísticas, optimización continua, Grey Wolf Optimizer, presupuesto fijo de evaluaciones, prueba de suma de rangos de Wilcoxon, funciones desplazadas

<!--
CLAIMS USADOS: C-27, C-60, C-61, C-63, C-64, C-65, C-67.
PENDIENTES CREADOS: ninguno.
Alcance (2026-12-16): solo ILSMGWO frente a GWO con la prueba original del barrido; rs:sum:* se presenta como conteo y no como prueba; nivel suite (2/50, 0/60, 0/60) visible; sin estado del arte; exploratorio y post hoc. Emphasis máximo 4 (conteos por prueba, sin atribución).
PROPUESTAS DE NUEVOS CLAIMS: ninguna.
Correcciones del revisor (2026-12-16): se añade la suma de math (rs:sum:math, conteo), el Holm de ingeniería por perfil y dimensión; análisis renombrados AP1-AP3 y H1-H2.
-->


---

## 1. Introducción

### 1.1 Contexto y problema

Muchos problemas de ingeniería y de análisis de datos se plantean como la minimización de una función continua, evaluada como caja negra, dentro de una caja de límites y con un número fijo de evaluaciones. El Grey Wolf Optimizer (GWO) [1] <!-- C:C-01 --> es una de las metaheurísticas que se aplican a ese problema, y existen variantes de GWO con parámetros adaptativos [2, 3, 4]. En este artículo describimos a GWO sin su metáfora: mantiene una población, toma las tres mejores soluciones como guías, muestrea un punto alrededor de cada guía con un paso proporcional a la distancia y promedia los tres puntos.

Con un presupuesto fijo de evaluaciones, el mismo total admite muchas particiones entre el número de épocas $E$ y el tamaño de la población $P$. En este estudio el presupuesto es de 50,000 <!-- L:design:nfe --> evaluaciones, repartidas en 10 <!-- L:design:profiles --> particiones $E \times P$, desde 10×5000 hasta 5000×10. La planificación lineal del factor $a$ de GWO dedica la mitad de las épocas a la fase de paso amplio, sea cual sea $E$ <!-- C:C-13 -->, de modo que lo que significa esa mitad cambia con la partición. Además, los bancos de prueba con el óptimo en el centro del dominio favorecen a los algoritmos con sesgo hacia el centro [5] <!-- C:C-04 -->, por lo que reportamos primero los resultados en funciones desplazadas.

La pregunta de este artículo es descriptiva: cómo se comparan LCGWO y GWO, prueba por prueba y por suite, cuando el mismo presupuesto se parte de diez maneras. El GWO que usamos como base no es el canónico: tiene reemplazo codicioso uno a uno y horizonte $T = E - 1$ <!-- C:C-42 -->.

### 1.2 La propuesta

LCGWO es una variante no publicada de GWO con selección codiciosa que reúne tres cambios (§3): (M1) una distancia $\lvert L - x\rvert$ al guía, con el coeficiente $C$ como factor positivo fuera del valor absoluto; (M2) una planificación de $a$ de la familia de potencias con exponente $\ln(t+1)$, cuya forma depende del horizonte, que mantiene $a > 1$ durante el 67 % <!-- L:sched-a-gt1-pct:10 --> de las épocas con $E = 10$ y el 92 % <!-- L:sched-a-gt1-pct:5000 --> con $E = 5000$, frente a la mitad con la planificación lineal <!-- C:C-13 -->; y (M3) la regla de adaptación por historial de éxitos de SHADE [6] aplicada a un único multiplicador de paso. Describimos los tres cambios sin atribuirles efecto alguno en los resultados. No presentamos LCGWO como una mejora establecida sobre GWO ni reclamamos novedad algorítmica: lo comparamos con GWO bajo un mismo presupuesto y describimos dónde la diferencia favorece a cada uno.

### 1.3 Motivación de diseño

W1 es una motivación algebraica de M1, y H1 y H2 son motivaciones de diseño de M2 y M3. Ninguna se evalúa como tal en este artículo ni se declara como debilidad establecida de GWO. El detalle está en la §2.3.

- **W1.** M1 se motiva con un argumento algebraico: ante una traslación $o$ del problema, el término de distancia de GWO, $\lvert C\,L - x\rvert$, cambia en $(C-1)\,o$, y el de LCGWO, $\lvert L - x\rvert$, no cambia. Es una motivación de diseño que no se comprobó con trayectorias y que no afirmamos como propiedad demostrada (§3.6). La literatura aporta contexto sobre el sesgo al centro de los bancos de prueba [5] <!-- C:C-04 --> y sobre el desempeño de GWO según la distancia del óptimo al origen [7]. En §5 comparamos las funciones con el óptimo en el origen con las que lo tienen fuera de él y las mismas funciones sin desplazar y desplazadas; esas lecturas son consistentes con W1, sin ser soporte independiente (§5.1.3, §5.4), porque comparan a LCGWO completo con GWO.
- **H1.** La fase de paso amplio debería depender del horizonte. Es una motivación de diseño de M2, no probada aquí, y no una debilidad declarada, porque las fuentes verificadas no tratan esa dependencia como limitación de GWO.
- **H2.** Los coeficientes de paso podrían adaptarse al historial de éxitos. Es una motivación de diseño de M3, no probada aquí.

### 1.4 Contribuciones

Todas las contribuciones son *post hoc* y valen por suite, D y partición $E \times P$. La prueba es la de suma de rangos de Wilcoxon (Mann-Whitney U), bilateral, sobre el valor final de las 30 <!-- L:design:trials --> corridas de cada algoritmo, con Holm dentro de cada bloque suite × D × perfil (en ingeniería, dentro de cada perfil y de cada dimensión del problema) y α = 0.05 <!-- L:design:alpha -->.

1. Una comparación de LCGWO con GWO por prueba, bajo 10 <!-- L:design:profiles --> particiones $E \times P$ de un presupuesto de 50,000 <!-- L:design:nfe --> evaluaciones, sobre funciones desplazadas, CEC2014, math sin desplazar e ingeniería (§4, §5.1). Como conteo sobre todos los D y perfiles, no como prueba, LCGWO gana, empata y pierde 437/80/143 <!-- L:rs:sum:shifted --> pruebas en desplazadas, 675/534/291 <!-- L:rs:sum:cec --> en CEC2014 y 115/44/51 <!-- L:rs:sum:eng --> en ingeniería (21 <!-- L:rs:problems:eng --> problemas), y pierde en math con 687/477/906 <!-- L:rs:sum:math --> <!-- C:C-60, C-61, C-62, C-63 -->. Los conteos por D están en la §5.1.
2. La lectura de math sin desplazar por grupo de óptimo: con el óptimo en el origen, GWO gana la mayoría de las pruebas con D ≥ 20 (con D = 120, 8/20/152 <!-- L:rs:d:origin:120D -->); fuera del origen, LCGWO gana más de las que pierde con D ≤ 80 y queda parejo con D = 120 (40/7/43 <!-- L:rs:d:off-origin:120D -->) <!-- C:C-64, C-65 -->. Es consistente con W1, sin ser soporte independiente (§5.1.3, §5.4).
3. La lectura a nivel suite, con el problema como unidad, la mediana por problema y Holm por suite: la diferencia es significativa en 2 <!-- L:sl-sig:cec --> de 50 <!-- L:sl-cells:cec --> celdas de CEC2014 y en ninguna de las 60 <!-- L:sl-cells:math --> de math ni de las 60 <!-- L:sl-cells:shifted --> de desplazadas <!-- C:C-27 -->. En desplazadas, con 11 <!-- L:sl-nmin:shifted --> problemas, el menor $p$ ajustado alcanzable es 0.0586 <!-- L:sl-floor:shifted -->, así que ninguna celda puede ser significativa <!-- C:C-29 -->.
4. Una lectura descriptiva del desempeño en el tiempo con la ECDF y su área (AUC): en desplazadas, LCGWO supera a GWO por más del umbral de empate en 33 <!-- L:auc-count:shifted:all:ilsm --> bloques y GWO en 0 <!-- L:auc-count:shifted:all:gwo --> <!-- C:C-34 -->; en CEC2014 los 50 <!-- L:auc-count:cec:all:tie --> bloques empatan, y el empate refleja la elección de objetivos y no paridad <!-- C:C-35 -->.
5. La comparación de las mismas funciones sin desplazar y desplazadas (AP3): con las 8 <!-- L:rs:e2:functions --> funciones presentes en ambas suites, el resultado de LCGWO frente a GWO mejora en 305 <!-- L:rs:e2:mejora --> de 480 <!-- L:rs:e2:cells --> celdas, queda igual en 173 <!-- L:rs:e2:igual --> y empeora en 2 <!-- L:rs:e2:empeora --> <!-- C:C-67 -->. Es descriptiva y sus celdas no son independientes.

**Lo que no afirmamos.**

- No hay comparación con el estado del arte ni con variantes cercanas de GWO, y ningún algoritmo se ajustó (§4).
- No reclamamos novedad algorítmica de LCGWO ni de ninguno de sus tres cambios, y no atribuimos la diferencia con GWO a ningún componente: el estudio compara LCGWO completo con GWO.
- No afirmamos novedad del movimiento con distancia $\lvert L - x\rvert$: el texto completo de Tsai y Shi [8] no se ha leído (§2.2).
- A nivel suite, la diferencia casi nunca es significativa: solo en 2 <!-- L:sl-sig:cec --> de 50 <!-- L:sl-cells:cec --> celdas de CEC2014 y en ninguna de math ni de desplazadas <!-- C:C-27 -->.
- No afirmamos que LCGWO mejore a GWO sin alcance: gana más pruebas en desplazadas y CEC2014, y pierde más en math sin desplazar y en ingeniería con 5000×10 (6/4/11 <!-- L:rs:p:eng:5000x10 -->) <!-- C:C-62, C-63 -->.
- El diseño no fue prerregistrado: todos los análisis son *post hoc* (§4).
- Las corridas de ambos algoritmos comparten semillas (1000-1029 <!-- L:design:seeds -->), pero la prueba, que es la original del barrido, no las empareja. Mantenerla es una decisión que consta entre las amenazas a la validez (§4.7 y §5.7).

### 1.5 Organización del artículo

La §2 presenta GWO, sus variantes cercanas y la motivación W1, H1 y H2. La §3 describe LCGWO. La §4 fija el diseño experimental: suites, presupuesto, algoritmos, métricas y plan estadístico. La §5 reporta los resultados por prueba, a nivel suite, en el tiempo y en AP3, y discute su alcance y sus amenazas a la validez. La §6 resume las conclusiones y el trabajo futuro. La sección de disponibilidad declara la disponibilidad del código y los datos y el uso de IA generativa.

<!--
CLAIMS USADOS: C-01, C-04, C-13, C-27, C-29, C-34, C-35, C-42, C-60, C-61, C-62, C-63, C-64, C-65, C-67.
No se afirman: C-69, C-70 (suggested; no usados aquí). W1/H1/H2 como motivación de diseño, sin claim afirmado.
PENDIENTES CREADOS: tsai2024corrections sigue con PENDIENTE (texto completo sin leer). niu2019defect es verified.
Alcance (2026-12-16): solo ILSMGWO frente a GWO de v4 con la prueba original; sin atribución a componentes; techo de énfasis sin cambios (nivel 3 en resultados, 4 en interpretación de W1 con "consistente con"); el nivel suite (2/50, 0/60, 0/60) está en la contribución 3 y en "Lo que no afirmamos".
PROPUESTAS DE NUEVOS CLAIMS: ninguna.
Correcciones del revisor (2026-12-16): análisis renombrados AP1-AP3 y H1-H2; Holm de ingeniería por perfil y dimensión; W1 como 'consistente, sin ser soporte independiente (§5.1.3, §5.4)'.
-->


---

## 2. Antecedentes y trabajo relacionado

Esta sección sitúa a GWO entre sus variantes y alternativas cercanas. Cada trabajo se cita solo por lo que se verificó en su resumen o en su texto; lo que no se pudo verificar se marca con PENDIENTE y no se atribuye a la fuente.

### 2.1 GWO

El Grey Wolf Optimizer (GWO) fue propuesto por Mirjalili, Mirjalili y Lewis como una metaheurística inspirada en los lobos grises [1] <!-- C:C-01 -->. Describimos aquí su idea en terminología estándar de optimización; la descripción es la de la implementación de referencia que usamos (§3.3) y no un resumen del texto original. Para traducir la metáfora, las tres mejores soluciones de la población, que aquí llamamos guías, son las que la literatura de GWO denomina alfa, beta y delta.

GWO mantiene una población de soluciones candidatas. En cada época toma las tres mejores soluciones como guías. Para cada individuo y cada guía calcula un punto desplazado respecto al guía, con un paso proporcional a la distancia entre el individuo y el guía, y promedia los tres puntos para obtener el hijo. El paso depende de dos coeficientes aleatorios, $A$ y $C$. El coeficiente $A$ es simétrico en torno a 0 y su amplitud la fija un factor global $a$ que decrece linealmente de 2 a 0 durante la corrida: mientras $|A| > 1$ el desplazamiento puede rebasar al guía, y cuando $|A| < 1$ queda entre el individuo y el guía. El coeficiente $C$ es un factor aleatorio positivo que escala al guía dentro del término de distancia. Las ecuaciones, con la notación que usa el resto del artículo, están en §3.3 (ecuaciones (1) a (3)) y no se repiten aquí.

Como propiedades de diseño, y sin juicio de desempeño, GWO tiene pocos parámetros propios (la planificación de $a$ es la única forma de control del paso), usa solo comparaciones entre soluciones para elegir a los guías y, con selección codiciosa, también para aceptar al hijo. Esto último hace que la implementación comparada sea insensible a transformaciones de $f$ que conservan el orden. El GWO comparado en este artículo no es el canónico: usa reemplazo codicioso uno a uno y horizonte $T = E - 1$ <!-- C:C-42 -->, como se precisa en §3.3.

### 2.2 Variantes cercanas y alternativas

La literatura de variantes de GWO es amplia. Las agrupamos por el enfoque que comparten con los tres cambios de LCGWO, no artículo por artículo. La Tabla 1 resume lo que el registro de citas respalda de cada trabajo y lo que no se le atribuye. No hacemos una comparación de desempeño con ninguno de ellos.

| Enfoque | Trabajo | Lo que respalda el registro | No se atribuye (pendiente de leer el texto) |
|:--|:--|:--|:--|
| Planificación no lineal de $a$ | Mittal et al. 2016 [9] | Critica que GWO dedique la mitad de las iteraciones a exploración y la otra mitad a explotación | Forma exacta de la planificación de $a$ |
| Planificación no lineal de $a$ | Long et al. 2018 [10] | Ajuste no lineal del parámetro de control y ecuación de posición con la mejor posición personal y la global | Forma de su parámetro no lineal |
| Planificación no lineal de $a$ | Rodríguez et al. 2021 [11] | Esquema síncrono-asíncrono, un conjunto de funciones no lineales y una operación para aumentar la diversidad | Que las funciones no lineales sean para $a$ |
| Adaptación por historial | SHADE, Tanabe y Fukunaga 2013 [6] | Memoria histórica de ajustes de parámetros de control exitosos en DE | El texto de 2013 no está en acceso abierto; el detalle del operador se verificó en L-SHADE, de los mismos autores |
| Adaptación por historial | JADE, Zhang y Sanderson 2009 [12] | Actualización adaptativa de parámetros de control en DE, con archivo externo opcional | Cauchy y media de Lehmer: solo constan en L-SHADE, que remite a JADE; el texto de JADE no se leyó |
| Adaptación por historial | L-SHADE, Tanabe y Fukunaga 2014 [13] | Texto leído. Describe la memoria de SHADE: $H$ ranuras iniciadas en 0.5, una ranura al azar por individuo, $F$ de una Cauchy de escala 0.1 recortada a 1 y remuestreada si $F \le 0$, media de Lehmer ponderada por la mejora, escritura circular y ningún cambio si no hay éxitos. $H = 6$ es el valor que L-SHADE ajusta | Su uso en GWO; un solo valor para dos factores |
| Adaptación en GWO | Meidani et al. 2022 [2] | Ajuste adaptativo de los parámetros de exploración y explotación a partir del historial de aptitud de las soluciones | Regla concreta de adaptación |
| Adaptación en GWO | Zamani et al. 2026 [3] | Parámetros de control autoadaptativos y mecanismos de memoria de élite | Qué parámetros adapta y con qué regla |
| Adaptación en GWO | Luo et al. 2026 [4] | Texto leído. Memoria de seis ranuras iniciadas en 1, ranura al azar, Cauchy de escala 0.1 recortada a 1, media de Lehmer ponderada por la mejora y puntero circular; adapta el coeficiente que reparte el paso entre el desplazamiento de GWO y una difusión de Lévy ortogonal; promedia el valor anterior de la ranura con el nuevo; el movimiento de GWO es el estándar | Parte de las ecuaciones, que no se leyeron completas |
| Movimiento corregido o sin sesgo | Niu et al. 2019 [7] | El resumen reporta que el rendimiento de GWO empeora cuanto más lejos de 0 está el óptimo | Causa del defecto en el operador |
| Movimiento corregido o sin sesgo | Akbari et al. 2021 [14] | Modificación que ignora la jerarquía social de GWO para reducir el defecto señalado por Niu et al. | Regla de selección |
| Movimiento corregido o sin sesgo | Tsai y Shi 2024 [8] | Metadatos y la página pública de su código: dos variantes corregidas de GWO para modificar un posible sesgo de la propuesta original | Si quitan $C$ del término de distancia y qué hacen con él; el texto no está en acceso abierto |
| Otro movimiento | Nadimi-Shahraki et al. 2021 [15] | Estrategia de movimiento por búsqueda basada en aprendizaje por dimensión | Memoria y distancia |
| PSO sin velocidad y QPSO | Kennedy 2003 [16] | PSO modificado al eliminar la fórmula de velocidad | Forma gaussiana y desviación igual a la distancia |
| PSO sin velocidad y QPSO | Sun et al. 2004 [17] | PSO con partículas de comportamiento cuántico, con un modelo de pozo de potencial delta | Ecuación del muestreo |
| Debate sobre metáforas y sesgo | Aranha et al. 2021 [18] | Carta que cuestiona las metaheurísticas basadas en metáforas | Menciones específicas de GWO |
| Debate sobre metáforas y sesgo | Camacho-Villalón et al. 2023 [19] | Su resumen sostiene que la única novedad de seis algoritmos con metáforas animales, entre ellos GWO por el título, son sus terminologías | Qué dicen específicamente de GWO |
| Debate sobre metáforas y sesgo | Kudela 2022 [5] | Algunas funciones de prueba frecuentes tienen su óptimo en el centro del dominio, lo que sesga el análisis | Qué hace GWO en esas funciones |

*Tabla 1. Trabajos cercanos agrupados por enfoque, lo que respalda el registro de citas y lo que no se les atribuye.*

**Planificaciones no lineales de $a$.** Varias variantes reemplazan la planificación lineal de $a$. Mittal et al. cuestionan el reparto mitad y mitad de la planificación lineal entre exploración y explotación [9]. Long et al. añaden un ajuste no lineal del parámetro de control junto con una ecuación de posición que usa la mejor posición personal y la global [10], y Rodríguez et al. usan un conjunto de funciones no lineales dentro de un esquema síncrono-asíncrono [11]. El registro solo respalda estas descripciones de resumen. Que cada una use una potencia de $t/T$, y qué forma exacta tenga, está pendiente de leer los textos. Nuestra planificación $a(t) = 2\bigl(1 - (t/T)^{\ln(t+1)}\bigr)$ es una ley de potencias con exponente $\ln(t+1)$ dentro de la familia $2\bigl(1 - (t/T)^k\bigr)$ (§3.3).

**Adaptación de parámetros por historial de éxitos.** En evolución diferencial, SHADE mantiene una memoria histórica de ajustes de parámetros de control que tuvieron éxito y la usa para guiar la elección de ajustes futuros [6]. JADE actualiza los parámetros de control de forma adaptativa [12], y L-SHADE parte de SHADE y añade una reducción lineal del tamaño de la población [13]. La memoria de LCGWO (M3, §3.3) toma sus piezas de SHADE. El texto de SHADE de 2013 no está en acceso abierto, así que las verificamos en el de L-SHADE, de los mismos autores, que describe la memoria de SHADE [13]: $H$ ranuras iniciadas en 0.5; cada individuo elige una ranura al azar; el factor $F$ sale de una Cauchy centrada en el valor de la ranura con escala 0.1, se recorta a 1 si pasa de 1 y se vuelve a sortear si es menor o igual que 0; los factores de los éxitos se combinan con una media de Lehmer ponderada por la mejora de aptitud; esa media sustituye el valor de una ranura que se recorre de forma circular, y si no hay éxitos la memoria no cambia. L-SHADE atribuye el recorte y el nuevo sorteo al procedimiento de JADE; el texto de JADE no se leyó, así que esa atribución queda PENDIENTE. El valor $H = 6$ que usa LCGWO es el que L-SHADE ajusta para su propio algoritmo, no un valor general. LCGWO aplica esa memoria de otra forma en tres puntos: guarda un solo valor para dos factores, $f_A$ y $f_C$, mientras que SHADE tiene una memoria para $F$ y otra para la tasa de cruce; solo vuelve a sortear cuando el factor es negativo, de modo que admite 0; y los factores escalan los coeficientes $A$ y $C$ de GWO, no la mutación de DE.

La adaptación del tamaño de paso a partir de los pasos exitosos tiene también antecedentes en las estrategias evolutivas; del lado de CMA-ES, el resumen de Hansen y Ostermeier describe la selección de pasos de mutación previos para favorecerlos en el futuro [20]. En GWO, Meidani et al. adaptan los parámetros de exploración y explotación a partir del historial de aptitud [2] (historial de aptitud, no de éxitos), y Zamani et al. usan parámetros de control autoadaptativos con memorias de élite [3]; la regla de Zamani et al. no se leyó en detalle.

El trabajo más cercano en GWO que leímos es el de Luo, Zhou y Hong [4]. Su memoria tiene las mismas piezas que la de SHADE: seis ranuras, una ranura al azar por individuo, una Cauchy de escala 0.1 recortada a 1, una media de Lehmer ponderada por la mejora y un puntero circular. La diferencia está en dónde se aplica y en cómo se actualiza. Luo et al. adaptan un coeficiente que reparte el paso entre el desplazamiento principal de GWO y una difusión de Lévy ortogonal; LCGWO adapta los factores de $A$ y $C$ y no tiene difusión. Sus ranuras empiezan en 1, las de LCGWO en 0.5. Al actualizar, Luo et al. promedian con igual peso el valor anterior de la ranura y el nuevo, mientras que LCGWO, como SHADE, lo sustituye. Además, su movimiento de GWO es el estándar, con $C$ dentro del término de distancia. Parte de sus ecuaciones no se leyó completa, y el promedio de la actualización se toma de la frase que lo describe. No hicimos una búsqueda sistemática, así que no afirmamos que LCGWO sea el primero en aplicar una memoria de éxitos a $A$ y $C$.

**Movimientos corregidos o sin sesgo.** Niu et al. reportan que el rendimiento de GWO empeora cuanto más lejos de 0 está el óptimo [7]. Akbari et al. reducen ese defecto al ignorar la jerarquía social de GWO [14]. Tsai y Shi presentan dos variantes corregidas de GWO para modificar un posible sesgo de la propuesta original, según la página pública de su código [8]. Es el trabajo más cercano al cambio de movimiento de LCGWO (M1), que saca $C$ del valor absoluto. Su texto no está en acceso abierto y no se leyó, así que no sabemos si sus variantes quitan $C$ del término de distancia. Si lo hacen, lo propio de M1 se reduce a conservar $C$ como factor positivo fuera de la distancia, con el multiplicador $A \cdot C$; si no, M1 se diferencia de ellas en el término de distancia. No afirmamos ninguna de las dos cosas. Nadimi-Shahraki et al. introducen una estrategia de movimiento por búsqueda basada en aprendizaje por dimensión [15].

**PSO sin velocidad y QPSO.** Kennedy modifica el PSO eliminando la fórmula de velocidad [16], y Sun et al. proponen un PSO con partículas de comportamiento cuántico y un modelo de pozo de potencial delta [17]. No afirmamos ninguna equivalencia ni parecido entre esos muestreadores y los operadores de GWO o de LCGWO: los resúmenes verificados no dan la forma del muestreo, y esa comparación queda pendiente de leer los textos.

**Metáforas y sesgo al centro.** Aranha et al. cuestionan las metaheurísticas basadas en metáforas propuestas, en sus palabras, sin una motivación clara más allá del deseo de publicar [18]. Camacho-Villalón, Dorigo y Stützle incluyen a GWO entre seis algoritmos con metáforas animales y sostienen que la única novedad de esos algoritmos son seis terminologías distintas [19]. Reconocemos esa crítica y por eso describimos a LCGWO en terminología estándar; el nombre identifica al algoritmo y no se le atribuye ningún papel explicativo. Lo que dicen específicamente sobre GWO está pendiente de leer el texto completo. Kudela muestra que algunas funciones de prueba de uso frecuente tienen su óptimo en el centro del dominio y que eso es un problema para el análisis de los métodos de cómputo evolutivo [5]; por eso las funciones desplazadas aparecen primero en este estudio.

### 2.3 Debilidades de GWO

Una debilidad solo se declara cuando tiene un soporte independiente de la propuesta. Una comparación con LCGWO no cuenta como soporte.

**W1: motivación algebraica de M1.** En GWO la distancia es $|C\,L - x|$. Si todo el espacio se traslada en $o$, $|C(L + o) - (x + o)| = |CL - x + (C - 1)\,o|$, que difiere de $|CL - x|$ en $(C - 1)\,o$ salvo cuando $C = 1$. Es la observación que motiva el cambio de M1. La presentamos como argumento de diseño y no como cifra (§3.3): su comprobación con trayectorias, la prueba unitaria de equivarianza, sigue pendiente, y no afirmamos que ese argumento demuestre un sesgo de GWO. Por otra parte, el resumen de Niu et al. reporta que el rendimiento de GWO empeora cuanto más lejos de 0 está el óptimo [7]; ese resumen no enuncia la causa del defecto. Kudela muestra además que el sesgo al centro es un problema real de los bancos de prueba [5]. Los resultados del artículo con óptimo en el origen son consistentes con W1, sin ser soporte independiente (§5.1.3, §5.4).

**H1: la fase de paso amplio depende del horizonte.** Con la planificación lineal, $a > 1$ si y solo si $t < T/2$, sea cual sea $T$. Con presupuesto fijo, el número de épocas $E$ varía entre perfiles. Esto describe una propiedad de GWO, no un defecto. Mittal et al. cuestionan el reparto mitad y mitad [9], pero el registro no respalda que esas variantes traten la dependencia del horizonte como una limitación. Lo formulamos como una hipótesis de diseño: la fase de paso amplio debería depender del horizonte. Es una motivación de diseño que este artículo no pone a prueba y no se declara como debilidad.

**H2: los coeficientes de paso podrían adaptarse al historial de éxitos.** Los coeficientes aleatorios $A$ y $C$ de GWO tienen una distribución fija en la implementación de referencia. Hay variantes de GWO con parámetros adaptativos [2, 3, 4]; en evolución diferencial, JADE adapta los parámetros de control [12] y SHADE lo hace con una memoria histórica de ajustes exitosos [6]. Esas citas muestran que la adaptación se ha explorado, pero ninguno de sus resúmenes declara la distribución fija de $A$ y $C$ como una limitación de GWO. La formulamos como motivación de diseño H2, que este artículo tampoco pone a prueba.

No consideramos debilidades de GWO ni la selección no codiciosa, porque el GWO comparado ya es codicioso, ni la metáfora, que es una crítica de presentación (§2.2).

### 2.4 Hueco

Los trabajos cercanos de §2.2, en lo que sus resúmenes permiten ver, proponen una variante de GWO y la evalúan como un todo; sus resúmenes no describen una comparación con GWO bajo distintas particiones $E \times P$ de un presupuesto fijo. No hicimos una búsqueda sistemática de la literatura, así que no afirmamos que ningún trabajo lo haga. No reclamamos novedad algorítmica. Lo que este artículo examina es la comparación de LCGWO completo, con sus tres cambios (la distancia con $C$ fuera del valor absoluto, la planificación de $a$ y la memoria de éxitos), frente a GWO con selección codiciosa, bajo 10 <!-- L:design:profiles --> particiones $E \times P$ de un presupuesto fijo de 50,000 <!-- L:design:nfe --> NFE. No atribuimos la diferencia a ningún componente. Lo presentamos como un estudio exploratorio y sin comparación con el estado del arte.

<!--
CLAIMS USADOS: C-01 (mirjalili2014gwo, demonstrated); C-42 (se enuncia como característica del GWO comparado, §3.3, sin cifras); C-04 (Kudela, citado como verified).
CITAS CON ESTADO DISTINTO DE verified (marcadas PENDIENTE en el texto): tsai2024corrections (pending, solo metadatos). niu2019defect pasó a verified (la causa del defecto sigue sin leerse).
ALCANCE: solo ILSMGWO frente a GWO (decisions/alcance_ilsmgwo_vs_gwo.md). H1 y H2 son motivaciones de diseño no probadas aquí; W1 queda como motivación algebraica.
PENDIENTES CREADOS:
- PENDIENTE: texto completo de tsai2024corrections | curador.
- PENDIENTE: causa del defecto en niu2019defect | curador.
- PENDIENTE: forma exacta de a en mittal2016modified, long2018inspired y rodriguez2021group | curador.
- PENDIENTE: qué dicen camacho2023exposing y aranha2022metaphor sobre GWO en específico | curador.
- PENDIENTE: forma del muestreo de kennedy2003bare y sun2004qpso | curador.
- PENDIENTE: prueba unitaria de equivarianza (C-07, C-08) | orquestador.
- PENDIENTE: regla de adaptación de zamani2026egwo | curador.
- PENDIENTE: texto de JADE (origen de la Cauchy y de la media de Lehmer) y texto original de SHADE 2013 | curador.
- Lectura de fuentes 2026-12-16: citations/lectura_fuentes_2026-12-16.md (L-SHADE y Luo et al. leídos; Tsai y Shi, SHADE 2013 y JADE sin acceso abierto).
PROPUESTAS DE NUEVOS CLAIMS (no afirmados en el texto):
- Propuesta: "Con selección codiciosa, el GWO comparado es insensible a transformaciones monótonas de f" (mechanism, nivel 2).
Correcciones del revisor (2026-12-16): hipótesis renombradas H1 (horizonte) y H2 (historial de éxitos); W1 'consistente, sin ser soporte independiente'. tanabe2013shade y zhang2009jade son verified en el log.
-->


---

## 3. Método propuesto: LCGWO

Esta sección describe el algoritmo tal como está implementado, en terminología estándar de optimización. Los mecanismos propios de LCGWO son tres cambios sobre el GWO con selección codiciosa que se define en §3.3. LCGWO significa *Log-Cauchy GWO*: el nombre recoge dos de sus operadores, la planificación logarítmica de $a$ (M2) y el muestreo de Cauchy de la memoria de éxitos (M3); no nombra el tercer cambio, el término de distancia (M1), y no se le atribuye ningún papel explicativo. En el código y en los datos de las corridas el algoritmo conserva su nombre interno anterior, `ILSMGWO`; los dos nombres designan el mismo algoritmo. Las tres mejores soluciones de la población son las guías (§2.1). En el código no hay jerarquía entre ellas: las tres pesan igual.

### 3.1 Visión general

LCGWO es una variante de GWO. En cada época toma las tres mejores soluciones como guías, muestrea un punto alrededor de cada guía con una dispersión proporcional a la distancia entre el individuo y el guía, promedia los tres puntos, recorta el resultado a la caja y acepta el hijo solo si mejora a su padre. Las tres diferencias con el GWO de referencia son estas:

- **M1, distancia con C fuera del valor absoluto.** M1 apunta a W1 (§2.3), un argumento algebraico sobre cómo el término de distancia de GWO cambia ante una traslación. W1 no se comprobó con trayectorias (§3.6); su contexto en la literatura está en §2.3.
- **M2, planificación de a con exponente ln(t + 1).** M2 apunta a H1 (§2.3), una motivación de diseño no probada aquí y no una debilidad declarada: la fase de paso amplio debería depender del horizonte E. Con la planificación lineal esa fase ocupa la mitad de las épocas sea cual sea E.
- **M3, memoria de éxitos para un único multiplicador de paso.** M3 apunta a H2 (§2.3), también una motivación de diseño no probada aquí: los coeficientes aleatorios de GWO tienen una distribución fija y podrían adaptarse con el historial de éxitos, como en SHADE [6].

M2 y M3 actúan sobre el mismo multiplicador de paso: a(t) es un controlador en lazo abierto, fijado de antemano, y M_f es un controlador en lazo cerrado, retroalimentado por los éxitos. El diseño experimental de §4 compara LCGWO completo con GWO. No atribuimos la diferencia entre los dos a ningún componente: el efecto esperado de cada mecanismo es solo una motivación de diseño, que este artículo no pone a prueba. Lo que muestran los datos está en §5.

### 3.2 Notación y parámetros

Para el individuo $i$, el guía $j \in \{1,2,3\}$ y la coordenada $d \in \{1,\dots,D\}$: $x_i \in \mathbb{R}^D$ es la posición actual, $L_j$ el guía $j$ (las tres mejores posiciones de la población actual, en orden estable), $r_1, r_2 \sim U(0,1)$ números aleatorios independientes por $(i,j,d)$, y $t$ la época de evolución, con $t = 1,\dots,T$. Ningún parámetro se ajustó: ni con irace ni con un análisis de sensibilidad, y los valores son los mismos en todos los problemas.

| Símbolo | Significado | Rango | Valor usado | Origen |
|:--|:--|:--|:--|:--|
| $P$ | Tamaño de la población | entero ≥ 3 | por perfil; $E \cdot P$ = 50,000 <!-- L:design:nfe --> en los 10 <!-- L:design:profiles --> perfiles $(E, P)$ | Elección de diseño fija (factor del diseño, no ajustado) |
| $E$ | Épocas, contando la inicialización | entero ≥ 2 | por perfil | Elección de diseño fija |
| $T$ | Horizonte de las planificaciones | $T = \max(E-1, 1)$ | $E - 1$ | Elección de diseño fija, igual en GWO y en LCGWO |
| Guías | Número de guías | — | 3 | Heredado de GWO |
| $a(t)$ | Factor global de paso | $[0, 2]$ | ecuación (5) | Elección de diseño fija (M2) |
| $H$ | Ranuras de la memoria $M_f$ | entero ≥ 1 (en el código, 0 equivale a $H = P$) | 6 <!-- L:design:memory-H --> | Elección de diseño fija; PENDIENTE de atribución de origen <!-- resp: curador --> |
| $M_f[k]$ | Ranura $k$ de la memoria | $[0, 1]$ | valor inicial 0.5 | Elección de diseño fija: con $f_A = f_C = 0.5$ se recuperan las distribuciones de $A$ y $C$ de GWO |
| Escala de Cauchy | Escala del muestreo de $f_A$ y $f_C$ | — | 0.1 <!-- L:design:cauchy-scale --> | Elección de implementación; PENDIENTE de atribución de origen <!-- resp: curador --> |
| Tope de $f$ | Truncamiento de $f_A$ y $f_C$ | — | $f \le 1$; se remuestrea si $f < 0$ | Elección de diseño fija |
| Constantes de $A$ y $C$ | Escalas de los coeficientes | — | 2 en $A$, 4 en $C$ | Elección de diseño fija (con $f = 0.5$ equivalen a las de GWO) |
| NFE | Presupuesto de evaluaciones | — | 50,000 <!-- L:design:nfe --> | Elección de diseño fija, igual para todos los algoritmos |

*Tabla 2. Símbolos, rangos, valores usados y origen de cada parámetro de LCGWO.*

### 3.3 Mecanismos

**GWO de referencia.** El algoritmo base es el GWO de Mirjalili, Mirjalili y Lewis [1] <!-- C:C-01 --> en la implementación del laboratorio, con dos precisiones que importan para la comparación (§3.7). Este GWO usa selección codiciosa, como la colección de cmenlab, y un horizonte $T = E - 1$, de modo que $a$ llega a 0 en la última actualización. No es el GWO canónico <!-- C:C-42 -->. Por época $t = 1,\dots,T$:

$$a_{\mathrm{GWO}}(t) = 2 - \frac{2t}{T}, \qquad T = E - 1 \tag{1}$$

$$A = a\,(2 r_1 - 1), \qquad C = 2 r_2 \tag{2}$$

$$Y_{j,d} = L_{j,d} - A\,\bigl|\,C\,L_{j,d} - x_{i,d}\,\bigr|, \qquad x_i' = \operatorname{clip}\!\Bigl(\tfrac{1}{3}\textstyle\sum_{j=1}^{3} Y_j,\ lb,\ ub\Bigr) \tag{3}$$

$$x_i \leftarrow x_i' \ \text{ si } f(x_i') < f(x_i); \qquad x_i \ \text{ en otro caso} \tag{4}$$

**M2: planificación de $a$.** LCGWO sustituye la ecuación (1) por una potencia de $t/T$ cuyo exponente depende de la época:

$$a(t) = 2\left(1 - \left(\frac{t}{T}\right)^{\ln(t+1)}\right), \qquad t = 1,\dots,T \tag{5}$$

Es una ley de potencias con exponente $\ln(t+1)$. Pertenece a la familia $2\bigl(1 - (t/T)^k\bigr)$; el término $\ln(t+1)$ se usa para que $a > 0$ en $t = 1$. Con la planificación lineal, $a > 1$ si y solo si $t < T/2$, sea cual sea $T$. Con la ecuación (5) la fracción de épocas con $a > 1$ depende de $E$: es 67 % <!-- L:sched-a-gt1-pct:10 --> con $E = 10$ y 92 % <!-- L:sched-a-gt1-pct:5000 --> con $E = 5000$, frente a la mitad con la lineal <!-- C:C-13 -->. La 3 da el valor para los 10 perfiles y la 1 muestra las curvas. En el último 20 % de las actualizaciones, el valor medio de $a$ de LCGWO es 1.066 <!-- L:sched-last20:ILSMGWO:5000 --> con $E = 5000$ y 0.228 <!-- L:sched-last20:ILSMGWO:10 --> con $E = 10$; el de la planificación lineal de GWO es 0.200 <!-- L:sched-last20:GWO:5000 --> y 0.111 <!-- L:sched-last20:GWO:10 -->, respectivamente <!-- C:C-71 -->.

| $E$ | $T = E - 1$ | Épocas con $a > 1$ (%) | $a(1)$ |
|--:|--:|--:|--:|
| 10 | 9 | 67 <!-- L:sched-a-gt1-pct:10 --> | 1.564 <!-- L:sched-a-first:10 --> |
| 25 | 24 | 79 <!-- L:sched-a-gt1-pct:25 --> | 1.779 <!-- L:sched-a-first:25 --> |
| 50 | 49 | 82 <!-- L:sched-a-gt1-pct:50 --> | 1.865 <!-- L:sched-a-first:50 --> |
| 100 | 99 | 85 <!-- L:sched-a-gt1-pct:100 --> | 1.917 <!-- L:sched-a-first:100 --> |
| 200 | 199 | 87 <!-- L:sched-a-gt1-pct:200 --> | 1.949 <!-- L:sched-a-first:200 --> |
| 250 | 249 | 88 <!-- L:sched-a-gt1-pct:250 --> | 1.956 <!-- L:sched-a-first:250 --> |
| 500 | 499 | 89 <!-- L:sched-a-gt1-pct:500 --> | 1.973 <!-- L:sched-a-first:500 --> |
| 1000 | 999 | 90 <!-- L:sched-a-gt1-pct:1000 --> | 1.983 <!-- L:sched-a-first:1000 --> |
| 2000 | 1999 | 91 <!-- L:sched-a-gt1-pct:2000 --> | 1.990 <!-- L:sched-a-first:2000 --> |
| 5000 | 4999 | 92 <!-- L:sched-a-gt1-pct:5000 --> | 1.995 <!-- L:sched-a-first:5000 --> |

*Tabla 3. Forma de la ecuación (5) según el número de épocas $E$ (cálculo directo de la fórmula, sin corridas; la planificación lineal da la mitad de las épocas con $a > 1$ en todos los casos).*

![Factor global de paso a(t) de LCGWO para cuatro horizontes y de GWO (lineal), en función de la iteración normalizada t/T](figures/fig_schedule.png)

*Figura 1. Planificación de $a$ de la ecuación (5) con $T = 9, 99, 999$ y $4999$ (azul) y planificación lineal de la ecuación (1) (naranja, discontinua). La línea horizontal marca $a = 1$. Curvas calculadas con la fórmula; no hay pruebas estadísticas ni corridas. Con $T = 9$ la curva empieza en $t/T = 1/9$, porque $t$ parte de 1.*

El efecto esperado de M2 es una motivación de diseño (H1): prolongar la fase de paso amplio con horizontes largos. No la ponemos a prueba.

**M1: distancia con $C$ fuera del valor absoluto.** El movimiento de LCGWO es

$$Y_{j,d} = L_{j,d} - A\,C\,\bigl|\,L_{j,d} - x_{i,d}\,\bigr|, \qquad x_i' = \operatorname{clip}\!\Bigl(\tfrac{1}{3}\textstyle\sum_{j=1}^{3} Y_j,\ lb,\ ub\Bigr) \tag{6}$$

con $A$ y $C$ como en el código (ecuación (8)). Frente a la ecuación (3), el término de distancia pasa de $|C L_j - x|$ a $|L_j - x|$, y $C$ queda como factor positivo fuera del valor absoluto: el multiplicador de paso pasa de $A$ a $\kappa = A\,C$. Con $f_A = f_C = 0.5$ las distribuciones de $A$ y $C$ son las de la ecuación (2).

La diferencia tiene una consecuencia algebraica que presentamos como argumento de diseño y no como propiedad comprobada. Sea $o$ una traslación. En GWO, $|C(L + o) - (x + o)| = |CL - x + (C - 1)\,o|$, que difiere de $|CL - x|$ en $(C - 1)\,o$ salvo cuando $C = 1$ (ese es el argumento de W1). En LCGWO, $|(L + o) - (x + o)| = |L - x|$. Con los mismos números aleatorios, y la inicialización uniforme y el recorte trasladados junto con la caja, el argumento indica que $x_i'$ se traslada en $o$ (equivarianza a traslaciones, en aritmética exacta y con la caja trasladada; §3.6). No hay prueba unitaria de trayectorias, así que no afirmamos que el código cumpla esa propiedad. El movimiento no es invariante a rotaciones, porque los factores son por coordenada, igual que en GWO.

El valor absoluto de la ecuación (6) no cambia la ley de $Y_j$ dado $x$: $A$ es simétrico en torno a 0 e independiente de $C$ y de $x$, así que $-A\,C\,|L_j - x|$ y $A\,C\,(x - L_j)$ tienen la misma distribución (derivación nuestra, sin comprobación numérica). Como $r_1$ y $r_2$ son independientes por $(i,j,d)$, cada $Y_{j,d}$ es un punto aleatorio en una caja alineada con los ejes, centrada en $L_{j,d}$ y con un semiancho proporcional a $|L_{j,d} - x_{i,d}|$, con un factor independiente por coordenada; no está sobre la recta que pasa por el guía y el individuo. El hijo es el promedio de tres puntos así. No afirmamos novedad para este movimiento. Se diferencia del término de GWO únicamente por la posición de $C$. El trabajo cercano que modifica ese término es Tsai y Shi (2024) [8]. Si ese trabajo ya quita $C$ de dentro de la distancia, lo propio de LCGWO se reduce a conservar $C$ como factor positivo fuera de ella, con el multiplicador $A \cdot C$.

**M3: memoria de éxitos de un único multiplicador.** LCGWO mantiene una memoria $M_f$ de $H$ ranuras. Cada individuo elige una ranura al azar y muestrea de ella dos factores:

$$k_i \sim U\{1,\dots,H\}, \qquad f_{A,i} = \operatorname{RandC}(M_f[k_i]), \quad f_{C,i} = \operatorname{RandC}(M_f[k_i]) \tag{7}$$

donde $\operatorname{RandC}(m) = \min(1, f)$ con $f \sim \mathrm{Cauchy}(m, 0.1)$, remuestreada mientras $f < 0$. Los dos factores usan la misma ranura $k_i$ y muestras independientes. Entran en los coeficientes de la ecuación (6):

$$A = 2 f_{A,i}\, a(t)\,(2 r_1 - 1), \qquad C = 4 f_{C,i}\, r_2, \qquad \kappa = A\,C = 8 f_{A,i} f_{C,i}\, a(t)\,(2 r_1 - 1)\, r_2 \tag{8}$$

Después de la selección, sea $S = \{\, i : f(x_i') < f(x_i) \,\}$ el conjunto de éxitos y $\Delta_i = |f(x_i) - f(x_i')|$ la mejora del éxito $i$, calculada con el valor del padre antes de reemplazarlo. Si $S$ no está vacío, los pesos son $w_i = \Delta_i / \sum_{l \in S} \Delta_l$ (y $w_i = 1/|S|$ si esa suma no es finita o no es positiva). Los $f_{A,i}$ y los $f_{C,i}$ de los éxitos se juntan en un solo vector, cada uno con peso $w_i / 2$, y la memoria se actualiza con su media de Lehmer ponderada:

$$M_f[s] \leftarrow \frac{\sum_{i \in S} \tfrac{w_i}{2}\left(f_{A,i}^2 + f_{C,i}^2\right)}{\sum_{i \in S} \tfrac{w_i}{2}\left(f_{A,i} + f_{C,i}\right)}, \qquad s \leftarrow (s \bmod H) + 1 \tag{9}$$

La actualización se hace solo si hay éxitos y el denominador es mayor que 0. En otro caso la memoria y el puntero $s$ no cambian. La ranura se sobrescribe y no hay valor terminal: $f = 0$ es admisible.

La regla se inspira en la adaptación de parámetros de control por historial de éxitos de SHADE [6]. La memoria de $H$ ranuras iniciadas en 0.5, la ranura aleatoria por individuo, el muestreo de Cauchy de escala 0.1 recortado a 1, la media de Lehmer ponderada por la mejora y la escritura circular son las piezas de la memoria de SHADE tal como la describe L-SHADE [13]; $H = 6$ es el valor que L-SHADE ajusta. LCGWO difiere en que guarda un solo valor para $f_A$ y $f_C$ y en que solo vuelve a sortear valores negativos (§2.2). La regla se aplica a un único multiplicador de paso, dentro del muestreo guiado por cada guía. LCGWO no es L-SHADE: es una variante de GWO y no tiene reducción de población. Luo, Zhou y Hong usan en GWO una memoria con las mismas piezas para adaptar el coeficiente que reparte el paso entre el desplazamiento principal y una difusión de Lévy ortogonal [4]; LCGWO no tiene difusión, adapta $A$ y $C$, empieza en 0.5 en lugar de 1 y sustituye el valor de la ranura en lugar de promediarlo con el anterior (§2.2). Que la memoria adapte $A$ y $C$ significa que adapta su producto $\kappa$ por medio de $f_A f_C$. El efecto esperado de M3 es una motivación de diseño (H2): ajustar el paso al estado de la búsqueda. No la ponemos a prueba, y tampoco aislamos la relación entre M2 y M3.

**Selección codiciosa y recorte.** La selección es la ecuación (4), uno a uno y estricta: el hijo reemplaza al padre solo si lo mejora. Con ella, la población conserva la mejor posición encontrada por cada individuo. Esta regla es la del GWO comparado y no es una contribución de este trabajo. El recorte es $\operatorname{clip}(y, lb, ub) = \min(\max(y, lb), ub)$ por coordenada, también igual en los dos algoritmos.

### 3.4 Pseudocódigo

```
Algoritmo 1: LCGWO
Entrada: f, caja [lb, ub] en R^D, tamaño de población P, épocas E (E·P = NFE), H
Salida: la mejor solución de la población y su valor f

 1  T <- max(E - 1, 1)
 2  X <- InicializaUniforme(P, lb, ub);  F <- evalúa(X)            // P evaluaciones, cuentan en el NFE
 3  M_f[1..H] <- 0.5;  s <- 1
 4  para t = 1, ..., T hacer                                       // el único paro es el tope exacto de NFE
 5      a <- Planificación(t, T)                                   // ecuación (5)
 6      ordena X por F con orden estable; L_1, L_2, L_3 <- las tres mejores posiciones
 7      (f_A, f_C) <- MuestreaFactores(M_f)                        // ecuación (7)
 8      para cada individuo i, guía j y coordenada d hacer
 9          r1, r2 <- U(0, 1) independientes
10          A <- 2 f_A[i] a (2 r1 - 1);  C <- 4 f_C[i] r2          // ecuación (8)
11          Y_j[d] <- L_j[d] - A C |L_j[d] - X[i][d]|              // ecuación (6)
12      fin para
13      hijo_i <- recorta( (Y_1 + Y_2 + Y_3) / 3, lb, ub )         // pesos iguales
14      Fh <- evalúa(hijos)                                        // P evaluaciones
15      éxitos S <- { i : Fh[i] < F[i] }
16      mejoras[i] <- F[i] - Fh[i] para i en S                     // antes de reemplazar al padre
17      X[i] <- hijo_i;  F[i] <- Fh[i] para i en S                 // selección codiciosa, ecuación (4)
18      ActualizaMemoria(M_f, s, S, f_A, f_C, mejoras)             // ecuación (9)
19  fin para
20  devuelve la mejor posición de X y su valor

Subrutina Planificación(t, T)
 1  devuelve 2 (1 - (t / T)^ln(t + 1))

Subrutina MuestreaFactores(M_f)
 1  para cada individuo i: k_i <- entero uniforme en {1, ..., H}
 2  para cada i: f_A[i] <- RandC(M_f[k_i]);  f_C[i] <- RandC(M_f[k_i])   // misma ranura, muestras independientes
 3  devuelve (f_A, f_C)

Subrutina RandC(m)
 1  f <- m + 0.1 · Cauchy estándar
 2  mientras f < 0: vuelve a muestrear ese f
 3  devuelve min(f, 1)

Subrutina ActualizaMemoria(M_f, s, S, f_A, f_C, mejoras)
 1  si S está vacío: sale
 2  suma <- Σ mejoras[i] para i en S                                // mejoras[i] = Δ_i, ya calculadas
 3  w_i <- mejoras[i] / suma si suma es finita y > 0; en otro caso w_i <- 1 / |S|
 4  valores <- {f_A[i]} ∪ {f_C[i]} para i en S;  pesos <- w_i / 2, repetidos para f_A y f_C
 5  den <- Σ pesos · valores
 6  si den > 0:
 7      M_f[s] <- Σ pesos · valores^2 / den                        // media de Lehmer ponderada
 8      s <- s mod H + 1
```

La elección de guías y la selección usan solo comparaciones; ni ellas ni el recorte consumen números aleatorios. Si $T = 1$ el bucle corre una vez. GWO es el mismo algoritmo con las líneas 3, 7, 16 y 18 eliminadas, $A \leftarrow a(2 r_1 - 1)$, $C \leftarrow 2 r_2$, la distancia $|C L_j[d] - X[i][d]|$ y la planificación lineal de la ecuación (1).

### 3.5 Diferencias frente a GWO

| Componente | GWO | LCGWO | W_i |
|:--|:--|:--|:--|
| Guías | Las 3 mejores soluciones, con pesos iguales | Igual | — |
| Horizonte | $T = E - 1$ | Igual | — |
| Selección | Codiciosa, uno a uno, estricta | Igual | — |
| Inicialización y límites | Uniforme en la caja; recorte | Igual | — |
| Término de distancia | $\lvert C\,L_j - x \rvert$, con $C$ dentro | $\lvert L_j - x \rvert$, con $C$ como factor positivo fuera | W1 |
| Multiplicador de paso | $A = a(2r_1 - 1)$; la dispersión de $C$ está dentro de la distancia | $\kappa = A\,C = 8 f_A f_C\, a\,(2r_1 - 1)\, r_2$ | W1 |
| Planificación de $a$ | Lineal, $2 - 2t/T$ | $2(1 - (t/T)^{\ln(t+1)})$ | H1 |
| Coeficientes $A$ y $C$ | Distribución fija | Escalados por $f_A$ y $f_C$, muestreados de $M_f$ | H2 |
| Memoria | Ninguna | $M_f$ con $H$ ranuras, ranura aleatoria por individuo, Cauchy de escala 0.1 y media de Lehmer ponderada | H2 |
| Traslaciones | El término $\lvert C\,L_j - x \rvert$ cambia con la traslación en $(C - 1)\,o$ (argumento algebraico, sin prueba de trayectorias) | El término $\lvert L_j - x \rvert$ no cambia con la traslación (argumento algebraico, sin prueba de trayectorias) | W1 |
| Transformaciones monótonas de $f$ | Solo usa comparaciones | Los pesos de la memoria usan $\lvert \Delta f \rvert$, así que depende de la escala de $f$ | — |
| Interacción de controladores | $a$ lineal, sin retroalimentación | $a(t)$ en lazo abierto y $M_f$ en lazo cerrado sobre el mismo multiplicador | H1 × H2 |

*Tabla 4. Diferencias entre el GWO de referencia (con selección codiciosa y $T = E - 1$) y LCGWO, y debilidad o hipótesis a la que apunta cada una.*

### 3.6 Manejo de límites y sesgo

**Límites.** Los hijos se recortan a la caja con la función $\operatorname{clip}$ de §3.3 y después pasan por la selección codiciosa. La población inicial es uniforme en la caja. GWO y LCGWO usan el mismo par recorte y selección. No hay reparación evaluada, búsqueda local ni reinicio, así que todas las evaluaciones cuentan en el NFE.

**Sesgo al origen y al centro: qué se comprobó.**

1. **Por inspección de la fórmula.** El término de distancia de la ecuación (6) no contiene el origen. El de GWO, $|C\,L_j - x|$ con $C \sim U(0, 2)$, sí: $C\,L_j$ escala la posición del guía respecto del origen.
2. **Argumento algebraico, sin comprobación con trayectorias.** La equivarianza a traslaciones de §3.3, que valdría en aritmética exacta, con la inicialización y el recorte trasladados junto con la caja, y sin la salvedad del redondeo de punto flotante.

**Qué no se comprobó.**

- La prueba empírica de la equivarianza no está hecha: PENDIENTE: prueba unitaria con la misma semilla, $f(x)$ frente a $f(x - o)$ y caja trasladada, con trayectorias iguales para LCGWO y distintas para GWO con $C \neq 1$ <!-- resp: orquestador -->. Sin ella no se afirma que el código cumple la propiedad.
- La suite desplazada no la comprueba. Se define $f_s(x) = f(x - o)$ con la **misma** caja, y la inicialización y el recorte dependen de la caja. Esa suite mide la sensibilidad a la ubicación del óptimo respecto del origen y del centro de la caja, es decir, el sesgo al origen. Que se mida sesgo al origen no prueba invarianza: la invarianza solo se afirma analíticamente, en aritmética exacta y con la caja desplazada.
- La comprobación empírica del sesgo al centro es la comparación de la misma función sin desplazar y desplazada (análisis *post hoc* AP3, §5). Esa comparación mide una diferencia de resultados y no la propiedad del operador.
- Los resultados de math con el óptimo en el origen son consistentes con el sesgo al origen de GWO. No se leen como evidencia de calidad de ninguno de los dos algoritmos y no se suman sin separar por grupo de ubicación del óptimo (§5).
- No se atribuye la ganancia de LCGWO en las funciones desplazadas a la invarianza ni a ningún otro componente: este artículo compara el algoritmo completo con GWO y no separa sus tres cambios.

**Alcance de la propiedad.** El argumento algebraico de §3.3 es de traslaciones. Aparte, $|\cdot|$ es homogéneo ante escalas positivas por coordenada alrededor del origen, y eso vale también para GWO, así que el escalamiento alrededor del origen no distingue a LCGWO de GWO. El movimiento no es invariante a rotaciones. Por los pesos $|\Delta f|$ de la ecuación (9), LCGWO pierde la invarianza a transformaciones monótonas de $f$ que sí tiene el GWO comparado.

### 3.7 Complejidad por iteración e implementación

**Complejidad por época.** Cada época evalúa $P$ hijos. Sin contar el costo de $f$, el movimiento de la ecuación (6) cuesta $O(P \cdot D)$, porque cada individuo recorre 3 guías y $D$ coordenadas. La selección y el recorte cuestan $O(P \cdot D)$. Elegir los guías implica ordenar la población, $O(P \log P)$, igual que en GWO. LCGWO añade a eso el muestreo de $f_A$ y $f_C$, $O(P)$ por época, y la actualización de la ecuación (9), $O(|S|) \le O(P)$. La memoria ocupa $O(H)$ de espacio y $O(H)$ de inicialización, con $H = 6$ <!-- L:design:memory-H --> fijo, sin dependencia de $P$ ni de $D$. En total LCGWO cuesta $O(P \cdot D)$ por época más $O(H)$, el mismo orden que GWO. No se midió el costo en tiempo de pared y no se hace ninguna afirmación de costo en este trabajo.

**Declaración del GWO comparado.** El GWO de §3.3 es una reimplementación que hereda el núcleo de actualización de la biblioteca experimental cmenlab. Frente al GWO de la colección (la implementación de referencia de la biblioteca), que ya usa selección codiciosa y $a = 2 - 2(e+1)/E$ con $E$ el número de épocas, la única diferencia es el horizonte $T = E - 1$. Frente al GWO de Mirjalili et al. [1] la diferencia es la selección codiciosa del padre y el hijo, heredada de la colección y compartida con LCGWO, de modo que la diferencia entre los dos brazos no proviene de la selección. No se validó contra un código de referencia: PENDIENTE: decisión de si se valida el GWO contra código de referencia <!-- resp: orquestador -->.

**Implementación.** Python, con cmenpy y cmenlab; los núcleos numéricos están precompilados. LCGWO y GWO corresponden a las clases de LCGWO y de GWO del commit 2145c99 <!-- L:design:commit-v4 -->, que es el de la corrida original (v4). Las versiones son Python 3.13.15 <!-- L:design:python -->, cmenpy 2026b2 <!-- L:design:pkg:cmenpy --> y cmenlab 2026a0 <!-- L:design:pkg:cmenlab -->; las demás están en §4.6. El repositorio: PENDIENTE: URL del repositorio. Los valores efectivos del diseño, entre ellos las semillas 1000-1029 <!-- L:design:seeds --> y la semilla de desplazamiento 2027 <!-- L:design:shift-seed -->, se declaran en §4. La documentación interna de la clase de LCGWO en el código de la corrida afirma que la búsqueda es «invariant» a traslaciones, que la memoria adaptativa «is L-SHADE's» y, en el comentario sobre el tamaño de la memoria, que «L-SHADE uses 6». Este texto no usa ninguna de las tres afirmaciones: la equivarianza no está comprobada (§3.6) y la atribución de la memoria y de $H$ está PENDIENTE (§3.2). En esos puntos prevalece el texto del artículo sobre esa documentación interna, y el código se publica tal como se ejecutó en el commit indicado.

<!--
CLAIMS USADOS: C-01 (demonstrated), C-13 (demonstrated), C-71 (demonstrated; valor medio de a en el último 20 % de las actualizaciones, ids sched-last20:*), C-42 (se escribe solo como enunciado de diseño sobre la implementación).
Derivaciones sin cifras, no afirmadas como claim: C-02, C-07 (pending), equivalencia en distribución del movimiento (C-46, pending). C-08 (pending) no se afirma.
ALCANCE: solo ILSMGWO frente a GWO de la corrida original v4 (decisions/alcance_ilsmgwo_vs_gwo.md). M1 a M3 se describen sin atribuirles efecto; H1 y H2 son motivaciones de diseño no probadas.

PENDIENTES creados:
- PENDIENTE: clave Tsai y Shi 2024 | curador
- Luo, Zhou y Hong 2026 leído el 2026-12-16 (citations/lectura_fuentes_2026-12-16.md)
- PENDIENTE: pasaje de L-SHADE que confirme H = 6 | curador
- PENDIENTE: prueba unitaria de equivarianza (misma semilla, f(x) frente a f(x - o), caja trasladada) | orquestador
- PENDIENTE: decisión de si se valida el GWO contra código de referencia | orquestador
- PENDIENTE: URL del repositorio | orquestador
- Citas con estado distinto de verified en el registro: ninguna en esta sección (tanabe2013shade y zhang2009jade son verified; el PENDIENTE de tsai2024corrections está en otras secciones).

Propuestas de nuevos claims (no afirmados en el texto):
- Equivarianza a traslaciones del movimiento de ILSMGWO como propiedad algebraica (C-07), hasta que exista la prueba unitaria.
- Orden asintótico de la complejidad por época (O(P·D) más O(H)) como claim de mecanismo.
Correcciones del revisor (2026-12-16): H1-H2 renombradas; tanabe2013shade sin PENDIENTE (verified); 'mecanismos propios'; 'ecuación (2)'.
-->


---

## 4. Diseño experimental

Este estudio es exploratorio. Compara LCGWO con GWO sobre las suites de §4.2 y 10 <!-- L:design:profiles --> particiones del mismo presupuesto. La prueba por problema es la original del barrido de corridas v4, y los análisis AP1, AP2 y AP3 son *post hoc*, como se declara en §4.5 y §4.7. El estudio no incluye algoritmos del estado del arte ni variantes cercanas de GWO, y ningún algoritmo se ajustó. Las desviaciones de la buena práctica se reúnen en §4.7.

### 4.1 Preguntas de investigación (*post hoc*)

Formulamos cinco preguntas, cada una ligada al análisis que la contesta. Son *post hoc* (§4.5 y §4.7): orientan la lectura y no son hipótesis confirmatorias. Ninguna presupone la dirección del resultado, y ninguna atribuye una diferencia a un componente de LCGWO: el algoritmo se compara completo. La etiqueta P-H distingue estas preguntas de los análisis *post hoc* AP1 y AP2 de §4.5.

| Etiqueta | Pregunta | Análisis |
|---|---|---|
| P-H1 | ¿LCGWO difiere de GWO en el valor final por problema, dentro de cada bloque suite × D × perfil? | Prueba original (§4.5.1); W/T/L por bloque |
| P-H2 | ¿La diferencia se sostiene a nivel suite, con el problema como unidad? | AP2 |
| P-H3 | ¿La diferencia cambia con la ubicación del óptimo respecto del origen? | Suite desplazada; math por grupo de ubicación del óptimo; comparación AP3 |
| P-H4 | ¿La diferencia cambia con la partición E × P del presupuesto de 50,000 <!-- L:design:nfe --> evaluaciones? | La misma prueba, leída perfil por perfil. No se contrasta una interacción perfil × algoritmo (queda como pendiente). |
| P-H5 | ¿Cómo se ven los dos algoritmos a lo largo del presupuesto? | AP1 (ECDF y AUC, descriptivo) |

*Tabla 5. Preguntas post hoc y los análisis que las contestan.*

### 4.2 Suites de problemas

Las suites se presentan en el orden en que se reportan: desplazadas, CEC2014, matemáticas sin desplazar e ingeniería. Todas minimizan. En ninguna se calcula una agregación sobre D que sirva como prueba: cada resultado es por suite × D × perfil.

| D | Desplazadas | CEC2014 | Matemáticas sin desplazar |
|---|---|---|---|
| 10 | 11 <!-- L:count:problems:shifted:10D --> | 30 <!-- L:count:problems:cec:10D --> | 36 <!-- L:count:problems:math:10D --> |
| 20 | 11 <!-- L:count:problems:shifted:20D --> | 30 <!-- L:count:problems:cec:20D --> | 36 <!-- L:count:problems:math:20D --> |
| 30 | 11 <!-- L:count:problems:shifted:30D --> | 30 <!-- L:count:problems:cec:30D --> | 35 <!-- L:count:problems:math:30D --> |
| 50 | 11 <!-- L:count:problems:shifted:50D --> | 30 <!-- L:count:problems:cec:50D --> | 35 <!-- L:count:problems:math:50D --> |
| 80 | 11 <!-- L:count:problems:shifted:80D --> | no se usa | 33 <!-- L:count:problems:math:80D --> |
| 100 | no se usa | 30 <!-- L:count:problems:cec:100D --> | no se usa |
| 120 | 11 <!-- L:count:problems:shifted:120D --> | no se usa | 32 <!-- L:count:problems:math:120D --> |
| Total (problemas × D) | 66 <!-- L:count:problems:shifted --> | 150 <!-- L:count:problems:cec --> | 207 <!-- L:count:problems:math --> |

*Tabla 6. Número de funciones por suite y dimensión, en las celdas de la prueba principal. "No se usa": la suite no se corrió en esa D.*

Ingeniería usa 21 <!-- L:rs:problems:eng --> problemas de dimensión propia cada uno, sin variar D.

#### 4.2.1 Desplazadas

- **Construcción.** Partimos de 11 <!-- L:design:shifted-base-functions --> funciones base: Sphere, Rastrigin y Rosenbrock son clases propias de la biblioteca experimental cmenlab, y las otras 8 vienen de opfunu [opfunu]: Ackley01, Alpine01, ChungReynolds, Csendes, DixonPrice, Griewank, Salomon y Zacharov. Cada una se evalúa en todas las dimensiones de desplazadas de la Tabla 6, lo que da 66 <!-- L:count:problems:shifted --> problemas. La función desplazada es $f_s(x) = f(x - o)$, con $o_d \sim U(0.8\,l_d,\; 0.8\,u_d)$ y semilla de desplazamiento 2027 <!-- L:design:shift-seed -->. Si $x^* + o$ cae fuera de la caja, las coordenadas afectadas se vuelven a sortear. La caja $[l, u]$ **no** se desplaza: conserva los límites de la función base. Las funciones no se rotan.
- **Qué mide.** Esta suite mide la sensibilidad de cada algoritmo a la ubicación del óptimo respecto del origen y del centro de la caja, es decir, el sesgo al origen o al centro. El tema del sesgo al centro en los benchmarks se discute en [5]. La suite no mide invarianza a traslaciones: como la caja queda fija, la inicialización y el recorte no se trasladan junto con la función, y la propiedad no puede comprobarse con estas corridas. Esa propiedad, para el operador de LCGWO, se trata analíticamente en §3.
- **Exclusiones.** Ninguna a priori ni *post hoc*: los 66 <!-- L:count:problems:shifted --> problemas entran a todos los análisis. En AP1 se usa la función base para fijar $f^*$.

#### 4.2.2 CEC2014

- **Composición.** Las 30 <!-- L:count:problems:cec:10D --> funciones de la suite CEC2014 de un solo objetivo con parámetros reales, en D = 10, 20, 30, 50 y 100, que son las dimensiones que cmenlab provee hasta 100. El reporte técnico lista D = 10, 30, 50 y 100 [21], así que D = 20 queda fuera de las dimensiones del protocolo oficial. Las funciones son desplazadas y rotadas por construcción, y $f^*_k = 100\,k$ para la función $k$ [21]. PENDIENTE: origen de la implementación de CEC2014 que usa cmenlab (¿opfunu?) <!-- resp: curador de literatura -->.
- **Desviación del protocolo oficial.** No seguimos el protocolo oficial. Corremos 30 <!-- L:count:trials --> corridas y 50,000 <!-- L:design:nfe --> evaluaciones, iguales en todas las dimensiones, por decisión del proyecto. El reporte técnico oficial fija 51 <!-- L:lit:cec2014-runs --> corridas por problema y MaxFES = 10000·D <!-- L:lit:cec2014-maxfes --> [21].
- **Exclusiones.** Ninguna.

#### 4.2.3 Matemáticas sin desplazar

- **Composición.** Funciones de opfunu [opfunu] en su forma original, con el óptimo donde lo sitúa la definición. Se dejan sin desplazar a propósito: su ubicación del óptimo es la variable de lectura. Cada función lleva el grupo de ubicación de su óptimo, tomado de la tabla de óptimos del barrido (material suplementario): *origin*, *off-origin* y *unverified* (sin óptimo verificado); los tres grupos suman los 207 <!-- L:count:problems:math --> problemas función × D. Los resultados de math se leen siempre por grupo y no se suman entre grupos.
- **Número de funciones por D.** Varía con D, como muestra la Tabla 6, por las exclusiones a priori de abajo.
- **Exclusiones a priori (en el código de la corrida).** Deb03 en todas las D, OddSquare desde D = 30, Katsuura desde D = 80, Mishra07 en D = 120, por inutilizables numéricamente. LennardJones en D = 80 y 120, porque opfunu no ofrece esas dimensiones. No se decidieron mirando resultados.
- **Exclusiones *post hoc*.** En AP1 (§4.5) se omiten las funciones del grupo *unverified*, que son 41 <!-- L:count:fdcells:math:unverified --> problemas función × D. AP2 y la tabla original sí las incluyen. Por eso el conjunto de funciones de math no es idéntico entre análisis.

#### 4.2.4 Ingeniería

- **Composición.** Problemas de enoppy [enoppy], 21 <!-- L:rs:problems:eng --> en las pruebas, entre ellos RobotGripperProblem, cada uno con su dimensión.
- **Exclusiones a priori.** Los problemas sin punto factible conocido: PDP_5D, PFSP_3D y TRP_8D. Se fijaron en el código de la corrida.
- **Evaluación.** Ambos brazos optimizan la misma función penalizada de enoppy, y la prueba compara el valor final de esa función, es decir, el objetivo penalizado por la violación de restricciones. No aplicamos una regla de factibilidad primero: un valor final infactible se compara por su valor penalizado, igual que uno factible.
- **Alcance.** Esta suite no entra a AP1 ni a AP2: no hay $f^*$ común.

### 4.3 Presupuesto, perfiles y condiciones comunes

- **Presupuesto.** 50,000 <!-- L:design:nfe --> evaluaciones de la función objetivo, como tope exacto de evaluaciones, igual para todos los algoritmos. La población inicial cuesta $P$ evaluaciones dentro del mismo presupuesto.
- **Perfiles E × P.** El presupuesto se parte de 10 <!-- L:design:profiles --> maneras con $E \cdot P$ igual a 50,000 <!-- L:design:nfe -->, donde $E$ es el número de épocas y $P$ el tamaño de la población. Los perfiles son 10×5000, 25×2000, 50×1000, 100×500, 200×250, 250×200, 500×100, 1000×50, 2000×25 y 5000×10 (E × P). Como la inicialización gasta una época de presupuesto, el bucle evolutivo corre $T = E - 1$ generaciones, y las planificaciones de $a$ llegan a 0 en la última actualización, en todos los algoritmos.
- **Paro.** Solo por presupuesto. No hay paro por umbral de error, por tiempo ni por estancamiento. Una corrida que alcanza $f^*$ continúa hasta agotar el presupuesto, y el éxito se cuenta después.
- **Límites.** En todos los algoritmos, los hijos se recortan a la caja y luego se aplica selección codiciosa: el hijo sustituye al padre solo si lo mejora estrictamente. No hay reinicios, archivo externo, reparación evaluada ni búsqueda local. Un valor NaN se puntúa como $+\infty$ en todos los brazos.
- **Inicialización y semillas.** La población inicial es uniforme en la caja. La semilla de cada corrida es una semilla base más el índice de corrida: las semillas son 1000-1029 <!-- L:design:seeds -->, las mismas en los dos algoritmos, con 30 <!-- L:count:trials --> corridas por celda. Con la misma semilla, los dos algoritmos parten de la misma población inicial. La prueba de §4.5.1 no empareja las corridas: trata los dos conjuntos de 30 valores como muestras independientes. No suponemos ningún acoplamiento posterior de los flujos aleatorios entre algoritmos.
- **Corridas atípicas.** No se descartó ninguna corrida. Las exclusiones son de problemas y se listan en §4.2.

### 4.4 Algoritmos comparados

Compartimos entre brazos el presupuesto, el criterio de paro, la inicialización, el recorte a la caja y la selección codiciosa, de modo que las diferencias entre brazos no vienen de ellos.

#### 4.4.1 GWO

GWO es una reimplementación sobre el GWO de la implementación de referencia de cmenlab. Se aparta del GWO original [1] en la **selección codiciosa** entre padre e hijo, que hereda de la colección. Se aparta del GWO de la colección solo en el horizonte: $a_t = 2 - 2t/T$ con $T = E - 1$. Las tres mejores soluciones de la población actual (los guías $L_1, L_2, L_3$) tiran de cada individuo:

$$x_i' = \frac{1}{3}\sum_{j=1}^{3}\Bigl(L_j - A_{ij}\,\lvert C_{ij}\,L_j - x_i\rvert\Bigr),\quad A_{ij} = a_t(2r_1 - 1),\quad C_{ij} = 2 r_2,$$

con $r_1, r_2 \sim U(0,1)$ por individuo, guía y dimensión. GWO no tiene parámetros fuera de su programa lineal.

#### 4.4.2 LCGWO

El algoritmo se define en §3. Aquí solo lo necesario para leer la comparación. En la época $t$, con los mismos tres guías:

$$Y_j = L_j - A\,C\,\lvert L_j - x_i\rvert,\quad A = 2 f_A\, a_t\,(2r_1 - 1),\quad C = 4 f_C\, r_2,\quad a_t = 2\Bigl(1 - (t/T)^{\ln(t+1)}\Bigr),$$

y $x_i' = \frac{1}{3}\sum_j Y_j$, recortado a la caja. La planificación es una ley de potencias con exponente $\ln(t+1)$. Los multiplicadores $f_A, f_C$ se muestrean de una Cauchy truncada centrada en una ranura de la memoria $M_f$; tras cada época, si algún individuo mejora, la ranura siguiente se sobrescribe con la media de Lehmer ponderada de los multiplicadores exitosos. Con $f_A = f_C = 1/2$ se recuperan el $A$ y el $C$ de GWO.

#### 4.4.3 Parámetros y su origen

Ningún algoritmo se ajustó, así que no hay presupuesto de ajuste ni instancias de ajuste. Los parámetros son fijos.

Los parámetros de LCGWO, sus valores y su origen están en la Tabla 2 de §3.2. $H$ = 6 <!-- L:design:memory-H --> ranuras y la escala de la Cauchy truncada de 0.1 <!-- L:design:cauchy-scale --> son elecciones fijas de implementación, y su atribución de origen a SHADE, JADE o L-SHADE está PENDIENTE de leer los textos. El tamaño de población $P$ y las épocas $E$ son los de cada perfil (§4.3). La tabla declara de dónde viene cada valor; no se afirma que el valor sea óptimo.

### 4.5 Métricas y plan estadístico

#### 4.5.1 Prueba por problema: la original del barrido

La comparación por problema usa la prueba original del barrido de v4, que definimos antes de este artículo. No se prerregistró el análisis y las corridas ya se habían inspeccionado cuando se fijaron los análisis AP1, AP2 y AP3, así que todo es *post hoc*. Las corridas de los dos algoritmos comparten semillas, pero la prueba no las empareja. Mantuvimos la prueba original.

- **Fuente de la tabla.** La tabla de resultados es `ILSMGWO_vs_GWO.xlsx` con sha256 649aed7e4caedd52be896b5b9f96abcf0d12d71c74e71bdbeafaa307b27b03c8 <!-- L:rs:xlsx-sha256 -->. Se recalculó con el código del barrido (commit 05b89de <!-- L:rs:recalc-commit -->) a partir de los valores finales guardados de v4, sin corridas nuevas. El mismo código reproduce sin diferencias las pruebas que el barrido guardó con su configuración original.
- **Variable.** El valor final de cada corrida, sin ajustes.
- **Prueba por problema.** Prueba de suma de rangos de Wilcoxon (Mann-Whitney U) [22], bilateral, sobre el valor final de las 30 <!-- L:count:trials --> corridas de cada algoritmo.
- **Corrección.** Holm [23] dentro de cada bloque suite × D × perfil y, en ingeniería, dentro de cada perfil y de cada dimensión del problema (familias de 1 a 3 problemas). No hay corrección entre bloques ni entre suites.
- **Significancia.** Nivel $\alpha$ sobre el $p$ ajustado. El valor es $\alpha$ = 0.05 <!-- L:design:alpha -->.
- **W/T/L.** Es W si el $p$ ajustado es menor que $\alpha$ y la suma de rangos favorece a LCGWO; L si favorece a GWO; T en otro caso. Los conteos W/T/L sumados sobre problemas, perfiles, D o grupos son conteos de pruebas individuales, cada una con su propio Holm; son un resumen descriptivo, no una prueba, y no hay corrección entre bloques.
- **Efecto.** El tamaño de efecto es $r$ de la tabla original (`Effect_Size_r`): $r$ es la correlación biserial de rangos de la prueba de suma de rangos, $r = 1 - 2U/(n_1 n_2)$, positiva a favor de LCGWO. Reportamos solo $|r|$ y solo su mediana entre las pruebas significativas de cada suite; no asignamos etiquetas de magnitud.
- **Ingeniería.** La prueba compara el valor final penalizado de cada corrida, sin regla de factibilidad primero (§4.2.4). AP2 no se aplica en esta suite.
- **Rango descriptivo.** La tabla original incluye un rango medio de Friedman con dos algoritmos por suite (1 para el mejor, 2 para el peor, 1.5 en empate). Ordena por la media, por lo que puede discrepar del W/T/L. Es descriptivo, sin prueba, y no sustituye al W/T/L.

#### 4.5.2 Niveles de afirmación

| Nivel | Prueba y familia | Qué permite | Qué no permite |
|---|---|---|---|
| Por problema (problema × D × perfil) | Suma de rangos de Wilcoxon y Holm dentro de suite × D × perfil (en ingeniería, dentro de cada perfil y de cada dimensión del problema); $\lvert r \rvert$ | Una diferencia en ese problema, D y perfil | Generalizar a otros problemas; leer un empate como equivalencia |
| Por celda (suite × D × perfil) | (a) W/T/L descriptivo; (b) AP2 | (a) Conteos por celda; (b) una afirmación inferencial sobre los problemas de la celda | Tratar el W/T/L como prueba de superioridad |
| Por suite | Solo AP2, con Holm sobre todas las celdas D × perfil de la suite | En CEC2014 y math, cuántas celdas son significativas | Agregar sobre D; en desplazadas, cualquier afirmación de significancia (§4.5.3) |
| En el tiempo (AP1) | AUC de la ECDF, sin prueba | Diferencias descriptivas por bloque | Afirmaciones inferenciales; agregar sobre D |

*Tabla 7. Niveles de afirmación del plan estadístico.*

#### 4.5.3 Análisis *post hoc* congelados antes de calcularse

Los datos de v4 ya se habían inspeccionado. Los criterios de AP1 y AP2 se escribieron antes de ejecutar cada análisis y no se cambiaron umbrales, objetivos, perfiles de figura ni familias de corrección después. Si uno contradice a un resultado de la prueba por problema (§4.5.1), se reportan los dos.

**AP1. Desempeño en el tiempo.** ECDF, AUC, ERT y una vista de presupuesto fijo, calculados con nuestros scripts de análisis, publicados con el código, sobre el error $f - f^*$. El texto reporta y analiza la ECDF y la AUC. El ERT y el presupuesto fijo se calcularon y se publican con los resultados generados (material suplementario); no se analizan en el texto.

- **Valor de $f^*$.** En CEC2014, $100\,k$ para la función $k$. En desplazadas y math, el $f_{\text{global}}$ conocido, tomado de la tabla de óptimos del barrido; para desplazadas, el de la función base. Sphere, Rastrigin y Rosenbrock son implementaciones propias de cmenlab, no de opfunu, con $f_{\text{global}} = 0$ y no aparecen en esa tabla, así que se usa $f^* = 0$. Los errores negativos por redondeo se recortan a 0.
- **Exclusiones.** Ingeniería y las funciones *unverified*. El valor de $f^*$ de esas clases propias se añadió como enmienda antes del cálculo completo, tras una prueba de humo sobre unos pocos bloques en la que no se miraron resultados de comparación.
- **Objetivos.** 51 <!-- L:design:p1-targets --> objetivos de error log-espaciados, de 1e2 <!-- L:design:p1-target-high --> a 1e-8 <!-- L:design:p1-target-low -->, con los valores por defecto del script.
- **Datos y resolución.** LCGWO y GWO de v4. La resolución es un punto por época más el punto inicial en NFE = $P$, no uno por evaluación. Los perfiles con pocas épocas dan ECDF gruesas.
- **Agregación.** Por bloque suite × D × perfil: 60 <!-- L:auc-blocks:shifted --> en desplazadas, 50 <!-- L:auc-blocks:cec --> en CEC2014 y 60 <!-- L:auc-blocks:math --> en math. Nunca se agrega sobre D. Las ECDF de las figuras son las de los perfiles 10×5000, 200×250 y 5000×10, por suite y D.
- **Lectura.** La AUC es descriptiva y sin prueba. Una diferencia menor que el umbral de empate práctico, 0.02 <!-- L:design:auc-tie -->, se lee como empate. El umbral se fijó antes de ver los valores.

**AP2. Nivel suite.** Prueba de rangos con signo de Wilcoxon, bilateral, pareada por problema (cada problema aporta la mediana de las 30 corridas de cada algoritmo), de LCGWO frente a GWO, por celda suite × D × perfil; a diferencia de la prueba por problema, aquí la unidad es el problema. Holm corrige sobre todas las celdas D × perfil de cada suite: 50 <!-- L:sl-cells:cec --> en CEC2014, 60 <!-- L:sl-cells:math --> en math y 60 <!-- L:sl-cells:shifted --> en desplazadas. Se reportan $n$, el número de problemas con mediana menor para cada brazo, los empates, $p$ crudo y $p$ ajustado. No se aplica en ingeniería.

- **Suelo de significancia en desplazadas.** Con $n$ = 11 <!-- L:sl-nmin:shifted --> problemas por celda y Holm sobre 60 <!-- L:sl-cells:shifted --> celdas, el menor $p$ ajustado alcanzable es 0.0586 <!-- L:sl-floor:shifted -->. Es mayor que 0.05, así que ninguna celda de desplazadas puede ser significativa a nivel suite, por construcción del diseño <!-- C:C-29 -->. Un resultado no significativo ahí no indica equivalencia ni ausencia de efecto. En CEC2014 y math, $n$ mínimo por celda es 30 <!-- L:sl-nmin:cec --> y 32 <!-- L:sl-nmin:math -->.

**AP3. Misma función sin desplazar y desplazada.** Se congeló antes de calcularse. Funciones: las que están en math y en desplazadas (Ackley01, Alpine01, ChungReynolds, Csendes, DixonPrice, Griewank, Salomon y Zacharov), en todas las D y perfiles que tengan ambas. Unidad: la celda función × D × perfil. Datos: los resultados ya calculados de la tabla original; no se hace ninguna prueba nueva. Estadístico: tabla cruzada de resultados W/T/L de LCGWO sin desplazar frente a desplazada. Lectura, descriptiva y sin prueba: se cuentan las celdas en que el resultado mejora para LCGWO al desplazar, las que no cambian y las que empeoran.

#### 4.5.4 Inconsistencias entre análisis

Declaramos dos, que afectan la comparación entre análisis y no los resultados de cada uno:

1. AP1 excluye las funciones *unverified* de math; AP2 y la tabla original las incluyen. El conjunto de funciones de math difiere entre análisis.
2. La unidad difiere: la tabla original usa las 30 corridas de cada problema; AP2 usa la mediana por problema.

### 4.6 Hardware, software y tiempos

- **Equipo.** Intel Core i5-12600KF, 16 CPU lógicas, 31 GB de RAM; 16 procesos en paralelo (todos los núcleos lógicos) <!-- S:count:hardware -->.
- **Sistema operativo.** Linux, openSUSE Leap 16.0 <!-- L:design:os -->, núcleo de la serie 6.12, arquitectura x86_64.
- **Software.** Python, cmenpy, cmenlab, opfunu-core, enoppy-core, numpy, numba y pandas, con las versiones registradas en los resultados publicados: Python 3.13.15 <!-- L:design:python -->, cmenpy 2026b2 <!-- L:design:pkg:cmenpy -->, cmenlab 2026a0 <!-- L:design:pkg:cmenlab -->, opfunu-core 2026.0 <!-- L:design:pkg:opfunu-core -->, enoppy-core 0.1.2.1 <!-- L:design:pkg:enoppy-core -->, numpy 2.5.4 <!-- L:design:pkg:numpy -->, numba 0.68.1 <!-- L:design:pkg:numba --> y pandas 3.1.2 <!-- L:design:pkg:pandas -->. Código de v4 en commit 2145c998fcd0efb26353ae9b485854f5f8696181 <!-- S:count:commit:v4 -->. El código que fija el diseño ejecutado (30 corridas, semillas 1000-1029 <!-- L:design:seeds -->, semilla de desplazamiento 2027 <!-- L:design:shift-seed -->) es el script de v4 del commit 2145c99, que reutiliza el de v3. El script del barrido de presupuesto trae valores por defecto de corridas, semilla y desplazamiento que **no** son los ejecutados. PENDIENTE: enlace del repositorio y lugar de publicación de los datos crudos <!-- resp: usuarios -->.
- **Tiempos.** El tiempo de ejecución se registró por corrida. Se midió con 16 procesos simultáneos y con la compilación JIT de numba incluida. No es una medida limpia de costo: cualquier tiempo se reporta solo como orden de magnitud y con esta salvedad. No se reporta tiempo por evaluación.

### 4.7 Desviaciones respecto de la buena práctica

> **Desviaciones del protocolo y limitaciones del diseño.** Las retomamos en la sección de amenazas a la validez.
>
> - **Sin prerregistro.** El diseño experimental no se prerregistró. Las corridas de LCGWO frente a GWO ya se habían inspeccionado cuando se fijaron los análisis AP1, AP2 y AP3. Por eso todas las hipótesis y todas las pruebas son *post hoc*. Los únicos análisis cuyos criterios se congelaron por escrito antes de calcularse son AP1, AP2 y AP3, y también son *post hoc*.
> - **Sin estado del arte ni ajuste.** El estudio compara LCGWO con GWO. No incluye algoritmos del estado del arte ni variantes cercanas de GWO, así que no permite conclusiones frente a ellos. No atribuye la diferencia a ningún componente de LCGWO. Ningún algoritmo se ajustó: los parámetros de LCGWO son fijos y GWO no tiene parámetros fuera de su programa lineal.
> - **El GWO comparado.** Es una reimplementación con selección codiciosa padre-hijo, la misma que usa LCGWO, y con $a$ llevado a cero en la última actualización. Puede comportarse distinto del GWO original. No se validó contra código de referencia.
> - **Condiciones comunes.** Ambos algoritmos comparten presupuesto de 50,000 <!-- L:design:nfe --> evaluaciones (contando la población inicial), criterio de paro (solo el presupuesto), inicialización uniforme y recorte a la caja.
> - **Prueba original, sin emparejar.** Las corridas de los dos algoritmos comparten semillas (1000-1029 <!-- L:design:seeds -->), pero la prueba de suma de rangos no las empareja. Decidimos mantener la prueba original del barrido; este artículo no reporta otra prueba como análisis de sensibilidad.
> - **CEC2014.** No se usó su protocolo oficial: se corrieron 30 <!-- L:count:trials --> corridas y el mismo presupuesto en todas las dimensiones [21].
> - **Suite desplazada.** Se construyó con la semilla de desplazamiento 2027 <!-- L:design:shift-seed -->, fijada por el script de ejecución y no por los valores por defecto del script del barrido. Conserva los límites de la función base. Mide la sensibilidad a la ubicación del óptimo (el sesgo al origen o al centro), no la invarianza a traslaciones.
> - **Funciones con óptimo en el origen.** Los resultados de math se leen por grupo de ubicación del óptimo y no se suman entre grupos. No se interpretan como evidencia de calidad de ninguno de los algoritmos sin esa separación.
> - **Ingeniería.** Ambos algoritmos optimizan la función penalizada de enoppy y la prueba compara su valor final penalizado, sin regla de factibilidad primero. RobotGripperProblem y SCPP pueden ser el mismo problema, y no se excluyó ninguno.
> - **Exclusiones.** Algunas se fijaron antes de la corrida: los problemas sin punto factible y las funciones numéricamente inutilizables en ciertas dimensiones. Otras son *post hoc*: en el análisis en el tiempo, las funciones sin óptimo verificado. Por eso los conjuntos de funciones de math difieren entre análisis.
> - **Comparaciones múltiples y efecto.** La corrección de Holm se aplica dentro de cada bloque suite × D × perfil (en ingeniería, dentro de cada perfil y de cada dimensión del problema). No hay corrección entre bloques, así que los conteos agregados son descriptivos. El tamaño de efecto $\lvert r \rvert$ se reporta solo como mediana entre las pruebas significativas de cada suite.
> - **Potencia a nivel suite.** En desplazadas, con 11 <!-- L:sl-nmin:shifted --> problemas por celda, la prueba a nivel suite no puede alcanzar significancia tras la corrección: el menor $p$ ajustado posible es 0.0586 <!-- L:sl-floor:shifted --> <!-- C:C-29 -->. Su resultado no se interpreta como equivalencia.
> - **Tiempos de cómputo.** Se midieron con ejecución paralela y compilación JIT. Solo indican un orden de magnitud.

<!--
CLAIMS USADOS:
- C-29 (demonstrated): suelo de significancia en desplazadas (§4.5.3 y §4.7). Es propiedad del diseño.
- Sección de nivel 1 y 2: sin claims de resultado. No se afirma ninguno. C-70 (rango de Friedman con dos algoritmos) solo se describe como columna de la tabla original, sin cifras.
- Claims relacionados NO afirmados (pending): C-02, C-07/C-08 (se remite a §3), C-42 (hecho de diseño verificable en el código), C-38 (origen de la regla de memoria).

ALCANCE: solo ILSMGWO frente a GWO de la corrida original v4, con la prueba original (decisions/alcance_ilsmgwo_vs_gwo.md). Ids usados para la fuente: rs:xlsx-sha256, rs:recalc-commit, rs:problems:eng.

PENDIENTES CREADOS:
- origen de la implementación de CEC2014 en cmenlab | curador de literatura
- confirmar si H = 6 coincide con L-SHADE | curador de literatura
- enlace del repositorio y publicación de datos crudos | usuarios
- claves de citas no verificadas, marcadas PENDIENTE: ninguna en esta sección (tanabe2013shade, zhang2009jade, liang2013cec2014, kudela2022bias y wilcoxon1945 son verified en el log)
Correcciones del revisor (2026-12-16): sin grupo de funciones ruidosas (rs:problems:noisy = 0; origin/off-origin/unverified suman los 207 problemas); lista de 11 funciones base corregida; análisis AP1-AP3; r definida; W/L por suma de rangos; AP2 descrita como Wilcoxon pareada por problema; Holm de ingeniería por perfil y dimensión (familias de 1 a 3 problemas).
-->


---

## 5. Resultados y discusión

Reportamos LCGWO frente a GWO con selección codiciosa, con el diseño de §4. Cada cifra es por suite × D × perfil; un perfil es una partición E × P del presupuesto de 50,000 <!-- L:design:nfe --> evaluaciones (10×5000 es E = 10 épocas con P = 5000 individuos). Hay 10 <!-- L:design:profiles --> perfiles y cada algoritmo aporta 30 <!-- L:design:trials --> corridas por problema y perfil. La prueba por problema es la prueba de suma de rangos de Wilcoxon (Mann-Whitney U), bilateral, sobre el valor final de las 30 corridas de cada algoritmo; Holm dentro de cada bloque suite × D × perfil (en ingeniería, dentro de cada perfil y de cada dimensión del problema); α = 0.05 <!-- L:design:alpha -->. Los W/T/L se cuentan desde LCGWO: W es una prueba con $p$ ajustado menor que α cuya suma de rangos favorece a LCGWO, L una cuya suma de rangos favorece a GWO, y T las demás. Como tamaño de efecto usamos $r$ (correlación biserial de rangos, §4.5.1), y de él reportamos solo la mediana de $|r|$ entre las pruebas significativas de cada suite. Un recuento sumado sobre perfiles o sobre D es un conteo descriptivo de pruebas individuales, cada una con su propio Holm; no es una prueba, y no hay corrección entre bloques. Los pies de tabla repiten la prueba, la corrección y α, y no repetimos esta salvedad en cada párrafo. Todos los análisis son *post hoc*; los de §5.2–§5.4 además se congelaron por escrito antes de calcularse (§4.5.3). La sección no compara con algoritmos del estado del arte.

### 5.1 Comparación por prueba

Presentamos primero las funciones desplazadas, después CEC2014, math sin desplazar (con la separación por ubicación del óptimo) e ingeniería. En las cuatro suites reportamos victorias, empates y derrotas por celda D × perfil.

#### 5.1.1 Funciones desplazadas

| D | 10×5000 | 25×2000 | 50×1000 | 100×500 | 200×250 | 250×200 | 500×100 | 1000×50 | 2000×25 | 5000×10 |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 10 | 11/0/0 | 11/0/0 | 11/0/0 | 11/0/0 | 11/0/0 | 11/0/0 | 10/1/0 | 9/2/0 | 8/2/1 | 7/0/4 |
| 20 | 4/6/1 | 10/1/0 | 10/1/0 | 10/1/0 | 11/0/0 | 10/1/0 | 9/2/0 | 8/3/0 | 7/1/3 | 7/2/2 |
| 30 | 1/8/2 | 10/0/1 | 9/1/1 | 8/3/0 | 9/2/0 | 9/2/0 | 9/0/2 | 8/1/2 | 7/1/3 | 8/0/3 |
| 50 | 1/3/7 | 6/4/1 | 8/2/1 | 8/1/2 | 8/1/2 | 8/0/3 | 7/1/3 | 7/1/3 | 7/0/4 | 7/0/4 |
| 80 | 1/3/7 | 0/6/5 | 6/3/2 | 7/1/3 | 7/1/3 | 8/0/3 | 7/1/3 | 7/0/4 | 7/0/4 | 7/0/4 |
| 120 | 1/2/8 | 0/2/9 | 0/5/6 | 6/1/4 | 7/1/3 | 7/0/4 | 7/0/4 | 7/0/4 | 7/0/4 | 7/0/4 |

*Tabla 8. W/T/L de LCGWO frente a GWO en funciones desplazadas (11 <!-- L:count:problems:shifted:10D --> problemas por D), por D y perfil. Prueba: suma de rangos de Wilcoxon (Mann-Whitney U), bilateral, sobre el valor final de las 30 <!-- L:design:trials --> corridas de cada algoritmo; corrección: Holm dentro de cada bloque suite × D × perfil; α = 0.05 <!-- L:design:alpha -->. Efecto: mediana de $|r|$ (correlación biserial de rangos, §4.5.1) de las pruebas significativas, 0.967 <!-- L:rs:r-med-sig:shifted -->. Cada celda es W/T/L desde LCGWO.*

Sumando los perfiles de cada D (conteo por D, no prueba), LCGWO gana más pruebas de las que pierde con D = 10 a 80, con 100/5/5 <!-- L:rs:d:shifted:10D --> con D = 10, 86/18/6 <!-- L:rs:d:shifted:20D --> con D = 20 y 78/18/14 <!-- L:rs:d:shifted:30D --> con D = 30 <!-- C:C-60 -->. La ventaja se reduce al aumentar D: 67/13/30 <!-- L:rs:d:shifted:50D --> con D = 50 y 57/15/38 <!-- L:rs:d:shifted:80D --> con D = 80, y con D = 120 el conteo es 49/11/50 <!-- L:rs:d:shifted:120D -->, donde las victorias y las derrotas quedan parejas <!-- C:C-60 -->. En las celdas con más victorias, LCGWO gana las 11 pruebas, por ejemplo con D = 10 y 200×250 (11/0/0 <!-- L:rs:shifted:10D:200x250 -->) <!-- C:C-60 -->. La mediana de $|r|$ de las pruebas significativas es 0.967 <!-- L:rs:r-med-sig:shifted --> <!-- C:C-60 -->. Sin la corrección de Holm, el conteo de la suite sumado sobre D y perfiles es 439/72/149 <!-- L:rs:sum-raw:shifted -->, y con Holm es 437/80/143 <!-- L:rs:sum:shifted --> (conteos descriptivos, no pruebas) <!-- C:C-60 -->.

La caída ocurre en dos zonas de la Tabla 8.

- **Pocas épocas con D alto.** Con E = 10, LCGWO pierde la mayoría de las pruebas con D = 50, 80 y 120 (1/3/7 <!-- L:rs:shifted:50D:10x5000 -->, 1/3/7 <!-- L:rs:shifted:80D:10x5000 --> y 1/2/8 <!-- L:rs:shifted:120D:10x5000 -->) <!-- C:C-60 -->. Con 25×2000 el resultado es 0/6/5 <!-- L:rs:shifted:80D:25x2000 --> con D = 80 y 0/2/9 <!-- L:rs:shifted:120D:25x2000 --> con D = 120, y con 50×1000 y D = 120 es 0/5/6 <!-- L:rs:shifted:120D:50x1000 --> <!-- C:C-60 -->. Con E = 10 y D = 20 predominan los empates (4/6/1 <!-- L:rs:shifted:20D:10x5000 -->), y con D = 30 el resultado es 1/8/2 <!-- L:rs:shifted:30D:10x5000 --> <!-- C:C-60 -->.
- **E = 5000, en todos los D.** Con 5000×10, LCGWO gana la mayoría de las pruebas pero también pierde algunas, y el resultado es el mismo con D = 10 (7/0/4 <!-- L:rs:shifted:10D:5000x10 -->) y con D = 120 (7/0/4 <!-- L:rs:shifted:120D:5000x10 -->) <!-- C:C-60 -->. Las funciones en que gana GWO son las mismas con D = 50, 80 y 120: Ackley01, Rastrigin, Salomon, Zacharov <!-- L:rs:L5000:shifted:120D -->; con D = 10 son Ackley01, Csendes, Rastrigin, Salomon <!-- L:rs:L5000:shifted:10D --> <!-- C:C-68 -->. La causa no está identificada.

**Alcance.** Los recuentos valen por celda D × perfil. No sostienen una afirmación a nivel suite (§5.2) y no atribuyen ni la ventaja ni la caída a ningún componente de LCGWO, porque la comparación es con el algoritmo completo.

#### 5.1.2 CEC2014

| D | 10×5000 | 25×2000 | 50×1000 | 100×500 | 200×250 | 250×200 | 500×100 | 1000×50 | 2000×25 | 5000×10 |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 10 | 10/20/0 | 13/17/0 | 12/18/0 | 14/15/1 | 16/13/1 | 16/11/3 | 13/15/2 | 10/17/3 | 13/11/6 | 8/15/7 |
| 20 | 12/14/4 | 15/12/3 | 14/13/3 | 14/13/3 | 14/11/5 | 15/10/5 | 17/8/5 | 14/12/4 | 15/7/8 | 14/7/9 |
| 30 | 7/21/2 | 11/15/4 | 14/10/6 | 14/10/6 | 16/8/6 | 16/9/5 | 16/9/5 | 14/10/6 | 14/9/7 | 15/7/8 |
| 50 | 5/17/8 | 11/12/7 | 14/9/7 | 13/11/6 | 16/7/7 | 16/7/7 | 15/8/7 | 15/8/7 | 16/8/6 | 15/8/7 |
| 100 | 1/17/12 | 4/15/11 | 11/8/11 | 14/7/9 | 17/4/9 | 18/4/8 | 18/3/9 | 17/4/9 | 17/5/8 | 16/5/9 |

*Tabla 9. W/T/L de LCGWO frente a GWO en CEC2014 (30 <!-- L:count:problems:cec:10D --> funciones por D), por D y perfil. Prueba: suma de rangos de Wilcoxon (Mann-Whitney U), bilateral, sobre el valor final de las 30 <!-- L:design:trials --> corridas de cada algoritmo; corrección: Holm dentro de cada bloque suite × D × perfil; α = 0.05 <!-- L:design:alpha -->. Efecto: mediana de $|r|$ (correlación biserial de rangos, §4.5.1) de las pruebas significativas, 0.882 <!-- L:rs:r-med-sig:cec -->. Cada celda es W/T/L desde LCGWO. No se usó el protocolo oficial de CEC2014 (mismo presupuesto en todos los D).*

Sumando los perfiles de cada D (conteo por D, no prueba), LCGWO gana más pruebas de las que pierde en los cinco D, con 125/152/23 <!-- L:rs:d:cec:10D --> en D = 10, 144/107/49 <!-- L:rs:d:cec:20D --> en D = 20, 137/108/55 <!-- L:rs:d:cec:30D --> en D = 30, 136/95/69 <!-- L:rs:d:cec:50D --> en D = 50 y 133/72/95 <!-- L:rs:d:cec:100D --> en D = 100 <!-- C:C-61 -->. Los empates son frecuentes: con D = 10, el resultado 125/152/23 <!-- L:rs:d:cec:10D --> tiene más empates que victorias o derrotas <!-- C:C-61 -->. Con D = 100, la ventaja aparece desde E = 100: LCGWO gana más pruebas de las que pierde (14/7/9 <!-- L:rs:cec:100D:100x500 --> con 100×500, 17/4/9 <!-- L:rs:cec:100D:200x250 --> con 200×250 y 18/4/8 <!-- L:rs:cec:100D:250x200 --> con 250×200) <!-- C:C-61 -->. La mediana de $|r|$ de las pruebas significativas es 0.882 <!-- L:rs:r-med-sig:cec --> <!-- C:C-61 -->.

Los contraejemplos son dos. Con D = 100 y pocas épocas LCGWO pierde más de las que gana: 1/17/12 <!-- L:rs:cec:100D:10x5000 --> con 10×5000 y 4/15/11 <!-- L:rs:cec:100D:25x2000 --> con 25×2000 <!-- C:C-61 -->. Con E = 5000 y D bajo la ventaja se reduce: 8/15/7 <!-- L:rs:cec:10D:5000x10 --> con D = 10 y 14/7/9 <!-- L:rs:cec:20D:5000x10 --> con D = 20 <!-- C:C-61 -->. **Alcance.** El resultado es por celda y no se extiende a la suite: a nivel suite la ventaja es significativa en pocas celdas (§5.2).

#### 5.1.3 Math sin desplazar

| D | 10×5000 | 25×2000 | 50×1000 | 100×500 | 200×250 | 250×200 | 500×100 | 1000×50 | 2000×25 | 5000×10 |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 10 | 6/30/0 | 18/13/5 | 18/16/2 | 17/15/4 | 16/15/5 | 15/17/4 | 14/14/8 | 11/12/13 | 10/12/14 | 9/11/16 |
| 20 | 10/19/7 | 13/13/10 | 14/12/10 | 15/8/13 | 13/7/16 | 14/6/16 | 14/5/17 | 15/5/16 | 14/6/16 | 12/7/17 |
| 30 | 10/14/11 | 12/10/13 | 11/9/15 | 13/4/18 | 13/7/15 | 13/7/15 | 14/5/16 | 15/6/14 | 14/6/15 | 12/8/15 |
| 50 | 9/8/18 | 11/6/18 | 10/7/18 | 11/5/19 | 11/7/17 | 12/7/16 | 13/5/17 | 11/8/16 | 11/7/17 | 10/7/18 |
| 80 | 8/9/16 | 8/6/19 | 9/4/20 | 9/3/21 | 9/5/19 | 10/5/18 | 11/5/17 | 13/4/16 | 12/5/16 | 10/4/19 |
| 120 | 8/9/15 | 7/6/19 | 7/3/22 | 8/2/22 | 8/4/20 | 9/4/19 | 9/3/20 | 9/4/19 | 9/4/19 | 10/2/20 |

*Tabla 10. W/T/L de LCGWO frente a GWO en funciones math sin desplazar (32 <!-- L:count:problems:math:120D --> a 36 <!-- L:count:problems:math:10D --> funciones por D), por D y perfil. Prueba: suma de rangos de Wilcoxon (Mann-Whitney U), bilateral, sobre el valor final de las 30 <!-- L:design:trials --> corridas de cada algoritmo; corrección: Holm dentro de cada bloque suite × D × perfil; α = 0.05 <!-- L:design:alpha -->. Efecto: mediana de $|r|$ (correlación biserial de rangos, §4.5.1) de las pruebas significativas, 1.0 <!-- L:rs:r-med-sig:math -->. La tabla incluye los grupos de óptimo en el origen, fuera del origen y no verificado; la separación por grupo está en la Tabla 11. Cada celda es W/T/L desde LCGWO.*

En math, GWO gana más pruebas que LCGWO desde D = 20. Sumando los perfiles de cada D (conteo por D, no prueba), el resultado es 134/155/71 <!-- L:rs:d:math:10D --> con D = 10, donde LCGWO gana más de las que pierde, y 134/88/138 <!-- L:rs:d:math:20D --> con D = 20, 127/76/147 <!-- L:rs:d:math:30D --> con D = 30, 109/67/174 <!-- L:rs:d:math:50D --> con D = 50, 99/50/181 <!-- L:rs:d:math:80D --> con D = 80 y 84/41/195 <!-- L:rs:d:math:120D --> con D = 120 <!-- C:C-62 -->. La mediana de $|r|$ de las pruebas significativas es 1.0 <!-- L:rs:r-med-sig:math --> <!-- C:C-62 -->. La tabla mezcla grupos de signo opuesto, y por eso los separamos por la ubicación del óptimo (Tabla 11).

| D | óptimo en el origen | óptimo fuera del origen | óptimo no verificado |
|:--|--:|--:|--:|
| 10 | 51/81/58 | 42/43/5 | 41/31/8 |
| 20 | 30/52/108 | 69/14/7 | 35/22/23 |
| 30 | 26/38/126 | 63/11/16 | 38/27/5 |
| 50 | 19/28/143 | 59/4/27 | 31/35/4 |
| 80 | 8/25/147 | 52/4/34 | 39/21/0 |
| 120 | 8/20/152 | 40/7/43 | 36/14/0 |

*Tabla 11. W/T/L de LCGWO frente a GWO en math por grupo de ubicación del óptimo, sumando los 10 <!-- L:design:profiles --> perfiles de cada D (resumen de conteo por D). Prueba y corrección: las de la Tabla 10; α = 0.05 <!-- L:design:alpha -->. Cada prueba cuenta en un solo grupo.*

Con el óptimo en el origen, GWO obtiene menor error en la mayoría de las pruebas para D ≥ 20: LCGWO tiene 30/52/108 <!-- L:rs:d:origin:20D --> con D = 20, 19/28/143 <!-- L:rs:d:origin:50D --> con D = 50 y 8/20/152 <!-- L:rs:d:origin:120D --> con D = 120 <!-- C:C-64 -->. Con el óptimo fuera del origen, LCGWO gana más pruebas de las que pierde con D ≤ 80 (por ejemplo 69/14/7 <!-- L:rs:d:off-origin:20D --> en D = 20) y queda parejo con D = 120 (40/7/43 <!-- L:rs:d:off-origin:120D -->) <!-- C:C-65 -->. La columna de óptimo no verificado (por ejemplo 41/31/8 <!-- L:rs:d:unverified:10D --> con D = 10) se muestra por completitud y no se interpreta en calidad <!-- C:C-66 -->. Que GWO gane donde el óptimo está en el origen y LCGWO gane fuera de él es consistente con la advertencia de que los benchmarks con el óptimo en el centro favorecen a los algoritmos con sesgo hacia el centro [5] <!-- C:C-04 -->, pero esta comparación no separa la causa y no es una prueba de ese mecanismo. Tampoco muestra que LCGWO sea equivariante: la suite no mide equivarianza.

Con D = 10 casi todo empata en el perfil 10×5000 (6/30/0 <!-- L:rs:math:10D:10x5000 -->) <!-- C:C-62 -->.

#### 5.1.4 Ingeniería

| D | 10×5000 | 25×2000 | 50×1000 | 100×500 | 200×250 | 250×200 | 500×100 | 1000×50 | 2000×25 | 5000×10 |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| propia | 11/6/4 | 12/5/4 | 12/5/4 | 14/4/3 | 13/5/3 | 13/4/4 | 12/4/5 | 11/4/6 | 11/3/7 | 6/4/11 |

*Tabla 12. W/T/L de LCGWO frente a GWO en 21 <!-- L:rs:problems:eng --> problemas de ingeniería con D propia de cada problema, por perfil. Prueba: suma de rangos de Wilcoxon (Mann-Whitney U), bilateral, sobre el valor final penalizado de las 30 <!-- L:design:trials --> corridas de cada algoritmo, sin regla de factibilidad primero; corrección: Holm dentro de cada perfil y de cada dimensión del problema (familias de 1 a 3 problemas); α = 0.05 <!-- L:design:alpha -->. Efecto: mediana de $|r|$ (correlación biserial de rangos, §4.5.1) de las pruebas significativas, 0.842 <!-- L:rs:r-med-sig:eng -->. Cada celda es W/T/L desde LCGWO.*

La prueba compara el valor final de la función penalizada (el objetivo más la penalización por violación de restricciones), sin una regla de factibilidad primero. Sumando los 10 <!-- L:design:profiles --> perfiles, LCGWO obtiene 115/44/51 <!-- L:rs:sum:eng --> sobre 21 <!-- L:rs:problems:eng --> problemas (conteo descriptivo, no prueba) <!-- C:C-63 -->. LCGWO gana más pruebas de las que pierde en todos los perfiles salvo 5000×10. El signo del resultado cambia con el perfil: con E = 10 LCGWO obtiene 11/6/4 <!-- L:rs:p:eng:10x5000 --> y con E = 5000 obtiene 6/4/11 <!-- L:rs:p:eng:5000x10 --> <!-- C:C-63 -->. La mediana de $|r|$ de las pruebas significativas es 0.842 <!-- L:rs:r-med-sig:eng --> <!-- C:C-63 -->. El resultado vale para estos problemas y este criterio de comparación, y no atribuimos el cambio de signo a ningún componente.

#### 5.1.5 Resumen visual por celda

![Mapas de calor de (W − L)/(W + T + L) de LCGWO frente a GWO por D y perfil, en funciones desplazadas, CEC2014, math sin desplazar e ingeniería](figures/fig_wtl_heatmap.png)


*Figura 2. (W − L)/(W + T + L) de LCGWO frente a GWO por D y perfil, con los mismos datos de las Tablas 8, 9, 10 y 12. Azul: más victorias de LCGWO; naranja: más victorias de GWO; cada celda imprime su W/T/L. Prueba, corrección y α: las de las tablas citadas (suma de rangos de Wilcoxon bilateral, Holm dentro de cada bloque suite × D × perfil y, en ingeniería, dentro de cada perfil y de cada dimensión del problema, α = 0.05 <!-- L:design:alpha -->). El color no muestra el tamaño de la familia (11 <!-- L:count:problems:shifted:10D -->, 30 <!-- L:count:problems:cec:10D -->, 32 <!-- L:count:problems:math:120D --> a 36 <!-- L:count:problems:math:10D --> y 21 <!-- L:rs:problems:eng --> problemas) ni el tamaño de efecto; es un resumen visual, no una prueba. En ingeniería hay una sola fila.*

El color del mapa no distingue el tamaño de la familia de cada suite ni el tamaño de efecto de cada celda; para eso están las tablas de §5.1 y las cifras citadas en el texto.

Como resumen descriptivo, sumado sobre D y perfiles, la tabla original da con dos algoritmos un rango de Friedman menor para LCGWO en desplazadas (1.285 <!-- L:rs:frank:shifted:ILSMGWO --> frente a 1.715 <!-- L:rs:frank:shifted:GWO -->), CEC2014 (1.381 <!-- L:rs:frank:cec:ILSMGWO --> frente a 1.619 <!-- L:rs:frank:cec:GWO -->) e ingeniería (1.386 <!-- L:rs:frank:eng:ILSMGWO --> frente a 1.614 <!-- L:rs:frank:eng:GWO -->), y menor para GWO en math (1.428 <!-- L:rs:frank:math:GWO --> frente a 1.572 <!-- L:rs:frank:math:ILSMGWO -->); el rango ordena por la media, por lo que puede discrepar de los W/T/L anteriores, y no es una prueba <!-- C:C-70 -->.

### 5.2 Nivel suite (AP2, *post hoc*)

El análisis *post hoc* AP2, fijado antes de calcularse (§4.5.3), no es la comparación por prueba de §5.1: responde con otra unidad y otra familia de corrección.

La unidad de AP2 es el problema: para cada celda D × perfil, una prueba de rangos con signo de Wilcoxon, bilateral, pareada por problema, compara las medianas por problema de LCGWO y de GWO (cada problema aporta la mediana de las 30 corridas de cada algoritmo); a diferencia de la prueba por problema de §5.1, aquí la unidad es el problema. El Holm corrige sobre las celdas D × perfil de cada suite (60 <!-- L:sl-cells:shifted --> en desplazadas, 50 <!-- L:sl-cells:cec --> en CEC2014 y 60 <!-- L:sl-cells:math --> en math). Cada celda de las tablas imprime k/m/e (problemas con mediana menor para LCGWO, para GWO e iguales) y, entre paréntesis, el $p$ ajustado.

| D | 10×5000 | 25×2000 | 50×1000 | 100×500 | 200×250 | 250×200 | 500×100 | 1000×50 | 2000×25 | 5000×10 |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 10 | 11/0/0 (0.059) | 11/0/0 (0.059) | 11/0/0 (0.059) | 11/0/0 (0.059) | 11/0/0 (0.059) | 11/0/0 (0.059) | 11/0/0 (0.059) | 11/0/0 (0.059) | 9/2/0 (1) | 7/4/0 (1) |
| 20 | 9/2/0 (0.8) | 10/1/0 (0.13) | 11/0/0 (0.059) | 11/0/0 (0.059) | 11/0/0 (0.059) | 11/0/0 (0.059) | 10/1/0 (0.8) | 10/1/0 (0.8) | 7/4/0 (1) | 8/3/0 (1) |
| 30 | 4/7/0 (1) | 10/1/0 (0.6) | 10/1/0 (0.8) | 11/0/0 (0.059) | 10/1/0 (0.8) | 9/2/0 (1) | 9/2/0 (1) | 9/2/0 (1) | 8/3/0 (1) | 8/3/0 (1) |
| 50 | 2/9/0 (1) | 8/3/0 (1) | 10/1/0 (0.8) | 9/2/0 (1) | 9/2/0 (1) | 8/3/0 (1) | 8/3/0 (1) | 7/4/0 (1) | 7/4/0 (1) | 7/4/0 (1) |
| 80 | 2/9/0 (1) | 3/8/0 (1) | 8/3/0 (1) | 8/3/0 (1) | 7/4/0 (1) | 8/3/0 (1) | 7/4/0 (1) | 7/4/0 (1) | 7/4/0 (1) | 7/4/0 (1) |
| 120 | 2/9/0 (1) | 1/10/0 (0.13) | 0/11/0 (0.059) | 7/4/0 (1) | 7/4/0 (1) | 7/4/0 (1) | 7/4/0 (1) | 7/4/0 (1) | 7/4/0 (1) | 7/4/0 (1) |

*Tabla 13. Nivel suite, funciones desplazadas (post hoc, AP2). Cada celda: problemas con mediana menor para LCGWO / para GWO / iguales, y entre paréntesis el $p$ ajustado. Prueba: prueba de rangos con signo de Wilcoxon, bilateral, pareada por problema, con la mediana de las 30 corridas de cada algoritmo (a diferencia de la prueba por problema, la unidad es el problema) (n = 11 <!-- L:sl-nmin:shifted --> problemas); corrección: Holm sobre las 60 <!-- L:sl-cells:shifted --> celdas D × perfil; α = 0.05 <!-- L:design:alpha -->. Ninguna celda es significativa; el menor $p$ ajustado alcanzable es 0.0586 <!-- L:sl-floor:shifted -->.*

| D | 10×5000 | 25×2000 | 50×1000 | 100×500 | 200×250 | 250×200 | 500×100 | 1000×50 | 2000×25 | 5000×10 |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 10 | 24/6/0 (0.00091) | 20/10/0 (0.27) | 24/6/0 (0.4) | 21/9/0 (0.54) | 22/8/0 (0.023) | 21/9/0 (0.54) | 22/8/0 (0.29) | 19/11/0 (0.94) | 18/12/0 (1) | 14/16/0 (1) |
| 20 | 18/12/0 (0.94) | 19/11/0 (0.65) | 19/11/0 (0.84) | 18/12/0 (1) | 20/10/0 (0.28) | 18/12/0 (0.73) | 16/14/0 (1) | 19/11/0 (0.65) | 16/14/0 (1) | 17/13/0 (1) |
| 30 | 17/13/0 (1) | 17/13/0 (1) | 21/9/0 (0.36) | 20/10/0 (0.65) | 21/9/0 (0.7) | 17/13/0 (1) | 20/10/0 (0.73) | 17/13/0 (1) | 16/14/0 (1) | 18/12/0 (1) |
| 50 | 14/16/0 (1) | 18/12/0 (1) | 17/13/0 (1) | 19/11/0 (1) | 20/10/0 (0.65) | 19/11/0 (0.94) | 20/10/0 (0.72) | 19/11/0 (0.73) | 18/12/0 (0.89) | 18/12/0 (0.79) |
| 100 | 7/23/0 (0.17) | 11/19/0 (1) | 17/13/0 (1) | 18/12/0 (0.69) | 21/9/0 (0.18) | 20/10/0 (0.27) | 19/11/0 (0.29) | 19/11/0 (0.26) | 18/12/0 (0.25) | 17/13/0 (0.73) |

*Tabla 14. Nivel suite, CEC2014 (post hoc, AP2). Cada celda: problemas con mediana menor para LCGWO / para GWO / iguales, y entre paréntesis el $p$ ajustado. Prueba: prueba de rangos con signo de Wilcoxon, bilateral, pareada por problema, con la mediana de las 30 corridas de cada algoritmo (a diferencia de la prueba por problema, la unidad es el problema) (n = 30 <!-- L:sl-nmin:cec --> problemas); corrección: Holm sobre las 50 <!-- L:sl-cells:cec --> celdas D × perfil; α = 0.05 <!-- L:design:alpha -->. Efecto: correlación biserial de rangos pareada, citada en el texto.*

| D | 10×5000 | 25×2000 | 50×1000 | 100×500 | 200×250 | 250×200 | 500×100 | 1000×50 | 2000×25 | 5000×10 |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 10 | 21/10/5 (0.21) | 24/7/5 (0.064) | 22/9/5 (1) | 18/12/6 (1) | 20/8/8 (1) | 20/8/8 (1) | 15/14/7 (1) | 11/15/10 (1) | 11/16/9 (1) | 12/16/8 (1) |
| 20 | 19/16/1 (1) | 20/15/1 (1) | 15/19/2 (1) | 18/16/2 (1) | 15/19/2 (1) | 16/18/2 (1) | 15/18/3 (1) | 16/16/4 (1) | 15/17/4 (1) | 15/17/4 (1) |
| 30 | 16/18/1 (1) | 15/19/1 (1) | 16/18/1 (1) | 13/20/2 (1) | 16/17/2 (1) | 17/16/2 (1) | 16/17/2 (1) | 16/15/4 (1) | 15/16/4 (1) | 15/17/3 (1) |
| 50 | 14/19/2 (1) | 12/21/2 (1) | 12/21/2 (1) | 13/20/2 (1) | 13/19/3 (1) | 14/18/3 (1) | 15/17/3 (1) | 15/17/3 (1) | 14/18/3 (1) | 14/18/3 (1) |
| 80 | 12/19/2 (1) | 11/20/2 (1) | 10/21/2 (1) | 9/22/2 (1) | 10/21/2 (1) | 11/20/2 (1) | 14/17/2 (1) | 14/16/3 (1) | 14/16/3 (1) | 10/20/3 (1) |
| 120 | 15/16/1 (1) | 11/20/1 (1) | 9/22/1 (1) | 9/22/1 (1) | 10/21/1 (1) | 9/22/1 (1) | 10/21/1 (1) | 10/20/2 (1) | 10/20/2 (1) | 10/20/2 (1) |

*Tabla 15. Nivel suite, math sin desplazar (post hoc, AP2). Cada celda: problemas con mediana menor para LCGWO / para GWO / iguales, y entre paréntesis el $p$ ajustado. Prueba: prueba de rangos con signo de Wilcoxon, bilateral, pareada por problema, con la mediana de las 30 corridas de cada algoritmo (a diferencia de la prueba por problema, la unidad es el problema) (n = 32 <!-- L:sl-nmin:math --> a 36 <!-- L:count:problems:math:10D --> problemas, todos los grupos de óptimo); corrección: Holm sobre las 60 <!-- L:sl-cells:math --> celdas D × perfil; α = 0.05 <!-- L:design:alpha -->. Se usa el valor final, como en la prueba por problema.*

A nivel suite, la diferencia entre LCGWO y GWO es significativa en 2 <!-- L:sl-sig:cec --> de 50 <!-- L:sl-cells:cec --> celdas de CEC2014, en 0 <!-- L:sl-sig:math --> de 60 <!-- L:sl-cells:math --> de math y en 0 <!-- L:sl-sig:shifted --> de 60 <!-- L:sl-cells:shifted --> de desplazadas <!-- C:C-27 -->. Las dos celdas de CEC2014 favorecen a LCGWO <!-- C:C-27 -->. En ellas, LCGWO tiene la mediana menor en 24/6/0 <!-- L:sl:cec:10D:10x5000 --> problemas con D = 10 y 10×5000 ($p$ ajustado 0.000912 <!-- L:sl-p:cec:10D:10x5000 -->, correlación biserial de rangos pareada 0.82 <!-- L:sl-effect:cec:10D:10x5000 -->) y en 22/8/0 <!-- L:sl:cec:10D:200x250 --> con D = 10 y 200×250 ($p$ ajustado 0.0225 <!-- L:sl-p:cec:10D:200x250 -->, correlación biserial 0.70 <!-- L:sl-effect:cec:10D:200x250 -->); esto sugiere una ventaja de LCGWO en esas dos celdas y no en la suite <!-- C:C-28 -->. Fuera de ellas, la ventaja por prueba de CEC2014 (§5.1.2) no se sostiene a nivel suite: con D = 100 y 250×200, LCGWO gana 18/4/8 <!-- L:rs:cec:100D:250x200 --> por prueba, pero a nivel suite el resultado es 20/10/0 <!-- L:sl:cec:100D:250x200 --> con $p$ ajustado 0.273 <!-- L:sl-p:cec:100D:250x200 -->, no significativo; y con D = 100 y 10×5000, GWO tiene la mediana menor en la mayoría de los problemas (7/23/0 <!-- L:sl:cec:100D:10x5000 -->, $p$ ajustado 0.167 <!-- L:sl-p:cec:100D:10x5000 -->, no significativo) <!-- C:C-27 -->.

En desplazadas el resultado de 0 de 60 no es un hallazgo sobre el algoritmo. Con n = 11 <!-- L:sl-nmin:shifted --> problemas el menor $p$ exacto de dos colas es $2/2^{n}$; multiplicado por las 60 <!-- L:sl-cells:shifted --> celdas de la familia queda 0.0586 <!-- L:sl-floor:shifted -->, mayor que α. Ninguna celda puede ser significativa, ni siquiera con todos los problemas a favor: con D = 10 y 200×250 el resultado es 11/0/0 <!-- L:sl:shifted:10D:200x250 --> y el $p$ ajustado es 0.0586 <!-- L:sl-p:shifted:10D:200x250 --> <!-- C:C-29 -->. El piso es simétrico: con D = 120 y 50×1000 GWO tiene la mediana menor en todos los problemas (0/11/0 <!-- L:sl:shifted:120D:50x1000 -->) y el $p$ ajustado vuelve a ser 0.0586 <!-- L:sl-p:shifted:120D:50x1000 --> <!-- C:C-29 -->. Un resultado no significativo aquí no indica equivalencia ni ausencia de efecto.

En math tampoco hay celdas significativas <!-- C:C-27 -->. La más cercana es D = 10 con 25×2000, con 24/7/5 <!-- L:sl:math:10D:25x2000 --> y $p$ ajustado 0.0639 <!-- L:sl-p:math:10D:25x2000 --> <!-- C:C-27 -->. La tabla mezcla los grupos de óptimo en el origen y fuera del origen, que tienen resultados de signo opuesto (Tabla 11); no calculamos AP2 por grupo. Con D = 120 y 50×1000 el resultado es 9/22/1 <!-- L:sl:math:120D:50x1000 --> (problemas con mediana menor para LCGWO / para GWO / iguales) <!-- C:C-27 -->. El resultado no autoriza a decir que LCGWO y GWO son equivalentes en math.

### 5.3 Desempeño en el tiempo (ECDF/AUC, *post hoc*)

Esta subsección es descriptiva y no incluye pruebas (AP1, §4.5.3). La ECDF da la fracción de combinaciones (problema, corrida, objetivo) resueltas en función de las evaluaciones, con 51 <!-- L:design:p1-targets --> objetivos log-espaciados de 1e2 <!-- L:design:p1-target-high --> a 1e-8 <!-- L:design:p1-target-low --> sobre el error $f - f^*$; la AUC es el área bajo esa curva. Una diferencia de AUC menor que 0.02 <!-- L:design:auc-tie --> se lee como empate práctico. Los perfiles de figura son 10×5000, 200×250 y 5000×10, por bloque suite × D × perfil: 60 <!-- L:auc-blocks:shifted --> bloques en desplazadas, 50 <!-- L:auc-blocks:cec --> en CEC2014 y 60 <!-- L:auc-blocks:math --> en math. Se grafica un punto por época más el punto inicial, de modo que los perfiles con pocas épocas dan curvas gruesas. Math excluye las funciones de óptimo no verificado; ingeniería no entra.

#### 5.3.1 Funciones desplazadas

![ECDF de LCGWO y GWO en funciones desplazadas, por D (filas) y perfil 10×5000, 200×250 y 5000×10 (columnas)](figures/fig_ecdf_shifted.png)


*Figura 3. ECDF (fracción resuelta frente a evaluaciones, escala logarítmica) de LCGWO y GWO en funciones desplazadas, con 51 <!-- L:design:p1-targets --> objetivos de 1e2 <!-- L:design:p1-target-high --> a 1e-8 <!-- L:design:p1-target-low --> sobre $f - f^*$. Un panel por D y perfil. Análisis *post hoc* descriptivo: sin prueba, sin corrección y sin α; el efecto se mide con la diferencia de AUC (Tabla 16).*

| D | 10×5000 LCGWO | 10×5000 GWO | 200×250 LCGWO | 200×250 GWO | 5000×10 LCGWO | 5000×10 GWO |
|:--|--:|--:|--:|--:|--:|--:|
| 10 | 0.166 | 0.140 | 0.324 | 0.141 | 0.276 | 0.123 |
| 20 | 0.088 | 0.087 | 0.215 | 0.092 | 0.179 | 0.078 |
| 30 | 0.065 | 0.067 | 0.155 | 0.077 | 0.124 | 0.063 |
| 50 | 0.045 | 0.046 | 0.086 | 0.058 | 0.067 | 0.047 |
| 80 | 0.032 | 0.032 | 0.052 | 0.044 | 0.038 | 0.034 |
| 120 | 0.024 | 0.024 | 0.037 | 0.034 | 0.027 | 0.028 |

*Tabla 16. AUC de la ECDF en funciones desplazadas, por D y perfil, para LCGWO y GWO (post hoc, AP1). Descriptiva: sin prueba, sin corrección y sin α. Una diferencia menor que 0.02 <!-- L:design:auc-tie --> es un empate práctico. Se muestran los perfiles 10×5000, 200×250 y 5000×10.*

En los perfiles 200×250 y 5000×10 con D ≤ 50, LCGWO resuelve más combinaciones por unidad de presupuesto que GWO: con 200×250 y D = 10 la AUC es 0.324 <!-- L:auc:shifted:10D:200x250:ILSMGWO --> frente a 0.141 <!-- L:auc:shifted:10D:200x250:GWO --> (diferencia 0.183 <!-- L:auc-diff:shifted:10D:200x250 -->), y con 5000×10 y D = 10 la diferencia es 0.153 <!-- L:auc-diff:shifted:10D:5000x10 --> <!-- C:C-34 -->. LCGWO supera a GWO en más de 0.02 <!-- L:design:auc-tie --> en 10 <!-- L:auc-count:shifted:10D:ilsm --> de los 10 <!-- L:design:profiles --> bloques de D = 10, en 9 <!-- L:auc-count:shifted:20D:ilsm --> de D = 20, en 8 <!-- L:auc-count:shifted:30D:ilsm --> de D = 30 y en 6 <!-- L:auc-count:shifted:50D:ilsm --> de D = 50, y GWO no la supera en ningún bloque con esos D <!-- C:C-34 -->; en total son 33 <!-- L:auc-count:shifted:all:ilsm --> de 60 <!-- L:auc-blocks:shifted --> bloques, con 0 <!-- L:auc-count:shifted:all:gwo --> a favor de GWO (resumen de conteo sobre D, no prueba) <!-- C:C-34 -->. Con D = 80 y D = 120 todos los bloques empatan (10 <!-- L:auc-count:shifted:80D:tie --> y 10 <!-- L:auc-count:shifted:120D:tie --> de 10 <!-- L:design:profiles -->): la mayor diferencia es 0.016 <!-- L:auc-diff:shifted:80D:1000x50 --> con D = 80 y 0.007 <!-- L:auc-diff:shifted:120D:1000x50 --> con D = 120, con 1000×50 <!-- C:C-34 -->.

Hay una contraparte. Con 10×5000, LCGWO y GWO empatan en 5 <!-- L:auc-count:shifted:10x5000:tie --> de los 6 D, y con D = 10 LCGWO supera a GWO (1 <!-- L:auc-count:shifted:10x5000:ilsm --> bloque, con diferencia 0.026 <!-- L:auc-diff:shifted:10D:10x5000 -->; resumen de conteo por perfil sobre D, no prueba) <!-- C:C-34 -->.

#### 5.3.2 CEC2014

![ECDF de LCGWO y GWO en CEC2014, por D (filas) y perfil 10×5000, 200×250 y 5000×10 (columnas)](figures/fig_ecdf_cec.png)


*Figura 4. ECDF de LCGWO y GWO en CEC2014 (misma construcción que la Figura 3), con $f^* = 100k$ para la función $F_k$. Análisis *post hoc* descriptivo: sin prueba, sin corrección y sin α; el efecto se mide con la diferencia de AUC (Tabla 17). Las dos curvas se superponen y quedan en una fracción baja: por una limitación del análisis (objetivos congelados), esta figura no distingue a los algoritmos.*

| D | 10×5000 LCGWO | 10×5000 GWO | 200×250 LCGWO | 200×250 GWO | 5000×10 LCGWO | 5000×10 GWO |
|:--|--:|--:|--:|--:|--:|--:|
| 10 | 0.047 | 0.044 | 0.053 | 0.044 | 0.047 | 0.039 |
| 20 | 0.029 | 0.028 | 0.045 | 0.030 | 0.039 | 0.027 |
| 30 | 0.021 | 0.021 | 0.030 | 0.023 | 0.025 | 0.020 |
| 50 | 0.016 | 0.016 | 0.022 | 0.018 | 0.019 | 0.016 |
| 100 | 0.012 | 0.012 | 0.015 | 0.013 | 0.013 | 0.012 |

*Tabla 17. AUC de la ECDF en CEC2014, por D y perfil, para LCGWO y GWO (post hoc, AP1). Descriptiva: sin prueba, sin corrección y sin α. Se muestran los perfiles 10×5000, 200×250 y 5000×10. El empate de los 50 <!-- L:auc-blocks:cec --> bloques refleja la elección de objetivos, no paridad entre los algoritmos.*

En CEC2014, los 10 <!-- L:design:profiles --> bloques de cada D empatan (10 <!-- L:auc-count:cec:10D:tie --> con D = 10, 10 <!-- L:auc-count:cec:20D:tie --> con D = 20, 10 <!-- L:auc-count:cec:30D:tie --> con D = 30, 10 <!-- L:auc-count:cec:50D:tie --> con D = 50 y 10 <!-- L:auc-count:cec:100D:tie --> con D = 100), de modo que las 50 <!-- L:auc-blocks:cec --> diferencias de AUC entre LCGWO y GWO quedan dentro del umbral de empate (resumen de conteo sobre D: 50 <!-- L:auc-count:cec:all:tie --> empates, 0 <!-- L:auc-count:cec:all:ilsm --> a favor de LCGWO y 0 <!-- L:auc-count:cec:all:gwo --> a favor de GWO); la mayor diferencia es 0.019 <!-- L:auc-diff:cec:20D:1000x50 --> <!-- C:C-35 -->. Este resultado es una limitación del análisis y no un resultado sobre los algoritmos. Con los objetivos congelados de 1e2 <!-- L:design:p1-target-high --> a 1e-8 <!-- L:design:p1-target-low -->, entre 0.13 <!-- L:cec-below-1e2:min:ILSMGWO --> y 0.49 <!-- L:cec-below-1e2:max:ILSMGWO --> de las corridas de LCGWO por bloque terminan con un error de 1e2 <!-- L:design:p1-target-high --> o menor, y entre 0.13 <!-- L:cec-below-1e2:min:GWO --> y 0.45 <!-- L:cec-below-1e2:max:GWO --> en GWO, pero casi ninguna cruza los objetivos más bajos; por eso la fracción resuelta final no pasa de 0.102 <!-- L:ecdf-final:cec:20D:250x200:ILSMGWO --> y las AUC de la tabla quedan entre 0.012 <!-- L:auc:cec:100D:10x5000:GWO --> y 0.053 <!-- L:auc:cec:10D:200x250:ILSMGWO --> <!-- C:C-35 -->. El empate de AUC en CEC2014 no contradice las victorias por prueba de §5.1.2 ni el nivel suite de §5.2, y no es evidencia de paridad.

#### 5.3.3 Math sin desplazar

![ECDF de LCGWO y GWO en math sin desplazar, por D (filas) y perfil 10×5000, 200×250 y 5000×10 (columnas)](figures/fig_ecdf_math.png)


*Figura 5. ECDF de LCGWO y GWO en math sin desplazar (misma construcción que la Figura 3); excluye las funciones de óptimo no verificado. Análisis *post hoc* descriptivo: sin prueba, sin corrección y sin α; el efecto se mide con la diferencia de AUC (Tabla 18). La figura no separa los grupos de ubicación del óptimo.*

| D | 10×5000 LCGWO | 10×5000 GWO | 200×250 LCGWO | 200×250 GWO | 5000×10 LCGWO | 5000×10 GWO |
|:--|--:|--:|--:|--:|--:|--:|
| 10 | 0.316 | 0.303 | 0.465 | 0.439 | 0.441 | 0.448 |
| 20 | 0.191 | 0.178 | 0.359 | 0.315 | 0.339 | 0.349 |
| 30 | 0.151 | 0.142 | 0.292 | 0.264 | 0.279 | 0.316 |
| 50 | 0.120 | 0.111 | 0.216 | 0.213 | 0.205 | 0.280 |
| 80 | 0.101 | 0.094 | 0.160 | 0.180 | 0.169 | 0.243 |
| 120 | 0.086 | 0.080 | 0.133 | 0.155 | 0.143 | 0.221 |

*Tabla 18. AUC de la ECDF en math sin desplazar, por D y perfil, para LCGWO y GWO (post hoc, AP1). Descriptiva: sin prueba, sin corrección y sin α. Se muestran los perfiles 10×5000, 200×250 y 5000×10.*

La AUC de math es consistente con que la ventaja en el tiempo de LCGWO se concentre en E intermedio y D bajo: con 200×250 y D = 20 la AUC es 0.359 <!-- L:auc:math:20D:200x250:ILSMGWO --> frente a 0.315 <!-- L:auc:math:20D:200x250:GWO --> (0.044 <!-- L:auc-diff:math:20D:200x250 -->) <!-- C:C-36 -->. Los recuentos por D sugieren lo mismo: LCGWO supera a GWO en más de 0.02 <!-- L:design:auc-tie --> en 6 <!-- L:auc-count:math:10D:ilsm --> de los 10 <!-- L:design:profiles --> bloques de D = 10, en 8 <!-- L:auc-count:math:20D:ilsm --> de D = 20 y en 6 <!-- L:auc-count:math:30D:ilsm --> de D = 30, y con D ≥ 50 no lo supera en ningún bloque (0 <!-- L:auc-count:math:50D:ilsm --> con D = 50, 0 <!-- L:auc-count:math:80D:ilsm --> con D = 80 y 0 <!-- L:auc-count:math:120D:ilsm --> con D = 120) <!-- C:C-36 -->. GWO supera a LCGWO en 2 <!-- L:auc-count:math:50D:gwo --> bloques con D = 50, en 5 <!-- L:auc-count:math:80D:gwo --> con D = 80 y en 6 <!-- L:auc-count:math:120D:gwo --> con D = 120; con 5000×10 la diferencia es de -0.075 <!-- L:auc-diff:math:50D:5000x10 --> con D = 50 y de -0.078 <!-- L:auc-diff:math:120D:5000x10 --> con D = 120, mientras que con D = 10 es -0.007 <!-- L:auc-diff:math:10D:5000x10 -->, un empate práctico <!-- C:C-36 -->. Este patrón es consistente con el de §5.1.3: en math, GWO resuelve más combinaciones con D alto. La AUC no está separada por ubicación del óptimo.

### 5.4 Misma función sin desplazar y desplazada (AP3, *post hoc*)

AP3 compara el resultado de LCGWO frente a GWO en la misma función sin desplazar (math) y desplazada, para las 8 <!-- L:rs:e2:functions --> funciones que están en las dos suites: Ackley01, Alpine01, ChungReynolds, Csendes, DixonPrice, Griewank, Salomon y Zacharov. La unidad es la celda función × D × perfil; no hay prueba nueva, solo se cruzan los resultados de §5.1. Hay 480 <!-- L:rs:e2:cells --> celdas, repartidas por igual entre los seis D, y no son independientes: las mismas funciones se repiten en todos los D y perfiles.

| D | celdas | W/T/L sin desplazar | W/T/L desplazada | mejora | igual | empeora |
|:--|--:|--:|--:|--:|--:|--:|
| 10 | 80 | 30/21/29 | 74/2/4 | 46 | 34 | 0 |
| 20 | 80 | 16/16/48 | 62/13/5 | 54 | 26 | 0 |
| 30 | 80 | 11/10/59 | 58/12/10 | 57 | 22 | 1 |
| 50 | 80 | 2/4/74 | 48/11/21 | 56 | 24 | 0 |
| 80 | 80 | 1/1/78 | 40/12/28 | 50 | 29 | 1 |
| 120 | 80 | 1/1/78 | 36/8/36 | 42 | 38 | 0 |

*Tabla 19. Resultado de LCGWO frente a GWO en las mismas funciones sin desplazar y desplazadas (AP3, post hoc), por D. Cada D tiene 80 celdas función × perfil. "Mejora", "igual" y "empeora" cuentan celdas cuyo resultado cambia (L→T, L→W, T→W), no cambia o empeora al desplazar. Descriptiva: usa los W/T/L ya calculados por la prueba de suma de rangos de Wilcoxon con Holm por bloque (α = 0.05 <!-- L:design:alpha -->); no hay prueba nueva.*

Al pasar de la versión sin desplazar a la desplazada, el resultado de LCGWO frente a GWO mejora en 305 <!-- L:rs:e2:mejora --> de las 480 <!-- L:rs:e2:cells --> celdas, queda igual en 173 <!-- L:rs:e2:igual --> y empeora en 2 <!-- L:rs:e2:empeora --> (resumen de conteo sobre D, no prueba) <!-- C:C-67 -->. Sumando las celdas, el W/T/L es 61/53/366 <!-- L:rs:e2:math --> sin desplazar y 318/58/104 <!-- L:rs:e2:shifted --> desplazadas <!-- C:C-67 -->. Esto es consistente con que el signo del resultado dependa de la ubicación del óptimo, pero el desplazamiento mueve el óptimo respecto del origen y del centro de la caja a la vez, y no separa ambos sesgos. Es una comparación descriptiva entre dos suites y no una prueba de causa.

### 5.5 Curvas de convergencia ilustrativas

![Error mediano frente a evaluaciones para LCGWO y GWO con D = 30, en ocho paneles](figures/fig_convergence_ilsm.png)


*Figura 6. Error mediano $f - f^*$ (escala logarítmica) frente a evaluaciones para LCGWO (azul, continua) y GWO (naranja, discontinua), con D = 30. Cuatro funciones (Ackley01 desplazada, Rastrigin desplazada, CEC2014 F1 y CEC2014 F10) y dos perfiles (100×500 arriba, 1000×50 abajo). **Figura ilustrativa: sin banda intercuartílica (solo la mediana de las corridas), sin prueba propia, sin corrección y sin α.** La elección de las cuatro funciones no sigue un criterio declarado.*

La figura ilustra la forma de las curvas con D = 30; no se lee como muestra representativa. Las cuatro funciones se escogieron sin un criterio que podamos declarar, y las curvas no llevan banda de dispersión: es una limitación de esta figura ilustrativa, que no se usa como evidencia. Según la prueba de §5.1, en los ocho paneles LCGWO gana, empata y pierde en la distribución 2/4/2 <!-- L:rs:conv-panels --> (ganados/empatados/perdidos); esto sugiere un panorama mixto, sin que los ocho paneles permitan generalizar <!-- C:C-69 -->. Con 100×500, LCGWO termina con error mediano de 2.013 <!-- L:err:ILSMGWO:Shifted_Opfunu_Ackley01_30D:100x500 --> en Ackley01 frente a 2.035 <!-- L:err:GWO:Shifted_Opfunu_Ackley01_30D:100x500 --> de GWO, y de 59.7 <!-- L:err:ILSMGWO:Shifted_Opfunu_Rastrigin_30D:100x500 --> en Rastrigin frente a 63.0 <!-- L:err:GWO:Shifted_Opfunu_Rastrigin_30D:100x500 -->; en ambas la prueba da empate <!-- C:C-69 -->. Con 1000×50, a simple vista LCGWO baja más rápido al principio y se estanca, y GWO desciende al final y termina por debajo: en Ackley01 el error final mediano es 5.75 <!-- L:err:ILSMGWO:Shifted_Opfunu_Ackley01_30D:1000x50 --> frente a 4.51 <!-- L:err:GWO:Shifted_Opfunu_Ackley01_30D:1000x50 -->, y en Rastrigin 97.0 <!-- L:err:ILSMGWO:Shifted_Opfunu_Rastrigin_30D:1000x50 --> frente a 69.6 <!-- L:err:GWO:Shifted_Opfunu_Rastrigin_30D:1000x50 -->, con derrota de LCGWO en ambas <!-- C:C-69 -->. En CEC2014 F1, LCGWO gana en los dos perfiles; en F10 empata en ambos <!-- C:C-69 -->.

El estancamiento de LCGWO con 1000×50 es una observación visual. No tenemos una traza de diversidad que lo explique y no afirmamos su causa.

### 5.6 Discusión

Leemos la evidencia de §5.1 a §5.5 como una comparación entre LCGWO y GWO, cada lectura con su alcance (una suite, un D y una partición E × P). Ninguna se extiende a otras suites ni a otros algoritmos, y todos los análisis son *post hoc*; los de §5.2 a §5.4 además se congelaron por escrito antes de calcularse (§4.5.3). Las hipótesis de diseño H1 y H2 (§2.3) no se prueban aquí.

**Lo que dice la comparación.** Por prueba, LCGWO gana más pruebas de las que pierde a GWO en desplazadas con D ≤ 80 y en CEC2014 en los cinco D (por ejemplo 100/5/5 <!-- L:rs:d:shifted:10D --> con D = 10 en desplazadas y 133/72/95 <!-- L:rs:d:cec:100D --> con D = 100 en CEC2014) <!-- C:C-60 --><!-- C:C-61 -->. En math sin desplazar GWO gana más desde D = 20 (84/41/195 <!-- L:rs:d:math:120D --> con D = 120) <!-- C:C-62 -->, y en ingeniería el signo cambia con el perfil: 11/6/4 <!-- L:rs:p:eng:10x5000 --> con E = 10 y 6/4/11 <!-- L:rs:p:eng:5000x10 --> con E = 5000 <!-- C:C-63 -->. La ventaja no es uniforme: depende de la suite, de D y de la partición E × P.

**La ubicación del óptimo.** En math, el resultado separa los grupos: GWO gana la mayoría de las pruebas cuando el óptimo está en el origen con D ≥ 20 (8/20/152 <!-- L:rs:d:origin:120D --> con D = 120) <!-- C:C-64 -->, y LCGWO gana más de las que pierde fuera del origen con D ≤ 80 (69/14/7 <!-- L:rs:d:off-origin:20D --> con D = 20) <!-- C:C-65 -->. La advertencia de que los benchmarks con el óptimo en el centro favorecen a los algoritmos con sesgo hacia el centro [5] <!-- C:C-04 --> es un contexto coherente con ese patrón. En AP3, desplazar las mismas funciones mejora el resultado de LCGWO en 305 <!-- L:rs:e2:mejora --> de 480 <!-- L:rs:e2:cells --> celdas <!-- C:C-67 -->. Estos datos son consistentes con W1, sin ser soporte independiente (§5.1.3, §5.4), y no la demuestran: no separan el sesgo al origen del sesgo al centro y no atribuimos a ninguna propiedad de LCGWO la diferencia.

**Lo que no se sostiene.** La ventaja por prueba sobre GWO no se sostiene a nivel suite, salvo en 2 <!-- L:sl-sig:cec --> de 50 <!-- L:sl-cells:cec --> celdas de CEC2014 <!-- C:C-27 -->. En desplazadas, con n = 11 <!-- L:sl-nmin:shifted --> problemas, el menor $p$ ajustado alcanzable es 0.0586 <!-- L:sl-floor:shifted --> y ninguna celda puede ser significativa; un resultado no significativo ahí no indica equivalencia <!-- C:C-29 -->. El rango de Friedman de dos algoritmos favorece a LCGWO en tres de las cuatro suites, pero es un resumen descriptivo y no una prueba <!-- C:C-70 -->. En desplazadas con E = 5000 GWO gana en funciones concretas (Ackley01, Rastrigin y Salomon, entre otras) <!-- C:C-68 -->. Con E = 5000 y D bajo la ventaja de LCGWO en CEC2014 también se reduce (8/15/7 <!-- L:rs:cec:10D:5000x10 --> con D = 10) <!-- C:C-61 -->. Y en CEC2014 el empate de AUC no se lee como paridad, porque proviene de los objetivos congelados <!-- C:C-35 -->.

**Qué atribuimos y qué no.** La comparación es entre dos algoritmos completos. La diferencia con GWO es la de LCGWO tal como se corrió, y no la atribuimos a ningún componente de su diseño (planificación de $a$, memoria de pasos o cambio de distancia). Las motivaciones de diseño H1 y H2 siguen sin probarse en este artículo; los resultados de §5.1 a §5.4 no las apoyan ni las contradicen.

### 5.7 Amenazas a la validez y limitaciones

Aquí se reúne lo que limita la lectura de §5.1 a §5.6. Las desviaciones del diseño están en §4.7; aquí decimos qué le hacen a las conclusiones.

- **Sin prerregistro.** El diseño no se prerregistró: las corridas ya se habían inspeccionado cuando se fijó el plan de análisis. Todas las pruebas y las preguntas P-H son *post hoc*, incluidos AP1, AP2 y AP3, aunque sus criterios se congelaron por escrito antes de calcularse (§4.5.3). Los valores $p$ no tienen la lectura confirmatoria de un diseño prerregistrado.
- **Prueba no pareada.** Las 30 <!-- L:design:trials --> corridas de los dos algoritmos comparten semillas (1000-1029 <!-- L:design:seeds -->), pero la prueba de suma de rangos no las empareja. Mantuvimos la prueba original del barrido; este artículo no reporta otra prueba como análisis de sensibilidad. Una prueba que use la estructura de las semillas podría dar otros recuentos.
- **Sin comparador del estado del arte ni GWO canónico.** Solo comparamos LCGWO con GWO. No hay algoritmos de la familia SHADE [13], ni variantes cercanas de GWO con retroalimentación de búsquedas exitosas [4], ni CMA-ES [20], ni el GWO canónico sin selección codiciosa como brazo. Es una decisión de diseño de este estudio exploratorio, y nada de lo reportado permite concluir algo frente a ellos.
- **Sin atribución a componentes.** La comparación es con LCGWO completo; no separa la contribución de ninguna parte de su diseño, y no reclamamos novedad algorítmica.
- **Sin ajuste de parámetros.** Ningún algoritmo se ajustó. Los valores de LCGWO son fijos, entre ellos $H$ = 6 <!-- L:design:memory-H --> ranuras y la escala de Cauchy de 0.1 <!-- L:design:cauchy-scale -->. Los resultados pueden depender de esos valores, y este diseño no lo separa.
- **El GWO comparado es una reimplementación.** Usa selección codiciosa padre-hijo, la misma que LCGWO, y horizonte $T = E - 1$ <!-- C:C-42 -->. No es el GWO canónico [1] y no se validó contra código de referencia. La diferencia podría no trasladarse al GWO canónico.
- **La suite desplazada mide sesgo, no invarianza.** Se construyó con una sola semilla de desplazamiento, 2027 <!-- L:design:shift-seed -->, de modo que su resultado depende de un único vector de desplazamiento y no muestrea la variabilidad entre instancias. El desplazamiento no separa el sesgo al origen del sesgo al centro.
- **Potencia en desplazadas.** Con n = 11 <!-- L:sl-nmin:shifted --> problemas por D y Holm sobre 60 <!-- L:sl-cells:shifted --> celdas, el suelo de significancia es 0.0586 <!-- L:sl-floor:shifted --> <!-- C:C-29 -->. El nivel suite no puede dar un resultado significativo en esa suite, y su ausencia no es evidencia de equivalencia. En las tres suites el nivel suite casi nunca es significativo (2 <!-- L:sl-sig:cec --> de 50 <!-- L:sl-cells:cec --> celdas en CEC2014 y 0 <!-- L:sl-sig:math --> de 60 <!-- L:sl-cells:math --> en math) <!-- C:C-27 -->.
- **En CEC2014 la AUC empata por los objetivos.** Las 50 <!-- L:auc-count:cec:all:tie --> diferencias de AUC caen dentro del umbral de empate. Con los objetivos congelados, entre 0.13 <!-- L:cec-below-1e2:min:ILSMGWO --> y 0.49 <!-- L:cec-below-1e2:max:ILSMGWO --> de las corridas de LCGWO por bloque terminan con error de 1e2 o menor y pocas cruzan los objetivos más bajos, así que la ECDF final queda baja. El empate es una limitación del análisis y no paridad <!-- C:C-35 -->.
- **No se siguió el protocolo oficial de CEC2014.** El reporte técnico fija 51 <!-- L:lit:cec2014-runs --> corridas por problema y un presupuesto de 10000·D <!-- L:lit:cec2014-maxfes --> evaluaciones [21]. Nosotros corrimos 30 <!-- L:design:trials --> corridas y 50,000 <!-- L:design:nfe --> evaluaciones en todos los D. Los resultados en CEC2014 no son comparables con los publicados con el protocolo oficial.
- **Corrección de comparaciones múltiples.** Holm corrige dentro de cada bloque suite × D × perfil (en ingeniería, dentro de cada perfil y de cada dimensión del problema). En ingeniería las familias son de 1 a 3 problemas, de modo que muchas pruebas quedan sin corrección efectiva. No hay corrección entre bloques, y por eso los conteos agregados sobre D o perfiles son descriptivos. El tamaño de efecto $r$ se reporta solo como mediana entre las pruebas significativas.
- **Los análisis AP1, AP2, AP3 y las curvas son descriptivos o *post hoc*.** Las curvas de convergencia (§5.5) no llevan banda de dispersión ni criterio de selección de funciones, son ilustrativas y no sostienen ningún claim por sí solas. AP3 cruza resultados ya calculados de 8 <!-- L:rs:e2:functions --> funciones; sus 480 <!-- L:rs:e2:cells --> celdas repiten las mismas funciones en todos los D y perfiles, de modo que no son independientes.
- **Ingeniería.** La prueba compara el valor final penalizado, sin una regla de factibilidad primero, de modo que un valor bajo puede corresponder a una solución que viola restricciones. Los 21 <!-- L:rs:problems:eng --> problemas incluyen RobotGripperProblem y SCPP, que pueden ser el mismo problema (sus resultados resumidos son idénticos en los 10 perfiles de la tabla de ingeniería del apéndice); si lo fueran, el conjunto tendría un problema duplicado y los recuentos de ingeniería lo contarían dos veces.
- **Math.** Los conjuntos de funciones difieren ligeramente entre análisis por las exclusiones (grupo de óptimo no verificado).
- **Los tiempos no se reportan.** El tiempo de ejecución se midió con 16 procesos en paralelo y con compilación JIT incluida, de modo que no sirve como medida de costo. No afirmamos nada sobre el costo computacional de LCGWO frente a GWO.

<!--
Claims usados: C-04, C-27, C-28, C-29, C-34, C-35, C-36, C-42, C-60, C-61, C-62, C-63, C-64, C-65, C-66, C-67, C-68, C-69 (suggested), C-70 (suggested). C-28 (suggested) se redactó con "sugiere".
No se usan: C-01, C-13, C-14, C-71 (el cronograma de a y la forma analítica no se discuten en esta sección).

PENDIENTES creados:
Ninguno con la marca PENDIENTE. Observaciones:
1. Sin id de ledger, y por eso sin número en el texto: recuento de perfiles de ingeniería con ILSMGWO mejor (se dice "todos los perfiles salvo 5000×10"); W/T/L por D de la Tabla AP3 (la tabla los trae sin id, solo se citan los totales rs:e2:*).
2. Los resultados por panel de fig_convergence_ilsm (Ackley01, Rastrigin, F1, F10) se verificaron contra rs_tests.csv (resultado de Outcome_Holm: 100×500 empate/empate, 1000×50 derrota/derrota en desplazadas; F1 victoria/victoria y F10 empate/empate en CEC2014) pero no tienen id por panel; se respaldan con rs:conv-panels = 2/4/2.
3. La tabla T_wtl_grupos no trae la columna "Math completa" (la tabla anterior sí); la suma por D de math está en rs:d:math:<D>.
4. C-61 menciona "gana más de las que pierde en los cinco D"; verificado con rs:d:cec:* (125/152/23 ... 133/72/95).

Propuestas de nuevos claims (no afirmados):
- N-1: ingeniería, en todos los perfiles salvo 5000×10 ILSMGWO gana más de las que pierde (rs:p:eng:*); C-63 dice "9 perfiles" pero ese número no tiene id.
- N-2: resultados por panel de la figura de convergencia (rs_tests.csv, D = 30, 100×500 y 1000×50).
- N-3: el efecto de Holm sobre el conteo de desplazadas (rs:sum-raw:shifted frente a rs:sum:shifted) como descripción de la corrección.
Correcciones del revisor (2026-12-16): desplazadas con D = 120 queda parejo (rs:d:shifted:120D); sin grupo de funciones ruidosas; análisis AP1-AP3; ejemplo de AP2 con 100D 250x200; Friedman de dos algoritmos movido al final de §5.1; E = 100 en CEC2014 con D = 100; pie de sl_math corregido; Holm de ingeniería con la amenaza de familias de 1 a 3 problemas; RobotGripperProblem y SCPP con resultados resumidos idénticos en los 10 perfiles (apéndice).
-->


---

## 6. Conclusiones y trabajo futuro

Este estudio exploratorio y *post hoc* compara LCGWO con GWO con selección codiciosa bajo 10 <!-- L:design:profiles --> particiones E × P de un presupuesto de 50,000 <!-- L:design:nfe --> evaluaciones, con la prueba de suma de rangos de Wilcoxon sobre el valor final de 30 <!-- L:design:trials --> corridas por algoritmo. Por prueba, LCGWO gana más de las que pierde en funciones desplazadas y en CEC2014, y pierde más en math sin desplazar <!-- C:C-60, C-61, C-62 -->. La ventaja es más estrecha a nivel suite: solo 2 <!-- L:sl-sig:cec --> celdas de CEC2014 son significativas, y ninguna de math ni de desplazadas <!-- C:C-27 -->. Los resultados no se atribuyen a ningún componente de LCGWO.

### 6.1 Estado de cada debilidad e hipótesis

| Motivación o hipótesis | Estado |
|---|---|
| W1: el término de distancia depende del origen | Argumento algebraico con lecturas consistentes en math (origen frente a fuera del origen) y en AP3; sin atribución causal, porque comparan a LCGWO completo con GWO, y sin prueba de trayectorias <!-- C:C-04, C-64, C-65, C-67 --> |
| H1: la fase de paso amplio depende del horizonte | No evaluada en este artículo; motivación de diseño de M2. Solo se describe la forma de la planificación <!-- C:C-13 --> |
| H2: los coeficientes de paso se adaptan al historial de éxitos | No evaluada en este artículo; motivación de diseño de M3 |
| Comparación LCGWO frente a GWO | Descrita por prueba y por D, con celdas de ventaja y de pérdida; a nivel suite, solo 2 <!-- L:sl-sig:cec --> celdas de CEC2014 <!-- C:C-60, C-61, C-62, C-63, C-27, C-29 --> |

*Tabla 20. Estado de la motivación W1 y de las hipótesis de diseño H1 y H2. Alcance: suites desplazada, CEC2014, math e ingeniería, por D y partición E × P; análisis post hoc.*

**W1.** M1 se motivó con un argumento algebraico sobre cómo el término de distancia de GWO cambia ante una traslación (§3), sin comprobación con trayectorias, y los benchmarks con el óptimo cerca del centro favorecen al sesgo hacia él [5] <!-- C:C-04 -->. Con el óptimo en el origen y D ≥ 20, GWO gana la mayoría de las pruebas (con D = 120, 8/20/152 <!-- L:rs:d:origin:120D -->) <!-- C:C-64 -->; fuera del origen, LCGWO gana más de las que pierde con D ≤ 80 <!-- C:C-65 -->, y al desplazar las 8 <!-- L:rs:e2:functions --> funciones comunes el resultado de LCGWO mejora en 305 <!-- L:rs:e2:mejora --> de 480 <!-- L:rs:e2:cells --> celdas <!-- C:C-67 -->. Estas lecturas son consistentes con W1, sin ser soporte independiente (§5.1.3, §5.4), y no la prueban: cada comparación enfrenta a LCGWO completo con GWO.

**H1 y H2.** Son motivaciones de diseño de M2 y M3 y no se evaluaron aquí. La planificación de $a$ con exponente $\ln(t+1)$ mantiene $a > 1$ durante el 67 % <!-- L:sched-a-gt1-pct:10 --> de las épocas con $E = 10$ y el 92 % <!-- L:sched-a-gt1-pct:5000 --> con $E = 5000$, frente a la mitad con la planificación lineal <!-- C:C-13 -->. Eso describe la planificación, no su efecto en los resultados.

**Comparación LCGWO frente a GWO.** Por prueba, LCGWO gana más de las que pierde en desplazadas con D = 10 a 80 y en CEC2014 con los cinco D <!-- C:C-60, C-61 -->, pierde más en math sin desplazar con D ≥ 20 <!-- C:C-62 -->, y en ingeniería suma 115/44/51 <!-- L:rs:sum:eng --> con 6/4/11 <!-- L:rs:p:eng:5000x10 --> con 5000×10 <!-- C:C-63 -->. A nivel suite, la diferencia es significativa en 2 <!-- L:sl-sig:cec --> de 50 <!-- L:sl-cells:cec --> celdas de CEC2014 <!-- C:C-27 -->.

### 6.2 Contribuciones (*post hoc*)

La primera contribución es la comparación por prueba de LCGWO con GWO bajo diez particiones del presupuesto, por suite, D y perfil, con la prueba original del barrido y sin elegir los bloques favorables <!-- C:C-60, C-61, C-62, C-63 -->. La segunda es la lectura de math sin desplazar por grupo de óptimo, donde el grupo del óptimo coincide con el signo del conteo <!-- C:C-64, C-65 -->. La tercera es la lectura a nivel suite, con el problema como unidad, que reduce la diferencia a 2 de 50 celdas de CEC2014 y a ninguna de math ni de desplazadas <!-- C:C-27 -->. La cuarta es la lectura descriptiva con ECDF y AUC, que en desplazadas favorece a LCGWO en 33 <!-- L:auc-count:shifted:all:ilsm --> bloques y a GWO en 0 <!-- L:auc-count:shifted:all:gwo --> <!-- C:C-34 -->, y que en CEC2014 empata por la elección de objetivos <!-- C:C-35 -->. La quinta es AP3, la comparación de las mismas funciones sin desplazar y desplazadas <!-- C:C-67 -->. LCGWO es una variante no publicada que reúne el movimiento con distancia $\lvert L - x\rvert$, la planificación de $a$ con exponente $\ln(t+1)$ y una memoria de éxitos de un solo multiplicador de paso; ninguna de las tres piezas se presenta como propuesta nueva (§3).

### 6.3 Limitaciones principales

Las conclusiones valen para este diseño y no más allá. No hubo prerregistro: todas las pruebas son *post hoc*. No hay comparador del estado del arte, no se ajustó ningún algoritmo, y el GWO comparado es una reimplementación con selección codiciosa que no se validó contra el GWO canónico <!-- C:C-42 -->. No atribuimos la diferencia con GWO a ningún componente de LCGWO ni reclamamos novedad algorítmica. Las corridas comparten semillas, pero la prueba no las empareja: mantuvimos la prueba original del barrido. Holm corrige dentro de cada bloque y no entre los 4,440 <!-- L:rs:tests --> contrastes, y los conteos sumados sobre D y perfiles son resúmenes y no pruebas. La suite desplazada mide sesgo y no invarianza, depende de una sola semilla de desplazamiento, y con n = 11 <!-- L:sl-nmin:shifted --> problemas su suelo de significancia a nivel suite es 0.0586 <!-- L:sl-floor:shifted --> <!-- C:C-29 -->. En CEC2014 no seguimos el protocolo oficial y la AUC empata por los objetivos congelados, no por paridad <!-- C:C-35 -->. En ingeniería, la prueba compara el valor final penalizado por violación, sin regla de factibilidad primero, y RobotGripperProblem y SCPP pueden ser el mismo problema. El grupo de math con óptimo no verificado se reporta sin interpretar su calidad. AP3 es descriptiva y sus celdas no son independientes. No reportamos tiempos. El texto completo de Tsai y Shi 2024 [8] sigue sin leerse, así que no afirmamos novedad en el término de distancia. El detalle está en §5.

### 6.4 Trabajo futuro derivado de las limitaciones

- **Sin estado del arte.** Comparar LCGWO con un algoritmo de la familia SHADE, por ejemplo L-SHADE [13], y con variantes de GWO con retroalimentación de búsquedas exitosas [4], bajo el protocolo oficial de CEC2014 [21] y con el presupuesto por dimensión que ese protocolo fija.
- **Atribución a componentes.** Un estudio que atribuya la diferencia con GWO a los tres cambios de LCGWO, con un diseño que lo planee desde el inicio y con sus propias hipótesis, necesario para probar o descartar H1 y H2.
- **Prueba que use las semillas compartidas.** Repetir la comparación con una prueba que aproveche las semillas compartidas y con números aleatorios comunes entre algoritmos, y reportar la sensibilidad de las conclusiones a la elección de prueba.
- **Potencia en desplazadas.** Añadir más funciones desplazadas por D hasta que el suelo $2/2^{n}$ multiplicado por el número de celdas quede por debajo de α; el $n$ mínimo sale de resolver esa desigualdad.
- **Sesgo sin invarianza.** Escribir la prueba unitaria de trayectorias idénticas con la caja trasladada y añadir una suite rotada además de desplazada, para medir invarianza y no solo sesgo [24]. Separar el sesgo al origen del sesgo al centro con desplazamientos que muevan el óptimo respecto de uno y no del otro, y usar más de una semilla de desplazamiento.
- **Sin prerregistro.** Prerregistrar una réplica confirmatoria con el alcance observado aquí.
- **Ingeniería.** Repetir la comparación con una regla de factibilidad primero y aclarar si RobotGripperProblem y SCPP son el mismo problema.
- **Mecanismos.** Registrar trazas de diversidad y de distancia al óptimo por fase para fundamentar W1, H1 y H2 con datos de trayectorias.
- **AUC en CEC2014.** Recalcular la ECDF con objetivos adaptados al rango de error que alcanzan las corridas, para que las curvas se separen y el empate deje de depender de la elección de objetivos <!-- C:C-35 -->.
- **Tiempos.** Medir el costo por evaluación con un solo proceso y sin compilación JIT en la medida.
- **Citas pendientes.** Leer las ecuaciones de [8] para fijar si sacar $C$ del término de distancia ya está publicado, y verificar el origen de los detalles de la memoria en [6].

<!--
CLAIMS USADOS: C-04, C-13, C-27, C-29, C-34, C-35, C-42, C-60, C-61, C-62, C-63, C-64, C-65, C-67.
No se afirman: C-69, C-70 (suggested; no usados), C-66 (solo se menciona que se reporta sin interpretar).
H1 y H2: no evaluadas; W1: consistente, sin atribución causal. Techo de énfasis sin cambios: la zona D no introduce magnitudes que no estén en §5 (el 4,440 es rs:tests, conteo de pruebas).
PENDIENTES CREADOS: tsai2024corrections (PENDIENTE); confirmar con los usuarios la redacción "ILSMGWO es una variante no publicada".
PROPUESTAS DE NUEVOS CLAIMS: ninguna.
Correcciones del revisor (2026-12-16): H1-H2 y AP3 renombrados; W1 'sin ser soporte independiente (§5.1.3, §5.4)'; tanabe2013shade es verified.
-->


---

## Disponibilidad de código y datos

**Código.** El GWO comparado y LCGWO se ejecutaron en el commit 2145c99 <!-- L:design:commit-v4 --> (hash completo 2145c998fcd0efb26353ae9b485854f5f8696181 <!-- L:count:commit:v4 -->). El código está en `proposal/` (`gwo_v4_2145c99.py`, que reutiliza `gwo_v3_2145c99.py`) y el GWO de la colección cmenlab (codicioso, no el GWO canónico) en `base/gwo_cmenlab_2145c99.py`. Las versiones de software son Python 3.13.15 <!-- L:design:python -->, cmenpy 2026b2 <!-- L:design:pkg:cmenpy -->, cmenlab 2026a0 <!-- L:design:pkg:cmenlab -->, opfunu-core 2026.0 <!-- L:design:pkg:opfunu-core -->, enoppy-core 0.1.2.1 <!-- L:design:pkg:enoppy-core -->, numpy 2.5.4 <!-- L:design:pkg:numpy -->, numba 0.68.1 <!-- L:design:pkg:numba --> y pandas 3.1.2 <!-- L:design:pkg:pandas -->, en openSUSE Leap 16.0 <!-- L:design:os -->. Equipo: Intel Core i5-12600KF, 16 CPU lógicas, 31 GB de RAM; 16 procesos en paralelo (`n_jobs=-1`) <!-- S:count:hardware -->.

**Nombre en el código y en los datos.** LCGWO aparece en el código (clase `ILSMGWO` de `proposal/gwo_budget_sweep_2145c99.py`), en los resultados por corrida y en la tabla de pruebas con su nombre interno anterior, `ILSMGWO`. No se cambió ningún archivo de código ni de datos para el renombre.

**Tabla de pruebas.** La tabla de la comparación con la prueba original del barrido está en `results/raw/ilsmgwo_vs_gwo_v4/ILSMGWO_vs_GWO.xlsx`, con suma de verificación SHA-256 649aed7e4caedd52be896b5b9f96abcf0d12d71c74e71bdbeafaa307b27b03c8 <!-- L:rs:xlsx-sha256 -->. Se recalculó desde los resultados por corrida de v4, sin corridas nuevas, con el script `results/raw/ilsmgwo_vs_gwo_v4/ilsmgwo_vs_gwo_v4.py` en el commit 05b89de <!-- L:rs:recalc-commit -->. El mismo código reproduce sin diferencias las pruebas que el barrido guardó con su configuración original.

**Regeneración.** El comando `make_all.sh` regenera, desde la tabla de pruebas y los datos de v4 y en modo de solo lectura, las tablas, las figuras, los apéndices y el registro de valores citados en el texto, y ejecuta el verificador `check_ledger.py`, que comprueba que cada número del texto coincide con ese registro.

**Datos y semillas.** Los resultados por corrida de v4 (por suite × D × perfil) no están copiados en el repositorio del manuscrito. Cada celda usa 30 <!-- L:design:trials --> corridas con las semillas 1000-1029 <!-- L:design:seeds -->, las mismas en los dos algoritmos, y la semilla de desplazamiento de las funciones desplazadas es 2027 <!-- L:design:shift-seed -->. El presupuesto es de 50,000 <!-- L:design:nfe --> evaluaciones en 10 <!-- L:design:profiles --> particiones $E \times P$. Las versiones, el diseño y el commit del lote están en `results/raw/versions_v4.json`.

**Enlaces y licencia.**

- PENDIENTE: URL del repositorio público con el código, el manuscrito y el registro de valores | autores
- PENDIENTE: lugar de publicación de los datos crudos de v4 y su DOI | autores
- PENDIENTE: licencia del código y de los datos | autores

---

## Agradecimientos y declaración de uso de IA generativa

<!-- IEEE (TEVC) pide esta declaración en los agradecimientos (venues-and-policies.md); por eso va bajo este encabezado. -->

Los autores usaron un asistente de IA, Claude (modelos Opus y Sonnet) de Anthropic, mediante Claude Code, para orquestar subagentes que redactaron el texto y el análisis del manuscrito, verificaron citas en la web y revisaron el texto. Las secciones afectadas son todas: título, resumen, introducción, antecedentes, método, diseño experimental, resultados, conclusiones y esta declaración. Los modelos Opus se usaron para los asesores y el revisor, y los modelos Sonnet para la redacción, el análisis y las citas. El asistente de IA no figura como autor. Todo el contenido, los datos y las referencias fueron verificados por los autores (PENDIENTE: esta frase solo puede quedar cuando sea cierta).

PENDIENTE: confirmación de verificación por los autores de todo el contenido, los datos y las referencias | autores

<!--
CLAIMS USADOS: ninguno (sección administrativa; números de diseño con ids L).
Alcance (2026-12-16): solo v4 y la tabla original (xlsx rs:xlsx-sha256, script de recálculo rs:recalc-commit); sin datos de otras corridas.
PENDIENTES CREADOS: URL del repositorio, lugar y DOI de los datos crudos, licencia, confirmación de verificación por los autores (todos con marcador PENDIENTE | autores).
PROPUESTAS DE NUEVOS CLAIMS: ninguna.
Correcciones del revisor (2026-12-16): reproducción con la configuración original.
-->


---

## Referencias

1. Seyedali Mirjalili; Seyed Mohammad Mirjalili; Andrew Lewis. Grey Wolf Optimizer. *Advances in Engineering Software 69, 46-61*, 2014. https://doi.org/10.1016/j.advengsoft.2013.12.007
2. Kazem Meidani; AmirPouya Hemmasian; Seyedali Mirjalili; Amir Barati Farimani. Adaptive grey wolf optimizer. *Neural Computing and Applications 34(10), 7711-7731*, 2022. https://doi.org/10.1007/s00521-021-06885-9
3. Hoda Zamani; Mohammad H. Nadimi-Shahraki; Seyedali Mirjalili. Evolutionary Grey Wolf Optimizer with Cross-Search and Memory Mechanisms for Complex Optimization Problems. *International Journal of Computational Intelligence Systems 19(1), 319*, 2026. https://doi.org/10.1007/s44196-026-01291-2
4. Mei-Xi Luo; Kai-Qing Zhou; Ying-Wei Hong. An Improved Grey Wolf Optimizer with Search-State Management and Self-Scaled Step Shaping for Coverage Optimization in Wireless Sensor Networks. *Applied Sciences 16(22), 11287*, 2026. https://doi.org/10.3390/app162211287
5. Jakub Kudela. A critical problem in benchmarking and analysis of evolutionary computation methods. *Nature Machine Intelligence 4(12), 1238-1245*, 2022. https://doi.org/10.1038/s42256-022-00579-0
6. Ryoji Tanabe; Alex Fukunaga. Success-history based parameter adaptation for Differential Evolution. *2013 IEEE Congress on Evolutionary Computation, 71-78*, 2013. https://doi.org/10.1109/CEC.2013.6557555
7. Peifeng Niu; Songpeng Niu; Nan Liu; Lingfang Chang. The defect of the Grey Wolf optimization algorithm and its verification method. *Knowledge-Based Systems 171, 37-43*, 2019. https://doi.org/10.1016/j.knosys.2019.01.018
8. Hsing-Chih Tsai; Jun-Yang Shi. Potential corrections to grey wolf optimizer. *Applied Soft Computing 161, 111776*, 2024. https://doi.org/10.1016/j.asoc.2024.111776 (PENDIENTE de verificación)
9. Nitin Mittal; Urvinder Singh; Balwinder Singh Sohi. Modified Grey Wolf Optimizer for Global Engineering Optimization. *Applied Computational Intelligence and Soft Computing 2016, 1-16*, 2016. https://doi.org/10.1155/2016/7950348
10. Wen Long; Jianjun Jiao; Ximing Liang; Mingzhu Tang. Inspired grey wolf optimizer for solving large-scale function optimization problems. *Applied Mathematical Modelling 60, 112-126*, 2018. https://doi.org/10.1016/j.apm.2018.03.005
11. Alma Rodríguez; Octavio Camarena; Erik Cuevas; Itzel Aranguren; Arturo Valdivia; Bernardo Morales-Castañeda; Daniel Zaldívar; Marco Pérez-Cisneros. Group-based synchronous-asynchronous Grey Wolf Optimizer. *Applied Mathematical Modelling 93, 226-243*, 2021. https://doi.org/10.1016/j.apm.2020.12.016
12. Jingqiao Zhang; A. C. Sanderson. JADE: Adaptive Differential Evolution With Optional External Archive. *IEEE Transactions on Evolutionary Computation 13(5), 945-958*, 2009. https://doi.org/10.1109/TEVC.2009.2014613
13. Ryoji Tanabe; Alex S. Fukunaga. Improving the search performance of SHADE using linear population size reduction. *2014 IEEE Congress on Evolutionary Computation (CEC), 1658-1665*, 2014. https://doi.org/10.1109/CEC.2014.6900380
14. Ebrahim Akbari; Abolfazl Rahimnejad; S. Andrew Gadsden. A greedy non-hierarchical grey wolf optimizer for real-world optimization. *Electronics Letters 57(13), 499-501*, 2021. https://doi.org/10.1049/ell2.12176
15. Mohammad H. Nadimi-Shahraki; Shokooh Taghian; Seyedali Mirjalili. An improved grey wolf optimizer for solving engineering problems. *Expert Systems with Applications 166, 113917*, 2021. https://doi.org/10.1016/j.eswa.2020.113917
16. James Kennedy. Bare bones particle swarms. *Proceedings of the 2003 IEEE Swarm Intelligence Symposium (SIS'03), 80-87*, 2003. https://doi.org/10.1109/SIS.2003.1202251
17. Jun Sun; Bin Feng; Wenbo Xu. Particle swarm optimization with particles having quantum behavior. *Proceedings of the 2004 Congress on Evolutionary Computation, 325-331*, 2004. https://doi.org/10.1109/cec.2004.1330875
18. Claus Aranha; Christian L. Camacho Villalón; Felipe Campelo; Marco Dorigo; Rubén Ruiz; Marc Sevaux; Kenneth Sörensen; Thomas Stützle. Metaphor-based metaheuristics, a call for action: the elephant in the room. *Swarm Intelligence 16 (online Nov 2021)*, 2021 (en línea 2021-11-30; el número 16(1) corresponde al año de impresión, no confirmado en el registro). https://doi.org/10.1007/s11721-021-00202-9
19. Christian L. Camacho-Villalón; Marco Dorigo; Thomas Stützle. Exposing the grey wolf, moth-flame, whale, firefly, bat, and antlion algorithms: six misleading optimization techniques inspired by bestial metaphors. *International Transactions in Operational Research 30(6), 2945-2971*, 2023. https://doi.org/10.1111/itor.13176
20. Nikolaus Hansen; Andreas Ostermeier. Completely derandomized self-adaptation in evolution strategies. *Evolutionary Computation 9(2), 159-195*, 2001. https://doi.org/10.1162/106365601750190398
21. J. J. Liang; B. Y. Qu; P. N. Suganthan. Problem Definitions and Evaluation Criteria for the CEC 2014 Special Session and Competition on Single Objective Real-Parameter Numerical Optimization. *Technical Report 201311, Computational Intelligence Laboratory, Zhengzhou University, and Nanyang Technological University, Singapore, December 2013*, 2013. https://www5.zzu.edu.cn/cilab/info/1005/1013.htm (PDF adjunto 'Definitions of CEC2014 benchmark suite Part A'); página de origen NTU: http://www.ntu.edu.sg/home/EPNSugan/index_files/CEC2014 (404 en el servidor)
22. Frank Wilcoxon. Individual Comparisons by Ranking Methods. *Biometrics Bulletin 1(6), 80-83*, 1945. https://doi.org/10.2307/3001968
23. Sture Holm. A simple sequentially rejective multiple test procedure. *Scandinavian Journal of Statistics 6(2), 65-70*, 1979. https://doi.org/10.2307/4615733
24. Nikolaus Hansen; Raymond Ros; Nikolas Mauny; Marc Schoenauer; Anne Auger. Impacts of invariance in search: When CMA-ES and PSO face ill-conditioned and non-separable problems. *Applied Soft Computing 11(8), 5755-5769*, 2011. https://doi.org/10.1016/j.asoc.2011.03.001

<!-- generado por docs/manuscript-canelita/tools/make_apendices_es.py: no editar a mano -->

---

## Apéndice A. Resultados completos por prueba

Resultados completos por problema de la comparación principal, LCGWO frente a GWO. Una tabla por suite, dimensión y perfil.

### Funciones desplazadas

30 corridas por algoritmo, 50,000 evaluaciones, las mismas semillas (1000-1029) para ambos algoritmos; los perfiles son épocas × población. LCGWO es el algoritmo estudiado y GWO la base. $p_\mathrm{Holm}$: prueba de suma de rangos de Wilcoxon (Mann-Whitney U), bilateral, sobre el valor final de las 30 corridas de cada algoritmo, ajustada por Holm dentro de suite, dimensión y perfil (en ingeniería, dentro de cada dimensión del problema); resultado W, T, L desde el lado de LCGWO con α = 0.05. La **negrita** marca todas las celdas de un brazo solo cuando ese brazo es significativamente mejor (resultado W: LCGWO; L: GWO); los empates no llevan negrita. Valores que se imprimen iguales pueden diferir más allá de las tres cifras mostradas. Mejor, Med., Media, DE: error $f - f^*$ sobre las 30 corridas; por debajo de $10^{-8}$ se muestra 0.

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | **2.49e-02** | 6.73e-01 | **1.09e-01** | 1.58e+00 | **1.81e-01** | 1.64e+00 | **2.59e-01** | 4.41e-01 | <0.001 | W |
| Alpine01 | **7.12e-03** | 1.00e-02 | **1.33e-02** | 4.49e-02 | **4.28e-02** | 9.28e-02 | **7.99e-02** | 1.31e-01 | 0.005 | W |
| ChungReynolds | **1.52e-06** | 2.23e-01 | **1.09e-03** | 2.75e+00 | **8.55e-03** | 2.01e+01 | **2.75e-02** | 4.75e+01 | <0.001 | W |
| Csendes | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| DixonPrice | **2.69e-01** | 7.15e-01 | **6.72e-01** | 8.71e-01 | **7.05e-01** | 1.01e+00 | **1.30e-01** | 3.54e-01 | <0.001 | W |
| Griewank | **5.11e-02** | 2.23e-01 | **2.65e-01** | 5.35e-01 | **2.92e-01** | 5.26e-01 | **1.67e-01** | 1.51e-01 | <0.001 | W |
| Rastrigin | **1.03e+00** | 7.01e+00 | **1.10e+01** | 1.95e+01 | **1.34e+01** | 1.97e+01 | **7.78e+00** | 7.82e+00 | 0.005 | W |
| Rosenbrock | **5.28e+00** | 2.69e+01 | **2.49e+01** | 2.15e+02 | **2.11e+02** | 2.62e+02 | **6.85e+02** | 1.77e+02 | <0.001 | W |
| Salomon | **9.99e-02** | 2.01e-01 | **1.88e-01** | 3.10e-01 | **1.55e-01** | 3.44e-01 | **4.86e-02** | 9.35e-02 | <0.001 | W |
| Sphere | **3.96e-03** | 7.29e-01 | **3.16e-02** | 1.50e+00 | **6.21e-02** | 1.68e+00 | **8.81e-02** | 7.37e-01 | <0.001 | W |
| Zacharov | **1.26e-03** | 3.06e-02 | **1.28e-02** | 8.35e-02 | **1.73e-02** | 1.25e-01 | **1.27e-02** | 9.15e-02 | <0.001 | W |

*Tabla A1. Funciones desplazadas, D = 10, perfil 10 × 5000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | **1.07e-05** | 2.46e-01 | **6.88e-05** | 4.60e-01 | **9.36e-05** | 5.21e-01 | **7.78e-05** | 2.83e-01 | <0.001 | W |
| Alpine01 | **3.16e-06** | 7.56e-03 | **2.91e-05** | 2.24e-02 | **3.15e-02** | 3.93e-02 | **9.58e-02** | 5.88e-02 | <0.001 | W |
| ChungReynolds | **0** | 1.79e-02 | **0** | 3.73e+00 | **0** | 1.65e+01 | **0** | 3.59e+01 | <0.001 | W |
| Csendes | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| DixonPrice | **6.65e-04** | 6.90e-01 | **6.67e-01** | 7.82e-01 | **5.47e-01** | 8.59e-01 | **2.62e-01** | 2.17e-01 | <0.001 | W |
| Griewank | **1.97e-02** | 1.09e-01 | **8.24e-02** | 4.98e-01 | **1.18e-01** | 4.67e-01 | **1.09e-01** | 2.05e-01 | <0.001 | W |
| Rastrigin | **9.95e-01** | 3.18e+00 | **4.05e+00** | 1.17e+01 | **4.67e+00** | 1.35e+01 | **2.91e+00** | 7.32e+00 | <0.001 | W |
| Rosenbrock | **9.81e-01** | 1.24e+01 | **8.05e+00** | 1.21e+02 | **2.91e+01** | 3.20e+02 | **5.23e+01** | 8.09e+02 | <0.001 | W |
| Salomon | **9.99e-02** | 1.01e-01 | **9.99e-02** | 2.01e-01 | **1.15e-01** | 3.12e-01 | **3.52e-02** | 2.21e-01 | <0.001 | W |
| Sphere | **1.49e-08** | 1.22e-01 | **7.10e-08** | 3.09e-01 | **1.08e-07** | 3.10e-01 | **1.20e-07** | 1.02e-01 | <0.001 | W |
| Zacharov | **8.69e-06** | 3.70e-03 | **6.54e-05** | 6.45e-02 | **9.50e-05** | 7.70e-02 | **1.03e-04** | 5.86e-02 | <0.001 | W |

*Tabla A2. Funciones desplazadas, D = 10, perfil 25 × 2000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | **0** | 1.01e-01 | **1.57e-08** | 2.09e-01 | **2.04e-08** | 2.11e-01 | **1.89e-08** | 6.10e-02 | <0.001 | W |
| Alpine01 | **0** | 3.97e-03 | **0** | 1.40e-02 | **3.14e-02** | 2.18e-02 | **9.58e-02** | 1.81e-02 | <0.001 | W |
| ChungReynolds | **0** | 1.02e-03 | **0** | 1.63e+00 | **0** | 1.30e+01 | **0** | 3.11e+01 | <0.001 | W |
| Csendes | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| DixonPrice | **8.97e-06** | 6.71e-01 | **6.67e-01** | 7.23e-01 | **6.44e-01** | 9.26e-01 | **1.22e-01** | 4.94e-01 | <0.001 | W |
| Griewank | **3.19e-02** | 5.35e-02 | **8.31e-02** | 4.07e-01 | **9.23e-02** | 3.99e-01 | **4.65e-02** | 2.14e-01 | <0.001 | W |
| Rastrigin | **0** | 2.62e+00 | **3.98e+00** | 8.84e+00 | **4.06e+00** | 1.09e+01 | **2.10e+00** | 6.54e+00 | <0.001 | W |
| Rosenbrock | **2.50e+00** | 7.46e+00 | **5.86e+00** | 1.29e+02 | **1.12e+01** | 3.62e+02 | **1.70e+01** | 6.36e+02 | <0.001 | W |
| Salomon | **9.99e-02** | 9.99e-02 | **9.99e-02** | 2.00e-01 | **1.17e-01** | 2.87e-01 | **3.79e-02** | 1.89e-01 | <0.001 | W |
| Sphere | **0** | 4.16e-02 | **0** | 1.05e-01 | **0** | 1.11e-01 | **0** | 5.65e-02 | <0.001 | W |
| Zacharov | **0** | 3.72e-03 | **7.68e-08** | 5.27e-02 | **1.21e-06** | 9.16e-02 | **3.30e-06** | 1.02e-01 | <0.001 | W |

*Tabla A3. Funciones desplazadas, D = 10, perfil 50 × 1000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | **0** | 5.51e-02 | **0** | 1.09e-01 | **0** | 1.17e-01 | **0** | 3.48e-02 | <0.001 | W |
| Alpine01 | **0** | 3.51e-03 | **0** | 2.45e-02 | **5.23e-02** | 4.32e-02 | **1.19e-01** | 6.24e-02 | <0.001 | W |
| ChungReynolds | **0** | 2.67e-04 | **0** | 4.82e-01 | **0** | 1.70e+01 | **0** | 3.42e+01 | <0.001 | W |
| Csendes | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| DixonPrice | **0** | 6.73e-01 | **6.67e-01** | 7.38e-01 | **4.89e-01** | 1.17e+00 | **3.00e-01** | 1.16e+00 | <0.001 | W |
| Griewank | **1.48e-02** | 6.85e-02 | **7.78e-02** | 4.35e-01 | **7.69e-02** | 3.98e-01 | **3.19e-02** | 2.57e-01 | <0.001 | W |
| Rastrigin | **9.95e-01** | 2.09e+00 | **5.97e+00** | 7.99e+00 | **5.79e+00** | 1.22e+01 | **3.19e+00** | 8.58e+00 | <0.001 | W |
| Rosenbrock | **6.84e-01** | 7.45e+00 | **4.74e+00** | 1.17e+02 | **8.36e+00** | 5.10e+02 | **1.36e+01** | 1.07e+03 | <0.001 | W |
| Salomon | **9.99e-02** | 9.99e-02 | **9.99e-02** | 2.00e-01 | **1.10e-01** | 3.17e-01 | **3.05e-02** | 2.26e-01 | <0.001 | W |
| Sphere | **0** | 1.38e-02 | **0** | 3.32e-02 | **0** | 4.12e-02 | **0** | 1.93e-02 | <0.001 | W |
| Zacharov | **0** | 5.83e-04 | **0** | 6.37e-02 | **0** | 1.01e-01 | **0** | 9.64e-02 | <0.001 | W |

*Tabla A4. Funciones desplazadas, D = 10, perfil 100 × 500.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | **0** | 3.18e-02 | **0** | 5.90e-02 | **0** | 6.09e-02 | **0** | 2.14e-02 | <0.001 | W |
| Alpine01 | **0** | 2.69e-03 | **0** | 4.08e-02 | **0** | 4.28e-02 | **0** | 5.33e-02 | <0.001 | W |
| ChungReynolds | **0** | 2.98e-04 | **0** | 7.97e-01 | **0** | 1.79e+01 | **0** | 2.96e+01 | <0.001 | W |
| Csendes | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 2.10e-08 | <0.001 | W |
| DixonPrice | **0** | 2.04e-01 | **6.67e-01** | 7.45e-01 | **5.78e-01** | 1.01e+00 | **2.30e-01** | 6.35e-01 | <0.001 | W |
| Griewank | **2.21e-02** | 6.97e-02 | **6.89e-02** | 3.96e-01 | **7.97e-02** | 3.97e-01 | **8.65e-02** | 2.13e-01 | <0.001 | W |
| Rastrigin | **1.99e+00** | 3.00e+00 | **5.97e+00** | 1.01e+01 | **6.26e+00** | 1.32e+01 | **2.88e+00** | 7.97e+00 | <0.001 | W |
| Rosenbrock | **1.19e-01** | 8.34e+00 | **3.14e+00** | 8.20e+01 | **6.45e+00** | 1.55e+02 | **1.68e+01** | 4.77e+02 | <0.001 | W |
| Salomon | **9.99e-02** | 9.99e-02 | **9.99e-02** | 3.00e-01 | **1.13e-01** | 3.43e-01 | **3.46e-02** | 2.31e-01 | <0.001 | W |
| Sphere | **0** | 3.21e-03 | **0** | 1.30e-02 | **0** | 1.39e-02 | **0** | 6.17e-03 | <0.001 | W |
| Zacharov | **0** | 2.29e-03 | **0** | 3.46e-02 | **0** | 7.20e-02 | **0** | 8.51e-02 | <0.001 | W |

*Tabla A5. Funciones desplazadas, D = 10, perfil 200 × 250.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | **0** | 2.74e-02 | **0** | 5.10e-02 | **1.10e-01** | 5.47e-02 | **4.18e-01** | 1.88e-02 | <0.001 | W |
| Alpine01 | **0** | 1.84e-03 | **0** | 2.85e-02 | **1.05e-02** | 3.05e-02 | **5.73e-02** | 2.69e-02 | <0.001 | W |
| ChungReynolds | **0** | 6.98e-06 | **0** | 3.29e-01 | **0** | 1.67e+01 | **0** | 3.40e+01 | <0.001 | W |
| Csendes | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| DixonPrice | **0** | 6.69e-01 | **6.67e-01** | 7.27e-01 | **6.00e-01** | 1.18e+00 | **2.03e-01** | 8.37e-01 | <0.001 | W |
| Griewank | **9.86e-03** | 7.90e-02 | **6.15e-02** | 5.10e-01 | **6.56e-02** | 4.76e-01 | **3.17e-02** | 2.28e-01 | <0.001 | W |
| Rastrigin | **1.99e+00** | 3.00e+00 | **4.97e+00** | 9.37e+00 | **6.06e+00** | 1.24e+01 | **3.38e+00** | 7.42e+00 | <0.001 | W |
| Rosenbrock | **1.22e-02** | 8.68e+00 | **3.10e+00** | 1.06e+02 | **4.07e+00** | 2.26e+02 | **2.51e+00** | 4.62e+02 | <0.001 | W |
| Salomon | **9.99e-02** | 9.99e-02 | **9.99e-02** | 2.00e-01 | **1.37e-01** | 3.14e-01 | **4.90e-02** | 2.06e-01 | <0.001 | W |
| Sphere | **0** | 4.00e-03 | **0** | 8.35e-03 | **0** | 1.13e-02 | **0** | 6.36e-03 | <0.001 | W |
| Zacharov | **0** | 1.51e-04 | **0** | 6.54e-02 | **0** | 9.78e-02 | **0** | 1.09e-01 | <0.001 | W |

*Tabla A6. Funciones desplazadas, D = 10, perfil 250 × 200.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | **0** | 1.77e-02 | **0** | 3.65e-02 | **2.47e-01** | 3.69e-02 | **5.10e-01** | 1.14e-02 | <0.001 | W |
| Alpine01 | **0** | 1.38e-03 | **0** | 1.40e-02 | **2.09e-02** | 6.27e-02 | **7.97e-02** | 1.07e-01 | <0.001 | W |
| ChungReynolds | **0** | 3.51e-05 | **0** | 1.84e+00 | **0** | 1.51e+01 | **0** | 2.48e+01 | <0.001 | W |
| Csendes | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| DixonPrice | **0** | 6.63e-01 | **6.67e-01** | 6.78e-01 | **5.56e-01** | 9.69e-01 | **2.53e-01** | 7.55e-01 | <0.001 | W |
| Griewank | **2.71e-02** | 3.52e-02 | **8.11e-02** | 4.74e-01 | **8.53e-02** | 4.01e-01 | **4.04e-02** | 2.17e-01 | <0.001 | W |
| Rastrigin | 1.99e+00 | 2.01e+00 | 8.46e+00 | 1.09e+01 | 8.39e+00 | 1.25e+01 | 3.60e+00 | 8.27e+00 | 0.061 | T |
| Rosenbrock | **1.07e-01** | 8.09e+00 | **1.28e+00** | 9.96e+01 | **1.16e+01** | 8.74e+01 | **2.79e+01** | 5.98e+01 | <0.001 | W |
| Salomon | **9.99e-02** | 9.99e-02 | **9.99e-02** | 3.00e-01 | **1.50e-01** | 3.40e-01 | **5.72e-02** | 2.19e-01 | <0.001 | W |
| Sphere | **0** | 1.21e-03 | **0** | 3.73e-03 | **0** | 4.70e-03 | **0** | 2.60e-03 | <0.001 | W |
| Zacharov | **0** | 9.59e-05 | **0** | 3.54e-02 | **0** | 5.45e-02 | **0** | 6.29e-02 | <0.001 | W |

*Tabla A7. Funciones desplazadas, D = 10, perfil 500 × 100.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 0 | 1.01e-02 | 0 | 2.26e-02 | 5.87e-01 | 6.20e-02 | 8.64e-01 | 2.09e-01 | 0.130 | T |
| Alpine01 | **0** | 5.20e-04 | **0** | 3.51e-02 | **5.23e-02** | 5.89e-02 | **1.19e-01** | 8.61e-02 | <0.001 | W |
| ChungReynolds | **0** | 2.24e-06 | **0** | 3.34e+00 | **0** | 2.53e+01 | **0** | 3.81e+01 | <0.001 | W |
| Csendes | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| DixonPrice | **0** | 6.68e-01 | **6.67e-01** | 7.94e-01 | **5.78e-01** | 1.32e+00 | **2.30e-01** | 1.14e+00 | <0.001 | W |
| Griewank | **9.86e-03** | 4.29e-02 | **7.13e-02** | 4.13e-01 | **7.53e-02** | 3.57e-01 | **4.36e-02** | 2.23e-01 | <0.001 | W |
| Rastrigin | 1.99e+00 | 2.99e+00 | 9.95e+00 | 1.10e+01 | 9.89e+00 | 1.25e+01 | 4.22e+00 | 7.69e+00 | 0.240 | T |
| Rosenbrock | **1.96e-02** | 5.44e+00 | **3.79e-01** | 1.12e+02 | **9.67e+00** | 1.52e+02 | **3.20e+01** | 1.79e+02 | <0.001 | W |
| Salomon | **9.99e-02** | 9.99e-02 | **2.00e-01** | 2.60e-01 | **2.33e-01** | 2.74e-01 | **1.18e-01** | 1.46e-01 | 0.033 | W |
| Sphere | **0** | 3.32e-04 | **0** | 2.36e-03 | **0** | 2.53e-03 | **0** | 1.16e-03 | <0.001 | W |
| Zacharov | **0** | 4.28e-05 | **0** | 6.25e-02 | **0** | 8.83e-02 | **0** | 8.15e-02 | <0.001 | W |

*Tabla A8. Funciones desplazadas, D = 10, perfil 1000 × 50.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 0 | **8.64e-03** | 1.40e+00 | **1.78e-02** | 1.38e+00 | **5.82e-02** | 1.12e+00 | **2.09e-01** | 0.031 | L |
| Alpine01 | **0** | 7.81e-04 | **0** | 2.38e-02 | **1.27e-01** | 5.25e-02 | **4.70e-01** | 8.11e-02 | <0.001 | W |
| ChungReynolds | **0** | 7.22e-04 | **0** | 1.86e+00 | **0** | 9.28e+02 | **0** | 5.00e+03 | <0.001 | W |
| Csendes | **0** | 0 | **0** | 0 | **0** | 0 | **2.23e-08** | 2.10e-08 | 0.003 | W |
| DixonPrice | **0** | 6.68e-01 | **6.67e-01** | 1.04e+00 | **3.56e-01** | 1.62e+00 | **3.38e-01** | 1.28e+00 | <0.001 | W |
| Griewank | **1.97e-02** | 5.85e-02 | **8.61e-02** | 2.48e-01 | **1.00e-01** | 3.37e-01 | **6.72e-02** | 2.32e-01 | <0.001 | W |
| Rastrigin | 4.97e+00 | 3.01e+00 | 1.09e+01 | 1.12e+01 | 1.32e+01 | 1.38e+01 | 8.02e+00 | 7.52e+00 | 1.000 | T |
| Rosenbrock | **1.15e-02** | 7.33e+00 | **1.90e-01** | 9.92e+01 | **6.93e+00** | 3.33e+02 | **1.74e+01** | 7.00e+02 | <0.001 | W |
| Salomon | 2.00e-01 | 9.99e-02 | 4.00e-01 | 3.00e-01 | 4.60e-01 | 3.77e-01 | 2.81e-01 | 2.06e-01 | 1.000 | T |
| Sphere | **0** | 3.47e-04 | **0** | 1.13e-03 | **0** | 1.70e-03 | **0** | 1.50e-03 | <0.001 | W |
| Zacharov | **0** | 1.18e-04 | **0** | 5.40e-02 | **0** | 8.66e-02 | **0** | 9.78e-02 | <0.001 | W |

*Tabla A9. Funciones desplazadas, D = 10, perfil 2000 × 25.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 0 | **7.55e-03** | 4.27e+00 | **1.81e-02** | 5.91e+00 | **8.50e-01** | 4.50e+00 | **2.50e+00** | <0.001 | L |
| Alpine01 | **0** | 5.79e-04 | **0** | 3.05e-02 | **2.49e-01** | 2.07e-01 | **8.45e-01** | 5.19e-01 | <0.001 | W |
| ChungReynolds | **0** | 7.26e-05 | **0** | 1.62e+00 | **0** | 2.65e+03 | **0** | 1.01e+04 | <0.001 | W |
| Csendes | 0 | **0** | 1.14e-07 | **0** | 1.49e-07 | **0** | 1.84e-07 | **0** | <0.001 | L |
| DixonPrice | **0** | 6.69e-01 | **6.67e-01** | 1.48e+00 | **3.22e+00** | 4.79e+00 | **1.53e+01** | 1.46e+01 | <0.001 | W |
| Griewank | **9.86e-03** | 5.81e-02 | **1.19e-01** | 2.79e-01 | **1.71e-01** | 3.28e-01 | **1.69e-01** | 2.20e-01 | 0.005 | W |
| Rastrigin | 7.96e+00 | **4.98e+00** | 1.64e+01 | **1.31e+01** | 1.90e+01 | **1.44e+01** | 8.13e+00 | **7.82e+00** | 0.029 | L |
| Rosenbrock | **2.42e-02** | 7.19e+00 | **3.92e+00** | 1.05e+02 | **6.67e+03** | 2.00e+02 | **3.56e+04** | 4.23e+02 | <0.001 | W |
| Salomon | 3.00e-01 | **9.99e-02** | 1.45e+00 | **3.00e-01** | 1.70e+00 | **4.00e-01** | 1.17e+00 | **3.94e-01** | <0.001 | L |
| Sphere | **0** | 3.44e-04 | **0** | 9.14e-04 | **0** | 6.32e+01 | **0** | 3.46e+02 | <0.001 | W |
| Zacharov | **0** | 6.58e-04 | **0** | 4.49e-02 | **1.08e+00** | 2.35e+00 | **5.94e+00** | 1.01e+01 | <0.001 | W |

*Tabla A10. Funciones desplazadas, D = 10, perfil 5000 × 10.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 3.11e+00 | 3.18e+00 | 3.96e+00 | 4.10e+00 | 4.01e+00 | 4.32e+00 | 5.10e-01 | 8.56e-01 | 1.000 | T |
| Alpine01 | 8.09e-01 | 5.63e-01 | 2.19e+00 | 3.02e+00 | 2.66e+00 | 2.78e+00 | 1.60e+00 | 1.51e+00 | 1.000 | T |
| ChungReynolds | **6.68e+01** | 8.23e+02 | **1.20e+03** | 9.89e+03 | **1.94e+03** | 1.50e+04 | **2.12e+03** | 2.02e+04 | <0.001 | W |
| Csendes | 0 | 0 | 2.84e-07 | 1.43e-07 | 9.72e-07 | 7.28e-07 | 2.19e-06 | 1.18e-06 | 1.000 | T |
| DixonPrice | 1.90e+00 | 4.68e+00 | 2.24e+01 | 4.16e+01 | 2.83e+01 | 4.27e+01 | 2.47e+01 | 2.44e+01 | 0.086 | T |
| Griewank | 5.31e-01 | 3.93e-01 | 9.02e-01 | 9.30e-01 | 8.71e-01 | 9.04e-01 | 1.30e-01 | 1.29e-01 | 1.000 | T |
| Rastrigin | **2.91e+01** | 2.14e+01 | **5.04e+01** | 8.21e+01 | **6.05e+01** | 8.33e+01 | **2.66e+01** | 2.35e+01 | 0.006 | W |
| Rosenbrock | **3.39e+02** | 4.02e+02 | **9.59e+02** | 2.57e+03 | **1.40e+03** | 2.75e+03 | **1.42e+03** | 2.11e+03 | 0.012 | W |
| Salomon | 6.04e-01 | 7.12e-01 | 1.11e+00 | 1.20e+00 | 1.15e+00 | 1.21e+00 | 2.87e-01 | 3.13e-01 | 1.000 | T |
| Sphere | **1.42e+01** | 9.44e+00 | **3.76e+01** | 6.51e+01 | **4.35e+01** | 6.34e+01 | **2.38e+01** | 3.03e+01 | 0.024 | W |
| Zacharov | 2.34e+00 | **4.91e-01** | 4.74e+00 | **3.37e+00** | 5.65e+00 | **3.70e+00** | 2.47e+00 | **2.16e+00** | 0.024 | L |

*Tabla A11. Funciones desplazadas, D = 20, perfil 10 × 5000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | **3.69e-02** | 1.30e+00 | **1.57e-01** | 2.57e+00 | **6.82e-01** | 2.80e+00 | **6.72e-01** | 9.81e-01 | <0.001 | W |
| Alpine01 | **6.03e-03** | 6.10e-02 | **1.44e-02** | 3.00e-01 | **4.24e-01** | 6.95e-01 | **2.03e+00** | 1.08e+00 | <0.001 | W |
| ChungReynolds | **1.78e-05** | 7.32e+01 | **9.38e-04** | 3.04e+03 | **2.80e-03** | 4.01e+03 | **5.06e-03** | 4.03e+03 | <0.001 | W |
| Csendes | **0** | 0 | **0** | 6.97e-08 | **0** | 3.38e-07 | **0** | 7.48e-07 | <0.001 | W |
| DixonPrice | **6.80e-01** | 1.88e+00 | **1.07e+00** | 1.15e+01 | **1.41e+00** | 2.20e+01 | **7.93e-01** | 2.16e+01 | <0.001 | W |
| Griewank | **1.16e-03** | 1.59e-01 | **2.06e-02** | 5.22e-01 | **2.68e-02** | 5.48e-01 | **2.72e-02** | 2.36e-01 | <0.001 | W |
| Rastrigin | **9.06e+00** | 2.44e+01 | **2.58e+01** | 4.27e+01 | **2.60e+01** | 5.94e+01 | **8.26e+00** | 3.15e+01 | <0.001 | W |
| Rosenbrock | **2.11e+01** | 2.42e+02 | **9.48e+01** | 1.10e+03 | **1.34e+02** | 1.52e+03 | **1.13e+02** | 1.30e+03 | <0.001 | W |
| Salomon | **2.00e-01** | 4.04e-01 | **3.00e-01** | 8.55e-01 | **3.08e-01** | 8.85e-01 | **6.74e-02** | 2.95e-01 | <0.001 | W |
| Sphere | **3.25e-03** | 6.22e+00 | **1.76e-02** | 4.52e+01 | **2.86e-02** | 5.71e+01 | **2.81e-02** | 4.63e+01 | <0.001 | W |
| Zacharov | 1.59e-01 | 1.33e-01 | 8.21e-01 | 5.80e-01 | 1.18e+00 | 8.37e-01 | 1.01e+00 | 6.39e-01 | 0.093 | T |

*Tabla A12. Funciones desplazadas, D = 20, perfil 25 × 2000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | **8.99e-05** | 9.11e-01 | **1.61e-03** | 2.31e+00 | **4.55e-01** | 2.72e+00 | **6.61e-01** | 1.20e+00 | <0.001 | W |
| Alpine01 | **5.01e-05** | 3.69e-02 | **2.19e-04** | 3.74e-01 | **6.82e-04** | 4.80e-01 | **1.06e-03** | 4.88e-01 | <0.001 | W |
| ChungReynolds | **0** | 5.84e+01 | **0** | 2.54e+03 | **0** | 6.70e+03 | **0** | 1.15e+04 | <0.001 | W |
| Csendes | **0** | 0 | **0** | 3.73e-08 | **0** | 3.87e-07 | **0** | 8.56e-07 | <0.001 | W |
| DixonPrice | **7.37e-02** | 8.67e-01 | **6.70e-01** | 2.84e+01 | **8.63e-01** | 2.90e+01 | **4.79e-01** | 2.01e+01 | <0.001 | W |
| Griewank | **1.07e-08** | 1.21e-01 | **9.86e-03** | 4.38e-01 | **1.22e-02** | 4.96e-01 | **1.22e-02** | 2.48e-01 | <0.001 | W |
| Rastrigin | **8.96e+00** | 1.91e+01 | **2.39e+01** | 3.42e+01 | **2.44e+01** | 5.19e+01 | **7.72e+00** | 3.44e+01 | <0.001 | W |
| Rosenbrock | **4.53e+00** | 1.96e+02 | **1.95e+01** | 1.15e+03 | **4.73e+01** | 1.48e+03 | **4.39e+01** | 1.22e+03 | <0.001 | W |
| Salomon | **2.00e-01** | 2.08e-01 | **3.00e-01** | 7.00e-01 | **2.77e-01** | 6.91e-01 | **6.79e-02** | 2.58e-01 | <0.001 | W |
| Sphere | **1.81e-07** | 2.75e+00 | **1.16e-06** | 4.66e+01 | **2.86e-06** | 5.09e+01 | **8.60e-06** | 4.53e+01 | <0.001 | W |
| Zacharov | 6.77e-02 | 1.27e-01 | 5.21e-01 | 6.47e-01 | 7.71e-01 | 8.70e-01 | 8.16e-01 | 7.73e-01 | 0.446 | T |

*Tabla A13. Funciones desplazadas, D = 20, perfil 50 × 1000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | **8.14e-08** | 4.56e-01 | **4.61e-06** | 2.12e+00 | **5.71e-01** | 2.42e+00 | **8.55e-01** | 1.19e+00 | <0.001 | W |
| Alpine01 | **0** | 2.41e-02 | **2.79e-07** | 2.64e-01 | **2.00e-02** | 3.65e-01 | **1.09e-01** | 3.59e-01 | <0.001 | W |
| ChungReynolds | **0** | 8.49e+01 | **0** | 2.25e+03 | **0** | 1.03e+04 | **0** | 2.33e+04 | <0.001 | W |
| Csendes | **0** | 0 | **0** | 2.98e-08 | **0** | 5.87e-07 | **0** | 1.09e-06 | <0.001 | W |
| DixonPrice | **6.67e-01** | 1.14e+00 | **6.67e-01** | 4.20e+01 | **7.38e-01** | 3.59e+01 | **2.01e-01** | 2.79e+01 | <0.001 | W |
| Griewank | **0** | 4.64e-02 | **9.86e-03** | 2.97e-01 | **1.43e-02** | 4.00e-01 | **1.70e-02** | 2.40e-01 | <0.001 | W |
| Rastrigin | 1.09e+01 | 1.37e+01 | 2.42e+01 | 2.74e+01 | 2.58e+01 | 4.05e+01 | 1.30e+01 | 2.92e+01 | 0.056 | T |
| Rosenbrock | **2.11e-01** | 1.07e+02 | **1.63e+01** | 1.82e+03 | **3.52e+01** | 2.30e+03 | **3.28e+01** | 1.60e+03 | <0.001 | W |
| Salomon | **2.00e-01** | 3.00e-01 | **3.00e-01** | 7.50e-01 | **2.87e-01** | 7.57e-01 | **6.72e-02** | 3.14e-01 | <0.001 | W |
| Sphere | **0** | 1.85e+00 | **0** | 2.75e+01 | **0** | 4.69e+01 | **0** | 5.23e+01 | <0.001 | W |
| Zacharov | **1.85e-03** | 5.15e-02 | **1.71e-02** | 8.37e-01 | **2.49e-02** | 1.42e+00 | **2.58e-02** | 1.39e+00 | <0.001 | W |

*Tabla A14. Funciones desplazadas, D = 20, perfil 100 × 500.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | **0** | 4.42e-01 | **1.29e+00** | 1.98e+00 | **1.19e+00** | 2.62e+00 | **1.03e+00** | 1.57e+00 | 0.002 | W |
| Alpine01 | **0** | 2.88e-02 | **0** | 3.40e-01 | **1.28e-01** | 4.88e-01 | **4.85e-01** | 5.71e-01 | <0.001 | W |
| ChungReynolds | **0** | 2.23e+02 | **0** | 4.59e+03 | **0** | 1.21e+04 | **0** | 1.90e+04 | <0.001 | W |
| Csendes | **0** | 0 | **0** | 1.15e-07 | **0** | 4.00e-06 | **0** | 1.21e-05 | <0.001 | W |
| DixonPrice | **2.51e-07** | 1.17e+00 | **6.67e-01** | 3.10e+01 | **6.44e-01** | 2.84e+01 | **1.22e-01** | 1.78e+01 | <0.001 | W |
| Griewank | **0** | 2.68e-02 | **1.60e-02** | 3.09e-01 | **3.73e-02** | 3.61e-01 | **7.88e-02** | 2.86e-01 | <0.001 | W |
| Rastrigin | **1.09e+01** | 1.69e+01 | **2.79e+01** | 3.84e+01 | **2.93e+01** | 6.04e+01 | **9.38e+00** | 3.89e+01 | 0.015 | W |
| Rosenbrock | **5.36e-01** | 9.60e+01 | **1.64e+01** | 1.40e+03 | **3.75e+01** | 1.66e+03 | **3.49e+01** | 1.22e+03 | <0.001 | W |
| Salomon | **2.00e-01** | 3.00e-01 | **3.00e-01** | 8.00e-01 | **3.03e-01** | 8.63e-01 | **8.09e-02** | 4.29e-01 | <0.001 | W |
| Sphere | **0** | 1.85e+00 | **0** | 2.10e+01 | **0** | 3.22e+01 | **0** | 2.94e+01 | <0.001 | W |
| Zacharov | **1.18e-06** | 7.38e-02 | **2.26e-04** | 1.80e+00 | **1.79e-03** | 2.17e+00 | **4.48e-03** | 2.07e+00 | <0.001 | W |

*Tabla A15. Funciones desplazadas, D = 20, perfil 200 × 250.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | **0** | 8.46e-01 | **1.53e+00** | 2.87e+00 | **1.22e+00** | 2.94e+00 | **1.18e+00** | 1.43e+00 | <0.001 | W |
| Alpine01 | **0** | 1.67e-02 | **0** | 3.88e-01 | **0** | 7.23e-01 | **0** | 1.63e+00 | <0.001 | W |
| ChungReynolds | **0** | 1.40e+02 | **0** | 3.90e+03 | **0** | 1.12e+04 | **0** | 1.76e+04 | <0.001 | W |
| Csendes | **0** | 0 | **0** | 5.27e-08 | **0** | 8.42e-07 | **0** | 1.23e-06 | <0.001 | W |
| DixonPrice | **6.67e-01** | 1.07e+00 | **6.67e-01** | 3.45e+01 | **6.67e-01** | 3.25e+01 | **0** | 2.36e+01 | <0.001 | W |
| Griewank | **0** | 2.58e-02 | **8.63e-03** | 2.93e-01 | **1.47e-02** | 3.33e-01 | **1.76e-02** | 2.75e-01 | <0.001 | W |
| Rastrigin | 1.59e+01 | 2.02e+01 | 3.18e+01 | 3.24e+01 | 3.36e+01 | 4.38e+01 | 1.18e+01 | 2.72e+01 | 0.473 | T |
| Rosenbrock | **4.26e-02** | 6.83e+01 | **1.31e+01** | 1.63e+03 | **2.08e+01** | 2.26e+03 | **2.81e+01** | 2.59e+03 | <0.001 | W |
| Salomon | **2.00e-01** | 3.00e-01 | **3.00e-01** | 8.00e-01 | **3.60e-01** | 8.87e-01 | **1.10e-01** | 3.88e-01 | <0.001 | W |
| Sphere | **0** | 6.57e-01 | **0** | 2.77e+01 | **0** | 4.37e+01 | **0** | 3.81e+01 | <0.001 | W |
| Zacharov | **5.04e-08** | 5.66e-02 | **5.93e-05** | 2.24e+00 | **7.20e-04** | 2.76e+00 | **1.85e-03** | 3.05e+00 | <0.001 | W |

*Tabla A16. Funciones desplazadas, D = 20, perfil 250 × 200.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 0 | 1.72e-01 | 2.17e+00 | 2.48e+00 | 2.04e+00 | 2.90e+00 | 1.03e+00 | 1.57e+00 | 0.090 | T |
| Alpine01 | **0** | 2.10e-02 | **0** | 3.07e-01 | **6.15e-02** | 3.92e-01 | **3.37e-01** | 3.58e-01 | <0.001 | W |
| ChungReynolds | **0** | 1.03e+02 | **0** | 5.82e+03 | **0** | 1.64e+04 | **0** | 1.98e+04 | <0.001 | W |
| Csendes | **0** | 0 | **0** | 7.80e-08 | **5.92e-08** | 3.99e-06 | **1.47e-07** | 1.21e-05 | 0.001 | W |
| DixonPrice | **0** | 8.68e-01 | **6.67e-01** | 3.66e+01 | **6.44e-01** | 3.53e+01 | **1.22e-01** | 3.02e+01 | <0.001 | W |
| Griewank | **0** | 2.99e-02 | **2.09e-02** | 3.51e-01 | **2.69e-02** | 4.25e-01 | **2.60e-02** | 3.40e-01 | <0.001 | W |
| Rastrigin | 1.79e+01 | 1.69e+01 | 3.78e+01 | 3.31e+01 | 3.90e+01 | 5.46e+01 | 1.29e+01 | 3.39e+01 | 0.483 | T |
| Rosenbrock | **6.73e-06** | 8.99e+01 | **1.23e+01** | 2.16e+03 | **2.75e+01** | 2.60e+03 | **3.11e+01** | 1.86e+03 | <0.001 | W |
| Salomon | **2.00e-01** | 3.00e-01 | **4.00e-01** | 9.50e-01 | **4.43e-01** | 9.92e-01 | **3.83e-01** | 5.65e-01 | <0.001 | W |
| Sphere | **0** | 3.41e+00 | **0** | 3.88e+01 | **0** | 7.16e+01 | **0** | 1.24e+02 | <0.001 | W |
| Zacharov | **0** | 2.83e-02 | **6.64e-07** | 2.09e+00 | **1.22e-03** | 2.54e+00 | **6.45e-03** | 2.51e+00 | <0.001 | W |

*Tabla A17. Funciones desplazadas, D = 20, perfil 500 × 100.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 0 | 1.00e-01 | 2.52e+00 | 3.65e+00 | 2.94e+00 | 3.59e+00 | 1.66e+00 | 1.85e+00 | 0.197 | T |
| Alpine01 | **0** | 2.24e-02 | **0** | 2.13e-01 | **0** | 3.13e-01 | **0** | 2.91e-01 | <0.001 | W |
| ChungReynolds | **0** | 6.23e+01 | **0** | 5.98e+03 | **0** | 2.42e+04 | **0** | 4.25e+04 | <0.001 | W |
| Csendes | 0 | 0 | 1.20e-08 | 7.68e-08 | 1.06e-07 | 5.49e-06 | 1.81e-07 | 1.53e-05 | 0.197 | T |
| DixonPrice | **0** | 1.43e+00 | **6.67e-01** | 3.07e+01 | **6.00e-01** | 3.38e+01 | **2.03e-01** | 2.10e+01 | <0.001 | W |
| Griewank | **0** | 2.61e-02 | **1.48e-02** | 3.70e-01 | **2.06e-02** | 4.30e-01 | **2.31e-02** | 3.25e-01 | <0.001 | W |
| Rastrigin | 9.95e+00 | 1.85e+01 | 4.28e+01 | 3.86e+01 | 4.10e+01 | 4.84e+01 | 1.42e+01 | 2.58e+01 | 0.773 | T |
| Rosenbrock | **1.18e-02** | 1.32e+02 | **1.06e+01** | 2.10e+03 | **2.38e+01** | 7.40e+03 | **3.18e+01** | 2.79e+04 | <0.001 | W |
| Salomon | **3.00e-01** | 3.00e-01 | **6.00e-01** | 9.00e-01 | **6.93e-01** | 9.50e-01 | **3.33e-01** | 3.76e-01 | 0.007 | W |
| Sphere | **0** | 1.31e+00 | **0** | 2.86e+01 | **0** | 6.58e+01 | **0** | 1.10e+02 | <0.001 | W |
| Zacharov | **0** | 3.82e-02 | **6.66e-07** | 2.38e+00 | **1.89e-02** | 4.31e+00 | **5.63e-02** | 4.95e+00 | <0.001 | W |

*Tabla A18. Funciones desplazadas, D = 20, perfil 1000 × 50.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.42e+00 | **1.33e-01** | 5.81e+00 | **2.60e+00** | 6.81e+00 | **3.01e+00** | 4.53e+00 | **1.88e+00** | <0.001 | L |
| Alpine01 | **0** | 2.25e-02 | **0** | 6.67e-01 | **3.51e-01** | 7.91e-01 | **1.08e+00** | 6.20e-01 | <0.001 | W |
| ChungReynolds | **0** | 9.23e+01 | **0** | 1.57e+04 | **0** | 5.92e+04 | **0** | 1.24e+05 | <0.001 | W |
| Csendes | 0 | 0 | 1.26e-07 | 1.15e-07 | 2.83e-07 | 1.73e-05 | 3.31e-07 | 7.30e-05 | 0.652 | T |
| DixonPrice | **0** | 2.03e+00 | **6.67e-01** | 4.65e+01 | **5.78e-01** | 6.33e+01 | **2.30e-01** | 8.99e+01 | <0.001 | W |
| Griewank | **0** | 6.00e-02 | **5.77e-02** | 4.90e-01 | **1.24e-01** | 5.06e-01 | **2.35e-01** | 2.70e-01 | <0.001 | W |
| Rastrigin | 2.49e+01 | **1.84e+01** | 6.02e+01 | **3.63e+01** | 5.56e+01 | **4.63e+01** | 1.46e+01 | **2.39e+01** | 0.018 | L |
| Rosenbrock | **4.97e-02** | 2.46e+02 | **6.26e+00** | 3.10e+03 | **1.28e+01** | 1.27e+04 | **2.30e+01** | 3.65e+04 | <0.001 | W |
| Salomon | 6.00e-01 | **3.00e-01** | 1.65e+00 | **8.50e-01** | 2.13e+00 | **1.07e+00** | 1.35e+00 | **6.77e-01** | 0.003 | L |
| Sphere | **0** | 2.05e+00 | **0** | 6.53e+01 | **0** | 1.12e+02 | **0** | 2.03e+02 | <0.001 | W |
| Zacharov | **0** | 4.87e-02 | **1.55e-04** | 4.36e+00 | **6.01e-01** | 8.90e+00 | **2.58e+00** | 1.15e+01 | <0.001 | W |

*Tabla A19. Funciones desplazadas, D = 20, perfil 2000 × 25.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.84e+00 | **1.42e+00** | 1.43e+01 | **7.31e+00** | 1.39e+01 | **7.80e+00** | 5.08e+00 | **3.93e+00** | <0.001 | L |
| Alpine01 | **0** | 2.49e-02 | **0** | 7.10e-01 | **5.76e-01** | 9.09e-01 | **1.27e+00** | 6.09e-01 | <0.001 | W |
| ChungReynolds | **0** | 1.77e+02 | **0** | 7.53e+04 | **5.51e+03** | 1.06e+06 | **3.02e+04** | 1.73e+06 | <0.001 | W |
| Csendes | 0 | 0 | 5.17e-07 | 2.58e-06 | 5.90e-07 | 1.88e-04 | 4.41e-07 | 8.08e-04 | 0.154 | T |
| DixonPrice | **0** | 1.28e+00 | **6.67e-01** | 4.84e+01 | **1.93e+00** | 5.54e+02 | **7.80e+00** | 1.39e+03 | <0.001 | W |
| Griewank | **0** | 4.16e-02 | **9.24e-02** | 5.36e-01 | **1.57e-01** | 6.44e-01 | **1.65e-01** | 5.15e-01 | <0.001 | W |
| Rastrigin | 3.09e+01 | 3.31e+01 | 7.35e+01 | 5.71e+01 | 7.24e+01 | 6.22e+01 | 1.93e+01 | 2.17e+01 | 0.097 | T |
| Rosenbrock | **3.64e-01** | 5.79e+02 | **7.27e+00** | 5.55e+03 | **3.31e+01** | 6.25e+04 | **4.65e+01** | 1.38e+05 | <0.001 | W |
| Salomon | 2.70e+00 | **5.00e-01** | 6.80e+00 | **2.50e+00** | 6.80e+00 | **2.71e+00** | 2.83e+00 | **2.18e+00** | <0.001 | L |
| Sphere | **0** | 5.96e+00 | **0** | 9.69e+01 | **0** | 5.08e+02 | **0** | 8.55e+02 | <0.001 | W |
| Zacharov | **1.22e-08** | 4.66e-01 | **4.85e-05** | 1.20e+01 | **2.16e+00** | 1.81e+01 | **7.27e+00** | 1.61e+01 | <0.001 | W |

*Tabla A20. Funciones desplazadas, D = 20, perfil 5000 × 10.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 5.50e+00 | 5.24e+00 | 6.80e+00 | 6.75e+00 | 7.00e+00 | 7.00e+00 | 9.54e-01 | 1.18e+00 | 1.000 | T |
| Alpine01 | 3.70e+00 | 3.99e+00 | 7.13e+00 | 8.32e+00 | 8.52e+00 | 8.69e+00 | 3.54e+00 | 3.80e+00 | 1.000 | T |
| ChungReynolds | 9.31e+04 | 2.52e+04 | 2.74e+05 | 2.76e+05 | 3.80e+05 | 3.36e+05 | 3.71e+05 | 2.77e+05 | 1.000 | T |
| Csendes | 7.37e-06 | **8.36e-07** | 1.68e-04 | **4.76e-05** | 2.25e-04 | **6.96e-05** | 2.03e-04 | **7.50e-05** | 0.002 | L |
| DixonPrice | 6.10e+01 | 7.34e+01 | 5.51e+02 | 4.16e+02 | 6.38e+02 | 4.81e+02 | 4.45e+02 | 3.45e+02 | 0.638 | T |
| Griewank | 1.04e+00 | 1.04e+00 | 1.11e+00 | 1.09e+00 | 1.11e+00 | 1.11e+00 | 4.12e-02 | 6.24e-02 | 1.000 | T |
| Rastrigin | **6.67e+01** | 7.51e+01 | **1.15e+02** | 1.44e+02 | **1.16e+02** | 1.46e+02 | **3.19e+01** | 3.81e+01 | 0.012 | W |
| Rosenbrock | 1.92e+04 | 1.39e+04 | 7.45e+04 | 8.77e+04 | 9.03e+04 | 8.84e+04 | 5.92e+04 | 5.74e+04 | 1.000 | T |
| Salomon | 2.00e+00 | 1.90e+00 | 3.40e+00 | 3.13e+00 | 3.35e+00 | 3.16e+00 | 6.81e-01 | 5.27e-01 | 1.000 | T |
| Sphere | 1.97e+02 | 1.32e+02 | 5.46e+02 | 5.18e+02 | 5.61e+02 | 5.47e+02 | 2.29e+02 | 3.00e+02 | 1.000 | T |
| Zacharov | 2.41e+01 | **9.60e+00** | 4.19e+01 | **2.83e+01** | 4.81e+01 | **2.97e+01** | 1.79e+01 | **1.37e+01** | <0.001 | L |

*Tabla A21. Funciones desplazadas, D = 30, perfil 10 × 5000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | **9.08e-01** | 2.12e+00 | **2.61e+00** | 3.14e+00 | **2.62e+00** | 3.34e+00 | **8.11e-01** | 9.47e-01 | 0.004 | W |
| Alpine01 | **9.49e-02** | 5.00e-01 | **3.81e-01** | 1.91e+00 | **5.12e-01** | 2.06e+00 | **3.32e-01** | 1.05e+00 | <0.001 | W |
| ChungReynolds | **7.61e+00** | 1.72e+03 | **3.46e+01** | 2.91e+04 | **5.48e+01** | 5.82e+04 | **7.79e+01** | 6.27e+04 | <0.001 | W |
| Csendes | **0** | 1.86e-08 | **3.50e-08** | 2.78e-06 | **1.63e-07** | 7.40e-06 | **2.87e-07** | 1.46e-05 | <0.001 | W |
| DixonPrice | **4.81e+00** | 3.34e+01 | **1.30e+01** | 1.49e+02 | **1.50e+01** | 2.26e+02 | **8.27e+00** | 1.95e+02 | <0.001 | W |
| Griewank | **6.00e-02** | 8.33e-01 | **2.32e-01** | 9.91e-01 | **2.35e-01** | 9.75e-01 | **1.13e-01** | 7.96e-02 | <0.001 | W |
| Rastrigin | **3.33e+01** | 4.62e+01 | **5.75e+01** | 8.80e+01 | **6.21e+01** | 1.03e+02 | **1.76e+01** | 5.10e+01 | <0.001 | W |
| Rosenbrock | **1.27e+02** | 1.26e+03 | **4.67e+02** | 2.28e+04 | **5.53e+02** | 2.38e+04 | **3.35e+02** | 1.96e+04 | <0.001 | W |
| Salomon | **6.00e-01** | 7.00e-01 | **9.96e-01** | 1.80e+00 | **9.79e-01** | 1.79e+00 | **2.36e-01** | 4.61e-01 | <0.001 | W |
| Sphere | **1.07e+00** | 5.69e+01 | **5.52e+00** | 2.15e+02 | **7.00e+00** | 2.62e+02 | **4.61e+00** | 1.65e+02 | <0.001 | W |
| Zacharov | 8.60e+00 | **1.53e+00** | 2.01e+01 | **8.00e+00** | 2.18e+01 | **9.42e+00** | 8.49e+00 | **4.99e+00** | <0.001 | L |

*Tabla A22. Funciones desplazadas, D = 30, perfil 25 × 2000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | **7.71e-02** | 8.59e-01 | **1.92e+00** | 2.30e+00 | **1.85e+00** | 2.86e+00 | **7.44e-01** | 1.55e+00 | 0.040 | W |
| Alpine01 | **4.18e-03** | 2.35e-01 | **1.70e-02** | 8.95e-01 | **8.39e-02** | 2.00e+00 | **1.40e-01** | 4.31e+00 | <0.001 | W |
| ChungReynolds | **8.32e-06** | 3.67e+02 | **3.78e-04** | 1.29e+04 | **1.02e-03** | 3.05e+04 | **1.72e-03** | 3.91e+04 | <0.001 | W |
| Csendes | **0** | 0 | **0** | 1.74e-06 | **0** | 3.95e-06 | **0** | 9.89e-06 | <0.001 | W |
| DixonPrice | **6.92e-01** | 7.97e+00 | **4.22e+00** | 1.08e+02 | **4.54e+00** | 1.84e+02 | **2.73e+00** | 2.14e+02 | <0.001 | W |
| Griewank | **1.24e-04** | 4.72e-01 | **1.18e-02** | 9.83e-01 | **2.02e-02** | 9.29e-01 | **2.06e-02** | 1.49e-01 | <0.001 | W |
| Rastrigin | 3.18e+01 | 3.44e+01 | 5.73e+01 | 6.38e+01 | 5.73e+01 | 7.54e+01 | 1.37e+01 | 4.92e+01 | 0.223 | T |
| Rosenbrock | **3.06e+01** | 2.07e+03 | **8.95e+01** | 4.83e+03 | **1.06e+02** | 1.11e+04 | **4.68e+01** | 1.31e+04 | <0.001 | W |
| Salomon | **3.66e-01** | 6.00e-01 | **6.00e-01** | 1.90e+00 | **5.85e-01** | 1.89e+00 | **1.77e-01** | 5.86e-01 | <0.001 | W |
| Sphere | **1.70e-03** | 4.29e+01 | **1.29e-02** | 1.91e+02 | **1.73e-02** | 2.39e+02 | **1.49e-02** | 1.54e+02 | <0.001 | W |
| Zacharov | 3.55e+00 | **1.10e+00** | 1.62e+01 | **4.77e+00** | 1.80e+01 | **5.65e+00** | 1.11e+01 | **3.97e+00** | <0.001 | L |

*Tabla A23. Funciones desplazadas, D = 30, perfil 50 × 1000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 7.74e-04 | 7.97e-01 | 2.01e+00 | 2.04e+00 | 2.04e+00 | 2.35e+00 | 1.01e+00 | 1.18e+00 | 1.000 | T |
| Alpine01 | **6.35e-05** | 2.34e-01 | **2.00e-03** | 1.07e+00 | **2.20e-01** | 1.79e+00 | **5.51e-01** | 4.00e+00 | <0.001 | W |
| ChungReynolds | **0** | 6.62e+01 | **0** | 1.54e+04 | **0** | 5.65e+04 | **0** | 8.52e+04 | <0.001 | W |
| Csendes | **0** | 0 | **0** | 7.06e-07 | **0** | 7.10e-06 | **1.09e-08** | 1.69e-05 | <0.001 | W |
| DixonPrice | **6.67e-01** | 2.04e+01 | **9.76e-01** | 1.18e+02 | **1.85e+00** | 1.68e+02 | **1.57e+00** | 2.04e+02 | <0.001 | W |
| Griewank | **0** | 4.14e-01 | **7.40e-03** | 9.48e-01 | **1.61e-02** | 8.54e-01 | **2.12e-02** | 1.97e-01 | <0.001 | W |
| Rastrigin | 3.58e+01 | 3.32e+01 | 5.97e+01 | 6.30e+01 | 6.35e+01 | 8.47e+01 | 1.90e+01 | 5.48e+01 | 1.000 | T |
| Rosenbrock | **1.82e+01** | 9.81e+02 | **5.56e+01** | 5.92e+03 | **6.50e+01** | 1.92e+04 | **6.55e+01** | 2.19e+04 | <0.001 | W |
| Salomon | **3.00e-01** | 8.00e-01 | **5.00e-01** | 1.90e+00 | **6.10e-01** | 1.90e+00 | **3.28e-01** | 4.55e-01 | <0.001 | W |
| Sphere | **1.81e-07** | 1.49e+01 | **9.27e-07** | 2.33e+02 | **1.95e-06** | 2.36e+02 | **2.68e-06** | 1.89e+02 | <0.001 | W |
| Zacharov | 1.28e+00 | 8.05e-01 | 6.47e+00 | 6.82e+00 | 8.89e+00 | 7.25e+00 | 1.01e+01 | 5.02e+00 | 1.000 | T |

*Tabla A24. Funciones desplazadas, D = 30, perfil 100 × 500.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.16e+00 | 7.07e-01 | 2.54e+00 | 2.64e+00 | 3.08e+00 | 3.08e+00 | 1.38e+00 | 1.94e+00 | 0.673 | T |
| Alpine01 | **6.15e-08** | 1.43e-01 | **1.79e-06** | 9.15e-01 | **2.11e-01** | 1.12e+00 | **5.06e-01** | 7.27e-01 | <0.001 | W |
| ChungReynolds | **0** | 2.80e+01 | **0** | 4.17e+04 | **0** | 1.18e+05 | **0** | 1.59e+05 | <0.001 | W |
| Csendes | **0** | 3.54e-08 | **1.34e-08** | 2.70e-06 | **4.86e-08** | 7.73e-06 | **6.68e-08** | 1.67e-05 | <0.001 | W |
| DixonPrice | **6.67e-01** | 6.19e+00 | **6.67e-01** | 1.13e+02 | **8.84e-01** | 1.73e+02 | **5.14e-01** | 1.62e+02 | <0.001 | W |
| Griewank | **0** | 2.33e-01 | **9.86e-03** | 9.05e-01 | **1.56e-02** | 8.58e-01 | **1.91e-02** | 1.84e-01 | <0.001 | W |
| Rastrigin | 3.48e+01 | 3.61e+01 | 6.96e+01 | 5.97e+01 | 7.18e+01 | 7.13e+01 | 2.40e+01 | 4.22e+01 | 0.291 | T |
| Rosenbrock | **1.45e+01** | 1.35e+03 | **2.81e+01** | 4.27e+03 | **4.87e+01** | 2.00e+04 | **3.37e+01** | 3.09e+04 | <0.001 | W |
| Salomon | **3.00e-01** | 8.00e-01 | **6.00e-01** | 1.90e+00 | **6.67e-01** | 1.98e+00 | **2.20e-01** | 6.27e-01 | <0.001 | W |
| Sphere | **0** | 2.39e+01 | **0** | 2.22e+02 | **0** | 3.08e+02 | **0** | 2.45e+02 | <0.001 | W |
| Zacharov | **2.22e-01** | 2.60e+00 | **2.11e+00** | 8.12e+00 | **2.61e+00** | 9.44e+00 | **2.69e+00** | 5.36e+00 | <0.001 | W |

*Tabla A25. Funciones desplazadas, D = 30, perfil 200 × 250.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.34e+00 | 1.92e-01 | 2.78e+00 | 2.26e+00 | 3.17e+00 | 2.48e+00 | 1.54e+00 | 1.65e+00 | 0.084 | T |
| Alpine01 | **0** | 1.62e-01 | **2.20e-07** | 7.49e-01 | **9.25e-02** | 1.27e+00 | **3.13e-01** | 1.22e+00 | <0.001 | W |
| ChungReynolds | **0** | 8.31e+01 | **0** | 6.75e+04 | **0** | 1.36e+05 | **0** | 1.99e+05 | <0.001 | W |
| Csendes | **0** | 0 | **3.67e-08** | 2.63e-06 | **1.90e-07** | 7.84e-06 | **2.85e-07** | 1.65e-05 | <0.001 | W |
| DixonPrice | **6.67e-01** | 6.04e+00 | **6.67e-01** | 1.42e+02 | **1.23e+00** | 2.54e+02 | **1.16e+00** | 2.98e+02 | <0.001 | W |
| Griewank | **0** | 5.72e-01 | **1.48e-02** | 9.70e-01 | **1.90e-02** | 9.11e-01 | **1.59e-02** | 1.62e-01 | <0.001 | W |
| Rastrigin | 1.79e+01 | 3.68e+01 | 7.13e+01 | 6.21e+01 | 7.07e+01 | 8.52e+01 | 2.27e+01 | 5.15e+01 | 0.728 | T |
| Rosenbrock | **4.46e+00** | 5.82e+02 | **2.20e+01** | 3.42e+03 | **3.65e+01** | 2.12e+04 | **3.30e+01** | 3.29e+04 | <0.001 | W |
| Salomon | **3.00e-01** | 1.10e+00 | **6.00e-01** | 2.10e+00 | **7.43e-01** | 2.07e+00 | **4.41e-01** | 5.11e-01 | <0.001 | W |
| Sphere | **0** | 2.61e+01 | **0** | 2.34e+02 | **0** | 3.14e+02 | **0** | 2.95e+02 | <0.001 | W |
| Zacharov | **2.30e-01** | 1.42e+00 | **1.49e+00** | 8.38e+00 | **2.36e+00** | 1.05e+01 | **2.20e+00** | 7.60e+00 | <0.001 | W |

*Tabla A26. Funciones desplazadas, D = 30, perfil 250 × 200.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.50e+00 | **1.32e-01** | 3.49e+00 | **2.21e+00** | 3.86e+00 | **2.83e+00** | 1.72e+00 | **2.14e+00** | 0.017 | L |
| Alpine01 | **0** | 2.25e-01 | **0** | 1.58e+00 | **7.67e-02** | 1.46e+00 | **2.88e-01** | 8.24e-01 | <0.001 | W |
| ChungReynolds | **0** | 2.73e+02 | **0** | 5.24e+04 | **0** | 1.97e+05 | **0** | 4.19e+05 | <0.001 | W |
| Csendes | **0** | 5.85e-08 | **2.15e-07** | 2.33e-06 | **3.62e-07** | 6.29e-06 | **3.61e-07** | 1.53e-05 | <0.001 | W |
| DixonPrice | **6.67e-01** | 1.34e+01 | **6.67e-01** | 1.08e+02 | **8.10e-01** | 1.87e+02 | **5.43e-01** | 2.59e+02 | <0.001 | W |
| Griewank | **0** | 6.12e-01 | **2.46e-02** | 9.38e-01 | **4.34e-02** | 9.20e-01 | **5.68e-02** | 1.22e-01 | <0.001 | W |
| Rastrigin | 3.50e+01 | **2.92e+01** | 8.61e+01 | **6.68e+01** | 8.53e+01 | **7.67e+01** | 2.35e+01 | **4.03e+01** | 0.017 | L |
| Rosenbrock | **1.10e+01** | 5.73e+02 | **2.49e+01** | 5.03e+03 | **4.32e+01** | 1.87e+04 | **3.20e+01** | 2.32e+04 | <0.001 | W |
| Salomon | **5.00e-01** | 1.40e+00 | **9.50e-01** | 2.25e+00 | **1.01e+00** | 2.32e+00 | **3.73e-01** | 5.78e-01 | <0.001 | W |
| Sphere | **0** | 1.18e+01 | **0** | 1.39e+02 | **0** | 2.16e+02 | **0** | 1.79e+02 | <0.001 | W |
| Zacharov | **3.67e-02** | 3.14e+00 | **2.83e+00** | 1.22e+01 | **8.57e+00** | 1.51e+01 | **1.20e+01** | 1.05e+01 | 0.001 | W |

*Tabla A27. Funciones desplazadas, D = 30, perfil 500 × 100.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 2.01e+00 | **3.44e-01** | 5.75e+00 | **4.51e+00** | 6.22e+00 | **4.12e+00** | 2.93e+00 | **2.12e+00** | 0.021 | L |
| Alpine01 | **0** | 1.62e-01 | **0** | 1.55e+00 | **3.01e-01** | 1.90e+00 | **6.00e-01** | 1.87e+00 | <0.001 | W |
| ChungReynolds | **0** | 1.96e+02 | **0** | 1.58e+05 | **0** | 5.42e+05 | **0** | 1.18e+06 | <0.001 | W |
| Csendes | **1.38e-08** | 0 | **1.66e-07** | 2.79e-06 | **3.37e-07** | 6.35e-05 | **2.90e-07** | 1.57e-04 | 0.003 | W |
| DixonPrice | **0** | 1.13e+01 | **6.67e-01** | 1.74e+02 | **6.22e-01** | 2.50e+02 | **1.69e-01** | 2.56e+02 | <0.001 | W |
| Griewank | **0** | 4.80e-01 | **3.07e-02** | 9.42e-01 | **5.03e-02** | 9.06e-01 | **5.29e-02** | 1.55e-01 | <0.001 | W |
| Rastrigin | 4.58e+01 | **3.87e+01** | 9.70e+01 | **6.96e+01** | 9.47e+01 | **7.93e+01** | 2.46e+01 | **3.94e+01** | 0.018 | L |
| Rosenbrock | **1.92e-01** | 1.19e+03 | **2.23e+01** | 1.27e+04 | **3.45e+01** | 7.61e+04 | **3.03e+01** | 1.25e+05 | <0.001 | W |
| Salomon | **1.00e+00** | 1.30e+00 | **2.05e+00** | 2.40e+00 | **2.13e+00** | 2.63e+00 | **9.21e-01** | 8.63e-01 | 0.030 | W |
| Sphere | **0** | 4.55e+01 | **0** | 2.43e+02 | **0** | 3.50e+02 | **0** | 3.18e+02 | <0.001 | W |
| Zacharov | 1.66e+00 | 2.12e+00 | 1.04e+01 | 1.47e+01 | 2.35e+01 | 1.61e+01 | 3.60e+01 | 8.05e+00 | 0.446 | T |

*Tabla A28. Funciones desplazadas, D = 30, perfil 1000 × 50.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 3.98e+00 | **6.55e-01** | 1.08e+01 | **4.99e+00** | 1.06e+01 | **4.97e+00** | 3.60e+00 | **2.65e+00** | <0.001 | L |
| Alpine01 | **0** | 2.63e-01 | **0** | 1.50e+00 | **3.47e-01** | 1.73e+00 | **1.05e+00** | 1.10e+00 | <0.001 | W |
| ChungReynolds | **0** | 1.86e+02 | **0** | 3.37e+05 | **0** | 1.17e+06 | **0** | 3.54e+06 | <0.001 | W |
| Csendes | **2.09e-08** | 1.37e-08 | **5.89e-07** | 3.31e-06 | **5.84e-07** | 4.65e-04 | **3.99e-07** | 2.39e-03 | <0.001 | W |
| DixonPrice | **0** | 1.85e+01 | **6.67e-01** | 2.72e+02 | **6.32e-01** | 8.68e+02 | **1.81e-01** | 1.42e+03 | <0.001 | W |
| Griewank | **0** | 5.01e-01 | **3.43e-02** | 9.88e-01 | **9.60e-02** | 9.94e-01 | **1.23e-01** | 2.32e-01 | <0.001 | W |
| Rastrigin | 5.27e+01 | **4.13e+01** | 1.07e+02 | **7.83e+01** | 1.09e+02 | **8.02e+01** | 2.93e+01 | **3.30e+01** | <0.001 | L |
| Rosenbrock | **5.57e-02** | 1.61e+03 | **2.11e+01** | 3.42e+04 | **3.45e+01** | 7.54e+04 | **3.15e+01** | 1.14e+05 | <0.001 | W |
| Salomon | 1.60e+00 | **1.70e+00** | 5.00e+00 | **2.70e+00** | 5.17e+00 | **2.73e+00** | 2.06e+00 | **6.74e-01** | <0.001 | L |
| Sphere | **0** | 7.05e+01 | **0** | 3.85e+02 | **0** | 4.94e+02 | **0** | 3.48e+02 | <0.001 | W |
| Zacharov | 1.39e+00 | 6.23e+00 | 2.21e+01 | 3.01e+01 | 3.08e+01 | 3.02e+01 | 2.70e+01 | 1.55e+01 | 0.395 | T |

*Tabla A29. Funciones desplazadas, D = 30, perfil 2000 × 25.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 7.12e+00 | **3.58e+00** | 1.75e+01 | **8.46e+00** | 1.72e+01 | **8.96e+00** | 2.31e+00 | **2.64e+00** | <0.001 | L |
| Alpine01 | **0** | 5.59e-01 | **1.41e-05** | 2.09e+00 | **5.48e-01** | 2.71e+00 | **1.05e+00** | 1.89e+00 | <0.001 | W |
| ChungReynolds | **0** | 5.72e+03 | **0** | 3.09e+06 | **1.14e+01** | 8.22e+06 | **6.22e+01** | 1.17e+07 | <0.001 | W |
| Csendes | **3.18e-08** | 1.13e-08 | **6.27e-07** | 5.02e-04 | **6.78e-05** | 3.76e-03 | **2.56e-04** | 1.39e-02 | <0.001 | W |
| DixonPrice | **0** | 3.62e+01 | **6.67e-01** | 1.73e+03 | **5.78e+02** | 8.47e+03 | **3.13e+03** | 1.63e+04 | <0.001 | W |
| Griewank | **0** | 8.37e-01 | **1.25e-01** | 1.31e+00 | **2.28e-01** | 1.37e+00 | **2.90e-01** | 3.96e-01 | <0.001 | W |
| Rastrigin | 7.36e+01 | **5.60e+01** | 1.64e+02 | **8.85e+01** | 1.62e+02 | **9.25e+01** | 4.11e+01 | **2.41e+01** | <0.001 | L |
| Rosenbrock | **7.05e-01** | 2.63e+03 | **6.87e+01** | 9.47e+04 | **9.27e+01** | 5.10e+05 | **2.36e+02** | 8.64e+05 | <0.001 | W |
| Salomon | 4.60e+00 | **1.80e+00** | 1.15e+01 | **3.90e+00** | 1.17e+01 | **4.19e+00** | 3.68e+00 | **1.58e+00** | <0.001 | L |
| Sphere | **0** | 1.58e+02 | **0** | 1.03e+03 | **1.47e+01** | 1.95e+03 | **8.08e+01** | 1.86e+03 | <0.001 | W |
| Zacharov | **2.16e-01** | 1.39e+01 | **1.51e+01** | 6.75e+01 | **2.45e+01** | 6.70e+01 | **2.89e+01** | 3.40e+01 | <0.001 | W |

*Tabla A30. Funciones desplazadas, D = 30, perfil 5000 × 10.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.28e+01 | **1.06e+01** | 1.56e+01 | **1.38e+01** | 1.54e+01 | **1.37e+01** | 1.48e+00 | **1.71e+00** | 0.003 | L |
| Alpine01 | 1.78e+01 | 1.92e+01 | 2.79e+01 | 2.97e+01 | 2.82e+01 | 3.03e+01 | 6.96e+00 | 6.70e+00 | 0.196 | T |
| ChungReynolds | 1.08e+07 | 2.46e+06 | 3.80e+07 | 2.58e+07 | 4.01e+07 | 3.07e+07 | 1.70e+07 | 2.07e+07 | 0.131 | T |
| Csendes | 3.29e-03 | **1.67e-03** | 1.80e-02 | **9.19e-03** | 1.91e-02 | **1.00e-02** | 1.06e-02 | **6.16e-03** | 0.002 | L |
| DixonPrice | 1.92e+04 | **5.59e+03** | 3.49e+04 | **2.27e+04** | 4.16e+04 | **2.57e+04** | 1.91e+04 | **1.63e+04** | 0.003 | L |
| Griewank | 1.75e+00 | 1.55e+00 | 2.43e+00 | 2.29e+00 | 2.43e+00 | 2.24e+00 | 3.69e-01 | 3.67e-01 | 0.131 | T |
| Rastrigin | **2.07e+02** | 2.36e+02 | **2.93e+02** | 3.29e+02 | **2.97e+02** | 3.40e+02 | **5.13e+01** | 5.71e+01 | 0.015 | W |
| Rosenbrock | 1.45e+06 | **6.37e+05** | 4.14e+06 | **2.50e+06** | 4.17e+06 | **2.43e+06** | 1.88e+06 | **1.12e+06** | 0.002 | L |
| Salomon | 7.55e+00 | **5.14e+00** | 9.54e+00 | **8.50e+00** | 9.79e+00 | **8.26e+00** | 1.21e+00 | **1.48e+00** | 0.002 | L |
| Sphere | 3.42e+03 | **1.87e+03** | 6.47e+03 | **4.05e+03** | 6.22e+03 | **4.49e+03** | 1.37e+03 | **1.36e+03** | <0.001 | L |
| Zacharov | 1.62e+02 | **9.75e+01** | 2.14e+02 | **1.50e+02** | 2.18e+02 | **1.55e+02** | 3.65e+01 | **3.36e+01** | <0.001 | L |

*Tabla A31. Funciones desplazadas, D = 50, perfil 10 × 5000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 6.04e+00 | 4.66e+00 | 8.76e+00 | 8.82e+00 | 8.93e+00 | 8.75e+00 | 1.57e+00 | 1.71e+00 | 1.000 | T |
| Alpine01 | **2.22e+00** | 2.71e+00 | **6.70e+00** | 9.12e+00 | **7.05e+00** | 9.23e+00 | **2.38e+00** | 3.27e+00 | 0.018 | W |
| ChungReynolds | **4.26e+04** | 5.38e+04 | **3.19e+05** | 8.88e+05 | **3.50e+05** | 1.98e+06 | **1.96e+05** | 3.37e+06 | 0.005 | W |
| Csendes | 1.03e-05 | 9.55e-06 | 2.23e-04 | 1.64e-04 | 2.71e-04 | 3.48e-04 | 2.55e-04 | 3.98e-04 | 1.000 | T |
| DixonPrice | **3.91e+02** | 1.11e+03 | **1.17e+03** | 4.13e+03 | **1.44e+03** | 4.58e+03 | **9.24e+02** | 3.42e+03 | <0.001 | W |
| Griewank | **1.07e+00** | 1.08e+00 | **1.13e+00** | 1.29e+00 | **1.14e+00** | 1.32e+00 | **4.46e-02** | 2.35e-01 | <0.001 | W |
| Rastrigin | 1.08e+02 | 1.03e+02 | 1.68e+02 | 1.67e+02 | 1.63e+02 | 2.07e+02 | 2.26e+01 | 9.65e+01 | 0.977 | T |
| Rosenbrock | **8.99e+03** | 2.59e+04 | **9.08e+04** | 3.60e+05 | **1.21e+05** | 4.19e+05 | **8.96e+04** | 2.69e+05 | <0.001 | W |
| Salomon | 2.80e+00 | 1.81e+00 | 4.35e+00 | 4.70e+00 | 4.27e+00 | 4.61e+00 | 7.76e-01 | 1.22e+00 | 0.650 | T |
| Sphere | **2.15e+02** | 2.74e+02 | **5.79e+02** | 1.17e+03 | **6.35e+02** | 1.25e+03 | **2.70e+02** | 6.63e+02 | <0.001 | W |
| Zacharov | 8.16e+01 | **4.66e+01** | 1.67e+02 | **8.27e+01** | 1.78e+02 | **8.54e+01** | 5.80e+01 | **2.18e+01** | <0.001 | L |

*Tabla A32. Funciones desplazadas, D = 50, perfil 25 × 2000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 3.34e+00 | 3.77e+00 | 5.34e+00 | 6.64e+00 | 6.06e+00 | 6.62e+00 | 1.96e+00 | 1.39e+00 | 0.150 | T |
| Alpine01 | **6.76e-01** | 1.90e+00 | **1.77e+00** | 5.16e+00 | **2.25e+00** | 5.10e+00 | **1.61e+00** | 2.32e+00 | <0.001 | W |
| ChungReynolds | **1.84e+02** | 3.94e+04 | **9.08e+02** | 5.92e+05 | **2.21e+04** | 1.65e+06 | **9.15e+04** | 3.81e+06 | <0.001 | W |
| Csendes | **3.22e-07** | 9.86e-06 | **3.82e-06** | 7.61e-05 | **6.93e-06** | 2.00e-04 | **9.81e-06** | 2.90e-04 | <0.001 | W |
| DixonPrice | **2.88e+01** | 1.61e+02 | **6.32e+01** | 2.03e+03 | **7.84e+01** | 2.88e+03 | **4.40e+01** | 3.42e+03 | <0.001 | W |
| Griewank | **2.65e-01** | 1.05e+00 | **6.95e-01** | 1.19e+00 | **6.86e-01** | 1.21e+00 | **2.20e-01** | 1.07e-01 | <0.001 | W |
| Rastrigin | 1.08e+02 | 9.82e+01 | 1.35e+02 | 1.45e+02 | 1.43e+02 | 1.71e+02 | 2.63e+01 | 8.25e+01 | 0.620 | T |
| Rosenbrock | **1.59e+03** | 1.15e+04 | **3.99e+03** | 2.75e+05 | **6.46e+03** | 3.23e+05 | **6.58e+03** | 2.28e+05 | <0.001 | W |
| Salomon | **1.20e+00** | 1.29e+00 | **2.37e+00** | 3.15e+00 | **2.34e+00** | 3.18e+00 | **5.94e-01** | 9.44e-01 | <0.001 | W |
| Sphere | **8.59e+00** | 2.95e+02 | **3.81e+01** | 8.47e+02 | **5.42e+01** | 9.50e+02 | **3.75e+01** | 4.49e+02 | <0.001 | W |
| Zacharov | 1.02e+02 | **4.29e+01** | 1.84e+02 | **6.14e+01** | 1.97e+02 | **6.56e+01** | 5.91e+01 | **2.02e+01** | <0.001 | L |

*Tabla A33. Funciones desplazadas, D = 50, perfil 50 × 1000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 3.49e+00 | 3.39e+00 | 5.53e+00 | 6.12e+00 | 5.91e+00 | 6.01e+00 | 1.80e+00 | 1.50e+00 | 0.549 | T |
| Alpine01 | **4.32e-02** | 1.94e+00 | **3.83e-01** | 5.54e+00 | **9.01e-01** | 6.27e+00 | **9.65e-01** | 5.71e+00 | <0.001 | W |
| ChungReynolds | **5.31e-03** | 4.56e+03 | **4.15e-01** | 7.14e+05 | **7.92e+01** | 1.03e+06 | **4.10e+02** | 1.07e+06 | <0.001 | W |
| Csendes | **5.50e-08** | 5.89e-07 | **5.91e-07** | 7.43e-05 | **6.94e-07** | 9.44e-05 | **5.58e-07** | 7.07e-05 | <0.001 | W |
| DixonPrice | **6.12e+00** | 3.38e+01 | **1.77e+01** | 1.86e+03 | **1.88e+01** | 3.26e+03 | **8.69e+00** | 5.07e+03 | <0.001 | W |
| Griewank | **2.56e-03** | 9.50e-01 | **7.55e-02** | 1.16e+00 | **8.21e-02** | 1.16e+00 | **6.53e-02** | 9.45e-02 | <0.001 | W |
| Rastrigin | 9.56e+01 | **8.99e+01** | 1.48e+02 | **1.27e+02** | 1.52e+02 | **1.41e+02** | 3.04e+01 | **5.00e+01** | 0.040 | L |
| Rosenbrock | **1.59e+02** | 7.80e+03 | **6.23e+02** | 2.72e+05 | **1.14e+03** | 3.41e+05 | **1.28e+03** | 2.34e+05 | <0.001 | W |
| Salomon | **8.00e-01** | 2.00e+00 | **1.57e+00** | 3.43e+00 | **1.75e+00** | 3.81e+00 | **6.90e-01** | 1.09e+00 | <0.001 | W |
| Sphere | **5.55e-02** | 1.18e+02 | **6.76e-01** | 9.27e+02 | **1.54e+01** | 8.95e+02 | **5.71e+01** | 4.18e+02 | <0.001 | W |
| Zacharov | 5.02e+01 | **2.55e+01** | 1.35e+02 | **5.36e+01** | 1.47e+02 | **5.65e+01** | 6.24e+01 | **1.97e+01** | <0.001 | L |

*Tabla A34. Funciones desplazadas, D = 50, perfil 100 × 500.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 3.11e+00 | 3.60e+00 | 6.12e+00 | 6.17e+00 | 6.50e+00 | 7.18e+00 | 2.24e+00 | 3.10e+00 | 0.501 | T |
| Alpine01 | **1.49e-03** | 2.37e+00 | **1.38e-01** | 6.11e+00 | **4.54e-01** | 6.04e+00 | **8.10e-01** | 2.53e+00 | <0.001 | W |
| ChungReynolds | **4.11e-08** | 2.28e+03 | **4.00e-06** | 4.74e+05 | **7.26e-04** | 3.25e+06 | **2.97e-03** | 7.89e+06 | <0.001 | W |
| Csendes | **3.64e-08** | 1.69e-07 | **5.76e-07** | 1.02e-04 | **6.28e-07** | 2.54e-04 | **4.62e-07** | 3.49e-04 | <0.001 | W |
| DixonPrice | **2.53e+00** | 9.08e+01 | **8.40e+00** | 2.59e+03 | **9.34e+00** | 3.58e+03 | **4.24e+00** | 3.26e+03 | <0.001 | W |
| Griewank | **1.41e-05** | 7.23e-01 | **5.39e-02** | 1.20e+00 | **8.23e-02** | 1.20e+00 | **9.90e-02** | 1.65e-01 | <0.001 | W |
| Rastrigin | 1.09e+02 | **9.23e+01** | 1.68e+02 | **1.34e+02** | 1.68e+02 | **1.44e+02** | 2.52e+01 | **6.50e+01** | <0.001 | L |
| Rosenbrock | **1.50e+02** | 6.30e+03 | **2.26e+02** | 3.64e+05 | **2.48e+02** | 3.82e+05 | **1.39e+02** | 2.89e+05 | <0.001 | W |
| Salomon | **1.00e+00** | 1.00e+00 | **2.35e+00** | 3.70e+00 | **2.39e+00** | 3.83e+00 | **9.81e-01** | 1.67e+00 | <0.001 | W |
| Sphere | **1.27e-04** | 1.83e+02 | **2.71e-03** | 1.19e+03 | **4.25e-02** | 1.13e+03 | **1.80e-01** | 4.96e+02 | <0.001 | W |
| Zacharov | 3.24e+01 | **2.20e+01** | 9.56e+01 | **6.25e+01** | 1.07e+02 | **7.14e+01** | 5.03e+01 | **3.72e+01** | 0.002 | L |

*Tabla A35. Funciones desplazadas, D = 50, perfil 200 × 250.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 4.22e+00 | **3.93e+00** | 8.97e+00 | **6.73e+00** | 9.65e+00 | **6.93e+00** | 3.66e+00 | **1.89e+00** | 0.001 | L |
| Alpine01 | **1.77e-03** | 1.59e+00 | **7.46e-02** | 4.50e+00 | **6.02e-01** | 5.00e+00 | **1.16e+00** | 2.18e+00 | <0.001 | W |
| ChungReynolds | **0** | 1.06e+04 | **6.66e-08** | 6.70e+05 | **7.62e+00** | 1.40e+06 | **4.08e+01** | 1.76e+06 | <0.001 | W |
| Csendes | **4.07e-08** | 6.42e-07 | **6.06e-07** | 8.64e-05 | **5.83e-07** | 3.27e-04 | **4.25e-07** | 9.26e-04 | <0.001 | W |
| DixonPrice | **1.14e+00** | 2.07e+02 | **7.51e+00** | 2.02e+03 | **7.56e+00** | 2.86e+03 | **4.15e+00** | 3.70e+03 | <0.001 | W |
| Griewank | **1.49e-07** | 8.92e-01 | **3.07e-02** | 1.21e+00 | **7.38e-02** | 1.25e+00 | **1.09e-01** | 1.47e-01 | <0.001 | W |
| Rastrigin | 1.26e+02 | **8.96e+01** | 1.83e+02 | **1.20e+02** | 1.84e+02 | **1.35e+02** | 3.29e+01 | **5.21e+01** | <0.001 | L |
| Rosenbrock | **8.57e+01** | 4.80e+03 | **2.02e+02** | 2.88e+05 | **2.39e+02** | 3.28e+05 | **1.60e+02** | 2.11e+05 | <0.001 | W |
| Salomon | **1.20e+00** | 1.40e+00 | **2.30e+00** | 4.05e+00 | **2.97e+00** | 3.99e+00 | **1.61e+00** | 1.19e+00 | <0.001 | W |
| Sphere | **6.25e-06** | 2.14e+02 | **2.22e-04** | 8.64e+02 | **1.53e-01** | 1.09e+03 | **7.42e-01** | 6.60e+02 | <0.001 | W |
| Zacharov | 5.87e+01 | **3.48e+01** | 1.10e+02 | **7.19e+01** | 1.13e+02 | **7.52e+01** | 3.81e+01 | **2.99e+01** | <0.001 | L |

*Tabla A36. Funciones desplazadas, D = 50, perfil 250 × 200.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 4.80e+00 | **4.16e+00** | 1.31e+01 | **7.18e+00** | 1.27e+01 | **7.65e+00** | 4.02e+00 | **3.07e+00** | <0.001 | L |
| Alpine01 | **5.44e-05** | 1.55e+00 | **4.68e-03** | 6.11e+00 | **3.40e-01** | 5.90e+00 | **1.46e+00** | 2.23e+00 | <0.001 | W |
| ChungReynolds | **0** | 1.33e+04 | **0** | 1.32e+06 | **2.69e-08** | 2.88e+06 | **1.42e-07** | 4.18e+06 | <0.001 | W |
| Csendes | **5.87e-08** | 7.16e-06 | **8.05e-07** | 1.13e-04 | **8.42e-07** | 5.22e-04 | **5.28e-07** | 7.37e-04 | <0.001 | W |
| DixonPrice | **6.69e-01** | 1.75e+02 | **4.66e+00** | 3.26e+03 | **7.80e+00** | 8.33e+03 | **1.58e+01** | 1.88e+04 | <0.001 | W |
| Griewank | **0** | 1.01e+00 | **9.09e-02** | 1.26e+00 | **9.21e-02** | 1.32e+00 | **9.27e-02** | 2.35e-01 | <0.001 | W |
| Rastrigin | 1.44e+02 | **9.93e+01** | 1.91e+02 | **1.44e+02** | 1.99e+02 | **1.63e+02** | 3.68e+01 | **7.17e+01** | <0.001 | L |
| Rosenbrock | **4.06e+01** | 2.82e+03 | **1.38e+02** | 3.77e+05 | **1.48e+02** | 4.58e+05 | **1.16e+02** | 3.58e+05 | <0.001 | W |
| Salomon | 1.70e+00 | 1.70e+00 | 3.15e+00 | 4.40e+00 | 4.07e+00 | 4.43e+00 | 2.13e+00 | 1.39e+00 | 0.141 | T |
| Sphere | **0** | 2.40e+02 | **3.22e-07** | 1.15e+03 | **1.90e-05** | 1.28e+03 | **9.55e-05** | 8.36e+02 | <0.001 | W |
| Zacharov | 5.98e+01 | **2.72e+01** | 2.05e+02 | **7.80e+01** | 2.14e+02 | **7.61e+01** | 1.08e+02 | **3.05e+01** | <0.001 | L |

*Tabla A37. Funciones desplazadas, D = 50, perfil 500 × 100.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 7.94e+00 | **5.03e+00** | 1.69e+01 | **8.63e+00** | 1.59e+01 | **8.74e+00** | 3.02e+00 | **2.70e+00** | <0.001 | L |
| Alpine01 | **9.30e-08** | 2.10e+00 | **1.46e-05** | 5.12e+00 | **5.66e-01** | 5.79e+00 | **1.18e+00** | 2.42e+00 | <0.001 | W |
| ChungReynolds | **0** | 4.33e+03 | **0** | 2.01e+06 | **1.87e-04** | 7.16e+06 | **1.03e-03** | 1.58e+07 | <0.001 | W |
| Csendes | **3.75e-08** | 4.04e-06 | **8.06e-07** | 2.44e-04 | **8.93e-07** | 1.96e-03 | **5.23e-07** | 4.69e-03 | <0.001 | W |
| DixonPrice | **6.67e-01** | 1.13e+02 | **3.56e+00** | 3.89e+03 | **4.51e+00** | 6.18e+03 | **3.36e+00** | 6.69e+03 | <0.001 | W |
| Griewank | **0** | 1.03e+00 | **1.16e-01** | 1.45e+00 | **1.46e-01** | 1.55e+00 | **1.45e-01** | 5.18e-01 | <0.001 | W |
| Rastrigin | 1.34e+02 | **1.10e+02** | 2.07e+02 | **1.54e+02** | 2.10e+02 | **1.60e+02** | 3.62e+01 | **2.84e+01** | <0.001 | L |
| Rosenbrock | **2.48e+01** | 1.90e+05 | **9.49e+01** | 7.33e+05 | **1.15e+02** | 1.19e+06 | **4.48e+01** | 1.42e+06 | <0.001 | W |
| Salomon | 2.20e+00 | 2.90e+00 | 6.05e+00 | 5.55e+00 | 5.88e+00 | 5.75e+00 | 1.76e+00 | 1.71e+00 | 0.728 | T |
| Sphere | **0** | 7.07e+02 | **0** | 1.72e+03 | **2.11e-06** | 2.21e+03 | **1.15e-05** | 1.31e+03 | <0.001 | W |
| Zacharov | 1.18e+02 | **4.40e+01** | 2.72e+02 | **9.55e+01** | 2.89e+02 | **1.01e+02** | 1.12e+02 | **3.34e+01** | <0.001 | L |

*Tabla A38. Funciones desplazadas, D = 50, perfil 1000 × 50.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.49e+01 | **5.08e+00** | 1.87e+01 | **1.06e+01** | 1.84e+01 | **1.05e+01** | 1.63e+00 | **2.40e+00** | <0.001 | L |
| Alpine01 | **0** | 3.00e+00 | **6.87e-06** | 7.53e+00 | **7.95e-01** | 7.32e+00 | **1.98e+00** | 2.78e+00 | <0.001 | W |
| ChungReynolds | **0** | 3.02e+05 | **0** | 9.93e+06 | **0** | 2.15e+07 | **0** | 2.55e+07 | <0.001 | W |
| Csendes | **1.05e-07** | 1.53e-05 | **1.01e-06** | 8.99e-04 | **1.27e-05** | 1.84e-03 | **6.40e-05** | 2.85e-03 | <0.001 | W |
| DixonPrice | **6.67e-01** | 1.32e+03 | **2.51e+00** | 1.21e+04 | **3.94e+00** | 2.19e+04 | **3.55e+00** | 2.43e+04 | <0.001 | W |
| Griewank | **0** | 1.08e+00 | **2.76e-01** | 1.57e+00 | **4.00e-01** | 1.71e+00 | **4.27e-01** | 4.37e-01 | <0.001 | W |
| Rastrigin | 1.77e+02 | **1.22e+02** | 2.34e+02 | **1.60e+02** | 2.33e+02 | **1.70e+02** | 4.41e+01 | **3.10e+01** | <0.001 | L |
| Rosenbrock | **5.60e+00** | 1.70e+05 | **1.37e+02** | 1.02e+06 | **1.28e+02** | 2.62e+06 | **7.22e+01** | 4.32e+06 | <0.001 | W |
| Salomon | 5.70e+00 | **4.90e+00** | 1.24e+01 | **7.90e+00** | 1.21e+01 | **7.93e+00** | 3.77e+00 | **1.54e+00** | <0.001 | L |
| Sphere | **0** | 6.07e+02 | **0** | 2.23e+03 | **4.76e-05** | 2.61e+03 | **2.59e-04** | 1.65e+03 | <0.001 | W |
| Zacharov | 8.63e+01 | **5.20e+01** | 2.98e+02 | **1.33e+02** | 3.24e+02 | **1.35e+02** | 1.31e+02 | **4.47e+01** | <0.001 | L |

*Tabla A39. Funciones desplazadas, D = 50, perfil 2000 × 25.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.68e+01 | **8.79e+00** | 1.95e+01 | **1.47e+01** | 1.94e+01 | **1.49e+01** | 7.56e-01 | **2.34e+00** | <0.001 | L |
| Alpine01 | **5.43e-05** | 3.01e+00 | **6.66e-01** | 9.26e+00 | **1.27e+00** | 9.95e+00 | **2.26e+00** | 3.80e+00 | <0.001 | W |
| ChungReynolds | **0** | 2.38e+06 | **3.06e-06** | 8.64e+07 | **1.07e+06** | 1.07e+08 | **3.68e+06** | 8.51e+07 | <0.001 | W |
| Csendes | **1.34e-07** | 3.16e-04 | **2.10e-06** | 9.85e-03 | **2.87e-02** | 1.87e-02 | **1.53e-01** | 2.40e-02 | <0.001 | W |
| DixonPrice | **2.16e+00** | 4.71e+03 | **9.92e+00** | 5.16e+04 | **1.24e+04** | 6.40e+04 | **6.11e+04** | 5.56e+04 | <0.001 | W |
| Griewank | **1.40e-08** | 1.39e+00 | **1.92e-01** | 2.37e+00 | **4.52e-01** | 2.63e+00 | **5.48e-01** | 9.53e-01 | <0.001 | W |
| Rastrigin | 1.65e+02 | **1.32e+02** | 2.78e+02 | **1.95e+02** | 2.89e+02 | **1.94e+02** | 6.01e+01 | **4.36e+01** | <0.001 | L |
| Rosenbrock | **7.22e+01** | 6.52e+05 | **3.01e+02** | 7.14e+06 | **8.85e+05** | 1.04e+07 | **3.53e+06** | 1.14e+07 | <0.001 | W |
| Salomon | 1.70e+01 | **8.20e+00** | 2.18e+01 | **1.18e+01** | 2.26e+01 | **1.19e+01** | 3.82e+00 | **2.06e+00** | <0.001 | L |
| Sphere | **1.60e-08** | 2.77e+03 | **1.34e-03** | 8.89e+03 | **3.79e+02** | 9.57e+03 | **1.85e+03** | 4.80e+03 | <0.001 | W |
| Zacharov | 9.62e+01 | **9.16e+01** | 2.40e+02 | **1.90e+02** | 2.61e+02 | **1.83e+02** | 1.11e+02 | **5.42e+01** | 0.009 | L |

*Tabla A40. Funciones desplazadas, D = 50, perfil 5000 × 10.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.74e+01 | **1.57e+01** | 1.89e+01 | **1.75e+01** | 1.90e+01 | **1.75e+01** | 9.73e-01 | **7.97e-01** | <0.001 | L |
| Alpine01 | 5.41e+01 | 5.06e+01 | 6.91e+01 | 7.71e+01 | 7.05e+01 | 7.60e+01 | 1.21e+01 | 1.60e+01 | 0.205 | T |
| ChungReynolds | 3.17e+08 | **1.49e+08** | 8.05e+08 | **4.27e+08** | 7.86e+08 | **4.67e+08** | 2.60e+08 | **2.04e+08** | <0.001 | L |
| Csendes | 1.22e-01 | 6.75e-02 | 2.47e-01 | 2.11e-01 | 2.59e-01 | 2.45e-01 | 1.03e-01 | 1.63e-01 | 0.264 | T |
| DixonPrice | 4.52e+05 | 2.20e+05 | 7.17e+05 | 5.81e+05 | 7.53e+05 | 6.32e+05 | 2.39e+05 | 2.94e+05 | 0.081 | T |
| Griewank | 6.11e+00 | **4.70e+00** | 7.79e+00 | **6.64e+00** | 7.91e+00 | **6.53e+00** | 9.68e-01 | **9.74e-01** | <0.001 | L |
| Rastrigin | **5.15e+02** | 5.03e+02 | **5.91e+02** | 6.69e+02 | **5.91e+02** | 6.60e+02 | **4.73e+01** | 7.93e+01 | 0.002 | W |
| Rosenbrock | 2.71e+07 | **1.37e+07** | 4.34e+07 | **3.27e+07** | 4.57e+07 | **3.47e+07** | 1.39e+07 | **1.19e+07** | 0.013 | L |
| Salomon | 1.73e+01 | **1.31e+01** | 1.92e+01 | **1.68e+01** | 1.95e+01 | **1.64e+01** | 1.30e+00 | **1.69e+00** | <0.001 | L |
| Sphere | 2.16e+04 | **1.71e+04** | 2.93e+04 | **2.20e+04** | 2.98e+04 | **2.38e+04** | 5.20e+03 | **4.51e+03** | <0.001 | L |
| Zacharov | 5.29e+02 | **4.47e+02** | 7.82e+02 | **6.27e+02** | 7.97e+02 | **6.36e+02** | 1.28e+02 | **1.12e+02** | <0.001 | L |

*Tabla A41. Funciones desplazadas, D = 80, perfil 10 × 5000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.27e+01 | **9.30e+00** | 1.53e+01 | **1.27e+01** | 1.58e+01 | **1.29e+01** | 1.76e+00 | **1.71e+00** | <0.001 | L |
| Alpine01 | 1.93e+01 | 2.11e+01 | 2.88e+01 | 3.18e+01 | 2.92e+01 | 3.22e+01 | 6.12e+00 | 6.65e+00 | 0.425 | T |
| ChungReynolds | 2.87e+07 | **3.45e+06** | 5.88e+07 | **3.11e+07** | 6.77e+07 | **4.14e+07** | 3.40e+07 | **3.73e+07** | 0.003 | L |
| Csendes | 7.92e-03 | 2.39e-03 | 2.21e-02 | 1.77e-02 | 2.31e-02 | 2.34e-02 | 1.21e-02 | 1.83e-02 | 0.851 | T |
| DixonPrice | 4.71e+04 | 3.62e+04 | 8.72e+04 | 9.07e+04 | 1.00e+05 | 9.64e+04 | 4.26e+04 | 5.36e+04 | 0.851 | T |
| Griewank | 2.25e+00 | 1.93e+00 | 2.76e+00 | 2.66e+00 | 2.88e+00 | 2.59e+00 | 5.13e-01 | 5.15e-01 | 0.425 | T |
| Rastrigin | 2.95e+02 | 3.02e+02 | 3.66e+02 | 3.83e+02 | 3.74e+02 | 3.86e+02 | 4.21e+01 | 5.02e+01 | 0.851 | T |
| Rosenbrock | 3.07e+06 | **6.88e+05** | 5.64e+06 | **3.46e+06** | 5.87e+06 | **3.77e+06** | 2.30e+06 | **2.62e+06** | 0.007 | L |
| Salomon | 1.05e+01 | **6.70e+00** | 1.18e+01 | **8.70e+00** | 1.19e+01 | **8.91e+00** | 9.31e-01 | **1.41e+00** | <0.001 | L |
| Sphere | 4.01e+03 | 3.56e+03 | 7.85e+03 | 6.26e+03 | 7.99e+03 | 7.07e+03 | 2.37e+03 | 2.82e+03 | 0.357 | T |
| Zacharov | 5.44e+02 | **3.15e+02** | 7.64e+02 | **4.77e+02** | 7.73e+02 | **4.81e+02** | 1.38e+02 | **9.12e+01** | <0.001 | L |

*Tabla A42. Funciones desplazadas, D = 80, perfil 25 × 2000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.07e+01 | **6.92e+00** | 1.51e+01 | **1.03e+01** | 1.48e+01 | **1.03e+01** | 2.59e+00 | **1.75e+00** | <0.001 | L |
| Alpine01 | 9.42e+00 | 8.88e+00 | 1.53e+01 | 1.68e+01 | 1.52e+01 | 1.80e+01 | 3.37e+00 | 6.40e+00 | 0.289 | T |
| ChungReynolds | **4.12e+05** | 2.30e+06 | **4.15e+06** | 1.17e+07 | **5.20e+06** | 1.65e+07 | **4.32e+06** | 1.22e+07 | <0.001 | W |
| Csendes | **3.00e-04** | 2.91e-04 | **1.18e-03** | 2.94e-03 | **1.78e-03** | 5.97e-03 | **1.36e-03** | 8.73e-03 | 0.013 | W |
| DixonPrice | **5.19e+03** | 1.03e+04 | **1.45e+04** | 4.44e+04 | **1.52e+04** | 5.80e+04 | **7.25e+03** | 5.58e+04 | <0.001 | W |
| Griewank | **1.26e+00** | 1.41e+00 | **1.68e+00** | 2.03e+00 | **1.65e+00** | 2.13e+00 | **2.80e-01** | 5.83e-01 | <0.001 | W |
| Rastrigin | 2.01e+02 | 2.29e+02 | 3.26e+02 | 3.02e+02 | 3.18e+02 | 3.02e+02 | 3.88e+01 | 4.32e+01 | 0.289 | T |
| Rosenbrock | **2.80e+05** | 2.78e+05 | **9.18e+05** | 1.66e+06 | **8.92e+05** | 2.41e+06 | **4.24e+05** | 2.05e+06 | 0.002 | W |
| Salomon | 6.20e+00 | 5.50e+00 | 7.70e+00 | 7.70e+00 | 7.95e+00 | 7.82e+00 | 1.07e+00 | 1.43e+00 | 0.589 | T |
| Sphere | **9.23e+02** | 2.11e+03 | **2.23e+03** | 4.14e+03 | **2.32e+03** | 4.45e+03 | **9.81e+02** | 1.73e+03 | <0.001 | W |
| Zacharov | 4.84e+02 | **2.24e+02** | 8.04e+02 | **4.12e+02** | 8.00e+02 | **4.18e+02** | 1.23e+02 | **1.02e+02** | <0.001 | L |

*Tabla A43. Funciones desplazadas, D = 80, perfil 50 × 1000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 9.83e+00 | **6.88e+00** | 1.58e+01 | **9.38e+00** | 1.54e+01 | **9.38e+00** | 2.54e+00 | **1.54e+00** | <0.001 | L |
| Alpine01 | **3.22e+00** | 8.97e+00 | **9.27e+00** | 1.54e+01 | **8.88e+00** | 1.67e+01 | **2.69e+00** | 6.38e+00 | <0.001 | W |
| ChungReynolds | **3.63e+04** | 1.45e+06 | **7.24e+05** | 1.05e+07 | **1.67e+06** | 1.51e+07 | **3.14e+06** | 1.65e+07 | <0.001 | W |
| Csendes | **1.24e-05** | 2.26e-04 | **9.31e-05** | 1.58e-03 | **1.18e-04** | 2.91e-03 | **1.10e-04** | 5.31e-03 | <0.001 | W |
| DixonPrice | **3.73e+02** | 5.42e+03 | **1.48e+03** | 3.52e+04 | **2.29e+03** | 4.50e+04 | **2.56e+03** | 3.82e+04 | <0.001 | W |
| Griewank | **7.85e-01** | 1.39e+00 | **1.09e+00** | 1.82e+00 | **1.11e+00** | 1.93e+00 | **1.24e-01** | 3.84e-01 | <0.001 | W |
| Rastrigin | 2.23e+02 | **2.10e+02** | 3.20e+02 | **2.77e+02** | 3.13e+02 | **2.81e+02** | 4.15e+01 | **3.95e+01** | 0.008 | L |
| Rosenbrock | **1.36e+04** | 1.90e+05 | **5.71e+04** | 1.42e+06 | **1.20e+05** | 1.73e+06 | **1.53e+05** | 1.52e+06 | <0.001 | W |
| Salomon | 5.10e+00 | 5.40e+00 | 6.65e+00 | 7.55e+00 | 6.94e+00 | 7.46e+00 | 1.48e+00 | 1.38e+00 | 0.099 | T |
| Sphere | **9.91e+01** | 1.72e+03 | **2.99e+02** | 3.81e+03 | **6.24e+02** | 4.29e+03 | **6.32e+02** | 1.93e+03 | <0.001 | W |
| Zacharov | 3.61e+02 | **2.55e+02** | 6.86e+02 | **3.59e+02** | 6.91e+02 | **3.55e+02** | 1.68e+02 | **6.36e+01** | <0.001 | L |

*Tabla A44. Funciones desplazadas, D = 80, perfil 100 × 500.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.31e+01 | **7.02e+00** | 1.63e+01 | **1.06e+01** | 1.65e+01 | **1.06e+01** | 1.91e+00 | **1.84e+00** | <0.001 | L |
| Alpine01 | **1.44e+00** | 9.08e+00 | **4.48e+00** | 1.74e+01 | **4.58e+00** | 1.86e+01 | **1.85e+00** | 5.83e+00 | <0.001 | W |
| ChungReynolds | **1.06e+02** | 2.33e+06 | **1.07e+04** | 1.01e+07 | **4.04e+05** | 1.35e+07 | **1.60e+06** | 1.29e+07 | <0.001 | W |
| Csendes | **4.73e-07** | 4.79e-04 | **2.27e-06** | 4.32e-03 | **4.81e-06** | 7.67e-03 | **9.87e-06** | 1.07e-02 | <0.001 | W |
| DixonPrice | **8.60e+01** | 9.43e+03 | **2.24e+02** | 3.86e+04 | **6.58e+02** | 5.22e+04 | **1.52e+03** | 3.61e+04 | <0.001 | W |
| Griewank | **1.67e-01** | 1.35e+00 | **5.76e-01** | 1.92e+00 | **6.11e-01** | 2.06e+00 | **2.89e-01** | 4.81e-01 | <0.001 | W |
| Rastrigin | 2.32e+02 | **2.21e+02** | 3.29e+02 | **2.79e+02** | 3.24e+02 | **2.90e+02** | 4.69e+01 | **9.19e+01** | <0.001 | L |
| Rosenbrock | **1.39e+03** | 3.69e+05 | **8.85e+03** | 1.70e+06 | **5.26e+04** | 2.47e+06 | **1.43e+05** | 2.09e+06 | <0.001 | W |
| Salomon | 3.00e+00 | 4.70e+00 | 7.85e+00 | 7.05e+00 | 7.62e+00 | 7.49e+00 | 1.99e+00 | 1.77e+00 | 0.569 | T |
| Sphere | **2.06e+01** | 1.55e+03 | **1.42e+02** | 4.39e+03 | **2.62e+02** | 4.70e+03 | **3.59e+02** | 2.10e+03 | <0.001 | W |
| Zacharov | 3.94e+02 | **2.07e+02** | 6.27e+02 | **3.18e+02** | 6.45e+02 | **3.12e+02** | 1.50e+02 | **6.01e+01** | <0.001 | L |

*Tabla A45. Funciones desplazadas, D = 80, perfil 200 × 250.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.07e+01 | **7.14e+00** | 1.72e+01 | **1.07e+01** | 1.66e+01 | **1.08e+01** | 2.18e+00 | **1.97e+00** | <0.001 | L |
| Alpine01 | **2.64e-01** | 4.58e+00 | **3.41e+00** | 1.54e+01 | **4.43e+00** | 1.63e+01 | **2.89e+00** | 6.92e+00 | <0.001 | W |
| ChungReynolds | **3.77e+00** | 1.26e+06 | **8.20e+02** | 1.23e+07 | **1.26e+05** | 1.72e+07 | **5.39e+05** | 1.62e+07 | <0.001 | W |
| Csendes | **3.62e-07** | 3.43e-04 | **1.38e-06** | 3.24e-03 | **1.92e-06** | 5.26e-03 | **1.44e-06** | 5.20e-03 | <0.001 | W |
| DixonPrice | **5.30e+01** | 4.58e+03 | **1.21e+02** | 2.89e+04 | **3.37e+02** | 3.76e+04 | **6.16e+02** | 3.35e+04 | <0.001 | W |
| Griewank | **5.91e-02** | 1.41e+00 | **4.43e-01** | 2.23e+00 | **5.18e-01** | 2.35e+00 | **3.93e-01** | 6.41e-01 | <0.001 | W |
| Rastrigin | 2.16e+02 | **2.17e+02** | 3.25e+02 | **2.84e+02** | 3.28e+02 | **3.34e+02** | 4.59e+01 | **1.32e+02** | 0.024 | L |
| Rosenbrock | **6.38e+02** | 1.38e+05 | **3.51e+03** | 1.36e+06 | **1.05e+04** | 2.01e+06 | **1.78e+04** | 1.94e+06 | <0.001 | W |
| Salomon | **4.70e+00** | 5.10e+00 | **6.65e+00** | 8.20e+00 | **7.06e+00** | 8.31e+00 | **1.87e+00** | 1.67e+00 | 0.010 | W |
| Sphere | **3.79e+00** | 2.07e+03 | **7.19e+01** | 4.70e+03 | **1.65e+02** | 5.23e+03 | **2.08e+02** | 2.11e+03 | <0.001 | W |
| Zacharov | 4.42e+02 | **1.65e+02** | 6.35e+02 | **3.53e+02** | 6.62e+02 | **3.32e+02** | 1.43e+02 | **8.86e+01** | <0.001 | L |

*Tabla A46. Funciones desplazadas, D = 80, perfil 250 × 200.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.36e+01 | **7.35e+00** | 1.82e+01 | **1.06e+01** | 1.79e+01 | **1.08e+01** | 1.37e+00 | **1.95e+00** | <0.001 | L |
| Alpine01 | **6.36e-02** | 8.54e+00 | **2.12e+00** | 1.78e+01 | **2.72e+00** | 1.77e+01 | **2.58e+00** | 5.11e+00 | <0.001 | W |
| ChungReynolds | **1.31e-04** | 2.26e+06 | **3.92e+00** | 1.09e+07 | **5.79e+05** | 2.08e+07 | **2.12e+06** | 2.11e+07 | <0.001 | W |
| Csendes | **5.13e-07** | 3.00e-04 | **1.58e-06** | 2.22e-03 | **2.53e-06** | 6.57e-03 | **5.28e-06** | 1.19e-02 | <0.001 | W |
| DixonPrice | **2.87e+01** | 6.99e+03 | **5.84e+01** | 5.39e+04 | **4.46e+02** | 9.35e+04 | **1.20e+03** | 9.98e+04 | <0.001 | W |
| Griewank | **5.19e-03** | 1.33e+00 | **2.36e-01** | 2.24e+00 | **2.87e-01** | 2.36e+00 | **2.52e-01** | 5.01e-01 | <0.001 | W |
| Rastrigin | 2.76e+02 | **1.82e+02** | 3.45e+02 | **2.96e+02** | 3.49e+02 | **3.03e+02** | 4.48e+01 | **6.47e+01** | <0.001 | L |
| Rosenbrock | **4.00e+02** | 2.15e+05 | **8.09e+02** | 2.09e+06 | **1.82e+03** | 3.40e+06 | **3.05e+03** | 3.45e+06 | <0.001 | W |
| Salomon | 5.40e+00 | 6.50e+00 | 9.80e+00 | 8.90e+00 | 1.02e+01 | 9.27e+00 | 2.91e+00 | 1.64e+00 | 0.290 | T |
| Sphere | **5.24e-02** | 2.40e+03 | **1.32e+00** | 5.58e+03 | **8.26e+01** | 5.84e+03 | **2.61e+02** | 2.13e+03 | <0.001 | W |
| Zacharov | 4.61e+02 | **2.19e+02** | 8.54e+02 | **3.49e+02** | 8.58e+02 | **3.63e+02** | 1.80e+02 | **8.43e+01** | <0.001 | L |

*Tabla A47. Funciones desplazadas, D = 80, perfil 500 × 100.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.57e+01 | **9.62e+00** | 1.90e+01 | **1.25e+01** | 1.87e+01 | **1.25e+01** | 9.83e-01 | **1.79e+00** | <0.001 | L |
| Alpine01 | **1.20e-02** | 1.13e+01 | **1.78e+00** | 1.70e+01 | **1.84e+00** | 1.91e+01 | **1.70e+00** | 5.73e+00 | <0.001 | W |
| ChungReynolds | **1.35e-05** | 2.82e+06 | **2.18e+00** | 4.87e+07 | **7.75e+04** | 5.36e+07 | **3.69e+05** | 3.74e+07 | <0.001 | W |
| Csendes | **2.89e-07** | 4.47e-04 | **1.44e-06** | 9.08e-03 | **1.52e-06** | 2.42e-02 | **7.84e-07** | 3.47e-02 | <0.001 | W |
| DixonPrice | **1.72e+01** | 2.74e+04 | **4.53e+01** | 8.39e+04 | **1.29e+03** | 1.13e+05 | **4.35e+03** | 8.74e+04 | <0.001 | W |
| Griewank | **2.54e-02** | 1.80e+00 | **2.95e-01** | 3.10e+00 | **4.27e-01** | 3.03e+00 | **3.93e-01** | 8.87e-01 | <0.001 | W |
| Rastrigin | 2.93e+02 | **2.22e+02** | 4.02e+02 | **2.92e+02** | 4.00e+02 | **2.98e+02** | 6.11e+01 | **4.29e+01** | <0.001 | L |
| Rosenbrock | **2.66e+02** | 4.48e+05 | **6.21e+02** | 4.19e+06 | **2.57e+03** | 6.92e+06 | **5.50e+03** | 6.28e+06 | <0.001 | W |
| Salomon | 9.20e+00 | **6.10e+00** | 1.34e+01 | **1.01e+01** | 1.46e+01 | **1.06e+01** | 3.76e+00 | **2.34e+00** | <0.001 | L |
| Sphere | **1.72e-03** | 3.73e+03 | **2.12e-01** | 7.96e+03 | **6.34e+01** | 8.64e+03 | **3.07e+02** | 3.36e+03 | <0.001 | W |
| Zacharov | 6.01e+02 | **2.41e+02** | 1.08e+03 | **3.47e+02** | 1.09e+03 | **3.62e+02** | 2.82e+02 | **7.18e+01** | <0.001 | L |

*Tabla A48. Funciones desplazadas, D = 80, perfil 1000 × 50.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.78e+01 | **9.55e+00** | 1.92e+01 | **1.40e+01** | 1.91e+01 | **1.40e+01** | 4.94e-01 | **1.71e+00** | <0.001 | L |
| Alpine01 | **3.11e-03** | 7.84e+00 | **1.71e+00** | 2.02e+01 | **1.89e+00** | 2.08e+01 | **1.91e+00** | 5.93e+00 | <0.001 | W |
| ChungReynolds | **1.07e-05** | 2.07e+07 | **2.18e-01** | 8.39e+07 | **4.46e+05** | 1.22e+08 | **2.23e+06** | 9.52e+07 | <0.001 | W |
| Csendes | **5.37e-07** | 4.47e-04 | **1.99e-06** | 2.25e-02 | **2.87e-05** | 3.07e-02 | **1.19e-04** | 2.50e-02 | <0.001 | W |
| DixonPrice | **1.04e+01** | 3.73e+04 | **5.54e+01** | 1.86e+05 | **2.52e+02** | 2.64e+05 | **6.63e+02** | 2.12e+05 | <0.001 | W |
| Griewank | **6.59e-05** | 2.32e+00 | **2.99e-01** | 4.10e+00 | **4.27e-01** | 4.16e+00 | **3.90e-01** | 1.05e+00 | <0.001 | W |
| Rastrigin | 2.65e+02 | **2.42e+02** | 4.10e+02 | **3.11e+02** | 4.11e+02 | **3.26e+02** | 4.51e+01 | **7.76e+01** | <0.001 | L |
| Rosenbrock | **3.37e+02** | 1.51e+06 | **9.07e+02** | 1.14e+07 | **1.79e+04** | 1.53e+07 | **6.11e+04** | 1.10e+07 | <0.001 | W |
| Salomon | 9.10e+00 | **9.90e+00** | 2.28e+01 | **1.23e+01** | 2.21e+01 | **1.29e+01** | 4.47e+00 | **1.67e+00** | <0.001 | L |
| Sphere | **6.57e-03** | 6.69e+03 | **4.85e-01** | 1.24e+04 | **7.93e+01** | 1.26e+04 | **2.87e+02** | 3.95e+03 | <0.001 | W |
| Zacharov | 8.06e+02 | **2.44e+02** | 1.20e+03 | **4.14e+02** | 1.22e+03 | **4.44e+02** | 2.41e+02 | **1.01e+02** | <0.001 | L |

*Tabla A49. Funciones desplazadas, D = 80, perfil 2000 × 25.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.83e+01 | **1.40e+01** | 1.95e+01 | **1.66e+01** | 1.96e+01 | **1.66e+01** | 5.01e-01 | **1.00e+00** | <0.001 | L |
| Alpine01 | **2.23e-01** | 1.56e+01 | **4.91e+00** | 3.11e+01 | **5.57e+00** | 2.98e+01 | **3.97e+00** | 7.21e+00 | <0.001 | W |
| ChungReynolds | **4.41e+00** | 8.74e+07 | **5.49e+05** | 5.04e+08 | **2.05e+07** | 5.92e+08 | **8.53e+07** | 4.49e+08 | <0.001 | W |
| Csendes | **2.43e-06** | 1.53e-02 | **5.03e-03** | 1.72e-01 | **6.36e-02** | 1.94e-01 | **1.51e-01** | 1.35e-01 | <0.001 | W |
| DixonPrice | **1.17e+02** | 1.54e+05 | **6.84e+03** | 6.07e+05 | **7.05e+04** | 6.76e+05 | **1.62e+05** | 3.27e+05 | <0.001 | W |
| Griewank | **3.94e-01** | 4.65e+00 | **1.40e+00** | 6.26e+00 | **1.65e+00** | 6.56e+00 | **9.83e-01** | 1.30e+00 | <0.001 | W |
| Rastrigin | 2.76e+02 | **2.77e+02** | 5.09e+02 | **3.59e+02** | 5.21e+02 | **3.62e+02** | 7.96e+01 | **3.87e+01** | <0.001 | L |
| Rosenbrock | **3.42e+03** | 3.40e+06 | **3.39e+05** | 3.26e+07 | **2.02e+07** | 3.70e+07 | **6.48e+07** | 1.95e+07 | <0.001 | W |
| Salomon | 2.57e+01 | **1.22e+01** | 3.59e+01 | **1.73e+01** | 3.49e+01 | **1.72e+01** | 4.13e+00 | **2.57e+00** | <0.001 | L |
| Sphere | **1.08e+00** | 8.87e+03 | **4.65e+02** | 2.24e+04 | **2.43e+03** | 2.27e+04 | **3.46e+03** | 8.16e+03 | <0.001 | W |
| Zacharov | 4.42e+02 | **3.46e+02** | 8.93e+02 | **5.71e+02** | 9.34e+02 | **5.78e+02** | 2.24e+02 | **1.07e+02** | <0.001 | L |

*Tabla A50. Funciones desplazadas, D = 80, perfil 5000 × 10.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.90e+01 | **1.80e+01** | 2.03e+01 | **1.90e+01** | 2.01e+01 | **1.90e+01** | 5.02e-01 | **6.22e-01** | <0.001 | L |
| Alpine01 | **9.66e+01** | 1.14e+02 | **1.25e+02** | 1.38e+02 | **1.26e+02** | 1.43e+02 | **1.51e+01** | 1.85e+01 | <0.001 | W |
| ChungReynolds | 4.53e+09 | **2.61e+09** | 6.60e+09 | **4.35e+09** | 6.70e+09 | **4.35e+09** | 1.37e+09 | **9.28e+08** | <0.001 | L |
| Csendes | 5.81e-01 | 6.05e-01 | 1.06e+00 | 8.35e-01 | 1.17e+00 | 9.72e-01 | 4.21e-01 | 3.65e-01 | 0.058 | T |
| DixonPrice | 2.26e+06 | **1.24e+06** | 3.25e+06 | **2.33e+06** | 3.31e+06 | **2.34e+06** | 7.45e+05 | **6.32e+05** | <0.001 | L |
| Griewank | 1.75e+01 | **1.28e+01** | 2.01e+01 | **1.67e+01** | 2.04e+01 | **1.68e+01** | 2.36e+00 | **2.67e+00** | <0.001 | L |
| Rastrigin | 1.06e+03 | 9.84e+02 | 1.19e+03 | 1.21e+03 | 1.20e+03 | 1.20e+03 | 8.72e+01 | 9.23e+01 | 0.784 | T |
| Rosenbrock | 1.09e+08 | **7.48e+07** | 1.68e+08 | **1.34e+08** | 1.68e+08 | **1.39e+08** | 2.90e+07 | **3.56e+07** | 0.005 | L |
| Salomon | 2.78e+01 | **2.44e+01** | 3.11e+01 | **2.75e+01** | 3.09e+01 | **2.71e+01** | 1.65e+00 | **1.50e+00** | <0.001 | L |
| Sphere | 7.35e+04 | **5.58e+04** | 8.45e+04 | **7.03e+04** | 8.60e+04 | **7.07e+04** | 7.17e+03 | **9.89e+03** | <0.001 | L |
| Zacharov | 1.36e+03 | **1.18e+03** | 1.63e+03 | **1.49e+03** | 1.66e+03 | **1.50e+03** | 1.76e+02 | **1.79e+02** | 0.008 | L |

*Tabla A51. Funciones desplazadas, D = 120, perfil 10 × 5000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.73e+01 | **1.41e+01** | 1.94e+01 | **1.59e+01** | 1.93e+01 | **1.59e+01** | 8.43e-01 | **1.01e+00** | <0.001 | L |
| Alpine01 | 5.37e+01 | 4.14e+01 | 7.06e+01 | 7.14e+01 | 7.07e+01 | 7.16e+01 | 7.67e+00 | 1.19e+01 | 0.620 | T |
| ChungReynolds | 4.99e+08 | **1.83e+08** | 1.08e+09 | **5.57e+08** | 1.17e+09 | **5.86e+08** | 4.80e+08 | **2.44e+08** | <0.001 | L |
| Csendes | 1.26e-01 | **7.43e-02** | 2.29e-01 | **1.79e-01** | 2.53e-01 | **2.02e-01** | 1.04e-01 | **1.28e-01** | 0.047 | L |
| DixonPrice | 3.36e+05 | **3.35e+05** | 9.12e+05 | **6.06e+05** | 9.16e+05 | **6.29e+05** | 2.48e+05 | **2.22e+05** | <0.001 | L |
| Griewank | 6.70e+00 | **5.07e+00** | 9.22e+00 | **6.87e+00** | 9.14e+00 | **7.04e+00** | 9.65e-01 | **1.19e+00** | <0.001 | L |
| Rastrigin | 7.00e+02 | 6.20e+02 | 8.07e+02 | 7.67e+02 | 8.06e+02 | 8.09e+02 | 5.09e+01 | 1.34e+02 | 0.291 | T |
| Rosenbrock | 2.51e+07 | **7.25e+06** | 4.65e+07 | **2.84e+07** | 4.67e+07 | **3.40e+07** | 1.13e+07 | **1.99e+07** | 0.004 | L |
| Salomon | 1.90e+01 | **1.35e+01** | 2.20e+01 | **1.70e+01** | 2.21e+01 | **1.71e+01** | 1.73e+00 | **1.91e+00** | <0.001 | L |
| Sphere | 2.45e+04 | **1.14e+04** | 3.22e+04 | **2.51e+04** | 3.47e+04 | **2.50e+04** | 6.37e+03 | **5.44e+03** | <0.001 | L |
| Zacharov | 1.29e+03 | **8.82e+02** | 1.53e+03 | **1.21e+03** | 1.54e+03 | **1.22e+03** | 1.69e+02 | **1.87e+02** | <0.001 | L |

*Tabla A52. Funciones desplazadas, D = 120, perfil 25 × 2000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.56e+01 | **1.08e+01** | 1.90e+01 | **1.36e+01** | 1.86e+01 | **1.35e+01** | 1.12e+00 | **1.42e+00** | <0.001 | L |
| Alpine01 | 3.75e+01 | 3.54e+01 | 4.86e+01 | 4.69e+01 | 4.87e+01 | 5.02e+01 | 5.88e+00 | 1.09e+01 | 0.877 | T |
| ChungReynolds | 9.18e+07 | 5.67e+07 | 2.72e+08 | 2.04e+08 | 2.78e+08 | 2.50e+08 | 1.26e+08 | 1.69e+08 | 0.763 | T |
| Csendes | 1.77e-02 | 1.52e-02 | 5.52e-02 | 4.81e-02 | 5.97e-02 | 5.79e-02 | 2.85e-02 | 4.84e-02 | 0.763 | T |
| DixonPrice | 1.34e+05 | 8.55e+04 | 2.72e+05 | 2.41e+05 | 2.84e+05 | 2.65e+05 | 9.46e+04 | 1.37e+05 | 0.763 | T |
| Griewank | 3.25e+00 | 3.14e+00 | 4.94e+00 | 4.61e+00 | 4.85e+00 | 4.48e+00 | 9.58e-01 | 7.40e-01 | 0.667 | T |
| Rastrigin | 6.14e+02 | **5.06e+02** | 7.06e+02 | **6.24e+02** | 7.07e+02 | **6.47e+02** | 5.26e+01 | **1.42e+02** | <0.001 | L |
| Rosenbrock | 4.55e+06 | **2.74e+06** | 1.36e+07 | **1.01e+07** | 1.61e+07 | **1.12e+07** | 7.71e+06 | **5.88e+06** | 0.023 | L |
| Salomon | 1.47e+01 | **1.03e+01** | 1.78e+01 | **1.39e+01** | 1.77e+01 | **1.37e+01** | 1.84e+00 | **1.88e+00** | <0.001 | L |
| Sphere | 9.86e+03 | **3.87e+03** | 1.63e+04 | **1.32e+04** | 1.64e+04 | **1.31e+04** | 3.83e+03 | **4.33e+03** | 0.032 | L |
| Zacharov | 1.21e+03 | **8.98e+02** | 1.59e+03 | **1.14e+03** | 1.64e+03 | **1.14e+03** | 2.01e+02 | **1.42e+02** | <0.001 | L |

*Tabla A53. Funciones desplazadas, D = 120, perfil 50 × 1000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.73e+01 | **1.12e+01** | 1.90e+01 | **1.30e+01** | 1.89e+01 | **1.30e+01** | 6.08e-01 | **1.02e+00** | <0.001 | L |
| Alpine01 | **2.14e+01** | 3.33e+01 | **3.15e+01** | 4.24e+01 | **3.24e+01** | 4.29e+01 | **6.42e+00** | 7.48e+00 | <0.001 | W |
| ChungReynolds | **1.11e+07** | 4.66e+07 | **6.83e+07** | 1.51e+08 | **6.97e+07** | 1.74e+08 | **4.76e+07** | 9.04e+07 | <0.001 | W |
| Csendes | **3.39e-03** | 4.31e-03 | **8.50e-03** | 2.96e-02 | **1.38e-02** | 3.39e-02 | **1.36e-02** | 2.23e-02 | <0.001 | W |
| DixonPrice | **2.72e+04** | 4.88e+04 | **7.32e+04** | 1.80e+05 | **7.35e+04** | 2.00e+05 | **4.04e+04** | 1.09e+05 | <0.001 | W |
| Griewank | **1.84e+00** | 2.78e+00 | **3.05e+00** | 3.97e+00 | **3.12e+00** | 3.97e+00 | **7.70e-01** | 7.77e-01 | <0.001 | W |
| Rastrigin | 5.34e+02 | **5.17e+02** | 6.77e+02 | **5.99e+02** | 6.71e+02 | **6.06e+02** | 5.91e+01 | **6.75e+01** | <0.001 | L |
| Rosenbrock | 1.65e+06 | 6.39e+05 | 3.93e+06 | 5.19e+06 | 4.46e+06 | 6.87e+06 | 2.51e+06 | 4.77e+06 | 0.066 | T |
| Salomon | 1.21e+01 | **8.20e+00** | 1.53e+01 | **1.30e+01** | 1.58e+01 | **1.30e+01** | 2.07e+00 | **1.88e+00** | <0.001 | L |
| Sphere | **3.51e+03** | 5.39e+03 | **8.65e+03** | 1.08e+04 | **8.87e+03** | 1.14e+04 | **3.43e+03** | 4.18e+03 | 0.034 | W |
| Zacharov | 1.28e+03 | **6.59e+02** | 1.60e+03 | **1.02e+03** | 1.64e+03 | **1.01e+03** | 1.93e+02 | **1.52e+02** | <0.001 | L |

*Tabla A54. Funciones desplazadas, D = 120, perfil 100 × 500.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.74e+01 | **1.07e+01** | 1.89e+01 | **1.27e+01** | 1.89e+01 | **1.29e+01** | 5.60e-01 | **1.17e+00** | <0.001 | L |
| Alpine01 | **1.03e+01** | 2.90e+01 | **2.42e+01** | 4.50e+01 | **2.40e+01** | 4.67e+01 | **7.59e+00** | 1.24e+01 | <0.001 | W |
| ChungReynolds | **9.04e+05** | 4.20e+07 | **1.44e+07** | 1.46e+08 | **3.56e+07** | 1.60e+08 | **8.56e+07** | 6.92e+07 | <0.001 | W |
| Csendes | **1.21e-04** | 6.05e-03 | **2.09e-03** | 2.71e-02 | **4.38e-03** | 3.14e-02 | **5.74e-03** | 2.55e-02 | <0.001 | W |
| DixonPrice | **1.56e+03** | 9.89e+04 | **2.24e+04** | 1.83e+05 | **3.12e+04** | 2.00e+05 | **2.60e+04** | 7.61e+04 | <0.001 | W |
| Griewank | **1.20e+00** | 1.90e+00 | **2.03e+00** | 4.16e+00 | **2.18e+00** | 4.37e+00 | **5.28e-01** | 1.24e+00 | <0.001 | W |
| Rastrigin | 5.06e+02 | **4.80e+02** | 6.51e+02 | **5.78e+02** | 6.54e+02 | **5.88e+02** | 7.24e+01 | **5.52e+01** | <0.001 | L |
| Rosenbrock | **1.94e+05** | 1.54e+06 | **1.30e+06** | 7.72e+06 | **1.56e+06** | 9.74e+06 | **1.20e+06** | 5.39e+06 | <0.001 | W |
| Salomon | 9.44e+00 | 1.01e+01 | 1.47e+01 | 1.44e+01 | 1.46e+01 | 1.41e+01 | 2.44e+00 | 1.68e+00 | 0.420 | T |
| Sphere | **1.73e+03** | 3.47e+03 | **4.56e+03** | 1.19e+04 | **4.68e+03** | 1.22e+04 | **2.52e+03** | 4.01e+03 | <0.001 | W |
| Zacharov | 1.32e+03 | **7.75e+02** | 1.63e+03 | **1.03e+03** | 1.67e+03 | **1.00e+03** | 2.60e+02 | **1.05e+02** | <0.001 | L |

*Tabla A55. Funciones desplazadas, D = 120, perfil 200 × 250.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.80e+01 | **1.02e+01** | 1.90e+01 | **1.33e+01** | 1.89e+01 | **1.32e+01** | 3.94e-01 | **1.23e+00** | <0.001 | L |
| Alpine01 | **1.14e+01** | 2.62e+01 | **2.05e+01** | 3.99e+01 | **2.05e+01** | 4.08e+01 | **5.53e+00** | 1.04e+01 | <0.001 | W |
| ChungReynolds | **2.15e+05** | 5.41e+07 | **7.43e+06** | 1.82e+08 | **2.07e+07** | 1.92e+08 | **3.55e+07** | 1.05e+08 | <0.001 | W |
| Csendes | **3.78e-05** | 6.18e-03 | **3.74e-04** | 3.44e-02 | **1.14e-03** | 3.51e-02 | **2.65e-03** | 2.02e-02 | <0.001 | W |
| DixonPrice | **2.93e+03** | 6.47e+04 | **2.16e+04** | 2.27e+05 | **5.07e+04** | 2.63e+05 | **5.78e+04** | 1.78e+05 | <0.001 | W |
| Griewank | **1.16e+00** | 2.62e+00 | **1.76e+00** | 4.69e+00 | **1.80e+00** | 4.66e+00 | **4.11e-01** | 1.03e+00 | <0.001 | W |
| Rastrigin | 5.23e+02 | **4.84e+02** | 6.65e+02 | **5.88e+02** | 6.58e+02 | **6.14e+02** | 6.09e+01 | **1.16e+02** | 0.001 | L |
| Rosenbrock | **9.59e+04** | 1.38e+06 | **1.24e+06** | 9.38e+06 | **1.79e+06** | 1.17e+07 | **1.58e+06** | 8.98e+06 | <0.001 | W |
| Salomon | 1.19e+01 | **1.20e+01** | 1.61e+01 | **1.49e+01** | 1.57e+01 | **1.46e+01** | 2.10e+00 | **1.42e+00** | 0.036 | L |
| Sphere | **7.90e+02** | 4.74e+03 | **2.88e+03** | 1.29e+04 | **3.27e+03** | 1.32e+04 | **1.93e+03** | 4.02e+03 | <0.001 | W |
| Zacharov | 1.11e+03 | **7.68e+02** | 1.75e+03 | **9.75e+02** | 1.69e+03 | **9.97e+02** | 3.30e+02 | **1.53e+02** | <0.001 | L |

*Tabla A56. Funciones desplazadas, D = 120, perfil 250 × 200.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.85e+01 | **1.11e+01** | 1.91e+01 | **1.37e+01** | 1.90e+01 | **1.38e+01** | 2.77e-01 | **1.19e+00** | <0.001 | L |
| Alpine01 | **7.30e+00** | 2.61e+01 | **1.20e+01** | 4.43e+01 | **1.37e+01** | 4.52e+01 | **5.87e+00** | 9.33e+00 | <0.001 | W |
| ChungReynolds | **1.38e+04** | 7.67e+07 | **4.83e+06** | 3.79e+08 | **1.54e+07** | 4.21e+08 | **2.25e+07** | 3.03e+08 | <0.001 | W |
| Csendes | **2.80e-06** | 1.18e-02 | **7.69e-05** | 5.49e-02 | **3.65e-03** | 5.66e-02 | **1.57e-02** | 3.20e-02 | <0.001 | W |
| DixonPrice | **5.14e+02** | 1.27e+05 | **9.99e+03** | 3.25e+05 | **1.91e+04** | 3.39e+05 | **2.70e+04** | 1.49e+05 | <0.001 | W |
| Griewank | **6.12e-01** | 3.54e+00 | **1.52e+00** | 5.24e+00 | **1.68e+00** | 5.27e+00 | **6.63e-01** | 1.05e+00 | <0.001 | W |
| Rastrigin | 4.88e+02 | **4.49e+02** | 6.86e+02 | **5.86e+02** | 6.97e+02 | **5.96e+02** | 8.50e+01 | **6.52e+01** | <0.001 | L |
| Rosenbrock | **1.30e+04** | 4.07e+06 | **3.08e+05** | 1.41e+07 | **8.51e+05** | 1.59e+07 | **1.30e+06** | 9.30e+06 | <0.001 | W |
| Salomon | 1.23e+01 | **1.30e+01** | 1.81e+01 | **1.59e+01** | 1.85e+01 | **1.63e+01** | 3.68e+00 | **1.83e+00** | 0.029 | L |
| Sphere | **3.19e+01** | 8.93e+03 | **2.27e+03** | 1.67e+04 | **3.01e+03** | 1.69e+04 | **2.71e+03** | 4.98e+03 | <0.001 | W |
| Zacharov | 1.11e+03 | **6.92e+02** | 1.89e+03 | **9.48e+02** | 1.86e+03 | **9.54e+02** | 3.78e+02 | **1.25e+02** | <0.001 | L |

*Tabla A57. Funciones desplazadas, D = 120, perfil 500 × 100.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.86e+01 | **1.27e+01** | 1.93e+01 | **1.46e+01** | 1.92e+01 | **1.47e+01** | 2.42e-01 | **1.13e+00** | <0.001 | L |
| Alpine01 | **1.29e+00** | 2.89e+01 | **1.12e+01** | 4.66e+01 | **1.11e+01** | 4.77e+01 | **5.50e+00** | 1.22e+01 | <0.001 | W |
| ChungReynolds | **6.57e+01** | 7.26e+07 | **1.63e+06** | 4.86e+08 | **1.39e+07** | 5.31e+08 | **3.32e+07** | 3.00e+08 | <0.001 | W |
| Csendes | **1.53e-06** | 2.54e-02 | **5.99e-05** | 1.13e-01 | **1.08e-03** | 1.25e-01 | **2.88e-03** | 8.12e-02 | <0.001 | W |
| DixonPrice | **3.11e+02** | 1.81e+05 | **4.94e+03** | 4.02e+05 | **2.41e+04** | 4.09e+05 | **5.24e+04** | 1.35e+05 | <0.001 | W |
| Griewank | **5.04e-01** | 4.36e+00 | **1.23e+00** | 6.59e+00 | **1.60e+00** | 6.79e+00 | **8.49e-01** | 1.53e+00 | <0.001 | W |
| Rastrigin | 5.89e+02 | **5.17e+02** | 7.29e+02 | **6.52e+02** | 7.38e+02 | **6.63e+02** | 7.65e+01 | **1.07e+02** | <0.001 | L |
| Rosenbrock | **9.51e+03** | 9.06e+06 | **1.24e+05** | 2.32e+07 | **7.69e+05** | 2.42e+07 | **1.70e+06** | 1.14e+07 | <0.001 | W |
| Salomon | 1.75e+01 | **1.38e+01** | 2.48e+01 | **1.79e+01** | 2.39e+01 | **1.78e+01** | 3.62e+00 | **1.97e+00** | <0.001 | L |
| Sphere | **6.19e+00** | 1.02e+04 | **1.15e+03** | 2.32e+04 | **2.06e+03** | 2.30e+04 | **3.07e+03** | 7.41e+03 | <0.001 | W |
| Zacharov | 1.40e+03 | **6.98e+02** | 2.08e+03 | **9.10e+02** | 2.12e+03 | **9.36e+02** | 3.84e+02 | **1.47e+02** | <0.001 | L |

*Tabla A58. Funciones desplazadas, D = 120, perfil 1000 × 50.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.89e+01 | **1.40e+01** | 1.93e+01 | **1.55e+01** | 1.93e+01 | **1.56e+01** | 1.86e-01 | **7.90e-01** | <0.001 | L |
| Alpine01 | **1.63e+00** | 3.42e+01 | **6.75e+00** | 5.12e+01 | **8.34e+00** | 5.19e+01 | **6.10e+00** | 9.07e+00 | <0.001 | W |
| ChungReynolds | **1.39e+04** | 3.15e+08 | **1.48e+06** | 1.17e+09 | **7.13e+06** | 1.27e+09 | **1.54e+07** | 7.32e+08 | <0.001 | W |
| Csendes | **3.55e-06** | 6.85e-02 | **1.27e-04** | 1.97e-01 | **2.22e-02** | 2.79e-01 | **5.23e-02** | 2.28e-01 | <0.001 | W |
| DixonPrice | **9.23e+02** | 1.88e+05 | **1.65e+04** | 6.99e+05 | **1.21e+05** | 8.35e+05 | **2.82e+05** | 4.90e+05 | <0.001 | W |
| Griewank | **1.31e-01** | 4.63e+00 | **1.32e+00** | 8.06e+00 | **1.65e+00** | 8.35e+00 | **9.80e-01** | 1.89e+00 | <0.001 | W |
| Rastrigin | 6.42e+02 | **5.21e+02** | 8.26e+02 | **6.63e+02** | 8.17e+02 | **6.50e+02** | 7.79e+01 | **6.57e+01** | <0.001 | L |
| Rosenbrock | **1.12e+04** | 1.42e+07 | **6.41e+05** | 3.54e+07 | **8.98e+06** | 4.23e+07 | **2.81e+07** | 2.01e+07 | <0.001 | W |
| Salomon | 2.34e+01 | **1.54e+01** | 3.37e+01 | **2.07e+01** | 3.37e+01 | **2.01e+01** | 3.92e+00 | **2.27e+00** | <0.001 | L |
| Sphere | **6.50e+00** | 1.76e+04 | **2.18e+03** | 3.59e+04 | **3.55e+03** | 3.34e+04 | **3.82e+03** | 8.81e+03 | <0.001 | W |
| Zacharov | 1.86e+03 | **7.56e+02** | 2.38e+03 | **9.62e+02** | 2.41e+03 | **9.89e+02** | 3.49e+02 | **1.40e+02** | <0.001 | L |

*Tabla A59. Funciones desplazadas, D = 120, perfil 2000 × 25.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.94e+01 | **1.59e+01** | 1.96e+01 | **1.75e+01** | 1.96e+01 | **1.74e+01** | 1.45e-01 | **6.76e-01** | <0.001 | L |
| Alpine01 | **5.45e+00** | 4.57e+01 | **1.93e+01** | 6.43e+01 | **2.10e+01** | 6.53e+01 | **1.01e+01** | 1.09e+01 | <0.001 | W |
| ChungReynolds | **1.45e+04** | 8.97e+08 | **1.51e+08** | 2.73e+09 | **3.13e+08** | 2.68e+09 | **4.27e+08** | 1.08e+09 | <0.001 | W |
| Csendes | **5.56e-03** | 1.28e-01 | **1.33e-01** | 4.47e-01 | **3.60e-01** | 4.83e-01 | **7.31e-01** | 2.34e-01 | <0.001 | W |
| DixonPrice | **7.98e+03** | 7.05e+05 | **6.28e+05** | 2.25e+06 | **1.27e+06** | 2.15e+06 | **1.72e+06** | 9.09e+05 | <0.001 | W |
| Griewank | **1.62e+00** | 8.57e+00 | **3.68e+00** | 1.41e+01 | **4.61e+00** | 1.39e+01 | **2.37e+00** | 2.33e+00 | <0.001 | W |
| Rastrigin | 7.40e+02 | **6.30e+02** | 9.10e+02 | **7.23e+02** | 9.12e+02 | **7.26e+02** | 8.34e+01 | **5.78e+01** | <0.001 | L |
| Rosenbrock | **1.86e+06** | 5.03e+07 | **3.16e+07** | 1.05e+08 | **4.93e+07** | 1.03e+08 | **4.88e+07** | 2.63e+07 | <0.001 | W |
| Salomon | 3.71e+01 | **2.19e+01** | 4.82e+01 | **2.47e+01** | 4.76e+01 | **2.53e+01** | 3.91e+00 | **2.42e+00** | <0.001 | L |
| Sphere | **4.97e+02** | 3.41e+04 | **1.05e+04** | 5.74e+04 | **1.35e+04** | 5.76e+04 | **9.09e+03** | 1.09e+04 | <0.001 | W |
| Zacharov | 1.32e+03 | **9.16e+02** | 2.14e+03 | **1.16e+03** | 2.16e+03 | **1.15e+03** | 4.50e+02 | **1.44e+02** | <0.001 | L |

*Tabla A60. Funciones desplazadas, D = 120, perfil 5000 × 10.*

### CEC2014

30 corridas por algoritmo, 50,000 evaluaciones, las mismas semillas (1000-1029) para ambos algoritmos; los perfiles son épocas × población. LCGWO es el algoritmo estudiado y GWO la base. $p_\mathrm{Holm}$: prueba de suma de rangos de Wilcoxon (Mann-Whitney U), bilateral, sobre el valor final de las 30 corridas de cada algoritmo, ajustada por Holm dentro de suite, dimensión y perfil (en ingeniería, dentro de cada dimensión del problema); resultado W, T, L desde el lado de LCGWO con α = 0.05. La **negrita** marca todas las celdas de un brazo solo cuando ese brazo es significativamente mejor (resultado W: LCGWO; L: GWO); los empates no llevan negrita. Valores que se imprimen iguales pueden diferir más allá de las tres cifras mostradas. Mejor, Med., Media, DE: error $f - f^*$ con $f^* = 100k$ para la función F$k$; por debajo de $10^{-8}$ se muestra 0.

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 1.04e+01 | 5.69e+01 | 7.55e+02 | 9.33e+02 | 7.32e+02 | 9.13e+02 | 3.59e+02 | 3.92e+02 | 1.000 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 1.71e+02 | 2.63e+02 | 1.09e+03 | 1.32e+03 | 1.02e+03 | 1.21e+03 | 4.23e+02 | 3.33e+02 | 0.889 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 9.44e-01 | 7.74e-01 | 1.24e+00 | 1.35e+00 | 1.29e+00 | 1.32e+00 | 2.24e-01 | 2.94e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 1.05e-01 | 7.76e-02 | 2.05e-01 | 1.90e-01 | 2.24e-01 | 1.91e-01 | 8.40e-02 | 4.30e-02 | 1.000 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | 1.15e-01 | 9.38e-02 | 2.62e-01 | 2.10e-01 | 2.62e-01 | 2.22e-01 | 8.89e-02 | 9.33e-02 | 0.985 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 7.38e-01 | 1.44e+00 | 2.02e+00 | 2.29e+00 | 2.07e+00 | 2.35e+00 | 7.24e-01 | 4.67e-01 | 1.000 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.91e+00 | 1.69e+00 | 2.62e+00 | 2.36e+00 | 2.66e+00 | 2.36e+00 | 3.94e-01 | 4.28e-01 | 0.239 | T |
| CEC14_F17: Hybrid Function 1 | 2.36e+03 | 3.32e+03 | 8.25e+03 | 9.90e+03 | 9.82e+03 | 1.17e+04 | 5.64e+03 | 6.61e+03 | 1.000 | T |
| CEC14_F18: Hybrid Function 2 | **3.33e+02** | 2.24e+03 | **2.57e+03** | 2.75e+04 | **3.26e+03** | 2.97e+04 | **2.19e+03** | 1.45e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | 3.76e+00 | 6.65e+00 | 7.21e+00 | 1.17e+01 | 1.20e+01 | 1.40e+01 | 1.36e+01 | 7.05e+00 | 0.127 | T |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **2.32e+04** | 4.85e+04 | **2.04e+05** | 6.98e+05 | **3.05e+05** | 1.14e+06 | **2.82e+05** | 1.29e+06 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **6.75e+02** | 4.42e+03 | **1.34e+04** | 2.29e+04 | **1.37e+04** | 2.60e+04 | **9.34e+03** | 1.41e+04 | 0.004 | W |
| CEC14_F21: Hybrid Function 5 | **1.85e+02** | 1.28e+03 | **7.58e+02** | 8.24e+03 | **1.20e+03** | 9.46e+03 | **1.07e+03** | 7.13e+03 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | 2.29e+01 | 2.56e+01 | 2.64e+01 | 1.39e+02 | 1.19e+02 | 1.47e+02 | 1.09e+02 | 1.27e+02 | 0.073 | T |
| CEC14_F23: Composition Function 1 | 2.34e+02 | 2.05e+02 | 2.42e+02 | 2.42e+02 | 2.42e+02 | 2.41e+02 | 1.92e+00 | 6.83e+00 | 1.000 | T |
| CEC14_F24: Composition Function 2 | 1.04e+02 | 1.08e+02 | 1.19e+02 | 1.21e+02 | 1.20e+02 | 1.23e+02 | 7.82e+00 | 1.06e+01 | 1.000 | T |
| CEC14_F25: Composition Function 3 | 1.41e+02 | 1.63e+02 | 2.01e+02 | 2.01e+02 | 1.98e+02 | 2.00e+02 | 1.21e+01 | 7.02e+00 | 0.715 | T |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 5.01e-02 | 5.48e-02 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 3.23e+00 | 2.64e+00 | 4.93e+00 | 4.63e+00 | 7.09e+01 | 8.39e+01 | 1.50e+02 | 1.61e+02 | 1.000 | T |
| CEC14_F28: Composition Function 6 | 3.69e+02 | 3.72e+02 | 3.81e+02 | 4.75e+02 | 4.15e+02 | 4.60e+02 | 5.54e+01 | 9.49e+01 | 1.000 | T |
| CEC14_F29: Composition Function 7 | **4.50e+06** | 4.50e+06 | **5.31e+06** | 5.31e+06 | **5.01e+06** | 5.62e+06 | **4.45e+05** | 7.27e+05 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **5.03e+03** | 3.10e+05 | **1.65e+04** | 8.22e+05 | **2.66e+04** | 9.74e+05 | **2.72e+04** | 3.88e+05 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **2.86e+03** | 9.98e+03 | **3.69e+04** | 1.23e+05 | **8.35e+04** | 2.66e+05 | **1.41e+05** | 3.43e+05 | 0.002 | W |
| CEC14_F3: Rotated Discus Function | 3.00e+02 | 1.36e+02 | 1.16e+03 | 1.16e+03 | 1.58e+03 | 1.79e+03 | 1.23e+03 | 1.71e+03 | 1.000 | T |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **3.49e+00** | 5.46e+00 | **3.48e+01** | 3.52e+01 | **2.90e+01** | 3.21e+01 | **1.16e+01** | 7.90e+00 | 0.048 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 5.19e+00 | 1.99e+01 | 2.04e+01 | 2.04e+01 | 1.99e+01 | 2.04e+01 | 2.78e+00 | 1.13e-01 | 1.000 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 5.37e-01 | 9.61e-01 | 2.30e+00 | 1.84e+00 | 2.28e+00 | 2.36e+00 | 1.15e+00 | 1.90e+00 | 1.000 | T |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **1.34e-01** | 7.51e-01 | **6.46e-01** | 9.96e-01 | **5.79e-01** | 1.04e+00 | **2.06e-01** | 1.92e-01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | **2.17e+00** | 5.56e+00 | **8.44e+00** | 2.28e+01 | **1.11e+01** | 2.04e+01 | **7.45e+00** | 9.22e+00 | 0.003 | W |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 6.08e+00 | 6.37e+00 | 1.21e+01 | 1.57e+01 | 1.47e+01 | 1.75e+01 | 7.73e+00 | 9.25e+00 | 1.000 | T |

*Tabla A61. CEC2014, D = 10, perfil 10 × 5000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 5.29e+01 | 6.29e+00 | 1.90e+02 | 3.70e+02 | 3.93e+02 | 5.18e+02 | 3.50e+02 | 4.61e+02 | 1.000 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 6.99e+00 | 1.30e+02 | 9.51e+02 | 6.72e+02 | 9.56e+02 | 8.24e+02 | 4.74e+02 | 5.31e+02 | 1.000 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 8.86e-01 | 9.33e-01 | 1.37e+00 | 1.31e+00 | 1.32e+00 | 1.26e+00 | 2.36e-01 | 1.71e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 7.28e-02 | 9.61e-02 | 1.81e-01 | 1.49e-01 | 1.78e-01 | 1.73e-01 | 5.91e-02 | 6.62e-02 | 1.000 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | 9.58e-02 | 7.91e-02 | 1.84e-01 | 1.71e-01 | 2.03e-01 | 2.12e-01 | 7.76e-02 | 1.13e-01 | 1.000 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 6.62e-01 | 1.36e+00 | 1.78e+00 | 2.17e+00 | 1.71e+00 | 2.16e+00 | 7.32e-01 | 4.68e-01 | 0.187 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.75e+00 | 1.50e+00 | 2.50e+00 | 2.26e+00 | 2.53e+00 | 2.22e+00 | 4.13e-01 | 4.17e-01 | 0.187 | T |
| CEC14_F17: Hybrid Function 1 | **7.86e+02** | 2.24e+03 | **3.64e+03** | 8.86e+03 | **4.59e+03** | 1.02e+04 | **3.58e+03** | 5.42e+03 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **1.68e+00** | 7.30e+03 | **3.76e+02** | 2.94e+04 | **1.49e+03** | 3.02e+04 | **1.94e+03** | 1.26e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **2.08e+00** | 5.88e+00 | **5.61e+00** | 1.19e+01 | **8.17e+00** | 1.30e+01 | **6.21e+00** | 5.89e+00 | 0.004 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **2.04e+03** | 4.77e+04 | **2.52e+04** | 4.95e+05 | **4.57e+04** | 7.16e+05 | **5.72e+04** | 7.21e+05 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **2.19e+03** | 1.06e+04 | **6.99e+03** | 2.42e+04 | **8.96e+03** | 2.93e+04 | **6.34e+03** | 1.46e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **1.44e+01** | 1.04e+03 | **2.70e+02** | 4.59e+03 | **2.77e+02** | 5.08e+03 | **1.75e+02** | 3.39e+03 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | 1.85e+01 | 2.18e+01 | 2.38e+01 | 2.68e+01 | 1.02e+02 | 1.12e+02 | 1.07e+02 | 1.08e+02 | 0.148 | T |
| CEC14_F23: Composition Function 1 | **2.37e+02** | 2.00e+02 | **2.42e+02** | 2.42e+02 | **2.42e+02** | 2.34e+02 | **1.37e+00** | 1.69e+01 | 0.029 | W |
| CEC14_F24: Composition Function 2 | 1.08e+02 | 1.04e+02 | 1.16e+02 | 1.17e+02 | 1.18e+02 | 1.20e+02 | 5.91e+00 | 1.11e+01 | 1.000 | T |
| CEC14_F25: Composition Function 3 | 1.43e+02 | 1.47e+02 | 2.00e+02 | 2.01e+02 | 1.97e+02 | 1.98e+02 | 1.46e+01 | 1.21e+01 | 0.973 | T |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 6.02e-02 | 5.35e-02 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 1.90e+00 | 2.90e+00 | 4.00e+02 | 4.00e+02 | 2.15e+02 | 2.28e+02 | 2.01e+02 | 1.99e+02 | 0.778 | T |
| CEC14_F28: Composition Function 6 | 3.57e+02 | 3.58e+02 | 3.80e+02 | 3.76e+02 | 4.01e+02 | 4.21e+02 | 4.66e+01 | 5.78e+01 | 1.000 | T |
| CEC14_F29: Composition Function 7 | **4.50e+06** | 4.50e+06 | **5.31e+06** | 5.31e+06 | **4.96e+06** | 5.34e+06 | **4.09e+05** | 5.46e+05 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **1.76e-01** | 8.37e+04 | **1.08e+03** | 1.91e+05 | **1.89e+03** | 4.37e+05 | **2.27e+03** | 1.23e+06 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **3.12e+03** | 1.06e+04 | **2.85e+04** | 7.27e+04 | **3.48e+04** | 8.77e+04 | **3.22e+04** | 4.98e+04 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | 3.14e+01 | 4.02e+01 | 6.63e+02 | 5.88e+02 | 1.36e+03 | 7.16e+02 | 2.80e+03 | 6.74e+02 | 1.000 | T |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **5.90e-02** | 5.64e+00 | **3.48e+01** | 3.52e+01 | **2.39e+01** | 3.43e+01 | **1.56e+01** | 5.42e+00 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.02e+01 | 2.02e+01 | 2.04e+01 | 2.04e+01 | 2.04e+01 | 2.04e+01 | 6.53e-02 | 8.04e-02 | 1.000 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 1.46e-01 | 4.85e-01 | 1.83e+00 | 1.25e+00 | 1.65e+00 | 1.53e+00 | 9.61e-01 | 8.20e-01 | 1.000 | T |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **3.46e-02** | 5.53e-01 | **1.62e-01** | 7.91e-01 | **1.89e-01** | 7.99e-01 | **1.46e-01** | 1.66e-01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | **9.95e-01** | 2.32e+00 | **4.02e+00** | 1.41e+01 | **6.34e+00** | 1.52e+01 | **7.12e+00** | 9.71e+00 | 0.002 | W |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 2.99e+00 | 3.05e+00 | 1.03e+01 | 1.17e+01 | 1.36e+01 | 1.68e+01 | 7.44e+00 | 1.11e+01 | 1.000 | T |

*Tabla A62. CEC2014, D = 10, perfil 25 × 2000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 4.89e+01 | 2.87e+01 | 1.86e+02 | 2.29e+02 | 2.98e+02 | 3.61e+02 | 2.87e+02 | 3.88e+02 | 1.000 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 1.26e+02 | 1.52e+01 | 1.08e+03 | 5.60e+02 | 9.51e+02 | 5.56e+02 | 5.35e+02 | 3.89e+02 | 0.055 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 6.98e-01 | 7.75e-01 | 1.25e+00 | 1.36e+00 | 1.25e+00 | 1.34e+00 | 2.21e-01 | 2.48e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 5.34e-02 | 7.06e-02 | 1.59e-01 | 1.73e-01 | 1.71e-01 | 1.82e-01 | 7.62e-02 | 5.91e-02 | 1.000 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | 1.09e-01 | 4.83e-02 | 1.89e-01 | 1.92e-01 | 1.99e-01 | 1.84e-01 | 6.23e-02 | 7.50e-02 | 1.000 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | **5.07e-01** | 6.13e-01 | **1.05e+00** | 2.10e+00 | **1.20e+00** | 1.94e+00 | **6.04e-01** | 5.67e-01 | <0.001 | W |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.26e+00 | 1.07e+00 | 2.47e+00 | 2.52e+00 | 2.41e+00 | 2.38e+00 | 4.32e-01 | 4.71e-01 | 1.000 | T |
| CEC14_F17: Hybrid Function 1 | **4.74e+02** | 2.05e+03 | **1.84e+03** | 9.51e+03 | **2.09e+03** | 1.07e+04 | **1.14e+03** | 6.40e+03 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **2.00e+00** | 1.28e+04 | **6.16e+02** | 2.88e+04 | **1.23e+03** | 2.91e+04 | **1.46e+03** | 9.99e+03 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **1.49e+00** | 3.92e+00 | **5.38e+00** | 9.90e+00 | **5.92e+00** | 1.16e+01 | **4.21e+00** | 4.94e+00 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **1.53e+03** | 4.43e+04 | **1.62e+04** | 4.60e+05 | **4.10e+04** | 6.40e+05 | **5.51e+04** | 6.30e+05 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **3.49e+02** | 6.39e+03 | **5.05e+03** | 1.86e+04 | **6.69e+03** | 2.34e+04 | **5.78e+03** | 1.33e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **4.33e+01** | 2.18e+02 | **3.37e+02** | 3.98e+03 | **3.39e+02** | 6.17e+03 | **1.95e+02** | 5.21e+03 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | 2.02e+01 | 2.22e+01 | 2.38e+02 | 2.55e+01 | 1.37e+02 | 9.71e+01 | 1.10e+02 | 1.05e+02 | 1.000 | T |
| CEC14_F23: Composition Function 1 | 2.37e+02 | 2.00e+02 | 2.42e+02 | 2.18e+02 | 2.42e+02 | 2.21e+02 | 1.37e+00 | 2.10e+01 | 1.000 | T |
| CEC14_F24: Composition Function 2 | 1.07e+02 | 1.05e+02 | 1.15e+02 | 1.15e+02 | 1.16e+02 | 1.17e+02 | 6.72e+00 | 9.26e+00 | 1.000 | T |
| CEC14_F25: Composition Function 3 | 1.59e+02 | 1.50e+02 | 2.00e+02 | 2.01e+02 | 1.99e+02 | 1.98e+02 | 7.65e+00 | 1.18e+01 | 0.365 | T |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 6.03e-02 | 3.98e-02 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 2.84e+00 | 1.77e+00 | 4.00e+02 | 4.01e+02 | 3.48e+02 | 2.82e+02 | 1.37e+02 | 1.85e+02 | 0.086 | T |
| CEC14_F28: Composition Function 6 | 3.69e+02 | 3.57e+02 | 3.81e+02 | 3.70e+02 | 4.04e+02 | 4.17e+02 | 4.80e+01 | 6.19e+01 | 1.000 | T |
| CEC14_F29: Composition Function 7 | **4.50e+06** | 4.50e+06 | **5.10e+06** | 5.31e+06 | **4.92e+06** | 5.18e+06 | **4.05e+05** | 4.06e+05 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **1.38e-01** | 2.51e+04 | **9.02e+02** | 6.51e+04 | **1.65e+03** | 7.51e+04 | **1.83e+03** | 4.48e+04 | <0.001 | W |
| CEC14_F30: Composition Function 8 | 3.44e+03 | 5.68e+03 | 4.69e+04 | 5.69e+04 | 4.34e+04 | 6.90e+04 | 5.01e+04 | 6.86e+04 | 0.133 | T |
| CEC14_F3: Rotated Discus Function | 9.95e-01 | 2.52e+01 | 5.48e+02 | 4.49e+02 | 1.07e+03 | 4.77e+02 | 1.29e+03 | 3.64e+02 | 1.000 | T |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **5.98e-02** | 4.57e+00 | **3.48e+01** | 3.54e+01 | **2.41e+01** | 3.34e+01 | **1.54e+01** | 7.58e+00 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.02e+01 | 2.02e+01 | 2.04e+01 | 2.04e+01 | 2.03e+01 | 2.04e+01 | 8.54e-02 | 6.06e-02 | 0.145 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 6.21e-02 | 3.50e-01 | 1.81e+00 | 1.02e+00 | 1.82e+00 | 1.33e+00 | 1.26e+00 | 8.04e-01 | 1.000 | T |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **2.23e-02** | 4.91e-01 | **1.01e-01** | 7.73e-01 | **1.09e-01** | 8.44e-01 | **5.46e-02** | 2.15e-01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | **2.42e-03** | 3.12e+00 | **3.98e+00** | 9.01e+00 | **4.69e+00** | 1.26e+01 | **3.84e+00** | 9.26e+00 | <0.001 | W |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 2.98e+00 | 2.03e+00 | 8.47e+00 | 1.53e+01 | 1.05e+01 | 1.60e+01 | 6.70e+00 | 1.03e+01 | 0.457 | T |

*Tabla A63. CEC2014, D = 10, perfil 50 × 1000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 4.72e+01 | 3.63e+01 | 1.46e+02 | 1.93e+02 | 2.61e+02 | 2.70e+02 | 2.87e+02 | 2.35e+02 | 1.000 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 9.00e+01 | **2.27e+01** | 1.26e+03 | **3.45e+02** | 1.07e+03 | **4.54e+02** | 5.23e+02 | **4.19e+02** | 0.005 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 5.47e-01 | 7.17e-01 | 1.21e+00 | 1.24e+00 | 1.21e+00 | 1.23e+00 | 2.88e-01 | 2.18e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 7.41e-02 | 1.06e-01 | 1.83e-01 | 1.69e-01 | 1.83e-01 | 1.72e-01 | 4.94e-02 | 4.27e-02 | 1.000 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | 7.01e-02 | 2.41e-02 | 2.08e-01 | 1.72e-01 | 2.00e-01 | 2.01e-01 | 6.41e-02 | 1.44e-01 | 1.000 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | **5.99e-01** | 6.46e-01 | **9.43e-01** | 2.15e+00 | **1.31e+00** | 1.99e+00 | **6.15e-01** | 7.43e-01 | 0.006 | W |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.59e+00 | 1.32e+00 | 2.51e+00 | 2.07e+00 | 2.45e+00 | 2.12e+00 | 3.93e-01 | 4.96e-01 | 0.142 | T |
| CEC14_F17: Hybrid Function 1 | **2.48e+02** | 1.58e+03 | **1.22e+03** | 1.03e+04 | **1.43e+03** | 1.21e+04 | **9.85e+02** | 7.64e+03 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **2.70e+00** | 7.46e+03 | **2.35e+02** | 2.27e+04 | **3.11e+02** | 2.42e+04 | **3.63e+02** | 9.07e+03 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **1.36e+00** | 4.47e+00 | **4.37e+00** | 9.40e+00 | **5.31e+00** | 1.08e+01 | **3.42e+00** | 5.15e+00 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **1.07e+03** | 3.63e+04 | **1.44e+04** | 4.53e+05 | **1.75e+04** | 8.97e+05 | **1.53e+04** | 1.03e+06 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **3.38e+02** | 4.80e+03 | **4.96e+03** | 1.83e+04 | **6.11e+03** | 2.17e+04 | **5.40e+03** | 1.45e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **6.42e+00** | 6.68e+02 | **3.48e+02** | 5.04e+03 | **3.25e+02** | 6.91e+03 | **1.90e+02** | 4.70e+03 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | 1.56e-01 | 2.10e+01 | 2.38e+02 | 2.51e+01 | 1.50e+02 | 1.18e+02 | 1.09e+02 | 1.10e+02 | 0.762 | T |
| CEC14_F23: Composition Function 1 | 2.37e+02 | 2.00e+02 | 2.42e+02 | 2.37e+02 | 2.42e+02 | 2.23e+02 | 1.65e+00 | 2.09e+01 | 1.000 | T |
| CEC14_F24: Composition Function 2 | 1.08e+02 | 1.07e+02 | 1.17e+02 | 1.16e+02 | 1.18e+02 | 1.18e+02 | 6.75e+00 | 7.38e+00 | 1.000 | T |
| CEC14_F25: Composition Function 3 | 2.00e+02 | 2.00e+02 | 2.00e+02 | 2.01e+02 | 2.01e+02 | 2.01e+02 | 7.63e-01 | 2.47e-01 | 0.965 | T |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 6.18e-02 | 6.39e-02 | 1.000 | T |
| CEC14_F27: Composition Function 5 | **4.00e+02** | 2.65e+00 | **4.00e+02** | 4.01e+02 | **4.00e+02** | 3.85e+02 | **1.50e-01** | 7.36e+01 | <0.001 | W |
| CEC14_F28: Composition Function 6 | 3.69e+02 | 3.69e+02 | 3.80e+02 | 3.70e+02 | 4.05e+02 | 4.14e+02 | 4.76e+01 | 5.39e+01 | 1.000 | T |
| CEC14_F29: Composition Function 7 | **4.50e+06** | 4.50e+06 | **5.31e+06** | 5.31e+06 | **5.08e+06** | 5.41e+06 | **3.99e+05** | 6.69e+05 | 0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **2.31e-01** | 7.76e+03 | **4.71e+02** | 2.82e+04 | **9.09e+02** | 3.06e+04 | **1.07e+03** | 1.63e+04 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **2.61e+03** | 2.52e+03 | **6.73e+03** | 6.07e+04 | **1.22e+05** | 7.50e+04 | **5.14e+05** | 5.28e+04 | 0.005 | W |
| CEC14_F3: Rotated Discus Function | 4.64e-01 | 6.35e+01 | 1.89e+02 | 6.59e+02 | 5.63e+02 | 6.23e+02 | 8.99e+02 | 3.67e+02 | 0.237 | T |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **5.21e-02** | 8.78e-01 | **3.48e+01** | 3.53e+01 | **2.13e+01** | 3.12e+01 | **1.68e+01** | 1.07e+01 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.01e+01 | 3.95e+00 | 2.04e+01 | 2.04e+01 | 2.04e+01 | 1.99e+01 | 1.02e-01 | 3.00e+00 | 1.000 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 8.56e-02 | 3.52e-01 | 1.89e+00 | 8.67e-01 | 1.81e+00 | 1.17e+00 | 1.05e+00 | 7.13e-01 | 0.237 | T |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **1.72e-02** | 2.24e-01 | **9.10e-02** | 7.43e-01 | **1.01e-01** | 7.71e-01 | **5.20e-02** | 2.27e-01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | **9.95e-01** | 4.06e+00 | **4.97e+00** | 8.02e+00 | **4.81e+00** | 1.24e+01 | **2.25e+00** | 8.95e+00 | <0.001 | W |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 2.98e+00 | 3.07e+00 | 8.46e+00 | 1.00e+01 | 9.89e+00 | 1.25e+01 | 6.52e+00 | 8.59e+00 | 1.000 | T |

*Tabla A64. CEC2014, D = 10, perfil 100 × 500.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 6.52e+01 | 2.36e+01 | 1.87e+02 | 2.17e+02 | 2.53e+02 | 3.00e+02 | 2.14e+02 | 2.93e+02 | 1.000 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 2.40e+01 | 1.87e+01 | 4.27e+02 | 4.61e+02 | 7.02e+02 | 4.84e+02 | 5.54e+02 | 3.66e+02 | 1.000 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 5.84e-01 | 3.87e-01 | 1.21e+00 | 1.20e+00 | 1.19e+00 | 1.19e+00 | 2.48e-01 | 3.10e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 6.09e-02 | 5.86e-02 | 1.83e-01 | 1.75e-01 | 1.76e-01 | 1.71e-01 | 7.08e-02 | 5.52e-02 | 1.000 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | 1.11e-01 | 5.70e-02 | 1.78e-01 | 1.72e-01 | 1.95e-01 | 2.13e-01 | 5.96e-02 | 1.55e-01 | 1.000 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | **3.52e-01** | 6.96e-01 | **1.02e+00** | 2.32e+00 | **1.14e+00** | 2.07e+00 | **4.96e-01** | 6.76e-01 | <0.001 | W |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.64e+00 | 1.08e+00 | 2.24e+00 | 2.23e+00 | 2.35e+00 | 2.20e+00 | 4.22e-01 | 4.03e-01 | 1.000 | T |
| CEC14_F17: Hybrid Function 1 | **9.89e+01** | 3.39e+03 | **8.98e+02** | 1.29e+04 | **9.78e+02** | 1.35e+04 | **6.58e+02** | 7.07e+03 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **1.17e+00** | 1.43e+04 | **1.25e+02** | 2.59e+04 | **2.06e+02** | 2.87e+04 | **2.28e+02** | 1.05e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **1.90e+00** | 3.57e+00 | **5.89e+00** | 1.07e+01 | **7.17e+00** | 1.07e+01 | **5.42e+00** | 4.74e+00 | 0.015 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **8.48e+02** | 1.55e+05 | **9.75e+03** | 8.04e+05 | **2.34e+04** | 1.49e+06 | **3.19e+04** | 1.90e+06 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **3.94e+01** | 8.36e+03 | **2.48e+03** | 2.21e+04 | **3.86e+03** | 2.23e+04 | **3.80e+03** | 9.50e+03 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **4.13e+00** | 7.43e+02 | **2.46e+02** | 4.79e+03 | **2.60e+02** | 5.79e+03 | **1.99e+02** | 3.88e+03 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | 2.01e+01 | 2.19e+01 | 2.28e+02 | 2.39e+02 | 1.36e+02 | 1.40e+02 | 1.09e+02 | 1.11e+02 | 0.100 | T |
| CEC14_F23: Composition Function 1 | 2.37e+02 | 2.00e+02 | 2.42e+02 | 2.00e+02 | 2.42e+02 | 2.16e+02 | 1.37e+00 | 2.04e+01 | 0.084 | T |
| CEC14_F24: Composition Function 2 | 1.12e+02 | 1.06e+02 | 1.16e+02 | 1.14e+02 | 1.17e+02 | 1.15e+02 | 3.50e+00 | 7.24e+00 | 0.237 | T |
| CEC14_F25: Composition Function 3 | 1.84e+02 | 1.63e+02 | 2.00e+02 | 2.01e+02 | 2.00e+02 | 1.99e+02 | 4.11e+00 | 6.95e+00 | 1.000 | T |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 7.27e-02 | 6.28e-02 | 1.000 | T |
| CEC14_F27: Composition Function 5 | **4.00e+02** | 3.13e+02 | **4.00e+02** | 4.01e+02 | **4.01e+02** | 3.98e+02 | **2.76e+00** | 1.62e+01 | <0.001 | W |
| CEC14_F28: Composition Function 6 | 3.69e+02 | 3.57e+02 | 3.81e+02 | 3.79e+02 | 4.12e+02 | 4.14e+02 | 5.40e+01 | 5.58e+01 | 1.000 | T |
| CEC14_F29: Composition Function 7 | **4.50e+06** | 4.50e+06 | **5.31e+06** | 5.31e+06 | **5.16e+06** | 5.46e+06 | **5.15e+05** | 7.83e+05 | 0.005 | W |
| CEC14_F2: Rotated Bent Cigar Function | **6.05e-04** | 2.26e+03 | **5.12e+02** | 1.10e+04 | **9.74e+02** | 1.32e+04 | **1.09e+03** | 8.48e+03 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **2.33e+03** | 3.25e+03 | **6.24e+03** | 6.33e+04 | **1.16e+05** | 6.84e+04 | **5.15e+05** | 7.13e+04 | 0.008 | W |
| CEC14_F3: Rotated Discus Function | **2.55e-01** | 6.09e+01 | **2.33e+01** | 3.43e+02 | **1.06e+02** | 4.84e+02 | **2.00e+02** | 3.45e+02 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **3.06e-02** | 6.23e+00 | **3.48e+01** | 3.52e+01 | **2.61e+01** | 3.34e+01 | **1.46e+01** | 7.19e+00 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | **2.02e+01** | 2.02e+01 | **2.03e+01** | 2.04e+01 | **2.03e+01** | 2.04e+01 | **1.12e-01** | 9.49e-02 | 0.022 | W |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 1.33e-02 | **2.43e-01** | 2.21e+00 | **1.02e+00** | 2.26e+00 | **1.28e+00** | 1.14e+00 | **8.36e-01** | 0.008 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **2.71e-02** | 4.11e-01 | **8.62e-02** | 7.68e-01 | **1.03e-01** | 7.88e-01 | **9.57e-02** | 2.45e-01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | **0** | 2.04e+00 | **5.97e+00** | 1.16e+01 | **6.44e+00** | 1.25e+01 | **3.36e+00** | 7.96e+00 | 0.005 | W |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 3.98e+00 | 3.02e+00 | 9.95e+00 | 1.20e+01 | 1.17e+01 | 1.45e+01 | 7.07e+00 | 9.50e+00 | 1.000 | T |

*Tabla A65. CEC2014, D = 10, perfil 200 × 250.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 4.22e+01 | 2.51e+01 | 1.69e+02 | 2.55e+02 | 2.68e+02 | 3.17e+02 | 2.56e+02 | 2.70e+02 | 1.000 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 3.75e-01 | **6.99e+00** | 1.22e+03 | **3.36e+02** | 1.01e+03 | **4.20e+02** | 5.10e+02 | **4.00e+02** | 0.003 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | **4.68e-01** | 8.52e-01 | **1.12e+00** | 1.36e+00 | **1.13e+00** | 1.37e+00 | **2.93e-01** | 2.47e-01 | 0.030 | W |
| CEC14_F13: Shifted and Rotated HappyCat Function | 6.02e-02 | 6.29e-02 | 1.47e-01 | 1.65e-01 | 1.70e-01 | 1.60e-01 | 9.04e-02 | 5.36e-02 | 1.000 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | 8.79e-02 | 9.50e-02 | 2.13e-01 | 1.83e-01 | 2.22e-01 | 2.05e-01 | 1.04e-01 | 1.08e-01 | 1.000 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | **3.46e-01** | 7.18e-01 | **9.66e-01** | 1.88e+00 | **1.13e+00** | 1.83e+00 | **6.40e-01** | 6.54e-01 | 0.004 | W |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.19e+00 | 7.84e-01 | 2.29e+00 | 2.24e+00 | 2.32e+00 | 2.18e+00 | 4.94e-01 | 5.41e-01 | 1.000 | T |
| CEC14_F17: Hybrid Function 1 | **1.19e+02** | 3.40e+03 | **6.26e+02** | 1.23e+04 | **1.04e+03** | 1.31e+04 | **1.24e+03** | 7.79e+03 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **1.76e+00** | 9.21e+03 | **9.41e+01** | 2.67e+04 | **2.55e+02** | 2.73e+04 | **3.81e+02** | 9.58e+03 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **2.24e+00** | 3.61e+00 | **7.02e+00** | 1.09e+01 | **9.40e+00** | 1.16e+01 | **1.09e+01** | 5.56e+00 | 0.035 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **1.12e+02** | 3.58e+04 | **4.50e+03** | 5.27e+05 | **8.06e+03** | 1.33e+06 | **1.07e+04** | 1.64e+06 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **1.66e+01** | 7.51e+03 | **4.44e+03** | 2.07e+04 | **6.18e+03** | 2.43e+04 | **6.63e+03** | 1.56e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **1.27e+00** | 2.20e+03 | **3.03e+02** | 6.33e+03 | **2.88e+02** | 7.51e+03 | **1.95e+02** | 4.46e+03 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | 2.00e+01 | 2.11e+01 | 2.31e+02 | 6.77e+01 | 1.36e+02 | 1.27e+02 | 1.09e+02 | 1.08e+02 | 0.156 | T |
| CEC14_F23: Composition Function 1 | 2.37e+02 | **2.00e+02** | 2.42e+02 | **2.00e+02** | 2.42e+02 | **2.15e+02** | 9.86e-01 | **2.00e+01** | 0.019 | L |
| CEC14_F24: Composition Function 2 | 1.07e+02 | 1.07e+02 | 1.19e+02 | 1.15e+02 | 1.20e+02 | 1.16e+02 | 6.02e+00 | 6.38e+00 | 0.152 | T |
| CEC14_F25: Composition Function 3 | 1.96e+02 | 2.00e+02 | 2.00e+02 | 2.01e+02 | 2.01e+02 | 2.01e+02 | 1.43e+00 | 2.34e-01 | 0.445 | T |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.02e-01 | 7.20e-02 | 1.000 | T |
| CEC14_F27: Composition Function 5 | **3.90e+00** | 5.20e+00 | **4.00e+02** | 4.01e+02 | **3.86e+02** | 3.88e+02 | **7.26e+01** | 7.23e+01 | <0.001 | W |
| CEC14_F28: Composition Function 6 | 3.69e+02 | 3.57e+02 | 3.81e+02 | 3.71e+02 | 4.25e+02 | 4.16e+02 | 5.51e+01 | 5.55e+01 | 0.445 | T |
| CEC14_F29: Composition Function 7 | **4.50e+06** | 4.50e+06 | **5.31e+06** | 5.31e+06 | **5.14e+06** | 5.35e+06 | **3.95e+05** | 7.03e+05 | 0.020 | W |
| CEC14_F2: Rotated Bent Cigar Function | **8.79e-01** | 2.48e+03 | **4.78e+02** | 1.12e+04 | **6.79e+02** | 1.16e+04 | **6.93e+02** | 7.46e+03 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **2.52e+03** | 3.85e+03 | **8.00e+03** | 4.38e+04 | **1.87e+04** | 5.69e+04 | **2.00e+04** | 5.76e+04 | 0.013 | W |
| CEC14_F3: Rotated Discus Function | **4.03e-02** | 2.41e+01 | **1.96e+01** | 7.22e+02 | **1.14e+02** | 9.47e+02 | **2.11e+02** | 1.23e+03 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **2.89e-01** | 6.90e-01 | **3.48e+01** | 3.53e+01 | **2.60e+01** | 3.20e+01 | **1.48e+01** | 1.06e+01 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.02e+01 | 5.67e+00 | 2.03e+01 | 2.04e+01 | 2.03e+01 | 1.99e+01 | 1.10e-01 | 2.68e+00 | 0.156 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 2.11e-01 | **2.59e-01** | 2.14e+00 | **1.02e+00** | 2.42e+00 | **1.39e+00** | 1.39e+00 | **9.58e-01** | 0.026 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **9.86e-03** | 3.05e-01 | **9.60e-02** | 8.03e-01 | **1.05e-01** | 8.86e-01 | **7.12e-02** | 3.10e-01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 9.95e-01 | 2.02e+00 | 7.96e+00 | 9.09e+00 | 7.48e+00 | 1.28e+01 | 3.80e+00 | 8.95e+00 | 0.156 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | **9.95e-01** | 3.14e+00 | **8.95e+00** | 1.23e+01 | **9.09e+00** | 1.48e+01 | **3.35e+00** | 7.94e+00 | 0.031 | W |

*Tabla A66. CEC2014, D = 10, perfil 250 × 200.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 1.85e+01 | 1.25e+01 | 1.87e+02 | 1.98e+02 | 2.09e+02 | 2.67e+02 | 1.40e+02 | 2.69e+02 | 1.000 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 9.25e+01 | 7.09e+00 | 4.76e+02 | 4.13e+02 | 6.96e+02 | 5.01e+02 | 5.00e+02 | 4.21e+02 | 0.778 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | **3.32e-01** | 7.37e-01 | **1.11e+00** | 1.29e+00 | **1.06e+00** | 1.34e+00 | **3.47e-01** | 2.23e-01 | 0.003 | W |
| CEC14_F13: Shifted and Rotated HappyCat Function | 6.64e-02 | 7.40e-02 | 1.56e-01 | 1.67e-01 | 1.73e-01 | 1.69e-01 | 8.71e-02 | 5.73e-02 | 1.000 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | 1.05e-01 | **6.23e-02** | 2.63e-01 | **1.87e-01** | 3.03e-01 | **1.82e-01** | 1.30e-01 | **6.87e-02** | 0.002 | L |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | **5.05e-01** | 6.01e-01 | **1.00e+00** | 1.87e+00 | **1.12e+00** | 1.79e+00 | **4.49e-01** | 7.39e-01 | 0.011 | W |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.03e+00 | 1.23e+00 | 2.53e+00 | 2.22e+00 | 2.44e+00 | 2.25e+00 | 4.98e-01 | 5.28e-01 | 0.294 | T |
| CEC14_F17: Hybrid Function 1 | **1.93e+02** | 1.98e+03 | **8.71e+02** | 1.05e+04 | **1.19e+03** | 1.07e+04 | **1.23e+03** | 4.96e+03 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **1.26e+00** | 4.62e+03 | **1.59e+02** | 1.95e+04 | **2.94e+02** | 2.15e+04 | **3.35e+02** | 1.04e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | 1.41e+00 | 5.39e+00 | 7.84e+00 | 1.08e+01 | 1.04e+01 | 1.39e+01 | 1.14e+01 | 9.73e+00 | 0.114 | T |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **1.83e+02** | 8.53e+04 | **3.77e+03** | 6.76e+05 | **8.09e+03** | 1.38e+06 | **1.19e+04** | 1.77e+06 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **4.80e+01** | 6.43e+03 | **3.16e+03** | 2.08e+04 | **4.81e+03** | 2.66e+04 | **5.40e+03** | 1.75e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **1.03e+01** | 6.22e+02 | **1.96e+02** | 3.92e+03 | **2.15e+02** | 4.72e+03 | **1.68e+02** | 3.15e+03 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | 2.03e+01 | 2.11e+01 | 2.25e+01 | 2.49e+01 | 1.15e+02 | 1.17e+02 | 1.09e+02 | 1.10e+02 | 0.062 | T |
| CEC14_F23: Composition Function 1 | 2.37e+02 | **6.22e-01** | 2.42e+02 | **2.00e+02** | 2.41e+02 | **2.04e+02** | 2.20e+00 | **4.28e+01** | 0.006 | L |
| CEC14_F24: Composition Function 2 | 1.13e+02 | 1.06e+02 | 1.18e+02 | 1.15e+02 | 1.20e+02 | 1.17e+02 | 5.97e+00 | 9.09e+00 | 0.146 | T |
| CEC14_F25: Composition Function 3 | 1.57e+02 | 1.48e+02 | 2.00e+02 | 2.01e+02 | 1.99e+02 | 1.99e+02 | 8.15e+00 | 9.66e+00 | 1.000 | T |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 7.81e-02 | 5.97e-02 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 5.88e+00 | 4.62e+00 | 4.00e+02 | 4.01e+02 | 3.81e+02 | 3.71e+02 | 7.30e+01 | 7.64e+01 | 0.543 | T |
| CEC14_F28: Composition Function 6 | 3.69e+02 | 3.57e+02 | 3.81e+02 | 3.70e+02 | 4.15e+02 | 4.05e+02 | 5.36e+01 | 5.16e+01 | 0.215 | T |
| CEC14_F29: Composition Function 7 | **4.50e+06** | 4.50e+06 | **5.31e+06** | 5.31e+06 | **5.32e+06** | 5.43e+06 | **4.54e+05** | 4.91e+05 | 0.016 | W |
| CEC14_F2: Rotated Bent Cigar Function | **5.85e-01** | 1.10e+03 | **6.28e+02** | 6.19e+03 | **9.40e+02** | 7.72e+03 | **1.03e+03** | 7.81e+03 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **2.61e+03** | 3.36e+03 | **7.64e+03** | 6.33e+04 | **6.83e+05** | 9.99e+04 | **2.67e+06** | 1.27e+05 | 0.026 | W |
| CEC14_F3: Rotated Discus Function | **1.17e-01** | 2.31e+01 | **2.87e+01** | 6.77e+02 | **2.05e+02** | 6.95e+02 | **4.92e+02** | 5.03e+02 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **9.57e-02** | 8.31e-01 | **3.48e+01** | 3.50e+01 | **2.58e+01** | 3.14e+01 | **1.51e+01** | 9.91e+00 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.02e+01 | 2.03e+01 | 2.03e+01 | 2.04e+01 | 2.03e+01 | 2.04e+01 | 9.69e-02 | 7.17e-02 | 0.103 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 1.48e-01 | 2.80e-01 | 2.30e+00 | 1.22e+00 | 2.46e+00 | 1.51e+00 | 1.32e+00 | 9.68e-01 | 0.058 | T |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **7.40e-03** | 6.34e-02 | **9.23e-02** | 7.58e-01 | **9.83e-02** | 7.23e-01 | **4.40e-02** | 3.34e-01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 1.99e+00 | 1.99e+00 | 5.97e+00 | 8.72e+00 | 8.05e+00 | 1.20e+01 | 5.41e+00 | 8.94e+00 | 0.693 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 3.98e+00 | 3.03e+00 | 1.19e+01 | 1.20e+01 | 1.29e+01 | 1.48e+01 | 5.71e+00 | 9.29e+00 | 1.000 | T |

*Tabla A67. CEC2014, D = 10, perfil 500 × 100.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 5.91e+01 | 1.47e+02 | 1.58e+02 | 2.75e+02 | 2.64e+02 | 3.51e+02 | 2.27e+02 | 2.17e+02 | 0.207 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 1.86e+01 | 1.87e+01 | 3.78e+02 | 3.41e+02 | 4.87e+02 | 4.35e+02 | 3.86e+02 | 3.92e+02 | 1.000 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 4.89e-02 | 1.70e-01 | 1.14e+00 | 1.36e+00 | 1.05e+00 | 1.27e+00 | 4.13e-01 | 3.52e-01 | 0.151 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 4.29e-02 | 6.84e-02 | 2.29e-01 | 1.61e-01 | 2.24e-01 | 1.68e-01 | 1.04e-01 | 7.74e-02 | 0.258 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | 1.14e-01 | 7.87e-02 | 2.89e-01 | 2.30e-01 | 2.82e-01 | 2.48e-01 | 8.99e-02 | 1.44e-01 | 0.406 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | **6.34e-01** | 8.09e-01 | **1.26e+00** | 1.97e+00 | **1.39e+00** | 2.06e+00 | **6.83e-01** | 8.23e-01 | 0.006 | W |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.75e+00 | 3.93e-01 | 2.60e+00 | 2.16e+00 | 2.55e+00 | 2.12e+00 | 4.26e-01 | 6.31e-01 | 0.057 | T |
| CEC14_F17: Hybrid Function 1 | **8.63e+01** | 2.02e+03 | **7.86e+02** | 1.50e+04 | **1.37e+03** | 1.36e+04 | **1.83e+03** | 7.60e+03 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **1.12e+00** | 8.76e+03 | **1.41e+02** | 2.53e+04 | **2.46e+02** | 2.76e+04 | **2.98e+02** | 1.47e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | 3.07e+00 | 2.06e+00 | 8.94e+00 | 9.26e+00 | 1.16e+01 | 9.67e+00 | 9.52e+00 | 4.83e+00 | 1.000 | T |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **3.32e+01** | 4.47e+04 | **3.31e+03** | 7.07e+05 | **3.95e+03** | 1.38e+06 | **3.29e+03** | 1.87e+06 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **6.66e+01** | 6.65e+03 | **2.73e+03** | 2.62e+04 | **5.83e+03** | 2.81e+04 | **6.48e+03** | 1.38e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **1.99e+00** | 5.18e+02 | **1.87e+02** | 4.40e+03 | **2.25e+02** | 5.78e+03 | **1.86e+02** | 4.18e+03 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | 2.01e+01 | 2.09e+01 | 2.38e+02 | 2.41e+01 | 1.38e+02 | 1.10e+02 | 1.10e+02 | 1.08e+02 | 1.000 | T |
| CEC14_F23: Composition Function 1 | 2.37e+02 | **2.00e+02** | 2.42e+02 | **2.00e+02** | 2.42e+02 | **2.06e+02** | 9.86e-01 | **1.46e+01** | <0.001 | L |
| CEC14_F24: Composition Function 2 | 1.10e+02 | **1.06e+02** | 1.25e+02 | **1.15e+02** | 1.27e+02 | **1.17e+02** | 9.63e+00 | **7.40e+00** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 1.61e+02 | 1.73e+02 | 2.00e+02 | 2.01e+02 | 2.00e+02 | 2.00e+02 | 7.76e+00 | 5.06e+00 | 1.000 | T |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.07e-01 | 5.62e-02 | 0.219 | T |
| CEC14_F27: Composition Function 5 | 2.33e+00 | 3.23e+00 | 4.00e+02 | 3.56e+02 | 3.57e+02 | 3.39e+02 | 1.24e+02 | 9.91e+01 | 1.000 | T |
| CEC14_F28: Composition Function 6 | 3.69e+02 | 3.57e+02 | 3.84e+02 | 4.17e+02 | 4.15e+02 | 4.29e+02 | 5.37e+01 | 6.12e+01 | 1.000 | T |
| CEC14_F29: Composition Function 7 | 4.50e+06 | 4.50e+06 | 5.31e+06 | 5.31e+06 | 5.67e+06 | 5.76e+06 | 1.00e+06 | 1.11e+06 | 0.891 | T |
| CEC14_F2: Rotated Bent Cigar Function | **1.14e+01** | 8.42e+02 | **4.40e+02** | 4.92e+03 | **9.16e+02** | 6.25e+03 | **1.16e+03** | 5.29e+03 | <0.001 | W |
| CEC14_F30: Composition Function 8 | 2.62e+03 | 5.56e+03 | 2.13e+04 | 2.99e+04 | 5.57e+05 | 2.13e+05 | 1.94e+06 | 7.98e+05 | 0.699 | T |
| CEC14_F3: Rotated Discus Function | **3.22e-01** | 2.44e+01 | **5.33e+01** | 7.69e+02 | **3.52e+02** | 9.81e+02 | **6.45e+02** | 1.01e+03 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **2.38e-03** | 2.64e-01 | **3.48e+01** | 3.52e+01 | **2.00e+01** | 2.85e+01 | **1.72e+01** | 1.37e+01 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.02e+01 | 2.02e+01 | 2.04e+01 | 2.04e+01 | 2.04e+01 | 2.04e+01 | 9.60e-02 | 7.82e-02 | 0.789 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 1.40e+00 | **2.00e-01** | 3.61e+00 | **1.65e+00** | 3.71e+00 | **1.71e+00** | 1.29e+00 | **1.12e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **1.23e-02** | 8.30e-02 | **8.24e-02** | 7.30e-01 | **9.51e-02** | 8.66e-01 | **6.07e-02** | 4.66e-01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 3.98e+00 | 2.35e+00 | 1.19e+01 | 8.96e+00 | 1.20e+01 | 1.00e+01 | 4.79e+00 | 6.12e+00 | 0.772 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 5.97e+00 | 3.98e+00 | 1.59e+01 | 1.85e+01 | 1.72e+01 | 2.04e+01 | 9.14e+00 | 1.08e+01 | 1.000 | T |

*Tabla A68. CEC2014, D = 10, perfil 1000 × 50.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 1.01e+01 | 3.04e+01 | 2.66e+02 | 2.70e+02 | 2.80e+02 | 3.17e+02 | 1.94e+02 | 2.27e+02 | 1.000 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 3.84e+01 | 3.68e+01 | 4.88e+02 | 3.15e+02 | 5.56e+02 | 4.80e+02 | 3.23e+02 | 4.09e+02 | 1.000 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 1.52e-01 | 7.60e-02 | 1.06e+00 | 1.24e+00 | 1.02e+00 | 1.18e+00 | 3.10e-01 | 3.63e-01 | 0.747 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 1.46e-01 | **8.78e-02** | 2.70e-01 | **1.59e-01** | 2.73e-01 | **1.80e-01** | 8.44e-02 | **7.17e-02** | <0.001 | L |
| CEC14_F14: Shifted and Rotated HGBat Function | 1.46e-01 | **4.57e-02** | 3.93e-01 | **1.77e-01** | 4.42e-01 | **2.38e-01** | 2.20e-01 | **1.71e-01** | <0.001 | L |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | **5.49e-01** | 8.52e-01 | **1.41e+00** | 2.52e+00 | **1.66e+00** | 2.45e+00 | **8.68e-01** | 8.03e-01 | 0.006 | W |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.82e+00 | **1.42e+00** | 3.00e+00 | **2.34e+00** | 2.87e+00 | **2.37e+00** | 4.86e-01 | **5.41e-01** | 0.014 | L |
| CEC14_F17: Hybrid Function 1 | **1.24e+02** | 3.89e+03 | **1.09e+03** | 1.46e+04 | **1.49e+03** | 1.45e+04 | **1.24e+03** | 6.34e+03 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **6.78e+00** | 7.60e+03 | **3.40e+02** | 2.10e+04 | **7.35e+02** | 2.25e+04 | **8.74e+02** | 8.58e+03 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | 3.27e+00 | 3.96e+00 | 9.30e+00 | 9.64e+00 | 1.16e+01 | 1.05e+01 | 7.02e+00 | 4.67e+00 | 1.000 | T |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **2.70e+01** | 1.59e+05 | **5.64e+03** | 1.52e+06 | **8.20e+03** | 1.96e+06 | **8.15e+03** | 1.57e+06 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **1.63e+01** | 8.09e+03 | **1.87e+03** | 1.80e+04 | **5.47e+03** | 2.28e+04 | **7.07e+03** | 1.21e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **9.53e+00** | 5.05e+02 | **2.18e+02** | 6.37e+03 | **2.42e+02** | 6.20e+03 | **1.81e+02** | 3.57e+03 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **1.99e+01** | 2.14e+01 | **2.37e+02** | 2.39e+02 | **1.53e+02** | 1.86e+02 | **1.10e+02** | 1.46e+02 | 0.012 | W |
| CEC14_F23: Composition Function 1 | 2.37e+02 | **2.00e+02** | 2.42e+02 | **2.00e+02** | 2.42e+02 | **2.07e+02** | 1.87e+00 | **1.52e+01** | <0.001 | L |
| CEC14_F24: Composition Function 2 | 1.06e+02 | **1.00e+02** | 1.28e+02 | **1.15e+02** | 1.29e+02 | **1.17e+02** | 1.26e+01 | **8.76e+00** | 0.001 | L |
| CEC14_F25: Composition Function 3 | 1.48e+02 | 1.45e+02 | 2.01e+02 | 2.01e+02 | 1.99e+02 | 1.98e+02 | 1.23e+01 | 1.12e+01 | 0.747 | T |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.19e-01 | 6.34e-02 | 0.747 | T |
| CEC14_F27: Composition Function 5 | 5.50e+00 | 4.69e+00 | 4.00e+02 | 3.96e+02 | 3.89e+02 | 3.66e+02 | 8.16e+01 | 7.91e+01 | 1.000 | T |
| CEC14_F28: Composition Function 6 | 3.78e+02 | 2.68e+02 | 4.09e+02 | 4.60e+02 | 4.61e+02 | 4.39e+02 | 9.49e+01 | 6.93e+01 | 1.000 | T |
| CEC14_F29: Composition Function 7 | **4.50e+06** | 4.50e+06 | **5.31e+06** | 5.80e+06 | **5.32e+06** | 5.96e+06 | **7.40e+05** | 1.02e+06 | 0.005 | W |
| CEC14_F2: Rotated Bent Cigar Function | **2.64e+00** | 7.97e+02 | **6.12e+02** | 3.78e+03 | **1.54e+03** | 1.68e+04 | **1.99e+03** | 4.22e+04 | <0.001 | W |
| CEC14_F30: Composition Function 8 | 2.63e+03 | 4.76e+03 | 9.05e+03 | 2.88e+04 | 1.43e+05 | 1.65e+05 | 5.19e+05 | 5.18e+05 | 1.000 | T |
| CEC14_F3: Rotated Discus Function | **2.89e-01** | 2.95e+02 | **4.05e+02** | 1.07e+03 | **1.54e+03** | 1.54e+03 | **2.86e+03** | 1.32e+03 | 0.038 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **2.24e-02** | 4.80e+00 | **3.48e+01** | 3.51e+01 | **2.38e+01** | 3.27e+01 | **1.59e+01** | 7.86e+00 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | **2.02e+01** | 2.02e+01 | **2.03e+01** | 2.04e+01 | **2.03e+01** | 2.04e+01 | **8.81e-02** | 9.62e-02 | 0.002 | W |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 9.43e-01 | **2.41e-01** | 4.61e+00 | **1.48e+00** | 4.43e+00 | **1.86e+00** | 1.65e+00 | **1.35e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **1.72e-02** | 1.54e-01 | **1.01e-01** | 7.79e-01 | **1.16e-01** | 1.01e+00 | **7.47e-02** | 7.23e-01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 3.98e+00 | 3.02e+00 | 1.19e+01 | 8.99e+00 | 1.29e+01 | 1.10e+01 | 6.00e+00 | 5.87e+00 | 1.000 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 2.98e+00 | 3.08e+00 | 1.84e+01 | 1.29e+01 | 1.79e+01 | 1.53e+01 | 9.54e+00 | 8.46e+00 | 1.000 | T |

*Tabla A69. CEC2014, D = 10, perfil 2000 × 25.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 3.72e+01 | 1.23e+01 | 4.40e+02 | 2.56e+02 | 4.52e+02 | 2.72e+02 | 2.43e+02 | 2.06e+02 | 0.085 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 2.68e+01 | **1.04e+01** | 7.56e+02 | **2.84e+02** | 7.70e+02 | **4.07e+02** | 3.12e+02 | **3.15e+02** | 0.003 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | **1.24e-01** | 6.00e-02 | **1.10e+00** | 1.39e+00 | **9.47e-01** | 1.30e+00 | **4.74e-01** | 3.32e-01 | 0.032 | W |
| CEC14_F13: Shifted and Rotated HappyCat Function | 9.54e-02 | **7.36e-02** | 3.24e-01 | **1.71e-01** | 3.60e-01 | **1.75e-01** | 1.58e-01 | **5.57e-02** | <0.001 | L |
| CEC14_F14: Shifted and Rotated HGBat Function | 1.25e-01 | **8.16e-02** | 4.07e-01 | **2.15e-01** | 5.05e-01 | **2.98e-01** | 2.84e-01 | **2.02e-01** | 0.006 | L |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 6.67e-01 | 7.64e-01 | 2.73e+00 | 2.08e+00 | 6.10e+00 | 2.16e+00 | 7.53e+00 | 8.58e-01 | 0.401 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.76e+00 | 1.54e+00 | 3.10e+00 | 2.66e+00 | 2.96e+00 | 2.66e+00 | 5.01e-01 | 3.78e-01 | 0.195 | T |
| CEC14_F17: Hybrid Function 1 | **4.51e+02** | 3.91e+03 | **1.32e+03** | 1.12e+04 | **2.58e+03** | 1.35e+04 | **5.46e+03** | 7.07e+03 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **1.64e+01** | 1.09e+04 | **1.55e+03** | 2.70e+04 | **5.23e+03** | 2.78e+04 | **1.29e+04** | 1.11e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | 2.19e+00 | 3.38e+00 | 7.95e+00 | 9.28e+00 | 1.80e+01 | 1.08e+01 | 2.83e+01 | 6.21e+00 | 1.000 | T |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **1.67e+03** | 2.29e+05 | **5.18e+04** | 3.29e+06 | **5.42e+04** | 4.07e+06 | **4.61e+04** | 3.43e+06 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **4.99e+01** | 3.24e+03 | **6.00e+03** | 1.79e+04 | **9.22e+03** | 2.16e+04 | **9.74e+03** | 1.15e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **4.25e+01** | 9.02e+02 | **2.01e+02** | 5.73e+03 | **7.25e+02** | 6.66e+03 | **2.54e+03** | 4.08e+03 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | 2.03e+01 | 2.07e+01 | 2.38e+02 | 2.38e+02 | 2.34e+02 | 1.49e+02 | 2.01e+02 | 1.21e+02 | 1.000 | T |
| CEC14_F23: Composition Function 1 | 0 | **2.00e+02** | 2.42e+02 | **2.00e+02** | 2.30e+02 | **2.07e+02** | 4.48e+01 | **1.52e+01** | <0.001 | L |
| CEC14_F24: Composition Function 2 | 1.23e+02 | **1.06e+02** | 1.37e+02 | **1.21e+02** | 1.46e+02 | **1.21e+02** | 2.32e+01 | **8.27e+00** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 1.70e+02 | 1.84e+02 | 2.01e+02 | 2.01e+02 | 2.02e+02 | 2.00e+02 | 6.85e+00 | 3.23e+00 | 0.123 | T |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.07e+02 | 1.10e+02 | 2.53e+01 | 3.04e+01 | 0.672 | T |
| CEC14_F27: Composition Function 5 | 8.28e+00 | **3.06e+02** | 4.03e+02 | **4.01e+02** | 4.16e+02 | **3.78e+02** | 8.86e+01 | **4.14e+01** | 0.049 | L |
| CEC14_F28: Composition Function 6 | 3.70e+02 | 3.05e+02 | 4.52e+02 | 4.64e+02 | 4.83e+02 | 4.64e+02 | 9.98e+01 | 1.25e+02 | 1.000 | T |
| CEC14_F29: Composition Function 7 | 4.50e+06 | 4.50e+06 | 5.80e+06 | 5.94e+06 | 6.80e+06 | 6.12e+06 | 2.50e+06 | 1.13e+06 | 1.000 | T |
| CEC14_F2: Rotated Bent Cigar Function | 5.08e+00 | 3.29e+02 | 1.20e+03 | 6.27e+03 | 2.95e+03 | 6.04e+07 | 3.35e+03 | 1.84e+08 | 0.053 | T |
| CEC14_F30: Composition Function 8 | 3.41e+03 | 5.62e+03 | 4.91e+04 | 1.06e+05 | 3.99e+05 | 1.12e+06 | 1.07e+06 | 3.89e+06 | 0.195 | T |
| CEC14_F3: Rotated Discus Function | 3.88e-05 | 1.31e+02 | 3.96e+03 | 1.96e+03 | 4.34e+03 | 3.20e+03 | 4.08e+03 | 3.59e+03 | 1.000 | T |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **2.60e-03** | 7.32e-01 | **4.81e+00** | 3.51e+01 | **1.69e+01** | 2.88e+01 | **1.71e+01** | 1.53e+01 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.01e+01 | 3.94e+00 | 2.03e+01 | 2.04e+01 | 2.03e+01 | 1.99e+01 | 1.06e-01 | 3.01e+00 | 0.316 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 2.82e+00 | **2.45e-01** | 6.17e+00 | **2.35e+00** | 6.25e+00 | **2.58e+00** | 1.87e+00 | **1.35e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **2.46e-02** | 1.41e-01 | **1.59e-01** | 1.13e+00 | **2.44e+00** | 2.01e+00 | **8.24e+00** | 2.32e+00 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 4.97e+00 | 3.99e+00 | 2.24e+01 | 1.54e+01 | 2.34e+01 | 1.59e+01 | 1.29e+01 | 9.37e+00 | 0.281 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 6.96e+00 | 6.43e+00 | 1.99e+01 | 1.69e+01 | 2.25e+01 | 1.74e+01 | 1.07e+01 | 8.31e+00 | 0.430 | T |

*Tabla A70. CEC2014, D = 10, perfil 5000 × 10.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 1.80e+03 | 2.07e+03 | 3.64e+03 | 3.84e+03 | 3.40e+03 | 3.71e+03 | 7.24e+02 | 6.06e+02 | 1.000 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 1.12e+03 | 1.75e+03 | 3.78e+03 | 3.58e+03 | 3.43e+03 | 3.57e+03 | 9.14e+02 | 6.91e+02 | 1.000 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 1.42e+00 | 1.59e+00 | 2.23e+00 | 2.17e+00 | 2.17e+00 | 2.20e+00 | 4.07e-01 | 2.98e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 2.59e-01 | **1.61e-01** | 3.67e-01 | **3.01e-01** | 4.04e-01 | **3.07e-01** | 1.09e-01 | **7.45e-02** | 0.002 | L |
| CEC14_F14: Shifted and Rotated HGBat Function | 2.48e-01 | 1.92e-01 | 3.66e-01 | 4.20e-01 | 3.84e-01 | 4.61e-01 | 1.16e-01 | 1.71e-01 | 0.509 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 7.65e+00 | **7.91e+00** | 1.10e+01 | **9.44e+00** | 1.10e+01 | **9.73e+00** | 1.78e+00 | **1.12e+00** | 0.030 | L |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 6.07e+00 | 6.06e+00 | 7.17e+00 | 7.15e+00 | 7.16e+00 | 7.12e+00 | 4.20e-01 | 4.77e-01 | 1.000 | T |
| CEC14_F17: Hybrid Function 1 | 2.60e+04 | 2.72e+04 | 1.52e+05 | 1.31e+05 | 1.84e+05 | 1.58e+05 | 1.24e+05 | 1.15e+05 | 1.000 | T |
| CEC14_F18: Hybrid Function 2 | **1.98e+04** | 7.12e+04 | **4.94e+04** | 1.99e+05 | **5.04e+04** | 2.09e+05 | **1.35e+04** | 8.97e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **1.20e+01** | 2.12e+01 | **1.70e+01** | 9.27e+01 | **1.90e+01** | 5.56e+03 | **7.29e+00** | 2.88e+04 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **6.57e+05** | 1.50e+06 | **1.81e+06** | 7.61e+06 | **2.03e+06** | 8.45e+06 | **1.10e+06** | 4.29e+06 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **1.40e+04** | 3.19e+04 | **5.26e+04** | 8.60e+04 | **5.69e+04** | 9.21e+04 | **2.82e+04** | 4.21e+04 | 0.010 | W |
| CEC14_F21: Hybrid Function 5 | **2.84e+04** | 1.10e+05 | **2.44e+05** | 7.96e+05 | **3.21e+05** | 1.17e+06 | **3.07e+05** | 1.01e+06 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **1.00e+02** | 1.19e+03 | **8.18e+02** | 2.83e+03 | **8.44e+02** | 2.88e+03 | **4.62e+02** | 1.15e+03 | <0.001 | W |
| CEC14_F23: Composition Function 1 | 1.95e+02 | 1.99e+02 | 2.23e+02 | 2.23e+02 | 2.19e+02 | 2.18e+02 | 8.54e+00 | 8.05e+00 | 1.000 | T |
| CEC14_F24: Composition Function 2 | 2.15e+02 | **2.13e+02** | 2.23e+02 | **2.17e+02** | 2.22e+02 | **2.17e+02** | 3.48e+00 | **2.02e+00** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.04e+02 | 2.03e+02 | 2.06e+02 | 2.05e+02 | 2.06e+02 | 2.05e+02 | 1.13e+00 | 1.05e+00 | 0.278 | T |
| CEC14_F26: Composition Function 4 | 1.00e+02 | **1.00e+02** | 1.00e+02 | **1.00e+02** | 1.00e+02 | **1.00e+02** | 1.05e-01 | **7.20e-02** | 0.036 | L |
| CEC14_F27: Composition Function 5 | **4.01e+02** | 4.02e+02 | **4.03e+02** | 4.08e+02 | **4.04e+02** | 4.11e+02 | **3.09e+00** | 8.30e+00 | <0.001 | W |
| CEC14_F28: Composition Function 6 | 6.52e+02 | 6.60e+02 | 7.65e+02 | 8.72e+02 | 8.33e+02 | 1.02e+03 | 1.52e+02 | 4.37e+02 | 0.737 | T |
| CEC14_F29: Composition Function 7 | 5.40e+03 | 1.48e+04 | 2.82e+04 | 2.57e+04 | 3.44e+04 | 7.07e+04 | 3.01e+04 | 1.77e+05 | 1.000 | T |
| CEC14_F2: Rotated Bent Cigar Function | **6.87e+06** | 1.46e+07 | **3.30e+07** | 5.19e+07 | **3.58e+07** | 7.91e+07 | **1.89e+07** | 5.97e+07 | 0.007 | W |
| CEC14_F30: Composition Function 8 | **2.04e+05** | 2.80e+05 | **2.59e+06** | 1.30e+07 | **1.09e+07** | 2.37e+07 | **2.35e+07** | 2.76e+07 | 0.048 | W |
| CEC14_F3: Rotated Discus Function | 3.42e+03 | 2.41e+03 | 7.42e+03 | 7.71e+03 | 8.26e+03 | 8.29e+03 | 3.92e+03 | 3.72e+03 | 1.000 | T |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | 3.36e+01 | 3.35e+01 | 8.78e+01 | 8.27e+01 | 9.03e+01 | 8.64e+01 | 3.16e+01 | 4.01e+01 | 1.000 | T |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.06e+01 | 2.06e+01 | 2.08e+01 | 2.08e+01 | 2.08e+01 | 2.08e+01 | 8.26e-02 | 8.10e-02 | 1.000 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 2.83e+00 | 4.84e+00 | 6.67e+00 | 7.14e+00 | 6.87e+00 | 7.51e+00 | 1.64e+00 | 1.74e+00 | 1.000 | T |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **1.11e+00** | 1.31e+00 | **1.44e+00** | 2.45e+00 | **1.48e+00** | 2.63e+00 | **2.50e-01** | 1.00e+00 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | **2.34e+01** | 4.10e+01 | **6.10e+01** | 8.68e+01 | **6.19e+01** | 8.54e+01 | **2.23e+01** | 2.54e+01 | 0.011 | W |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | **2.78e+01** | 3.43e+01 | **5.03e+01** | 9.17e+01 | **5.87e+01** | 8.42e+01 | **2.60e+01** | 2.74e+01 | 0.013 | W |

*Tabla A71. CEC2014, D = 20, perfil 10 × 5000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 2.15e+02 | 6.83e+02 | 2.46e+03 | 1.81e+03 | 2.24e+03 | 2.30e+03 | 1.10e+03 | 1.28e+03 | 1.000 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 4.11e+02 | 6.79e+02 | 3.41e+03 | 2.26e+03 | 3.11e+03 | 2.56e+03 | 1.08e+03 | 1.20e+03 | 0.543 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 1.76e+00 | 1.54e+00 | 2.35e+00 | 2.18e+00 | 2.31e+00 | 2.15e+00 | 3.04e-01 | 3.34e-01 | 0.543 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 2.30e-01 | **1.74e-01** | 3.37e-01 | **2.74e-01** | 3.54e-01 | **2.90e-01** | 8.41e-02 | **7.12e-02** | 0.029 | L |
| CEC14_F14: Shifted and Rotated HGBat Function | 1.97e-01 | 2.14e-01 | 3.26e-01 | 3.66e-01 | 3.45e-01 | 4.64e-01 | 9.89e-02 | 1.82e-01 | 0.292 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | **2.69e+00** | 5.46e+00 | **6.19e+00** | 8.41e+00 | **6.33e+00** | 8.25e+00 | **2.79e+00** | 1.46e+00 | 0.049 | W |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 6.24e+00 | **5.60e+00** | 7.26e+00 | **6.72e+00** | 7.20e+00 | **6.76e+00** | 4.29e-01 | **5.52e-01** | 0.029 | L |
| CEC14_F17: Hybrid Function 1 | **1.74e+04** | 2.49e+04 | **6.36e+04** | 1.08e+05 | **7.50e+04** | 1.22e+05 | **4.38e+04** | 6.58e+04 | 0.049 | W |
| CEC14_F18: Hybrid Function 2 | **3.05e+04** | 4.52e+04 | **4.88e+04** | 8.17e+04 | **5.09e+04** | 8.50e+04 | **1.25e+04** | 2.54e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **6.71e+00** | 2.18e+01 | **1.20e+01** | 3.39e+01 | **1.25e+01** | 6.48e+01 | **2.65e+00** | 6.77e+01 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **4.46e+04** | 4.85e+05 | **5.45e+05** | 5.00e+06 | **5.38e+05** | 5.65e+06 | **2.89e+05** | 3.67e+06 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **5.97e+03** | 3.09e+04 | **3.33e+04** | 9.92e+04 | **3.53e+04** | 1.06e+05 | **1.61e+04** | 4.35e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **9.83e+03** | 5.25e+04 | **2.45e+04** | 2.58e+05 | **4.93e+04** | 5.29e+05 | **6.63e+04** | 6.16e+05 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **3.94e+01** | 8.07e+01 | **1.54e+02** | 1.18e+03 | **1.91e+02** | 1.42e+03 | **1.29e+02** | 1.11e+03 | <0.001 | W |
| CEC14_F23: Composition Function 1 | 1.93e+02 | 1.93e+02 | 2.10e+02 | 1.97e+02 | 2.08e+02 | 2.08e+02 | 1.44e+01 | 1.39e+01 | 0.138 | T |
| CEC14_F24: Composition Function 2 | 2.13e+02 | **2.05e+02** | 2.17e+02 | **2.12e+02** | 2.17e+02 | **2.11e+02** | 2.85e+00 | **2.82e+00** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.03e+02 | 2.03e+02 | 2.04e+02 | 2.04e+02 | 2.05e+02 | 2.04e+02 | 1.61e+00 | 7.88e-01 | 0.235 | T |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 8.06e-02 | 7.39e-02 | 0.936 | T |
| CEC14_F27: Composition Function 5 | **3.72e+02** | 3.90e+02 | **4.01e+02** | 4.05e+02 | **4.09e+02** | 4.39e+02 | **3.01e+01** | 1.13e+02 | <0.001 | W |
| CEC14_F28: Composition Function 6 | 5.79e+02 | 6.03e+02 | 6.65e+02 | 7.55e+02 | 7.20e+02 | 7.69e+02 | 1.10e+02 | 1.13e+02 | 0.416 | T |
| CEC14_F29: Composition Function 7 | 2.45e+03 | 4.68e+03 | 1.21e+04 | 1.09e+04 | 1.22e+04 | 2.10e+04 | 7.43e+03 | 4.12e+04 | 0.936 | T |
| CEC14_F2: Rotated Bent Cigar Function | **4.39e+03** | 2.55e+06 | **2.56e+04** | 4.08e+07 | **3.17e+04** | 5.33e+07 | **2.28e+04** | 5.61e+07 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **2.83e+04** | 3.99e+04 | **1.46e+05** | 4.19e+05 | **2.79e+05** | 2.39e+06 | **3.14e+05** | 5.75e+06 | 0.049 | W |
| CEC14_F3: Rotated Discus Function | 1.46e+02 | 4.83e+02 | 2.73e+03 | 4.48e+03 | 3.14e+03 | 5.35e+03 | 2.63e+03 | 3.59e+03 | 0.067 | T |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **9.89e+00** | 2.52e+01 | **2.45e+01** | 4.89e+01 | **3.98e+01** | 6.43e+01 | **2.91e+01** | 3.39e+01 | 0.015 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | **2.05e+01** | 2.06e+01 | **2.07e+01** | 2.08e+01 | **2.07e+01** | 2.08e+01 | **7.66e-02** | 6.34e-02 | <0.001 | W |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 1.36e+00 | 2.24e+00 | 4.08e+00 | 3.59e+00 | 4.25e+00 | 4.07e+00 | 1.78e+00 | 1.61e+00 | 1.000 | T |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **1.85e-02** | 1.12e+00 | **1.23e-01** | 1.59e+00 | **1.44e-01** | 1.80e+00 | **1.00e-01** | 5.91e-01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 1.02e+01 | 1.62e+01 | 2.15e+01 | 2.93e+01 | 2.62e+01 | 4.18e+01 | 1.47e+01 | 2.57e+01 | 0.067 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | **1.70e+01** | 1.49e+01 | **2.72e+01** | 3.83e+01 | **2.79e+01** | 5.78e+01 | **8.94e+00** | 3.89e+01 | 0.049 | W |

*Tabla A72. CEC2014, D = 20, perfil 25 × 2000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 1.42e+02 | 2.77e+02 | 2.73e+03 | 1.29e+03 | 2.37e+03 | 1.42e+03 | 1.26e+03 | 8.16e+02 | 0.058 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 2.41e+02 | 3.03e+02 | 3.18e+03 | 1.62e+03 | 2.55e+03 | 2.31e+03 | 1.44e+03 | 1.30e+03 | 1.000 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 1.67e+00 | 1.79e+00 | 2.36e+00 | 2.30e+00 | 2.37e+00 | 2.31e+00 | 3.06e-01 | 2.26e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 2.29e-01 | **1.58e-01** | 3.63e-01 | **2.87e-01** | 3.74e-01 | **2.79e-01** | 8.37e-02 | **7.21e-02** | <0.001 | L |
| CEC14_F14: Shifted and Rotated HGBat Function | **1.70e-01** | 2.58e-01 | **3.19e-01** | 4.75e-01 | **3.54e-01** | 4.97e-01 | **1.37e-01** | 1.85e-01 | 0.042 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | **1.51e+00** | 3.25e+00 | **4.71e+00** | 9.25e+00 | **5.78e+00** | 8.20e+00 | **3.11e+00** | 2.22e+00 | 0.023 | W |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 5.95e+00 | 4.96e+00 | 7.04e+00 | 6.84e+00 | 7.06e+00 | 6.71e+00 | 5.18e-01 | 6.01e-01 | 0.283 | T |
| CEC14_F17: Hybrid Function 1 | **2.01e+04** | 3.63e+04 | **5.95e+04** | 8.50e+04 | **6.48e+04** | 1.38e+05 | **4.01e+04** | 1.23e+05 | 0.013 | W |
| CEC14_F18: Hybrid Function 2 | **2.02e+04** | 4.24e+04 | **4.24e+04** | 8.69e+04 | **4.60e+04** | 8.63e+04 | **1.57e+04** | 2.44e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **6.51e+00** | 1.36e+01 | **1.23e+01** | 2.53e+01 | **1.32e+01** | 9.73e+01 | **5.09e+00** | 1.85e+02 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **2.29e+04** | 8.17e+05 | **1.54e+05** | 5.11e+06 | **2.61e+05** | 4.95e+06 | **2.92e+05** | 2.87e+06 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **5.31e+03** | 3.89e+04 | **1.81e+04** | 9.58e+04 | **2.02e+04** | 9.73e+04 | **1.22e+04** | 3.60e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **3.68e+03** | 2.94e+04 | **1.62e+04** | 3.16e+05 | **1.79e+04** | 4.50e+05 | **1.09e+04** | 5.15e+05 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **3.32e+01** | 1.78e+02 | **1.21e+02** | 1.39e+03 | **2.09e+02** | 1.53e+03 | **1.89e+02** | 1.07e+03 | <0.001 | W |
| CEC14_F23: Composition Function 1 | **1.93e+02** | 1.93e+02 | **2.22e+02** | 2.22e+02 | **2.10e+02** | 2.09e+02 | **1.45e+01** | 1.42e+01 | 0.031 | W |
| CEC14_F24: Composition Function 2 | 2.13e+02 | **2.00e+02** | 2.15e+02 | **2.02e+02** | 2.16e+02 | **2.05e+02** | 2.92e+00 | **4.85e+00** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.03e+02 | **2.03e+02** | 2.04e+02 | **2.04e+02** | 2.05e+02 | **2.04e+02** | 1.70e+00 | **4.31e-01** | 0.022 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.27e-01 | 6.89e-02 | 0.595 | T |
| CEC14_F27: Composition Function 5 | 3.31e+02 | 3.38e+02 | 4.01e+02 | 4.05e+02 | 4.10e+02 | 3.98e+02 | 3.94e+01 | 2.08e+01 | 1.000 | T |
| CEC14_F28: Composition Function 6 | 5.80e+02 | 5.67e+02 | 7.14e+02 | 6.96e+02 | 7.38e+02 | 7.61e+02 | 1.09e+02 | 1.59e+02 | 1.000 | T |
| CEC14_F29: Composition Function 7 | 1.43e+03 | 2.40e+03 | 6.91e+03 | 5.71e+03 | 8.80e+03 | 1.01e+04 | 5.54e+03 | 8.16e+03 | 1.000 | T |
| CEC14_F2: Rotated Bent Cigar Function | **8.12e-01** | 3.25e+06 | **2.29e+01** | 4.99e+07 | **8.98e+02** | 5.23e+07 | **3.30e+03** | 3.57e+07 | <0.001 | W |
| CEC14_F30: Composition Function 8 | 2.40e+04 | 3.33e+04 | 7.79e+04 | 1.51e+05 | 1.09e+05 | 1.01e+06 | 9.22e+04 | 2.36e+06 | 0.064 | T |
| CEC14_F3: Rotated Discus Function | 1.19e+02 | 5.71e+02 | 1.86e+03 | 2.94e+03 | 2.88e+03 | 3.75e+03 | 2.62e+03 | 2.47e+03 | 0.337 | T |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **1.30e-01** | 2.43e+01 | **2.04e+01** | 4.43e+01 | **3.05e+01** | 6.15e+01 | **2.67e+01** | 3.49e+01 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | **2.04e+01** | 2.06e+01 | **2.07e+01** | 2.08e+01 | **2.07e+01** | 2.08e+01 | **9.60e-02** | 7.98e-02 | <0.001 | W |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 8.26e-01 | 1.87e+00 | 4.31e+00 | 3.64e+00 | 4.15e+00 | 3.56e+00 | 1.60e+00 | 1.11e+00 | 0.595 | T |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **3.94e-06** | 1.02e+00 | **9.93e-03** | 1.44e+00 | **2.06e-02** | 1.67e+00 | **2.04e-02** | 5.29e-01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 8.95e+00 | 1.37e+01 | 1.99e+01 | 2.47e+01 | 2.13e+01 | 4.39e+01 | 6.21e+00 | 3.57e+01 | 0.058 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 1.19e+01 | 1.88e+01 | 2.54e+01 | 3.22e+01 | 2.71e+01 | 4.55e+01 | 8.92e+00 | 3.11e+01 | 0.261 | T |

*Tabla A73. CEC2014, D = 20, perfil 50 × 1000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 4.64e+01 | 3.70e+02 | 1.52e+03 | 1.37e+03 | 1.99e+03 | 1.84e+03 | 1.52e+03 | 1.14e+03 | 1.000 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 1.34e+02 | 2.52e+02 | 3.17e+03 | 1.35e+03 | 2.48e+03 | 1.90e+03 | 1.62e+03 | 1.29e+03 | 1.000 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 1.69e+00 | 8.64e-01 | 2.33e+00 | 2.18e+00 | 2.33e+00 | 2.14e+00 | 3.15e-01 | 4.11e-01 | 0.695 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 2.02e-01 | **1.50e-01** | 3.65e-01 | **2.77e-01** | 3.90e-01 | **2.72e-01** | 1.14e-01 | **5.51e-02** | <0.001 | L |
| CEC14_F14: Shifted and Rotated HGBat Function | 1.89e-01 | 1.90e-01 | 3.23e-01 | 5.57e-01 | 3.15e-01 | 5.00e-01 | 8.16e-02 | 2.23e-01 | 0.123 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | **1.52e+00** | 2.76e+00 | **4.31e+00** | 7.15e+00 | **4.81e+00** | 7.11e+00 | **2.67e+00** | 2.40e+00 | 0.009 | W |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 6.21e+00 | 5.34e+00 | 7.10e+00 | 6.79e+00 | 7.05e+00 | 6.73e+00 | 4.16e-01 | 5.09e-01 | 0.219 | T |
| CEC14_F17: Hybrid Function 1 | 2.29e+04 | 2.10e+04 | 6.26e+04 | 7.80e+04 | 6.90e+04 | 9.48e+04 | 4.25e+04 | 1.02e+05 | 0.979 | T |
| CEC14_F18: Hybrid Function 2 | **1.74e+04** | 3.19e+04 | **4.02e+04** | 7.11e+04 | **4.17e+04** | 7.06e+04 | **1.24e+04** | 2.12e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **6.47e+00** | 1.27e+01 | **1.15e+01** | 2.32e+01 | **1.17e+01** | 2.79e+01 | **2.65e+00** | 1.59e+01 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **1.83e+04** | 6.43e+05 | **1.72e+05** | 3.29e+06 | **1.97e+05** | 4.02e+06 | **1.57e+05** | 2.73e+06 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **2.15e+03** | 3.34e+04 | **1.43e+04** | 9.86e+04 | **1.68e+04** | 1.02e+05 | **1.22e+04** | 4.26e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **1.95e+03** | 5.81e+04 | **1.10e+04** | 3.85e+05 | **1.17e+04** | 4.78e+05 | **7.04e+03** | 3.60e+05 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **2.91e+01** | 1.66e+02 | **1.61e+02** | 5.53e+02 | **2.27e+02** | 8.99e+02 | **2.00e+02** | 7.86e+02 | <0.001 | W |
| CEC14_F23: Composition Function 1 | **1.93e+02** | 1.93e+02 | **1.93e+02** | 1.93e+02 | **2.05e+02** | 2.02e+02 | **1.44e+01** | 1.33e+01 | 0.049 | W |
| CEC14_F24: Composition Function 2 | 2.13e+02 | **2.00e+02** | 2.15e+02 | **2.00e+02** | 2.16e+02 | **2.00e+02** | 3.04e+00 | **2.69e-01** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.03e+02 | **2.03e+02** | 2.06e+02 | **2.04e+02** | 2.05e+02 | **2.04e+02** | 1.59e+00 | **6.01e-01** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 8.87e-02 | 6.35e-02 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 3.10e+02 | 3.30e+02 | 4.01e+02 | 3.67e+02 | 4.06e+02 | 3.83e+02 | 4.63e+01 | 3.87e+01 | 0.364 | T |
| CEC14_F28: Composition Function 6 | 5.93e+02 | 6.12e+02 | 7.56e+02 | 7.48e+02 | 7.66e+02 | 7.95e+02 | 1.03e+02 | 1.59e+02 | 1.000 | T |
| CEC14_F29: Composition Function 7 | 1.69e+03 | 1.87e+03 | 6.90e+03 | 6.04e+03 | 8.26e+03 | 1.47e+04 | 5.44e+03 | 3.00e+04 | 1.000 | T |
| CEC14_F2: Rotated Bent Cigar Function | **7.26e-08** | 1.64e+06 | **4.59e-06** | 4.26e+07 | **2.75e-05** | 8.60e+07 | **5.72e-05** | 1.02e+08 | <0.001 | W |
| CEC14_F30: Composition Function 8 | 1.44e+04 | 1.45e+04 | 7.55e+04 | 1.52e+05 | 1.62e+05 | 1.62e+06 | 3.45e+05 | 4.59e+06 | 0.173 | T |
| CEC14_F3: Rotated Discus Function | **9.37e+00** | 6.26e+02 | **1.84e+03** | 3.54e+03 | **2.18e+03** | 3.85e+03 | **1.94e+03** | 2.34e+03 | 0.027 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **9.86e-02** | 2.37e+01 | **1.80e+01** | 4.11e+01 | **1.83e+01** | 4.57e+01 | **1.27e+01** | 1.82e+01 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | **2.04e+01** | 2.07e+01 | **2.06e+01** | 2.08e+01 | **2.06e+01** | 2.08e+01 | **1.08e-01** | 6.62e-02 | <0.001 | W |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 2.14e+00 | 1.62e+00 | 4.24e+00 | 3.68e+00 | 4.57e+00 | 3.93e+00 | 1.60e+00 | 1.30e+00 | 1.000 | T |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **0** | 1.02e+00 | **1.23e-02** | 1.43e+00 | **1.85e-02** | 1.70e+00 | **1.77e-02** | 9.11e-01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 8.95e+00 | 1.18e+01 | 2.44e+01 | 2.75e+01 | 2.51e+01 | 3.67e+01 | 1.04e+01 | 2.67e+01 | 1.000 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | **1.39e+01** | 1.53e+01 | **2.39e+01** | 3.30e+01 | **2.61e+01** | 4.81e+01 | **9.75e+00** | 3.54e+01 | 0.032 | W |

*Tabla A74. CEC2014, D = 20, perfil 100 × 500.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 5.66e+01 | 3.88e+02 | 7.07e+02 | 1.02e+03 | 9.82e+02 | 1.38e+03 | 9.35e+02 | 1.03e+03 | 0.172 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 3.70e+02 | 2.05e+02 | 1.15e+03 | 1.29e+03 | 1.60e+03 | 1.63e+03 | 1.21e+03 | 1.15e+03 | 1.000 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 1.64e+00 | 1.46e+00 | 2.35e+00 | 2.24e+00 | 2.35e+00 | 2.27e+00 | 3.36e-01 | 3.20e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 1.92e-01 | **1.27e-01** | 3.72e-01 | **2.90e-01** | 3.70e-01 | **2.74e-01** | 1.01e-01 | **6.99e-02** | 0.003 | L |
| CEC14_F14: Shifted and Rotated HGBat Function | 2.17e-01 | 1.66e-01 | 3.12e-01 | 4.03e-01 | 3.36e-01 | 4.52e-01 | 9.86e-02 | 2.17e-01 | 1.000 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | **1.24e+00** | 3.47e+00 | **3.84e+00** | 8.27e+00 | **5.11e+00** | 8.16e+00 | **3.18e+00** | 2.19e+00 | 0.001 | W |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 4.64e+00 | 5.23e+00 | 6.67e+00 | 6.67e+00 | 6.62e+00 | 6.53e+00 | 6.94e-01 | 5.04e-01 | 1.000 | T |
| CEC14_F17: Hybrid Function 1 | **1.80e+04** | 2.38e+04 | **4.90e+04** | 8.60e+04 | **5.24e+04** | 1.18e+05 | **2.31e+04** | 1.45e+05 | 0.012 | W |
| CEC14_F18: Hybrid Function 2 | **1.72e+04** | 4.34e+04 | **4.28e+04** | 7.13e+04 | **4.43e+04** | 7.40e+04 | **1.55e+04** | 2.09e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **5.74e+00** | 1.39e+01 | **1.25e+01** | 2.02e+01 | **1.30e+01** | 4.54e+01 | **4.54e+00** | 6.36e+01 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **6.98e+03** | 4.24e+05 | **6.60e+04** | 4.45e+06 | **9.18e+04** | 4.67e+06 | **7.07e+04** | 2.68e+06 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **1.42e+03** | 3.89e+04 | **1.16e+04** | 9.20e+04 | **1.26e+04** | 9.58e+04 | **8.81e+03** | 3.24e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **2.60e+03** | 3.22e+04 | **1.04e+04** | 2.04e+05 | **1.21e+04** | 3.74e+05 | **9.60e+03** | 5.62e+05 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **2.49e+01** | 1.33e+02 | **7.17e+01** | 7.33e+02 | **1.57e+02** | 9.46e+02 | **1.64e+02** | 7.61e+02 | <0.001 | W |
| CEC14_F23: Composition Function 1 | 1.93e+02 | 1.93e+02 | 1.93e+02 | 1.94e+02 | 2.07e+02 | 2.04e+02 | 1.46e+01 | 1.40e+01 | 0.071 | T |
| CEC14_F24: Composition Function 2 | 2.12e+02 | **2.00e+02** | 2.20e+02 | **2.00e+02** | 2.18e+02 | **2.01e+02** | 3.72e+00 | **2.72e+00** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.02e+02 | **2.03e+02** | 2.04e+02 | **2.03e+02** | 2.06e+02 | **2.03e+02** | 2.55e+00 | **5.15e-01** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 8.35e-02 | 6.86e-02 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 3.49e+02 | **3.23e+02** | 4.27e+02 | **3.82e+02** | 4.34e+02 | **3.75e+02** | 5.07e+01 | **3.00e+01** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 6.14e+02 | 5.73e+02 | 8.05e+02 | 7.19e+02 | 8.18e+02 | 7.92e+02 | 1.15e+02 | 1.88e+02 | 0.882 | T |
| CEC14_F29: Composition Function 7 | 1.20e+03 | 2.27e+03 | 5.93e+03 | 1.10e+04 | 6.77e+03 | 3.70e+04 | 4.01e+03 | 9.53e+04 | 0.071 | T |
| CEC14_F2: Rotated Bent Cigar Function | **0** | 1.38e+06 | **0** | 4.93e+07 | **0** | 5.01e+07 | **0** | 3.93e+07 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **1.03e+04** | 1.25e+04 | **5.35e+04** | 1.80e+05 | **2.89e+05** | 1.79e+06 | **1.05e+06** | 3.98e+06 | 0.001 | W |
| CEC14_F3: Rotated Discus Function | **2.72e+00** | 8.14e+02 | **2.25e+02** | 3.21e+03 | **5.16e+02** | 3.66e+03 | **6.92e+02** | 2.23e+03 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **4.35e-03** | 2.19e+01 | **1.60e+01** | 4.26e+01 | **1.30e+01** | 5.32e+01 | **9.56e+00** | 3.07e+01 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | **2.03e+01** | 2.06e+01 | **2.06e+01** | 2.08e+01 | **2.06e+01** | 2.08e+01 | **1.10e-01** | 6.59e-02 | <0.001 | W |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 2.45e+00 | **1.69e+00** | 4.95e+00 | **3.19e+00** | 5.46e+00 | **3.35e+00** | 1.95e+00 | **1.26e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **0** | 7.83e-01 | **1.72e-02** | 1.72e+00 | **2.71e-02** | 1.73e+00 | **2.78e-02** | 6.01e-01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 1.79e+01 | 1.31e+01 | 3.28e+01 | 2.48e+01 | 3.39e+01 | 3.69e+01 | 1.31e+01 | 3.01e+01 | 0.580 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 1.79e+01 | 1.40e+01 | 2.89e+01 | 2.67e+01 | 3.03e+01 | 3.67e+01 | 7.89e+00 | 2.65e+01 | 1.000 | T |

*Tabla A75. CEC2014, D = 20, perfil 200 × 250.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 1.50e+02 | 3.90e+02 | 9.41e+02 | 1.03e+03 | 1.21e+03 | 1.49e+03 | 1.11e+03 | 1.15e+03 | 1.000 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 1.49e+02 | 1.85e+02 | 1.16e+03 | 1.16e+03 | 1.86e+03 | 1.42e+03 | 1.45e+03 | 9.60e+02 | 1.000 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 1.50e+00 | 1.37e-01 | 2.34e+00 | 2.18e+00 | 2.31e+00 | 2.08e+00 | 3.31e-01 | 5.83e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 2.41e-01 | **1.85e-01** | 3.72e-01 | **2.84e-01** | 3.61e-01 | **2.92e-01** | 8.63e-02 | **7.77e-02** | 0.027 | L |
| CEC14_F14: Shifted and Rotated HGBat Function | 1.96e-01 | 1.68e-01 | 3.42e-01 | 3.21e-01 | 3.80e-01 | 4.24e-01 | 1.60e-01 | 2.18e-01 | 1.000 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | **2.30e+00** | 2.94e+00 | **3.79e+00** | 7.92e+00 | **4.32e+00** | 7.30e+00 | **2.01e+00** | 2.22e+00 | <0.001 | W |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 4.93e+00 | 5.38e+00 | 6.76e+00 | 6.68e+00 | 6.68e+00 | 6.69e+00 | 5.77e-01 | 5.42e-01 | 1.000 | T |
| CEC14_F17: Hybrid Function 1 | **1.42e+04** | 2.11e+04 | **3.87e+04** | 9.47e+04 | **4.44e+04** | 1.20e+05 | **2.49e+04** | 9.46e+04 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **1.83e+04** | 4.06e+04 | **4.05e+04** | 7.33e+04 | **3.94e+04** | 7.83e+04 | **1.22e+04** | 2.54e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **7.54e+00** | 1.36e+01 | **1.12e+01** | 2.09e+01 | **1.24e+01** | 3.84e+01 | **3.81e+00** | 5.30e+01 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **2.14e+03** | 4.78e+05 | **4.70e+04** | 3.37e+06 | **7.09e+04** | 3.78e+06 | **6.76e+04** | 3.31e+06 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **5.55e+02** | 3.37e+04 | **7.44e+03** | 8.87e+04 | **1.06e+04** | 9.32e+04 | **8.67e+03** | 3.38e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **2.24e+03** | 3.17e+04 | **7.50e+03** | 3.04e+05 | **1.01e+04** | 6.10e+05 | **6.59e+03** | 6.98e+05 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **2.34e+01** | 5.28e+01 | **3.94e+01** | 8.30e+02 | **1.30e+02** | 9.72e+02 | **1.78e+02** | 8.67e+02 | <0.001 | W |
| CEC14_F23: Composition Function 1 | **1.93e+02** | 1.93e+02 | **1.93e+02** | 1.95e+02 | **2.03e+02** | 2.04e+02 | **1.38e+01** | 1.37e+01 | 0.001 | W |
| CEC14_F24: Composition Function 2 | 2.13e+02 | **2.00e+02** | 2.15e+02 | **2.00e+02** | 2.17e+02 | **2.01e+02** | 3.53e+00 | **3.95e+00** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.03e+02 | **2.02e+02** | 2.05e+02 | **2.04e+02** | 2.06e+02 | **2.04e+02** | 1.90e+00 | **6.02e-01** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.07e-01 | 6.74e-02 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 3.49e+02 | **3.23e+02** | 4.09e+02 | **3.63e+02** | 4.15e+02 | **3.70e+02** | 3.43e+01 | **2.89e+01** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 6.52e+02 | 5.90e+02 | 7.56e+02 | 7.04e+02 | 7.89e+02 | 7.55e+02 | 1.05e+02 | 1.14e+02 | 1.000 | T |
| CEC14_F29: Composition Function 7 | 1.42e+03 | 2.06e+03 | 6.77e+03 | 4.98e+03 | 7.86e+03 | 1.45e+04 | 5.10e+03 | 3.58e+04 | 1.000 | T |
| CEC14_F2: Rotated Bent Cigar Function | **0** | 7.71e+05 | **0** | 4.70e+07 | **0** | 6.11e+07 | **0** | 4.64e+07 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **1.77e+04** | 4.26e+04 | **4.52e+04** | 1.42e+05 | **5.80e+04** | 6.71e+05 | **3.93e+04** | 1.46e+06 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **3.12e+00** | 4.29e+02 | **3.59e+02** | 3.66e+03 | **8.63e+02** | 4.08e+03 | **1.03e+03** | 2.46e+03 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **6.98e-04** | 1.55e+01 | **1.60e+01** | 5.24e+01 | **1.85e+01** | 6.74e+01 | **1.88e+01** | 3.88e+01 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | **2.04e+01** | 2.07e+01 | **2.05e+01** | 2.08e+01 | **2.05e+01** | 2.08e+01 | **9.64e-02** | 7.16e-02 | <0.001 | W |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 2.53e+00 | **1.57e+00** | 6.03e+00 | **3.54e+00** | 6.42e+00 | **3.67e+00** | 2.03e+00 | **1.42e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **0** | 8.31e-01 | **1.23e-02** | 1.53e+00 | **2.09e-02** | 1.80e+00 | **2.44e-02** | 7.17e-01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 1.19e+01 | 1.51e+01 | 2.94e+01 | 2.99e+01 | 3.09e+01 | 3.93e+01 | 1.15e+01 | 2.53e+01 | 1.000 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 1.89e+01 | 7.86e+00 | 3.48e+01 | 2.93e+01 | 3.68e+01 | 4.80e+01 | 1.54e+01 | 3.74e+01 | 1.000 | T |

*Tabla A76. CEC2014, D = 20, perfil 250 × 200.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | **4.42e+01** | 4.75e+02 | **6.15e+02** | 1.16e+03 | **7.29e+02** | 1.37e+03 | **6.31e+02** | 1.00e+03 | 0.002 | W |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 3.08e+02 | 4.97e+02 | 1.17e+03 | 1.11e+03 | 1.31e+03 | 1.53e+03 | 7.83e+02 | 1.13e+03 | 1.000 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 2.88e-02 | 4.30e-01 | 2.23e+00 | 2.14e+00 | 2.20e+00 | 2.05e+00 | 5.88e-01 | 4.51e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 1.96e-01 | **1.84e-01** | 3.69e-01 | **2.85e-01** | 3.92e-01 | **2.87e-01** | 1.11e-01 | **6.95e-02** | <0.001 | L |
| CEC14_F14: Shifted and Rotated HGBat Function | **2.03e-01** | 1.89e-01 | **3.04e-01** | 5.95e-01 | **3.30e-01** | 5.30e-01 | **1.28e-01** | 1.83e-01 | 0.002 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 2.84e+00 | 2.08e+00 | 6.33e+00 | 4.93e+00 | 6.82e+00 | 6.35e+00 | 3.46e+00 | 3.34e+00 | 1.000 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | **5.18e+00** | 5.81e+00 | **6.29e+00** | 6.94e+00 | **6.25e+00** | 6.86e+00 | **6.09e-01** | 5.72e-01 | 0.003 | W |
| CEC14_F17: Hybrid Function 1 | **5.69e+03** | 3.35e+04 | **4.45e+04** | 7.30e+04 | **4.68e+04** | 8.77e+04 | **2.96e+04** | 4.29e+04 | 0.001 | W |
| CEC14_F18: Hybrid Function 2 | **1.90e+04** | 2.12e+04 | **3.89e+04** | 8.14e+04 | **4.19e+04** | 8.26e+04 | **1.63e+04** | 2.57e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **7.51e+00** | 1.16e+01 | **1.11e+01** | 2.17e+01 | **1.19e+01** | 3.93e+01 | **2.91e+00** | 5.20e+01 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **1.12e+03** | 4.27e+05 | **6.60e+04** | 5.63e+06 | **9.13e+04** | 6.23e+06 | **8.88e+04** | 4.68e+06 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **1.97e+02** | 3.40e+04 | **4.70e+03** | 1.11e+05 | **6.11e+03** | 1.15e+05 | **6.76e+03** | 4.27e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **2.16e+03** | 2.96e+04 | **7.31e+03** | 4.79e+05 | **8.80e+03** | 7.49e+05 | **5.43e+03** | 8.81e+05 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **2.45e+01** | 8.75e+01 | **5.29e+01** | 5.95e+02 | **1.16e+02** | 8.65e+02 | **1.18e+02** | 8.93e+02 | <0.001 | W |
| CEC14_F23: Composition Function 1 | **1.93e+02** | 1.93e+02 | **2.22e+02** | 2.09e+02 | **2.09e+02** | 2.08e+02 | **1.46e+01** | 1.44e+01 | 0.017 | W |
| CEC14_F24: Composition Function 2 | 2.12e+02 | **2.00e+02** | 2.16e+02 | **2.00e+02** | 2.18e+02 | **2.00e+02** | 4.70e+00 | **1.24e-02** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.02e+02 | **2.03e+02** | 2.07e+02 | **2.04e+02** | 2.07e+02 | **2.04e+02** | 2.70e+00 | **1.05e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.19e-01 | 2.03e-01 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 4.00e+02 | **3.23e+02** | 4.49e+02 | **3.86e+02** | 4.65e+02 | **3.78e+02** | 5.59e+01 | **3.77e+01** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 6.34e+02 | 6.26e+02 | 8.20e+02 | 7.87e+02 | 8.45e+02 | 8.23e+02 | 1.51e+02 | 1.76e+02 | 1.000 | T |
| CEC14_F29: Composition Function 7 | 1.98e+03 | 1.37e+03 | 5.44e+03 | 5.17e+03 | 1.71e+04 | 1.81e+04 | 5.65e+04 | 5.66e+04 | 1.000 | T |
| CEC14_F2: Rotated Bent Cigar Function | **0** | 1.25e+06 | **0** | 6.89e+07 | **0** | 6.73e+07 | **0** | 4.30e+07 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **1.14e+04** | 2.76e+04 | **2.67e+04** | 1.36e+05 | **5.90e+04** | 7.00e+05 | **1.28e+05** | 1.81e+06 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **2.12e+00** | 3.98e+02 | **5.22e+02** | 3.72e+03 | **1.14e+03** | 4.16e+03 | **2.04e+03** | 3.04e+03 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **1.58e-06** | 2.05e+01 | **1.51e+01** | 4.68e+01 | **1.22e+01** | 5.40e+01 | **7.56e+00** | 2.83e+01 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | **2.03e+01** | 2.06e+01 | **2.05e+01** | 2.08e+01 | **2.06e+01** | 2.08e+01 | **1.24e-01** | 6.86e-02 | <0.001 | W |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 3.20e+00 | **1.87e+00** | 6.62e+00 | **3.80e+00** | 6.73e+00 | **4.35e+00** | 2.23e+00 | **1.65e+00** | 0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **0** | 6.47e-01 | **2.34e-02** | 1.59e+00 | **2.47e-02** | 1.72e+00 | **1.84e-02** | 7.98e-01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 1.29e+01 | 1.80e+01 | 3.38e+01 | 3.27e+01 | 3.93e+01 | 4.13e+01 | 1.55e+01 | 2.27e+01 | 1.000 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 1.79e+01 | 1.92e+01 | 3.93e+01 | 3.29e+01 | 4.04e+01 | 4.32e+01 | 1.25e+01 | 2.84e+01 | 1.000 | T |

*Tabla A77. CEC2014, D = 20, perfil 500 × 100.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 2.38e+02 | 1.92e+02 | 7.91e+02 | 1.05e+03 | 8.19e+02 | 1.21e+03 | 3.83e+02 | 6.35e+02 | 0.077 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 3.21e+02 | 2.78e+02 | 1.19e+03 | 1.18e+03 | 1.26e+03 | 1.50e+03 | 6.52e+02 | 1.07e+03 | 1.000 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 3.45e-02 | 7.56e-02 | 2.20e+00 | 2.19e+00 | 2.16e+00 | 1.97e+00 | 5.25e-01 | 7.79e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 1.71e-01 | 1.86e-01 | 3.47e-01 | 2.98e-01 | 3.79e-01 | 2.93e-01 | 1.53e-01 | 5.79e-02 | 0.201 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | 2.33e-01 | 2.23e-01 | 3.25e-01 | 4.40e-01 | 4.05e-01 | 4.78e-01 | 2.04e-01 | 2.17e-01 | 1.000 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 2.50e+00 | 2.96e+00 | 6.99e+00 | 8.60e+00 | 8.01e+00 | 7.78e+00 | 4.53e+00 | 2.52e+00 | 1.000 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 5.06e+00 | 4.92e+00 | 6.59e+00 | 6.87e+00 | 6.49e+00 | 6.67e+00 | 7.30e-01 | 6.24e-01 | 1.000 | T |
| CEC14_F17: Hybrid Function 1 | **1.66e+04** | 2.38e+04 | **3.53e+04** | 8.25e+04 | **5.46e+04** | 1.09e+05 | **3.72e+04** | 6.88e+04 | 0.002 | W |
| CEC14_F18: Hybrid Function 2 | **1.75e+04** | 3.23e+04 | **4.15e+04** | 8.53e+04 | **4.31e+04** | 8.34e+04 | **1.72e+04** | 2.13e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **7.43e+00** | 1.24e+01 | **1.16e+01** | 1.91e+01 | **1.35e+01** | 5.44e+01 | **5.81e+00** | 1.03e+02 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **2.40e+03** | 3.11e+05 | **4.38e+04** | 6.59e+06 | **9.56e+04** | 6.67e+06 | **1.38e+05** | 4.62e+06 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **1.41e+02** | 4.73e+04 | **1.80e+03** | 1.00e+05 | **3.49e+03** | 9.74e+04 | **4.84e+03** | 2.63e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **1.38e+03** | 1.53e+04 | **6.39e+03** | 5.22e+05 | **8.23e+03** | 7.01e+05 | **5.73e+03** | 6.98e+05 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **2.42e+01** | 1.34e+02 | **6.49e+01** | 1.08e+03 | **1.60e+02** | 1.20e+03 | **1.80e+02** | 8.28e+02 | <0.001 | W |
| CEC14_F23: Composition Function 1 | **1.93e+02** | 1.93e+02 | **1.93e+02** | 1.96e+02 | **2.04e+02** | 2.05e+02 | **1.41e+01** | 1.39e+01 | 0.003 | W |
| CEC14_F24: Composition Function 2 | 2.13e+02 | **2.00e+02** | 2.22e+02 | **2.00e+02** | 2.22e+02 | **2.00e+02** | 5.66e+00 | **8.09e-03** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.02e+02 | **2.03e+02** | 2.06e+02 | **2.04e+02** | 2.06e+02 | **2.04e+02** | 2.69e+00 | **7.13e-01** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.07e+02 | 1.37e-01 | 2.53e+01 | 0.460 | T |
| CEC14_F27: Composition Function 5 | 3.56e+02 | **3.24e+02** | 4.89e+02 | **3.78e+02** | 4.83e+02 | **3.76e+02** | 7.16e+01 | **3.60e+01** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 5.94e+02 | 6.07e+02 | 8.77e+02 | 8.71e+02 | 8.79e+02 | 8.52e+02 | 1.34e+02 | 1.32e+02 | 1.000 | T |
| CEC14_F29: Composition Function 7 | 1.35e+03 | 2.16e+03 | 4.86e+03 | 1.11e+04 | 6.38e+03 | 3.97e+04 | 5.21e+03 | 7.92e+04 | 0.064 | T |
| CEC14_F2: Rotated Bent Cigar Function | **0** | 8.84e+05 | **0** | 6.59e+07 | **0** | 7.26e+07 | **0** | 5.31e+07 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **1.02e+04** | 1.98e+04 | **2.94e+04** | 1.73e+05 | **4.82e+04** | 6.95e+05 | **5.69e+04** | 1.68e+06 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **7.50e+00** | 1.26e+03 | **5.06e+02** | 4.69e+03 | **1.38e+03** | 4.99e+03 | **1.98e+03** | 2.32e+03 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **3.73e-02** | 1.57e+01 | **1.53e+01** | 5.06e+01 | **1.30e+01** | 6.17e+01 | **7.33e+00** | 2.99e+01 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | **2.04e+01** | 2.06e+01 | **2.05e+01** | 2.08e+01 | **2.05e+01** | 2.08e+01 | **8.66e-02** | 6.86e-02 | <0.001 | W |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 2.57e+00 | **2.13e+00** | 7.32e+00 | **4.22e+00** | 7.67e+00 | **4.58e+00** | 2.55e+00 | **1.32e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **0** | 6.96e-01 | **3.08e-02** | 1.78e+00 | **5.24e-02** | 2.01e+00 | **5.43e-02** | 1.03e+00 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 1.69e+01 | 1.12e+01 | 3.94e+01 | 2.97e+01 | 4.14e+01 | 3.50e+01 | 1.37e+01 | 1.87e+01 | 0.156 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 2.39e+01 | 1.95e+01 | 4.48e+01 | 3.67e+01 | 4.78e+01 | 4.34e+01 | 1.68e+01 | 2.44e+01 | 0.460 | T |

*Tabla A78. CEC2014, D = 20, perfil 1000 × 50.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 1.55e+02 | 2.85e+02 | 1.14e+03 | 1.02e+03 | 1.13e+03 | 1.32e+03 | 4.07e+02 | 9.69e+02 | 1.000 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 7.02e+02 | **1.97e+02** | 1.63e+03 | **9.94e+02** | 1.69e+03 | **1.21e+03** | 6.73e+02 | **8.26e+02** | 0.006 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 1.64e-01 | 1.75e-01 | 2.14e+00 | 2.07e+00 | 1.99e+00 | 2.05e+00 | 6.34e-01 | 4.62e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 2.86e-01 | **1.67e-01** | 4.30e-01 | **3.11e-01** | 4.59e-01 | **3.14e-01** | 1.30e-01 | **8.03e-02** | <0.001 | L |
| CEC14_F14: Shifted and Rotated HGBat Function | 1.74e-01 | 1.78e-01 | 3.37e-01 | 3.76e-01 | 3.75e-01 | 4.77e-01 | 1.91e-01 | 2.20e-01 | 1.000 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 5.19e+00 | 3.01e+00 | 1.02e+01 | 8.90e+00 | 1.26e+01 | 9.77e+00 | 6.50e+00 | 7.52e+00 | 0.351 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 5.64e+00 | 3.63e+00 | 6.85e+00 | 6.59e+00 | 6.79e+00 | 6.44e+00 | 5.72e-01 | 7.85e-01 | 0.614 | T |
| CEC14_F17: Hybrid Function 1 | **2.13e+04** | 2.66e+04 | **4.05e+04** | 8.97e+04 | **5.68e+04** | 1.39e+05 | **3.71e+04** | 1.31e+05 | 0.003 | W |
| CEC14_F18: Hybrid Function 2 | **1.49e+04** | 3.49e+04 | **4.41e+04** | 8.60e+04 | **4.56e+04** | 8.43e+04 | **1.37e+04** | 2.99e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **6.31e+00** | 1.11e+01 | **1.13e+01** | 2.01e+01 | **1.22e+01** | 4.62e+02 | **3.63e+00** | 2.33e+03 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **1.33e+04** | 6.92e+05 | **6.57e+04** | 6.86e+06 | **9.92e+04** | 9.05e+06 | **8.27e+04** | 1.07e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **1.48e+02** | 4.31e+04 | **1.43e+03** | 9.33e+04 | **2.50e+03** | 9.54e+04 | **3.17e+03** | 2.88e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **1.62e+03** | 1.90e+04 | **7.78e+03** | 2.88e+05 | **9.38e+03** | 6.42e+05 | **7.11e+03** | 6.64e+05 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **2.43e+01** | 2.26e+02 | **6.17e+01** | 8.62e+02 | **1.56e+02** | 1.29e+03 | **1.55e+02** | 1.14e+03 | <0.001 | W |
| CEC14_F23: Composition Function 1 | **1.93e+02** | 1.93e+02 | **1.93e+02** | 2.22e+02 | **2.01e+02** | 2.11e+02 | **1.30e+01** | 1.37e+01 | <0.001 | W |
| CEC14_F24: Composition Function 2 | 2.13e+02 | **2.00e+02** | 2.24e+02 | **2.00e+02** | 2.23e+02 | **2.00e+02** | 3.98e+00 | **1.07e-02** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.03e+02 | **2.00e+02** | 2.07e+02 | **2.04e+02** | 2.07e+02 | **2.04e+02** | 2.81e+00 | **1.15e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.50e-01 | 3.83e-01 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 4.01e+02 | **3.44e+02** | 5.28e+02 | **4.01e+02** | 5.40e+02 | **4.00e+02** | 7.71e+01 | **3.48e+01** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 7.40e+02 | 5.91e+02 | 9.00e+02 | 8.83e+02 | 9.24e+02 | 8.93e+02 | 1.33e+02 | 1.98e+02 | 1.000 | T |
| CEC14_F29: Composition Function 7 | **8.43e+02** | 2.77e+03 | **4.91e+03** | 1.09e+04 | **5.84e+03** | 6.79e+05 | **4.40e+03** | 3.33e+06 | 0.005 | W |
| CEC14_F2: Rotated Bent Cigar Function | **0** | 3.10e+06 | **0** | 7.01e+07 | **0** | 1.38e+08 | **0** | 2.12e+08 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **9.71e+03** | 2.33e+04 | **2.15e+04** | 2.05e+05 | **3.24e+04** | 2.32e+06 | **2.83e+04** | 6.04e+06 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **2.00e+01** | 2.07e+03 | **1.51e+03** | 6.38e+03 | **1.67e+03** | 7.34e+03 | **1.36e+03** | 3.68e+03 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **3.31e-02** | 1.61e+01 | **1.43e+01** | 6.94e+01 | **1.04e+01** | 9.02e+01 | **7.37e+00** | 5.62e+01 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | **2.03e+01** | 2.06e+01 | **2.05e+01** | 2.08e+01 | **2.05e+01** | 2.08e+01 | **9.56e-02** | 6.86e-02 | <0.001 | W |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 6.86e+00 | **1.88e+00** | 9.80e+00 | **4.23e+00** | 1.03e+01 | **4.32e+00** | 1.92e+00 | **1.52e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **0** | 5.20e-01 | **7.50e-02** | 1.60e+00 | **1.84e-01** | 1.90e+00 | **2.59e-01** | 1.01e+00 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 2.51e+01 | **1.34e+01** | 5.17e+01 | **3.35e+01** | 5.32e+01 | **4.07e+01** | 1.72e+01 | **2.01e+01** | 0.035 | L |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 3.18e+01 | **2.00e+01** | 6.12e+01 | **3.87e+01** | 5.98e+01 | **4.79e+01** | 1.53e+01 | **2.79e+01** | 0.008 | L |

*Tabla A79. CEC2014, D = 20, perfil 2000 × 25.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 8.32e+02 | 2.95e+02 | 1.48e+03 | 1.36e+03 | 1.59e+03 | 1.24e+03 | 5.65e+02 | 4.92e+02 | 0.318 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 5.56e+02 | **4.26e+02** | 1.74e+03 | **1.17e+03** | 1.77e+03 | **1.17e+03** | 6.29e+02 | **4.36e+02** | 0.001 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 2.85e-02 | 9.75e-02 | 1.67e+00 | 2.19e+00 | 1.44e+00 | 2.03e+00 | 1.04e+00 | 5.94e-01 | 0.305 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 1.99e-01 | **1.30e-01** | 4.64e-01 | **3.50e-01** | 4.76e-01 | **3.58e-01** | 1.65e-01 | **1.49e-01** | 0.023 | L |
| CEC14_F14: Shifted and Rotated HGBat Function | 1.57e-01 | 1.57e-01 | 3.21e-01 | 3.58e-01 | 4.38e-01 | 1.45e+00 | 2.67e-01 | 3.78e+00 | 0.528 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 6.87e+00 | **2.01e+00** | 5.12e+01 | **1.08e+01** | 1.48e+02 | **1.83e+01** | 3.93e+02 | **2.36e+01** | <0.001 | L |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 5.29e+00 | 5.28e+00 | 7.25e+00 | 6.87e+00 | 7.11e+00 | 6.78e+00 | 7.59e-01 | 5.80e-01 | 0.305 | T |
| CEC14_F17: Hybrid Function 1 | **1.42e+04** | 2.96e+04 | **4.46e+04** | 7.87e+04 | **5.75e+04** | 1.27e+05 | **4.19e+04** | 1.24e+05 | 0.003 | W |
| CEC14_F18: Hybrid Function 2 | 2.41e+04 | 3.02e+04 | 5.80e+04 | 7.42e+04 | 6.24e+04 | 7.59e+04 | 2.11e+04 | 2.78e+04 | 0.318 | T |
| CEC14_F19: Hybrid Function 3 | **9.11e+00** | 1.10e+01 | **1.37e+01** | 1.83e+01 | **1.47e+01** | 7.12e+03 | **4.92e+00** | 3.86e+04 | 0.002 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **3.59e+03** | 2.42e+06 | **3.16e+05** | 9.53e+06 | **5.09e+05** | 1.75e+07 | **5.43e+05** | 1.85e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **5.30e+02** | 2.54e+04 | **4.85e+03** | 9.00e+04 | **7.28e+03** | 8.90e+04 | **7.09e+03** | 3.04e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **1.85e+03** | 3.49e+04 | **1.01e+04** | 9.22e+05 | **1.44e+04** | 1.31e+06 | **1.07e+04** | 1.73e+06 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **4.66e+01** | 1.60e+02 | **4.71e+02** | 1.19e+03 | **5.79e+02** | 1.31e+03 | **4.83e+02** | 7.53e+02 | <0.001 | W |
| CEC14_F23: Composition Function 1 | **1.93e+02** | 1.93e+02 | **1.93e+02** | 2.22e+02 | **2.00e+02** | 2.14e+02 | **1.24e+01** | 1.24e+01 | <0.001 | W |
| CEC14_F24: Composition Function 2 | 1.70e+02 | **2.00e+02** | 2.25e+02 | **2.00e+02** | 2.26e+02 | **2.01e+02** | 1.60e+01 | **2.69e+00** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.04e+02 | **2.00e+02** | 2.08e+02 | **2.04e+02** | 2.09e+02 | **2.04e+02** | 4.03e+00 | **2.27e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.01e+02 | 1.00e+02 | 1.04e+02 | 1.20e+02 | 1.81e+01 | 4.05e+01 | 0.528 | T |
| CEC14_F27: Composition Function 5 | 4.01e+02 | **3.50e+02** | 6.88e+02 | **4.49e+02** | 6.78e+02 | **4.48e+02** | 1.21e+02 | **6.13e+01** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 7.05e+02 | 7.26e+02 | 1.03e+03 | 9.85e+02 | 1.15e+03 | 1.05e+03 | 3.47e+02 | 2.58e+02 | 0.528 | T |
| CEC14_F29: Composition Function 7 | **1.37e+03** | 2.03e+03 | **5.72e+03** | 2.29e+04 | **9.25e+04** | 1.43e+06 | **4.41e+05** | 3.80e+06 | 0.003 | W |
| CEC14_F2: Rotated Bent Cigar Function | **0** | 4.05e+06 | **0** | 1.25e+08 | **7.64e+07** | 4.50e+08 | **4.18e+08** | 7.26e+08 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **1.03e+04** | 4.63e+04 | **3.43e+04** | 6.32e+05 | **1.09e+05** | 4.40e+06 | **2.61e+05** | 9.04e+06 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **2.27e+01** | 2.11e+03 | **3.73e+03** | 9.03e+03 | **5.42e+03** | 9.80e+03 | **5.06e+03** | 4.41e+03 | 0.002 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **7.75e-02** | 1.48e+01 | **1.61e+01** | 9.99e+01 | **2.17e+01** | 2.20e+02 | **1.64e+01** | 4.09e+02 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | **2.03e+01** | 2.06e+01 | **2.05e+01** | 2.08e+01 | **2.05e+01** | 2.08e+01 | **1.21e-01** | 6.83e-02 | <0.001 | W |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 9.43e+00 | **3.19e+00** | 1.27e+01 | **6.38e+00** | 1.32e+01 | **6.39e+00** | 2.31e+00 | **1.62e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **0** | 2.62e-01 | **1.35e-01** | 3.27e+00 | **2.57e+00** | 8.40e+00 | **9.19e+00** | 1.57e+01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 2.29e+01 | **2.08e+01** | 6.96e+01 | **4.66e+01** | 7.19e+01 | **4.81e+01** | 2.64e+01 | **1.89e+01** | 0.003 | L |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 2.89e+01 | **2.52e+01** | 6.72e+01 | **4.84e+01** | 7.29e+01 | **4.94e+01** | 2.35e+01 | **1.84e+01** | <0.001 | L |

*Tabla A80. CEC2014, D = 20, perfil 5000 × 10.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 3.93e+03 | 3.97e+03 | 6.09e+03 | 6.68e+03 | 5.93e+03 | 6.45e+03 | 9.32e+02 | 8.85e+02 | 0.213 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 4.87e+03 | 5.52e+03 | 7.20e+03 | 7.17e+03 | 7.04e+03 | 7.07e+03 | 6.39e+02 | 5.44e+02 | 1.000 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 2.30e+00 | 2.29e+00 | 2.90e+00 | 3.00e+00 | 2.92e+00 | 2.99e+00 | 3.13e-01 | 3.13e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 2.86e-01 | 3.08e-01 | 4.90e-01 | 4.68e-01 | 4.83e-01 | 4.61e-01 | 8.94e-02 | 8.39e-02 | 1.000 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | 2.16e-01 | 2.39e-01 | 3.54e-01 | 3.62e-01 | 4.03e-01 | 4.42e-01 | 1.72e-01 | 2.15e-01 | 1.000 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 2.16e+01 | **1.77e+01** | 4.24e+01 | **2.49e+01** | 5.01e+01 | **3.12e+01** | 2.38e+01 | **1.34e+01** | 0.003 | L |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.16e+01 | 1.09e+01 | 1.24e+01 | 1.22e+01 | 1.24e+01 | 1.23e+01 | 3.66e-01 | 5.75e-01 | 1.000 | T |
| CEC14_F17: Hybrid Function 1 | 1.06e+05 | 2.03e+05 | 6.91e+05 | 1.25e+06 | 1.12e+06 | 1.60e+06 | 1.16e+06 | 1.21e+06 | 0.701 | T |
| CEC14_F18: Hybrid Function 2 | **4.47e+04** | 4.21e+05 | **7.04e+04** | 9.37e+05 | **7.28e+04** | 1.04e+06 | **1.92e+04** | 4.13e+05 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **3.66e+01** | 2.46e+02 | **1.45e+02** | 2.10e+03 | **3.58e+03** | 1.73e+04 | **1.22e+04** | 5.22e+04 | 0.006 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | 2.07e+07 | 1.93e+07 | 4.90e+07 | 5.11e+07 | 5.31e+07 | 5.84e+07 | 1.83e+07 | 3.09e+07 | 1.000 | T |
| CEC14_F20: Hybrid Function 4 | **6.91e+04** | 5.78e+04 | **1.04e+05** | 1.27e+05 | **1.08e+05** | 1.17e+06 | **2.65e+04** | 4.24e+06 | 0.010 | W |
| CEC14_F21: Hybrid Function 5 | 6.03e+04 | 1.09e+05 | 4.97e+05 | 1.00e+06 | 6.02e+05 | 1.52e+06 | 6.68e+05 | 1.73e+06 | 0.052 | T |
| CEC14_F22: Hybrid Function 6 | **1.22e+03** | 1.92e+03 | **2.28e+03** | 3.71e+03 | **2.40e+03** | 3.64e+03 | **6.28e+02** | 1.03e+03 | <0.001 | W |
| CEC14_F23: Composition Function 1 | 2.36e+02 | 2.42e+02 | 2.48e+02 | 2.47e+02 | 2.48e+02 | 2.47e+02 | 4.30e+00 | 2.87e+00 | 1.000 | T |
| CEC14_F24: Composition Function 2 | 2.42e+02 | 2.43e+02 | 2.53e+02 | 2.51e+02 | 2.53e+02 | 2.51e+02 | 4.55e+00 | 3.79e+00 | 0.485 | T |
| CEC14_F25: Composition Function 3 | 2.20e+02 | **2.15e+02** | 2.25e+02 | **2.22e+02** | 2.26e+02 | **2.22e+02** | 3.57e+00 | **4.02e+00** | 0.010 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.01e+02 | 1.00e+02 | 1.69e-01 | 1.02e-01 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 4.24e+02 | 4.46e+02 | 8.20e+02 | 7.78e+02 | 7.67e+02 | 7.69e+02 | 1.87e+02 | 1.87e+02 | 1.000 | T |
| CEC14_F28: Composition Function 6 | **1.01e+03** | 1.10e+03 | **1.14e+03** | 1.42e+03 | **1.27e+03** | 1.49e+03 | **2.72e+02** | 2.81e+02 | 0.010 | W |
| CEC14_F29: Composition Function 7 | 2.74e+05 | 1.95e+05 | 9.75e+06 | 2.10e+07 | 1.27e+07 | 2.66e+07 | 1.15e+07 | 2.30e+07 | 0.387 | T |
| CEC14_F2: Rotated Bent Cigar Function | 5.15e+08 | 1.90e+08 | 1.06e+09 | 7.64e+08 | 1.16e+09 | 8.02e+08 | 4.76e+08 | 4.87e+08 | 0.077 | T |
| CEC14_F30: Composition Function 8 | **3.07e+07** | 3.30e+07 | **1.07e+08** | 2.64e+08 | **1.30e+08** | 3.09e+08 | **7.42e+07** | 2.11e+08 | 0.007 | W |
| CEC14_F3: Rotated Discus Function | 1.63e+04 | 1.53e+04 | 3.08e+04 | 2.78e+04 | 3.22e+04 | 2.94e+04 | 1.01e+04 | 9.14e+03 | 1.000 | T |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | 1.86e+02 | 1.48e+02 | 2.57e+02 | 2.24e+02 | 2.78e+02 | 2.33e+02 | 8.16e+01 | 4.92e+01 | 0.427 | T |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.09e+01 | 2.09e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 5.32e-02 | 4.96e-02 | 1.000 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 1.69e+01 | 1.39e+01 | 2.15e+01 | 2.01e+01 | 2.17e+01 | 2.03e+01 | 2.62e+00 | 3.11e+00 | 0.752 | T |
| CEC14_F7: Shifted and Rotated Griewank’s Function | 4.37e+00 | 3.61e+00 | 1.06e+01 | 8.82e+00 | 1.07e+01 | 9.38e+00 | 3.56e+00 | 3.65e+00 | 1.000 | T |
| CEC14_F8: Shifted Rastrigin’s Function | **6.89e+01** | 6.93e+01 | **1.16e+02** | 1.62e+02 | **1.20e+02** | 1.58e+02 | **3.15e+01** | 4.01e+01 | 0.009 | W |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 8.05e+01 | 9.96e+01 | 1.49e+02 | 1.56e+02 | 1.53e+02 | 1.62e+02 | 4.27e+01 | 3.57e+01 | 1.000 | T |

*Tabla A81. CEC2014, D = 30, perfil 10 × 5000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 2.42e+03 | 1.54e+03 | 6.10e+03 | 4.12e+03 | 5.80e+03 | 4.56e+03 | 1.20e+03 | 2.02e+03 | 0.547 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 6.27e+03 | 2.86e+03 | 7.35e+03 | 7.00e+03 | 7.24e+03 | 6.73e+03 | 3.48e+02 | 1.26e+03 | 1.000 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 2.42e+00 | 2.22e+00 | 2.95e+00 | 2.97e+00 | 2.96e+00 | 3.00e+00 | 3.43e-01 | 3.85e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 2.82e-01 | 2.57e-01 | 4.37e-01 | 3.74e-01 | 4.37e-01 | 3.89e-01 | 9.07e-02 | 8.36e-02 | 0.547 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | 1.79e-01 | 2.05e-01 | 3.12e-01 | 3.63e-01 | 3.18e-01 | 5.19e-01 | 9.51e-02 | 2.82e-01 | 0.237 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 5.96e+00 | 1.18e+01 | 2.09e+01 | 1.78e+01 | 2.07e+01 | 1.80e+01 | 6.70e+00 | 3.09e+00 | 0.547 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.14e+01 | **1.12e+01** | 1.23e+01 | **1.19e+01** | 1.23e+01 | **1.18e+01** | 3.86e-01 | **3.83e-01** | <0.001 | L |
| CEC14_F17: Hybrid Function 1 | **5.20e+04** | 1.49e+05 | **2.03e+05** | 5.58e+05 | **2.43e+05** | 6.76e+05 | **1.36e+05** | 4.36e+05 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **3.70e+04** | 1.35e+05 | **6.31e+04** | 2.36e+05 | **6.51e+04** | 2.40e+05 | **1.73e+04** | 6.13e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **1.55e+01** | 4.44e+01 | **2.84e+01** | 1.20e+03 | **1.83e+02** | 7.76e+03 | **4.43e+02** | 1.27e+04 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | 8.53e+06 | 7.33e+06 | 2.19e+07 | 3.00e+07 | 2.34e+07 | 3.41e+07 | 1.36e+07 | 1.79e+07 | 0.142 | T |
| CEC14_F20: Hybrid Function 4 | **4.53e+04** | 7.11e+04 | **9.88e+04** | 1.34e+05 | **9.72e+04** | 1.32e+05 | **3.32e+04** | 3.15e+04 | 0.008 | W |
| CEC14_F21: Hybrid Function 5 | **2.03e+04** | 6.00e+04 | **7.00e+04** | 3.71e+05 | **9.34e+04** | 6.08e+05 | **6.58e+04** | 6.64e+05 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **5.40e+02** | 2.41e+03 | **1.15e+03** | 4.05e+03 | **1.25e+03** | 4.17e+03 | **4.02e+02** | 1.24e+03 | <0.001 | W |
| CEC14_F23: Composition Function 1 | 2.26e+02 | 2.25e+02 | 2.39e+02 | 2.36e+02 | 2.36e+02 | 2.35e+02 | 5.30e+00 | 5.55e+00 | 1.000 | T |
| CEC14_F24: Composition Function 2 | 2.27e+02 | **2.13e+02** | 2.42e+02 | **2.26e+02** | 2.42e+02 | **2.26e+02** | 5.85e+00 | **4.28e+00** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.11e+02 | **2.08e+02** | 2.23e+02 | **2.15e+02** | 2.22e+02 | **2.15e+02** | 3.59e+00 | **3.71e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 9.81e-02 | 8.13e-02 | 0.961 | T |
| CEC14_F27: Composition Function 5 | 4.18e+02 | 4.25e+02 | 7.26e+02 | 6.41e+02 | 6.86e+02 | 6.49e+02 | 1.38e+02 | 1.57e+02 | 0.547 | T |
| CEC14_F28: Composition Function 6 | **8.06e+02** | 9.13e+02 | **9.37e+02** | 1.04e+03 | **9.41e+02** | 1.08e+03 | **8.02e+01** | 1.66e+02 | <0.001 | W |
| CEC14_F29: Composition Function 7 | 3.77e+04 | 3.02e+04 | 4.09e+05 | 8.48e+05 | 1.35e+06 | 6.32e+06 | 2.01e+06 | 1.14e+07 | 0.961 | T |
| CEC14_F2: Rotated Bent Cigar Function | **1.73e+06** | 2.46e+07 | **1.58e+07** | 2.28e+08 | **1.82e+07** | 2.91e+08 | **1.14e+07** | 2.32e+08 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **4.87e+05** | 2.65e+06 | **8.89e+06** | 5.24e+07 | **1.65e+07** | 7.51e+07 | **1.92e+07** | 9.92e+07 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | 2.06e+03 | 4.88e+03 | 9.87e+03 | 1.50e+04 | 1.17e+04 | 1.50e+04 | 6.39e+03 | 7.15e+03 | 0.572 | T |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | 1.02e+02 | 1.18e+02 | 1.79e+02 | 1.73e+02 | 1.76e+02 | 1.79e+02 | 4.02e+01 | 3.59e+01 | 1.000 | T |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.09e+01 | 2.09e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 5.69e-02 | 5.00e-02 | 0.896 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 1.14e+01 | **8.23e+00** | 1.71e+01 | **1.23e+01** | 1.70e+01 | **1.25e+01** | 3.33e+00 | **1.97e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **1.06e+00** | 1.78e+00 | **1.22e+00** | 4.35e+00 | **1.23e+00** | 4.52e+00 | **1.25e-01** | 1.72e+00 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | **3.12e+01** | 3.32e+01 | **6.01e+01** | 7.41e+01 | **5.86e+01** | 1.01e+02 | **1.49e+01** | 5.55e+01 | 0.013 | W |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 5.22e+01 | 5.05e+01 | 9.22e+01 | 8.78e+01 | 1.05e+02 | 1.11e+02 | 4.12e+01 | 5.81e+01 | 1.000 | T |

*Tabla A82. CEC2014, D = 30, perfil 25 × 2000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 1.38e+03 | 1.06e+03 | 5.95e+03 | 3.21e+03 | 5.45e+03 | 4.34e+03 | 1.87e+03 | 2.26e+03 | 0.632 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 6.07e+03 | **2.34e+03** | 7.25e+03 | **6.76e+03** | 7.20e+03 | **5.46e+03** | 4.00e+02 | **1.95e+03** | 0.012 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 2.20e+00 | 2.55e+00 | 2.90e+00 | 3.16e+00 | 2.93e+00 | 3.10e+00 | 3.27e-01 | 2.54e-01 | 0.289 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 2.65e-01 | 2.60e-01 | 4.24e-01 | 3.91e-01 | 4.48e-01 | 3.96e-01 | 9.98e-02 | 7.00e-02 | 0.261 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | **2.02e-01** | 1.97e-01 | **3.02e-01** | 3.97e-01 | **3.24e-01** | 5.66e-01 | **9.66e-02** | 2.84e-01 | 0.016 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 4.91e+00 | 1.34e+01 | 1.41e+01 | 1.80e+01 | 1.48e+01 | 1.78e+01 | 5.60e+00 | 1.76e+00 | 0.110 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.17e+01 | **1.04e+01** | 1.25e+01 | **1.20e+01** | 1.25e+01 | **1.18e+01** | 4.03e-01 | **5.17e-01** | <0.001 | L |
| CEC14_F17: Hybrid Function 1 | **5.07e+04** | 1.32e+05 | **1.57e+05** | 4.98e+05 | **2.16e+05** | 6.79e+05 | **1.84e+05** | 6.14e+05 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **3.60e+04** | 1.08e+05 | **6.56e+04** | 1.67e+05 | **6.86e+04** | 1.71e+05 | **1.66e+04** | 5.61e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **1.42e+01** | 3.29e+01 | **2.50e+01** | 3.14e+02 | **1.08e+02** | 8.72e+03 | **1.64e+02** | 2.86e+04 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **2.71e+06** | 6.40e+06 | **1.16e+07** | 2.58e+07 | **1.21e+07** | 2.76e+07 | **5.82e+06** | 1.46e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **2.57e+04** | 4.61e+04 | **6.27e+04** | 1.47e+05 | **7.52e+04** | 3.46e+05 | **3.51e+04** | 1.06e+06 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **1.11e+04** | 5.87e+04 | **3.24e+04** | 2.26e+05 | **3.59e+04** | 4.24e+05 | **1.25e+04** | 5.37e+05 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **2.25e+02** | 2.17e+03 | **9.75e+02** | 3.63e+03 | **9.62e+02** | 3.82e+03 | **3.94e+02** | 9.52e+02 | <0.001 | W |
| CEC14_F23: Composition Function 1 | 2.23e+02 | 2.24e+02 | 2.25e+02 | 2.27e+02 | 2.26e+02 | 2.27e+02 | 2.27e+00 | 3.59e+00 | 0.339 | T |
| CEC14_F24: Composition Function 2 | 2.23e+02 | **2.02e+02** | 2.40e+02 | **2.05e+02** | 2.39e+02 | **2.07e+02** | 6.92e+00 | **5.50e+00** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.14e+02 | **2.09e+02** | 2.23e+02 | **2.14e+02** | 2.24e+02 | **2.14e+02** | 6.73e+00 | **3.05e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.28e-01 | 8.65e-02 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 4.03e+02 | **4.42e+02** | 7.31e+02 | **5.84e+02** | 7.10e+02 | **5.93e+02** | 1.18e+02 | **1.50e+02** | <0.001 | L |
| CEC14_F28: Composition Function 6 | **8.19e+02** | 8.76e+02 | **9.16e+02** | 9.54e+02 | **9.38e+02** | 1.00e+03 | **1.12e+02** | 1.19e+02 | 0.039 | W |
| CEC14_F29: Composition Function 7 | **8.16e+03** | 1.79e+04 | **7.33e+04** | 1.11e+06 | **1.62e+05** | 4.25e+06 | **2.13e+05** | 7.92e+06 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **2.77e+04** | 4.31e+07 | **7.84e+04** | 2.53e+08 | **1.18e+05** | 2.96e+08 | **1.03e+05** | 1.99e+08 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **3.72e+05** | 1.29e+06 | **3.99e+06** | 2.65e+07 | **5.50e+06** | 3.67e+07 | **7.00e+06** | 3.20e+07 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | 5.05e+02 | 4.28e+03 | 6.21e+03 | 1.02e+04 | 1.07e+04 | 1.04e+04 | 8.59e+03 | 4.17e+03 | 1.000 | T |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **8.30e+01** | 1.29e+02 | **1.44e+02** | 1.70e+02 | **1.39e+02** | 1.75e+02 | **3.46e+01** | 3.54e+01 | 0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.08e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 5.50e-02 | 3.58e-02 | 0.099 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 1.20e+01 | **8.74e+00** | 1.80e+01 | **1.26e+01** | 1.76e+01 | **1.26e+01** | 2.70e+00 | **2.11e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **1.17e-01** | 1.25e+00 | **3.08e-01** | 3.59e+00 | **3.13e-01** | 4.12e+00 | **1.43e-01** | 2.35e+00 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 2.69e+01 | 3.10e+01 | 5.28e+01 | 5.70e+01 | 5.23e+01 | 8.45e+01 | 1.62e+01 | 5.57e+01 | 0.289 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 3.59e+01 | 3.88e+01 | 8.21e+01 | 8.49e+01 | 8.65e+01 | 1.09e+02 | 2.70e+01 | 5.75e+01 | 1.000 | T |

*Tabla A83. CEC2014, D = 30, perfil 50 × 1000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 1.22e+03 | 1.21e+03 | 6.02e+03 | 2.50e+03 | 4.90e+03 | 3.10e+03 | 2.15e+03 | 1.72e+03 | 0.099 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 2.56e+03 | **1.84e+03** | 7.19e+03 | **6.31e+03** | 7.07e+03 | **5.14e+03** | 9.54e+02 | **2.22e+03** | 0.019 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 2.40e+00 | 2.07e+00 | 3.09e+00 | 3.03e+00 | 3.06e+00 | 3.01e+00 | 3.17e-01 | 3.44e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 2.77e-01 | 1.79e-01 | 4.23e-01 | 3.97e-01 | 4.35e-01 | 4.10e-01 | 8.61e-02 | 7.72e-02 | 1.000 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | 2.10e-01 | 2.06e-01 | 3.29e-01 | 7.15e-01 | 3.25e-01 | 6.21e-01 | 5.64e-02 | 3.30e-01 | 0.099 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | **4.21e+00** | 7.53e+00 | **1.09e+01** | 1.70e+01 | **1.23e+01** | 1.63e+01 | **5.24e+00** | 3.90e+00 | 0.005 | W |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.16e+01 | **9.47e+00** | 1.22e+01 | **1.18e+01** | 1.24e+01 | **1.18e+01** | 4.68e-01 | **7.45e-01** | 0.007 | L |
| CEC14_F17: Hybrid Function 1 | **5.26e+04** | 5.11e+04 | **1.11e+05** | 4.26e+05 | **1.19e+05** | 6.25e+05 | **5.60e+04** | 5.10e+05 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **3.20e+04** | 6.25e+04 | **6.11e+04** | 1.06e+05 | **6.52e+04** | 1.10e+05 | **1.83e+04** | 2.75e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **1.52e+01** | 3.52e+01 | **2.40e+01** | 3.35e+02 | **1.56e+02** | 4.91e+03 | **2.81e+02** | 1.15e+04 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **1.22e+06** | 1.17e+07 | **6.39e+06** | 2.90e+07 | **7.62e+06** | 3.77e+07 | **4.81e+06** | 2.24e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **3.19e+04** | 6.30e+04 | **7.76e+04** | 1.37e+05 | **7.22e+04** | 1.37e+05 | **2.57e+04** | 3.58e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **8.93e+03** | 6.62e+04 | **3.11e+04** | 5.67e+05 | **3.10e+04** | 6.11e+05 | **1.42e+04** | 4.42e+05 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **2.72e+02** | 1.39e+03 | **1.06e+03** | 3.17e+03 | **1.10e+03** | 3.55e+03 | **7.53e+02** | 1.61e+03 | <0.001 | W |
| CEC14_F23: Composition Function 1 | **2.23e+02** | 2.23e+02 | **2.23e+02** | 2.24e+02 | **2.23e+02** | 2.25e+02 | **4.96e-01** | 2.55e+00 | <0.001 | W |
| CEC14_F24: Composition Function 2 | 2.25e+02 | **2.00e+02** | 2.40e+02 | **2.00e+02** | 2.40e+02 | **2.01e+02** | 7.55e+00 | **3.34e-01** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.09e+02 | **2.00e+02** | 2.22e+02 | **2.11e+02** | 2.23e+02 | **2.12e+02** | 7.50e+00 | **3.39e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 9.72e-02 | 1.06e-01 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 4.04e+02 | **4.12e+02** | 7.73e+02 | **5.57e+02** | 7.58e+02 | **5.68e+02** | 1.06e+02 | **6.98e+01** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 8.46e+02 | 8.39e+02 | 9.25e+02 | 9.43e+02 | 9.75e+02 | 1.01e+03 | 1.44e+02 | 2.24e+02 | 1.000 | T |
| CEC14_F29: Composition Function 7 | **3.16e+03** | 1.71e+04 | **1.51e+04** | 1.65e+06 | **5.44e+04** | 4.58e+06 | **1.45e+05** | 8.18e+06 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **2.27e+01** | 1.17e+07 | **8.84e+03** | 2.07e+08 | **1.19e+04** | 2.45e+08 | **8.48e+03** | 1.99e+08 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **5.86e+04** | 5.01e+05 | **1.05e+06** | 2.22e+07 | **1.88e+06** | 2.72e+07 | **1.99e+06** | 2.07e+07 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | 5.15e+02 | 2.83e+03 | 4.81e+03 | 8.90e+03 | 7.45e+03 | 9.08e+03 | 7.50e+03 | 3.88e+03 | 0.176 | T |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **6.83e+01** | 1.03e+02 | **1.38e+02** | 1.57e+02 | **1.28e+02** | 1.63e+02 | **2.74e+01** | 3.26e+01 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.08e+01 | 2.09e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 7.37e-02 | 5.26e-02 | 0.099 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 1.35e+01 | **7.82e+00** | 1.78e+01 | **1.09e+01** | 1.83e+01 | **1.16e+01** | 3.51e+00 | **2.47e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **1.49e-04** | 1.43e+00 | **1.54e-02** | 3.36e+00 | **2.09e-02** | 3.90e+00 | **1.89e-02** | 1.79e+00 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 3.48e+01 | 3.74e+01 | 5.67e+01 | 6.48e+01 | 5.72e+01 | 7.45e+01 | 1.15e+01 | 4.20e+01 | 1.000 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 3.98e+01 | 3.39e+01 | 9.05e+01 | 7.90e+01 | 9.41e+01 | 9.48e+01 | 3.62e+01 | 5.21e+01 | 1.000 | T |

*Tabla A84. CEC2014, D = 30, perfil 100 × 500.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 1.58e+03 | **8.19e+02** | 3.07e+03 | **2.08e+03** | 4.06e+03 | **2.62e+03** | 2.01e+03 | **1.55e+03** | 0.011 | L |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 6.62e+03 | **1.89e+03** | 7.45e+03 | **4.15e+03** | 7.48e+03 | **4.94e+03** | 3.02e+02 | **2.12e+03** | <0.001 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 2.04e+00 | 2.24e+00 | 2.93e+00 | 2.93e+00 | 2.92e+00 | 2.94e+00 | 3.41e-01 | 3.22e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 2.38e-01 | 3.00e-01 | 4.56e-01 | 4.00e-01 | 4.45e-01 | 4.00e-01 | 9.63e-02 | 5.72e-02 | 0.106 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | **2.02e-01** | 2.34e-01 | **3.00e-01** | 3.86e-01 | **3.10e-01** | 5.84e-01 | **9.18e-02** | 3.03e-01 | <0.001 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 7.37e+00 | 8.27e+00 | 1.21e+01 | 1.60e+01 | 1.33e+01 | 1.50e+01 | 5.25e+00 | 4.50e+00 | 0.452 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 9.87e+00 | 1.10e+01 | 1.22e+01 | 1.20e+01 | 1.21e+01 | 1.19e+01 | 6.31e-01 | 3.77e-01 | 0.157 | T |
| CEC14_F17: Hybrid Function 1 | **2.17e+04** | 8.98e+04 | **6.93e+04** | 3.84e+05 | **7.18e+04** | 5.08e+05 | **3.17e+04** | 3.83e+05 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **2.49e+04** | 5.76e+04 | **6.65e+04** | 1.13e+05 | **6.77e+04** | 1.40e+05 | **1.66e+04** | 9.86e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **1.83e+01** | 2.92e+01 | **2.72e+01** | 2.19e+02 | **1.56e+02** | 1.81e+03 | **2.80e+02** | 3.51e+03 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **9.47e+05** | 8.70e+06 | **3.43e+06** | 2.81e+07 | **4.35e+06** | 3.04e+07 | **3.12e+06** | 1.76e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **3.19e+04** | 4.81e+04 | **5.96e+04** | 1.27e+05 | **6.25e+04** | 1.30e+05 | **2.32e+04** | 4.30e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **9.31e+03** | 4.12e+04 | **2.61e+04** | 2.83e+05 | **2.78e+04** | 5.58e+05 | **1.42e+04** | 5.61e+05 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **7.95e+01** | 2.04e+03 | **7.73e+02** | 2.94e+03 | **7.42e+02** | 3.38e+03 | **3.04e+02** | 1.18e+03 | <0.001 | W |
| CEC14_F23: Composition Function 1 | **2.23e+02** | 2.23e+02 | **2.23e+02** | 2.24e+02 | **2.23e+02** | 2.25e+02 | **4.79e-07** | 1.47e+00 | <0.001 | W |
| CEC14_F24: Composition Function 2 | 2.28e+02 | **2.00e+02** | 2.42e+02 | **2.00e+02** | 2.42e+02 | **2.00e+02** | 5.53e+00 | **4.36e-02** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.12e+02 | **2.07e+02** | 2.23e+02 | **2.13e+02** | 2.22e+02 | **2.13e+02** | 5.28e+00 | **3.76e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.07e+02 | 1.10e+02 | 2.53e+01 | 3.05e+01 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 4.03e+02 | **4.49e+02** | 8.03e+02 | **5.82e+02** | 7.77e+02 | **5.98e+02** | 1.10e+02 | **1.58e+02** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 8.36e+02 | 8.48e+02 | 9.43e+02 | 9.43e+02 | 1.00e+03 | 9.87e+02 | 1.96e+02 | 1.50e+02 | 1.000 | T |
| CEC14_F29: Composition Function 7 | **2.87e+03** | 5.82e+03 | **1.09e+04** | 8.82e+05 | **1.66e+04** | 5.44e+06 | **1.82e+04** | 1.09e+07 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **9.11e-01** | 6.43e+06 | **1.45e+02** | 2.32e+08 | **1.46e+03** | 2.44e+08 | **3.21e+03** | 1.42e+08 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **3.85e+04** | 9.69e+05 | **2.44e+05** | 2.14e+07 | **7.31e+05** | 2.91e+07 | **1.37e+06** | 3.05e+07 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **2.50e+01** | 9.94e+02 | **1.05e+03** | 7.50e+03 | **2.39e+03** | 8.04e+03 | **2.62e+03** | 3.27e+03 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **4.04e+00** | 9.86e+01 | **1.32e+02** | 1.63e+02 | **1.18e+02** | 1.58e+02 | **4.03e+01** | 3.00e+01 | 0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | **2.08e+01** | 2.10e+01 | **2.10e+01** | 2.10e+01 | **2.10e+01** | 2.10e+01 | **6.10e-02** | 3.29e-02 | 0.025 | W |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 1.28e+01 | **7.20e+00** | 1.99e+01 | **1.06e+01** | 1.94e+01 | **1.14e+01** | 3.31e+00 | **3.09e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **2.43e-07** | 1.28e+00 | **1.11e-02** | 3.41e+00 | **1.91e-02** | 3.73e+00 | **2.85e-02** | 1.90e+00 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 2.89e+01 | 2.60e+01 | 6.22e+01 | 6.32e+01 | 6.40e+01 | 7.52e+01 | 1.83e+01 | 4.41e+01 | 1.000 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 5.47e+01 | 3.82e+01 | 9.90e+01 | 7.97e+01 | 9.97e+01 | 1.01e+02 | 2.08e+01 | 5.92e+01 | 0.271 | T |

*Tabla A85. CEC2014, D = 30, perfil 200 × 250.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 5.17e+02 | 4.29e+02 | 2.84e+03 | 2.05e+03 | 3.67e+03 | 2.61e+03 | 2.05e+03 | 1.80e+03 | 0.129 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 3.11e+03 | **1.93e+03** | 7.44e+03 | **3.24e+03** | 7.14e+03 | **3.95e+03** | 1.14e+03 | **1.97e+03** | <0.001 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 2.02e+00 | 2.16e+00 | 3.06e+00 | 2.98e+00 | 3.02e+00 | 2.97e+00 | 3.22e-01 | 3.83e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 2.40e-01 | 2.34e-01 | 4.37e-01 | 3.98e-01 | 4.37e-01 | 4.22e-01 | 9.85e-02 | 1.13e-01 | 1.000 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | **1.62e-01** | 2.28e-01 | **3.11e-01** | 6.91e-01 | **3.25e-01** | 6.13e-01 | **8.34e-02** | 2.91e-01 | 0.002 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 4.39e+00 | 7.14e+00 | 1.42e+01 | 1.69e+01 | 1.73e+01 | 1.59e+01 | 9.54e+00 | 4.14e+00 | 1.000 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.03e+01 | 1.07e+01 | 1.22e+01 | 1.17e+01 | 1.21e+01 | 1.17e+01 | 6.52e-01 | 5.10e-01 | 0.124 | T |
| CEC14_F17: Hybrid Function 1 | **1.49e+04** | 9.82e+04 | **7.63e+04** | 3.70e+05 | **1.13e+05** | 4.11e+05 | **1.07e+05** | 2.27e+05 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **3.54e+04** | 5.64e+04 | **6.80e+04** | 1.03e+05 | **6.73e+04** | 1.04e+05 | **1.57e+04** | 2.60e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **1.64e+01** | 2.82e+01 | **2.62e+01** | 1.72e+02 | **7.97e+01** | 4.25e+03 | **1.76e+02** | 8.38e+03 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **3.67e+05** | 4.83e+06 | **2.77e+06** | 2.85e+07 | **3.60e+06** | 2.83e+07 | **2.87e+06** | 1.25e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **1.73e+04** | 6.93e+04 | **6.28e+04** | 1.36e+05 | **6.31e+04** | 1.76e+05 | **3.45e+04** | 1.89e+05 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **3.70e+03** | 3.90e+04 | **2.65e+04** | 4.33e+05 | **2.64e+04** | 4.98e+05 | **1.23e+04** | 4.30e+05 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **6.04e+01** | 1.54e+03 | **7.12e+02** | 3.07e+03 | **6.72e+02** | 3.15e+03 | **3.26e+02** | 7.26e+02 | <0.001 | W |
| CEC14_F23: Composition Function 1 | **2.23e+02** | 2.23e+02 | **2.23e+02** | 2.24e+02 | **2.23e+02** | 2.25e+02 | **9.63e-07** | 2.45e+00 | <0.001 | W |
| CEC14_F24: Composition Function 2 | 2.27e+02 | **2.00e+02** | 2.44e+02 | **2.00e+02** | 2.43e+02 | **2.00e+02** | 7.07e+00 | **2.64e-02** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.05e+02 | **2.07e+02** | 2.23e+02 | **2.12e+02** | 2.23e+02 | **2.13e+02** | 7.69e+00 | **2.70e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.01e+02 | 1.01e+02 | 1.10e+02 | 1.14e+02 | 3.04e+01 | 3.46e+01 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 4.05e+02 | **4.18e+02** | 8.26e+02 | **5.40e+02** | 7.87e+02 | **5.45e+02** | 1.38e+02 | **7.48e+01** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 8.62e+02 | 8.29e+02 | 9.34e+02 | 9.07e+02 | 9.80e+02 | 9.28e+02 | 1.52e+02 | 8.21e+01 | 0.357 | T |
| CEC14_F29: Composition Function 7 | **2.54e+03** | 1.23e+04 | **8.62e+03** | 6.36e+05 | **1.07e+04** | 3.53e+06 | **1.05e+04** | 5.27e+06 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **1.10e+00** | 3.02e+07 | **1.13e+02** | 2.50e+08 | **2.76e+02** | 3.17e+08 | **7.36e+02** | 2.16e+08 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **3.16e+04** | 8.79e+04 | **2.63e+05** | 1.51e+07 | **7.80e+05** | 2.23e+07 | **1.33e+06** | 2.64e+07 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **1.48e+01** | 5.21e+03 | **1.13e+03** | 8.54e+03 | **2.33e+03** | 9.20e+03 | **2.65e+03** | 2.48e+03 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **2.83e-02** | 1.02e+02 | **8.50e+01** | 1.66e+02 | **9.63e+01** | 1.61e+02 | **3.94e+01** | 2.88e+01 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | **2.09e+01** | 2.09e+01 | **2.10e+01** | 2.10e+01 | **2.10e+01** | 2.10e+01 | **5.14e-02** | 4.79e-02 | 0.038 | W |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 1.54e+01 | **7.84e+00** | 1.89e+01 | **1.19e+01** | 1.92e+01 | **1.19e+01** | 2.54e+00 | **2.57e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **5.77e-08** | 2.14e+00 | **9.86e-03** | 4.43e+00 | **1.77e-02** | 4.85e+00 | **2.19e-02** | 2.16e+00 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 3.58e+01 | 3.32e+01 | 6.48e+01 | 6.23e+01 | 6.88e+01 | 6.43e+01 | 2.13e+01 | 2.34e+01 | 1.000 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 5.97e+01 | 3.98e+01 | 1.02e+02 | 8.02e+01 | 1.04e+02 | 1.01e+02 | 2.20e+01 | 5.58e+01 | 0.124 | T |

*Tabla A86. CEC2014, D = 30, perfil 250 × 200.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 8.56e+02 | 6.38e+02 | 1.93e+03 | 2.14e+03 | 2.14e+03 | 2.84e+03 | 1.08e+03 | 1.99e+03 | 1.000 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 2.18e+03 | **1.25e+03** | 6.94e+03 | **2.97e+03** | 6.17e+03 | **3.60e+03** | 1.98e+03 | **2.05e+03** | 0.005 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 2.16e+00 | 9.80e-01 | 2.91e+00 | 2.80e+00 | 2.90e+00 | 2.78e+00 | 3.08e-01 | 5.45e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 2.03e-01 | 2.85e-01 | 3.98e-01 | 4.08e-01 | 4.41e-01 | 4.24e-01 | 1.50e-01 | 9.92e-02 | 1.000 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | **2.05e-01** | 2.23e-01 | **2.88e-01** | 3.83e-01 | **2.95e-01** | 6.03e-01 | **5.61e-02** | 3.43e-01 | 0.010 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 5.02e+00 | 6.44e+00 | 1.72e+01 | 1.75e+01 | 1.81e+01 | 1.61e+01 | 8.99e+00 | 7.33e+00 | 1.000 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 9.06e+00 | 1.03e+01 | 1.19e+01 | 1.18e+01 | 1.17e+01 | 1.18e+01 | 8.66e-01 | 5.42e-01 | 1.000 | T |
| CEC14_F17: Hybrid Function 1 | **1.41e+04** | 1.70e+05 | **7.33e+04** | 7.05e+05 | **1.02e+05** | 7.87e+05 | **8.63e+04** | 5.59e+05 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **4.01e+04** | 4.07e+04 | **7.49e+04** | 1.02e+05 | **7.33e+04** | 1.04e+05 | **1.93e+04** | 2.89e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **1.89e+01** | 2.45e+01 | **2.84e+01** | 3.98e+02 | **1.68e+02** | 6.39e+03 | **3.43e+02** | 1.69e+04 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **2.61e+05** | 9.73e+06 | **1.63e+06** | 3.53e+07 | **2.26e+06** | 3.53e+07 | **2.64e+06** | 1.60e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **1.58e+04** | 6.55e+04 | **5.52e+04** | 1.33e+05 | **6.01e+04** | 1.36e+05 | **2.47e+04** | 4.11e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **8.74e+03** | 5.74e+04 | **2.45e+04** | 3.30e+05 | **2.41e+04** | 4.23e+05 | **9.54e+03** | 3.86e+05 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **3.38e+01** | 1.22e+03 | **6.58e+02** | 2.39e+03 | **7.18e+02** | 2.71e+03 | **3.62e+02** | 9.07e+02 | <0.001 | W |
| CEC14_F23: Composition Function 1 | **2.23e+02** | 2.23e+02 | **2.23e+02** | 2.24e+02 | **2.23e+02** | 2.26e+02 | **0** | 3.77e+00 | <0.001 | W |
| CEC14_F24: Composition Function 2 | 2.25e+02 | **2.00e+02** | 2.46e+02 | **2.00e+02** | 2.45e+02 | **2.00e+02** | 7.40e+00 | **1.79e-02** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.06e+02 | **2.00e+02** | 2.25e+02 | **2.12e+02** | 2.26e+02 | **2.11e+02** | 9.08e+00 | **5.75e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.01e+02 | 1.17e+02 | 1.27e+02 | 3.78e+01 | 4.48e+01 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 4.03e+02 | **4.33e+02** | 8.29e+02 | **5.76e+02** | 8.03e+02 | **5.93e+02** | 1.30e+02 | **8.72e+01** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 8.28e+02 | 8.69e+02 | 1.00e+03 | 9.59e+02 | 1.02e+03 | 1.01e+03 | 1.40e+02 | 1.54e+02 | 1.000 | T |
| CEC14_F29: Composition Function 7 | **2.14e+03** | 8.19e+03 | **7.94e+03** | 7.88e+05 | **8.85e+03** | 3.40e+06 | **5.21e+03** | 4.98e+06 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **6.50e-03** | 3.03e+07 | **1.00e+02** | 3.01e+08 | **1.83e+02** | 6.60e+08 | **2.70e+02** | 9.79e+08 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **9.75e+03** | 1.41e+06 | **4.43e+04** | 2.44e+07 | **1.30e+05** | 2.98e+07 | **2.33e+05** | 2.75e+07 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **3.45e+01** | 2.71e+03 | **6.53e+02** | 1.00e+04 | **3.53e+03** | 1.08e+04 | **7.59e+03** | 4.82e+03 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **4.36e+00** | 8.27e+01 | **7.91e+01** | 1.63e+02 | **8.94e+01** | 1.66e+02 | **3.53e+01** | 3.58e+01 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | **2.08e+01** | 2.08e+01 | **2.10e+01** | 2.10e+01 | **2.10e+01** | 2.10e+01 | **5.14e-02** | 6.25e-02 | 0.002 | W |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 1.54e+01 | **6.26e+00** | 2.04e+01 | **1.10e+01** | 2.10e+01 | **1.11e+01** | 2.93e+00 | **2.35e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **0** | 1.56e+00 | **1.48e-02** | 3.97e+00 | **3.55e-02** | 4.88e+00 | **4.75e-02** | 3.16e+00 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 3.08e+01 | 3.62e+01 | 8.61e+01 | 6.84e+01 | 8.36e+01 | 7.96e+01 | 2.77e+01 | 4.66e+01 | 1.000 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 4.88e+01 | 4.32e+01 | 1.06e+02 | 7.64e+01 | 1.07e+02 | 9.75e+01 | 3.46e+01 | 5.47e+01 | 0.631 | T |

*Tabla A87. CEC2014, D = 30, perfil 500 × 100.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 9.42e+02 | 8.74e+02 | 2.08e+03 | 1.89e+03 | 2.46e+03 | 2.11e+03 | 1.34e+03 | 1.22e+03 | 0.560 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 2.29e+03 | **2.03e+03** | 7.19e+03 | **3.18e+03** | 6.15e+03 | **4.22e+03** | 1.84e+03 | **2.10e+03** | 0.005 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 2.19e+00 | 1.87e+00 | 3.01e+00 | 2.95e+00 | 2.94e+00 | 2.96e+00 | 3.31e-01 | 3.61e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 2.58e-01 | **2.59e-01** | 5.05e-01 | **4.13e-01** | 4.91e-01 | **4.10e-01** | 1.20e-01 | **6.88e-02** | 0.018 | L |
| CEC14_F14: Shifted and Rotated HGBat Function | 1.86e-01 | 2.21e-01 | 3.06e-01 | 3.41e-01 | 3.46e-01 | 5.41e-01 | 1.70e-01 | 3.08e-01 | 0.159 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 7.18e+00 | 5.57e+00 | 1.89e+01 | 1.89e+01 | 2.68e+01 | 2.36e+01 | 2.27e+01 | 2.18e+01 | 1.000 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.05e+01 | 1.04e+01 | 1.18e+01 | 1.17e+01 | 1.17e+01 | 1.16e+01 | 6.67e-01 | 4.72e-01 | 1.000 | T |
| CEC14_F17: Hybrid Function 1 | **2.27e+04** | 1.03e+05 | **6.05e+04** | 7.18e+05 | **7.02e+04** | 6.75e+05 | **3.74e+04** | 4.18e+05 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | 4.01e+04 | 4.81e+04 | 7.99e+04 | 1.05e+05 | 8.25e+04 | 1.01e+05 | 2.62e+04 | 2.98e+04 | 0.159 | T |
| CEC14_F19: Hybrid Function 3 | **1.67e+01** | 2.34e+01 | **2.63e+01** | 1.55e+02 | **1.01e+02** | 2.31e+03 | **1.57e+02** | 4.72e+03 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **2.53e+05** | 6.73e+06 | **7.84e+05** | 2.75e+07 | **1.22e+06** | 3.34e+07 | **1.45e+06** | 2.31e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **2.15e+04** | 7.71e+04 | **5.16e+04** | 1.39e+05 | **5.27e+04** | 1.43e+05 | **2.16e+04** | 4.82e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **7.74e+03** | 5.52e+04 | **2.02e+04** | 2.88e+05 | **2.22e+04** | 4.14e+05 | **8.68e+03** | 4.70e+05 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **2.45e+02** | 1.44e+03 | **7.72e+02** | 2.50e+03 | **8.54e+02** | 2.64e+03 | **4.07e+02** | 8.94e+02 | <0.001 | W |
| CEC14_F23: Composition Function 1 | **2.23e+02** | 2.23e+02 | **2.23e+02** | 2.28e+02 | **2.23e+02** | 2.28e+02 | **0** | 3.82e+00 | <0.001 | W |
| CEC14_F24: Composition Function 2 | 2.24e+02 | **2.00e+02** | 2.44e+02 | **2.00e+02** | 2.45e+02 | **2.00e+02** | 8.43e+00 | **1.62e-02** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.07e+02 | **2.00e+02** | 2.27e+02 | **2.13e+02** | 2.27e+02 | **2.14e+02** | 8.73e+00 | **5.12e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.01e+02 | 1.01e+02 | 1.44e+02 | 1.44e+02 | 5.02e+01 | 5.02e+01 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 4.03e+02 | **4.15e+02** | 8.98e+02 | **6.19e+02** | 8.79e+02 | **6.16e+02** | 1.56e+02 | **7.04e+01** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 8.83e+02 | 8.62e+02 | 9.95e+02 | 9.68e+02 | 1.08e+03 | 9.96e+02 | 1.91e+02 | 1.36e+02 | 0.376 | T |
| CEC14_F29: Composition Function 7 | **1.98e+03** | 3.89e+03 | **1.06e+04** | 1.03e+06 | **1.11e+04** | 6.79e+06 | **6.71e+03** | 1.17e+07 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **6.14e-03** | 2.67e+07 | **7.40e+01** | 3.06e+08 | **2.15e+02** | 7.85e+08 | **4.52e+02** | 1.31e+09 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **1.08e+04** | 1.51e+06 | **2.49e+04** | 2.59e+07 | **7.01e+04** | 2.86e+07 | **1.50e+05** | 1.93e+07 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **1.23e+00** | 5.01e+03 | **4.78e+02** | 1.36e+04 | **2.07e+03** | 1.30e+04 | **4.39e+03** | 3.38e+03 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **3.62e+00** | 9.72e+01 | **7.89e+01** | 1.75e+02 | **9.15e+01** | 1.84e+02 | **3.66e+01** | 4.47e+01 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | **2.09e+01** | 2.09e+01 | **2.10e+01** | 2.10e+01 | **2.10e+01** | 2.10e+01 | **4.89e-02** | 4.82e-02 | 0.003 | W |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 1.51e+01 | **7.68e+00** | 2.15e+01 | **1.19e+01** | 2.18e+01 | **1.25e+01** | 3.24e+00 | **3.07e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **0** | 2.05e+00 | **2.95e-02** | 5.68e+00 | **4.16e-02** | 9.68e+00 | **6.21e-02** | 1.21e+01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 4.88e+01 | 2.86e+01 | 8.86e+01 | 6.72e+01 | 9.24e+01 | 7.97e+01 | 2.61e+01 | 3.96e+01 | 0.133 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 5.07e+01 | 3.66e+01 | 1.29e+02 | 8.64e+01 | 1.24e+02 | 1.13e+02 | 3.66e+01 | 6.20e+01 | 0.376 | T |

*Tabla A88. CEC2014, D = 30, perfil 1000 × 50.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 1.56e+03 | 9.60e+02 | 2.71e+03 | 2.12e+03 | 2.93e+03 | 2.42e+03 | 1.10e+03 | 1.22e+03 | 0.097 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 2.21e+03 | **1.66e+03** | 6.48e+03 | **3.13e+03** | 5.61e+03 | **3.81e+03** | 2.03e+03 | **1.83e+03** | 0.014 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 1.77e+00 | 2.03e+00 | 2.99e+00 | 3.04e+00 | 2.92e+00 | 2.96e+00 | 4.29e-01 | 3.59e-01 | 0.994 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 2.36e-01 | 2.82e-01 | 4.47e-01 | 4.39e-01 | 4.97e-01 | 4.31e-01 | 1.40e-01 | 7.80e-02 | 0.543 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | 2.29e-01 | 2.08e-01 | 3.19e-01 | 3.16e-01 | 4.10e-01 | 7.58e-01 | 2.42e-01 | 1.32e+00 | 0.959 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 8.50e+00 | 9.24e+00 | 4.38e+01 | 2.32e+01 | 6.31e+01 | 1.03e+02 | 7.95e+01 | 3.70e+02 | 0.136 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.02e+01 | 1.05e+01 | 1.20e+01 | 1.18e+01 | 1.18e+01 | 1.17e+01 | 7.03e-01 | 4.89e-01 | 0.984 | T |
| CEC14_F17: Hybrid Function 1 | **1.24e+04** | 1.77e+05 | **4.76e+04** | 7.26e+05 | **5.36e+04** | 1.00e+06 | **3.35e+04** | 9.85e+05 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | 5.24e+04 | 5.61e+04 | 8.02e+04 | 9.32e+04 | 8.36e+04 | 9.38e+04 | 2.48e+04 | 2.31e+04 | 0.416 | T |
| CEC14_F19: Hybrid Function 3 | **1.40e+01** | 2.00e+01 | **2.67e+01** | 1.40e+02 | **1.05e+02** | 1.30e+03 | **2.07e+02** | 3.19e+03 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **4.07e+05** | 4.71e+06 | **7.70e+05** | 3.22e+07 | **9.28e+05** | 3.57e+07 | **5.17e+05** | 2.46e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **1.63e+04** | 8.08e+04 | **4.64e+04** | 1.28e+05 | **4.94e+04** | 1.48e+05 | **2.44e+04** | 8.00e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **5.88e+03** | 2.29e+04 | **1.87e+04** | 3.40e+05 | **2.40e+04** | 6.68e+05 | **1.21e+04** | 8.72e+05 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **1.10e+02** | 1.64e+03 | **9.99e+02** | 2.24e+03 | **1.00e+03** | 2.65e+03 | **5.07e+02** | 9.42e+02 | <0.001 | W |
| CEC14_F23: Composition Function 1 | **2.23e+02** | 2.23e+02 | **2.23e+02** | 2.28e+02 | **2.23e+02** | 2.31e+02 | **0** | 5.74e+00 | <0.001 | W |
| CEC14_F24: Composition Function 2 | 2.29e+02 | **2.00e+02** | 2.47e+02 | **2.00e+02** | 2.48e+02 | **2.00e+02** | 7.99e+00 | **1.06e-02** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.06e+02 | **2.00e+02** | 2.26e+02 | **2.15e+02** | 2.27e+02 | **2.14e+02** | 1.12e+01 | **4.79e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 2.00e+02 | 2.00e+02 | 1.71e+02 | 1.60e+02 | 7.18e+01 | 4.97e+01 | 0.977 | T |
| CEC14_F27: Composition Function 5 | 8.67e+02 | **4.90e+02** | 9.86e+02 | **6.30e+02** | 9.98e+02 | **6.30e+02** | 7.61e+01 | **6.31e+01** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 9.36e+02 | 8.80e+02 | 1.07e+03 | 1.04e+03 | 1.17e+03 | 1.08e+03 | 2.34e+02 | 1.91e+02 | 0.727 | T |
| CEC14_F29: Composition Function 7 | **1.75e+03** | 9.04e+03 | **8.20e+03** | 2.04e+06 | **8.50e+03** | 7.86e+06 | **4.57e+03** | 1.21e+07 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **2.04e-04** | 1.05e+08 | **4.32e+02** | 5.92e+08 | **7.94e+02** | 1.14e+09 | **8.88e+02** | 1.28e+09 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **1.17e+04** | 2.30e+06 | **3.62e+04** | 2.90e+07 | **1.03e+05** | 3.79e+07 | **2.08e+05** | 3.49e+07 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **1.49e+00** | 6.51e+03 | **2.03e+03** | 1.71e+04 | **4.32e+03** | 1.80e+04 | **8.01e+03** | 5.69e+03 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **9.31e-02** | 9.46e+01 | **7.96e+01** | 1.81e+02 | **9.12e+01** | 1.97e+02 | **4.29e+01** | 5.86e+01 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | **2.07e+01** | 2.09e+01 | **2.10e+01** | 2.10e+01 | **2.09e+01** | 2.10e+01 | **7.32e-02** | 4.21e-02 | <0.001 | W |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 2.04e+01 | **7.55e+00** | 2.55e+01 | **1.17e+01** | 2.51e+01 | **1.24e+01** | 2.49e+00 | **3.44e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **0** | 1.32e+00 | **2.95e-02** | 6.34e+00 | **2.21e-01** | 8.30e+00 | **5.51e-01** | 7.20e+00 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 4.78e+01 | **4.85e+01** | 9.85e+01 | **6.78e+01** | 1.02e+02 | **8.06e+01** | 2.29e+01 | **3.63e+01** | <0.001 | L |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 7.56e+01 | **4.31e+01** | 1.44e+02 | **8.50e+01** | 1.43e+02 | **9.66e+01** | 3.64e+01 | **4.48e+01** | <0.001 | L |

*Tabla A89. CEC2014, D = 30, perfil 2000 × 25.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 1.53e+03 | **9.99e+02** | 3.06e+03 | **2.09e+03** | 3.10e+03 | **2.24e+03** | 7.84e+02 | **8.61e+02** | <0.001 | L |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 2.01e+03 | **1.56e+03** | 4.28e+03 | **2.94e+03** | 5.08e+03 | **3.34e+03** | 1.92e+03 | **1.43e+03** | <0.001 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 2.13e+00 | 1.60e-01 | 3.12e+00 | 2.95e+00 | 3.09e+00 | 2.84e+00 | 3.24e-01 | 6.27e-01 | 0.234 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 2.58e-01 | 3.55e-01 | 4.62e-01 | 5.08e-01 | 5.10e-01 | 5.89e-01 | 1.68e-01 | 3.76e-01 | 0.756 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | **2.14e-01** | 2.57e-01 | **3.15e-01** | 6.39e-01 | **3.38e-01** | 4.98e+00 | **1.16e-01** | 8.19e+00 | 0.047 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 2.09e+01 | 7.62e+00 | 1.09e+02 | 1.17e+02 | 2.40e+02 | 3.42e+02 | 3.70e+02 | 6.94e+02 | 0.756 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.10e+01 | 1.11e+01 | 1.19e+01 | 1.19e+01 | 1.20e+01 | 1.18e+01 | 5.22e-01 | 3.69e-01 | 0.329 | T |
| CEC14_F17: Hybrid Function 1 | **2.82e+04** | 6.54e+04 | **6.06e+04** | 7.18e+05 | **1.20e+05** | 1.29e+06 | **1.33e+05** | 1.72e+06 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | 5.72e+04 | 4.35e+04 | 9.15e+04 | 9.51e+04 | 9.59e+04 | 9.82e+04 | 2.54e+04 | 3.40e+04 | 0.971 | T |
| CEC14_F19: Hybrid Function 3 | **2.22e+01** | 2.43e+01 | **3.35e+01** | 2.08e+02 | **1.89e+02** | 2.31e+03 | **3.19e+02** | 3.66e+03 | 0.005 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **4.00e+05** | 7.32e+06 | **1.32e+06** | 5.20e+07 | **3.54e+06** | 6.39e+07 | **5.05e+06** | 4.33e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **3.36e+04** | 6.79e+04 | **7.50e+04** | 1.18e+05 | **7.99e+04** | 1.53e+05 | **3.42e+04** | 1.55e+05 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **3.17e+03** | 9.23e+04 | **3.26e+04** | 5.83e+05 | **4.58e+04** | 1.19e+06 | **6.26e+04** | 1.36e+06 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **5.87e+01** | 7.61e+02 | **1.63e+03** | 2.46e+03 | **1.66e+03** | 2.43e+03 | **8.18e+02** | 9.67e+02 | 0.020 | W |
| CEC14_F23: Composition Function 1 | **2.23e+02** | 2.26e+02 | **2.23e+02** | 2.37e+02 | **2.24e+02** | 2.35e+02 | **3.60e+00** | 5.25e+00 | <0.001 | W |
| CEC14_F24: Composition Function 2 | 2.29e+02 | **2.00e+02** | 2.50e+02 | **2.00e+02** | 2.54e+02 | **2.00e+02** | 1.89e+01 | **1.19e-02** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.08e+02 | **2.00e+02** | 2.25e+02 | **2.17e+02** | 2.30e+02 | **2.15e+02** | 1.52e+01 | **6.91e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 2.00e+02 | 2.00e+02 | 1.85e+02 | 1.64e+02 | 6.56e+01 | 4.86e+01 | 0.053 | T |
| CEC14_F27: Composition Function 5 | 4.14e+02 | **5.48e+02** | 1.11e+03 | **6.95e+02** | 1.11e+03 | **7.04e+02** | 1.56e+02 | **7.76e+01** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 9.69e+02 | 8.55e+02 | 1.48e+03 | 1.21e+03 | 1.55e+03 | 1.25e+03 | 5.14e+02 | 2.78e+02 | 0.080 | T |
| CEC14_F29: Composition Function 7 | **2.21e+03** | 2.38e+04 | **9.28e+03** | 4.74e+06 | **7.34e+05** | 1.38e+07 | **3.02e+06** | 2.41e+07 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **9.28e-01** | 1.30e+07 | **1.69e+04** | 2.48e+09 | **1.42e+07** | 3.56e+09 | **7.76e+07** | 3.46e+09 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **1.09e+04** | 1.18e+05 | **1.33e+05** | 3.77e+07 | **3.62e+05** | 5.30e+07 | **6.69e+05** | 6.08e+07 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **6.48e+01** | 8.56e+03 | **1.11e+04** | 2.40e+04 | **1.63e+04** | 2.43e+04 | **1.28e+04** | 8.05e+03 | 0.019 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **7.99e+00** | 1.29e+02 | **8.77e+01** | 2.67e+02 | **1.12e+02** | 3.01e+02 | **7.08e+01** | 2.04e+02 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | **2.08e+01** | 2.09e+01 | **2.09e+01** | 2.10e+01 | **2.09e+01** | 2.10e+01 | **7.18e-02** | 5.25e-02 | <0.001 | W |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 2.44e+01 | **8.69e+00** | 2.99e+01 | **1.24e+01** | 3.04e+01 | **1.27e+01** | 3.37e+00 | **2.38e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **0** | 2.18e+00 | **6.75e-02** | 1.80e+01 | **1.25e+00** | 3.17e+01 | **3.61e+00** | 3.18e+01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 7.96e+01 | **4.76e+01** | 1.45e+02 | **8.11e+01** | 1.43e+02 | **8.87e+01** | 3.63e+01 | **2.54e+01** | <0.001 | L |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 1.12e+02 | **7.39e+01** | 1.69e+02 | **1.12e+02** | 1.78e+02 | **1.19e+02** | 4.27e+01 | **3.75e+01** | <0.001 | L |

*Tabla A90. CEC2014, D = 30, perfil 5000 × 10.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 6.94e+03 | 9.11e+03 | 1.32e+04 | 1.32e+04 | 1.27e+04 | 1.28e+04 | 1.56e+03 | 1.27e+03 | 1.000 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 1.27e+04 | 1.25e+04 | 1.39e+04 | 1.40e+04 | 1.39e+04 | 1.39e+04 | 4.22e+02 | 5.59e+02 | 1.000 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 3.34e+00 | 2.71e+00 | 4.05e+00 | 4.04e+00 | 4.00e+00 | 3.94e+00 | 3.06e-01 | 4.00e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 4.43e-01 | **3.85e-01** | 8.27e-01 | **6.35e-01** | 1.13e+00 | **7.75e-01** | 5.78e-01 | **5.12e-01** | 0.002 | L |
| CEC14_F14: Shifted and Rotated HGBat Function | 1.50e+01 | **8.12e+00** | 2.97e+01 | **2.22e+01** | 2.89e+01 | **2.18e+01** | 7.45e+00 | **7.42e+00** | 0.023 | L |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 7.48e+02 | **1.80e+02** | 4.20e+03 | **1.13e+03** | 4.59e+03 | **1.56e+03** | 2.98e+03 | **1.28e+03** | <0.001 | L |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 2.11e+01 | 2.10e+01 | 2.21e+01 | 2.23e+01 | 2.21e+01 | 2.22e+01 | 4.05e-01 | 4.98e-01 | 1.000 | T |
| CEC14_F17: Hybrid Function 1 | 3.16e+06 | 2.95e+06 | 7.54e+06 | 9.46e+06 | 8.08e+06 | 9.66e+06 | 4.28e+06 | 5.26e+06 | 1.000 | T |
| CEC14_F18: Hybrid Function 2 | **3.64e+05** | 1.87e+06 | **1.10e+06** | 4.92e+06 | **1.34e+06** | 6.03e+06 | **7.31e+05** | 4.12e+06 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | 1.47e+03 | 1.57e+03 | 9.25e+03 | 9.27e+03 | 3.10e+04 | 5.96e+04 | 4.82e+04 | 1.62e+05 | 1.000 | T |
| CEC14_F1: Rotated High Conditioned Elliptic Function | 6.65e+07 | 5.38e+07 | 1.47e+08 | 1.54e+08 | 1.57e+08 | 1.50e+08 | 5.54e+07 | 5.03e+07 | 1.000 | T |
| CEC14_F20: Hybrid Function 4 | **1.33e+05** | 1.48e+05 | **3.64e+05** | 4.30e+08 | **1.18e+08** | 1.26e+09 | **3.76e+08** | 1.89e+09 | 0.009 | W |
| CEC14_F21: Hybrid Function 5 | 1.74e+06 | 6.26e+05 | 1.21e+07 | 1.52e+07 | 1.55e+07 | 1.87e+07 | 1.50e+07 | 1.45e+07 | 1.000 | T |
| CEC14_F22: Hybrid Function 6 | **3.02e+03** | 3.94e+03 | **4.61e+03** | 5.22e+03 | **4.50e+03** | 5.36e+03 | **9.34e+02** | 9.79e+02 | 0.020 | W |
| CEC14_F23: Composition Function 1 | 2.46e+02 | **2.48e+02** | 2.66e+02 | **2.58e+02** | 2.66e+02 | **2.58e+02** | 8.97e+00 | **4.92e+00** | 0.003 | L |
| CEC14_F24: Composition Function 2 | 3.26e+02 | **3.15e+02** | 3.56e+02 | **3.34e+02** | 3.57e+02 | **3.36e+02** | 1.20e+01 | **9.92e+00** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.52e+02 | **2.39e+02** | 2.64e+02 | **2.52e+02** | 2.65e+02 | **2.53e+02** | 9.83e+00 | **8.01e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.01e+02 | 1.01e+02 | 1.01e+02 | 1.01e+02 | 7.41e-01 | 7.30e-01 | 0.713 | T |
| CEC14_F27: Composition Function 5 | 1.33e+03 | **1.25e+03** | 1.50e+03 | **1.38e+03** | 1.49e+03 | **1.40e+03** | 9.02e+01 | **9.44e+01** | 0.006 | L |
| CEC14_F28: Composition Function 6 | **1.82e+03** | 2.37e+03 | **2.61e+03** | 4.05e+03 | **2.95e+03** | 4.13e+03 | **9.28e+02** | 1.08e+03 | <0.001 | W |
| CEC14_F29: Composition Function 7 | 2.13e+07 | 2.21e+07 | 1.90e+08 | 2.28e+08 | 1.82e+08 | 2.49e+08 | 7.84e+07 | 1.11e+08 | 0.366 | T |
| CEC14_F2: Rotated Bent Cigar Function | 5.23e+09 | 3.85e+09 | 1.03e+10 | 8.64e+09 | 1.00e+10 | 8.81e+09 | 2.38e+09 | 2.94e+09 | 1.000 | T |
| CEC14_F30: Composition Function 8 | **2.29e+08** | 3.67e+08 | **8.06e+08** | 1.38e+09 | **9.19e+08** | 1.80e+09 | **5.51e+08** | 1.20e+09 | 0.050 | W |
| CEC14_F3: Rotated Discus Function | 5.16e+04 | 4.30e+04 | 8.03e+04 | 6.68e+04 | 8.04e+04 | 6.92e+04 | 1.45e+04 | 1.55e+04 | 0.074 | T |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | 8.60e+02 | **4.61e+02** | 1.25e+03 | **9.83e+02** | 1.31e+03 | **9.82e+02** | 2.67e+02 | **2.49e+02** | 0.001 | L |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.12e+01 | 2.10e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 3.46e-02 | 4.65e-02 | 1.000 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 3.92e+01 | 3.54e+01 | 4.72e+01 | 4.37e+01 | 4.74e+01 | 4.45e+01 | 4.64e+00 | 4.91e+00 | 0.247 | T |
| CEC14_F7: Shifted and Rotated Griewank’s Function | 5.96e+01 | 3.29e+01 | 1.17e+02 | 8.65e+01 | 1.11e+02 | 8.70e+01 | 3.05e+01 | 2.77e+01 | 0.062 | T |
| CEC14_F8: Shifted Rastrigin’s Function | 2.39e+02 | 2.28e+02 | 2.90e+02 | 3.52e+02 | 2.99e+02 | 3.44e+02 | 3.76e+01 | 7.04e+01 | 0.130 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 3.05e+02 | 2.91e+02 | 3.88e+02 | 3.81e+02 | 3.92e+02 | 3.86e+02 | 5.84e+01 | 4.98e+01 | 1.000 | T |

*Tabla A91. CEC2014, D = 50, perfil 10 × 5000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 5.68e+03 | 5.25e+03 | 1.21e+04 | 1.25e+04 | 1.13e+04 | 1.08e+04 | 2.55e+03 | 3.32e+03 | 1.000 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 5.05e+03 | 7.12e+03 | 1.41e+04 | 1.36e+04 | 1.36e+04 | 1.25e+04 | 1.79e+03 | 2.29e+03 | 0.106 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 3.35e+00 | 3.55e+00 | 3.97e+00 | 4.06e+00 | 4.00e+00 | 4.06e+00 | 3.79e-01 | 2.67e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 3.80e-01 | 4.12e-01 | 5.71e-01 | 6.14e-01 | 5.78e-01 | 6.30e-01 | 9.11e-02 | 1.08e-01 | 0.761 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | **2.44e-01** | 3.13e-01 | **3.54e-01** | 4.16e-01 | **3.71e-01** | 1.78e+00 | **8.55e-02** | 3.06e+00 | 0.029 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 6.53e+01 | 4.03e+01 | 1.27e+02 | 9.67e+01 | 1.79e+02 | 1.53e+02 | 1.48e+02 | 1.74e+02 | 0.112 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 2.09e+01 | **2.11e+01** | 2.24e+01 | **2.17e+01** | 2.23e+01 | **2.18e+01** | 4.73e-01 | **4.41e-01** | <0.001 | L |
| CEC14_F17: Hybrid Function 1 | **6.90e+05** | 1.55e+06 | **2.19e+06** | 4.69e+06 | **2.29e+06** | 5.02e+06 | **9.34e+05** | 2.72e+06 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **8.16e+04** | 5.40e+05 | **1.31e+05** | 1.11e+06 | **1.34e+05** | 1.11e+06 | **2.38e+04** | 3.57e+05 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **5.00e+01** | 3.57e+02 | **1.87e+02** | 2.53e+03 | **1.07e+03** | 1.60e+04 | **1.69e+03** | 3.02e+04 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **1.71e+07** | 2.21e+07 | **4.56e+07** | 8.23e+07 | **4.66e+07** | 8.22e+07 | **1.90e+07** | 3.32e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **1.29e+05** | 1.50e+05 | **1.83e+05** | 2.53e+05 | **1.88e+05** | 5.04e+06 | **3.27e+04** | 1.75e+07 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **4.57e+05** | 1.34e+06 | **1.97e+06** | 4.20e+06 | **2.56e+06** | 5.48e+06 | **1.97e+06** | 4.14e+06 | 0.006 | W |
| CEC14_F22: Hybrid Function 6 | **1.13e+03** | 2.79e+03 | **3.17e+03** | 5.06e+03 | **3.21e+03** | 4.98e+03 | **9.69e+02** | 1.21e+03 | <0.001 | W |
| CEC14_F23: Composition Function 1 | 2.38e+02 | **2.37e+02** | 2.43e+02 | **2.38e+02** | 2.43e+02 | **2.39e+02** | 3.89e+00 | **2.06e+00** | <0.001 | L |
| CEC14_F24: Composition Function 2 | 3.04e+02 | **2.69e+02** | 3.24e+02 | **2.97e+02** | 3.21e+02 | **2.90e+02** | 7.79e+00 | **1.27e+01** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.32e+02 | **2.26e+02** | 2.54e+02 | **2.37e+02** | 2.53e+02 | **2.37e+02** | 1.11e+01 | **5.87e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.01e+02 | 1.01e+02 | 1.21e+02 | 1.18e+02 | 4.14e+01 | 3.85e+01 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 1.02e+03 | **9.08e+02** | 1.30e+03 | **1.11e+03** | 1.29e+03 | **1.11e+03** | 1.22e+02 | **1.12e+02** | <0.001 | L |
| CEC14_F28: Composition Function 6 | **1.38e+03** | 1.69e+03 | **1.62e+03** | 2.42e+03 | **1.71e+03** | 2.65e+03 | **3.10e+02** | 8.58e+02 | <0.001 | W |
| CEC14_F29: Composition Function 7 | 9.93e+05 | 2.29e+06 | 1.52e+07 | 2.87e+07 | 1.95e+07 | 5.64e+07 | 1.61e+07 | 5.99e+07 | 0.217 | T |
| CEC14_F2: Rotated Bent Cigar Function | **6.03e+08** | 7.12e+08 | **1.18e+09** | 2.57e+09 | **1.20e+09** | 2.91e+09 | **3.45e+08** | 1.66e+09 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **3.22e+07** | 1.20e+08 | **1.33e+08** | 3.85e+08 | **1.33e+08** | 4.34e+08 | **7.65e+07** | 3.08e+08 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | 4.34e+04 | **2.54e+04** | 6.33e+04 | **4.77e+04** | 6.41e+04 | **4.70e+04** | 1.61e+04 | **1.12e+04** | 0.001 | L |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | 3.11e+02 | 1.68e+02 | 4.56e+02 | 3.99e+02 | 4.75e+02 | 4.15e+02 | 1.00e+02 | 1.35e+02 | 0.543 | T |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.11e+01 | 2.11e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 3.40e-02 | 4.25e-02 | 1.000 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 3.34e+01 | **2.44e+01** | 3.90e+01 | **3.13e+01** | 3.91e+01 | **3.15e+01** | 3.74e+00 | **3.53e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | 6.71e+00 | 6.67e+00 | 1.36e+01 | 2.02e+01 | 1.48e+01 | 2.34e+01 | 6.70e+00 | 1.46e+01 | 0.073 | T |
| CEC14_F8: Shifted Rastrigin’s Function | 1.24e+02 | 8.71e+01 | 1.71e+02 | 1.67e+02 | 1.74e+02 | 1.98e+02 | 3.27e+01 | 8.31e+01 | 1.000 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 1.82e+02 | 1.48e+02 | 2.34e+02 | 2.43e+02 | 2.46e+02 | 2.72e+02 | 5.11e+01 | 9.66e+01 | 1.000 | T |

*Tabla A92. CEC2014, D = 50, perfil 25 × 2000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 3.91e+03 | 3.65e+03 | 1.26e+04 | 7.29e+03 | 1.12e+04 | 8.96e+03 | 3.25e+03 | 3.49e+03 | 0.243 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 7.07e+03 | **4.80e+03** | 1.41e+04 | **1.36e+04** | 1.38e+04 | **1.23e+04** | 1.34e+03 | **3.01e+03** | 0.018 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 3.65e+00 | 2.32e+00 | 4.13e+00 | 3.97e+00 | 4.14e+00 | 3.91e+00 | 2.82e-01 | 4.62e-01 | 0.311 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | **3.26e-01** | 5.31e-01 | **5.73e-01** | 6.30e-01 | **5.63e-01** | 6.56e-01 | **1.08e-01** | 8.64e-02 | 0.033 | W |
| CEC14_F14: Shifted and Rotated HGBat Function | **2.64e-01** | 3.32e-01 | **3.74e-01** | 4.13e-01 | **4.20e-01** | 7.46e-01 | **1.49e-01** | 5.69e-01 | 0.011 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 4.68e+01 | 3.12e+01 | 6.71e+01 | 5.21e+01 | 7.73e+01 | 1.22e+02 | 2.87e+01 | 1.71e+02 | 0.399 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 2.12e+01 | 2.09e+01 | 2.21e+01 | 2.19e+01 | 2.21e+01 | 2.18e+01 | 5.12e-01 | 5.23e-01 | 0.209 | T |
| CEC14_F17: Hybrid Function 1 | **3.97e+05** | 9.30e+05 | **1.27e+06** | 3.10e+06 | **1.27e+06** | 3.69e+06 | **5.31e+05** | 2.70e+06 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **7.80e+04** | 2.51e+05 | **1.26e+05** | 6.01e+05 | **1.27e+05** | 6.62e+05 | **2.74e+04** | 2.64e+05 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **3.80e+01** | 2.71e+02 | **6.60e+01** | 1.45e+03 | **1.08e+03** | 1.39e+04 | **2.09e+03** | 3.23e+04 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **6.50e+06** | 2.48e+07 | **1.74e+07** | 6.01e+07 | **2.13e+07** | 6.81e+07 | **8.87e+06** | 4.11e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **1.11e+05** | 1.62e+05 | **1.60e+05** | 2.68e+05 | **1.70e+05** | 1.35e+07 | **3.71e+04** | 6.26e+07 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **9.46e+04** | 9.47e+05 | **9.84e+05** | 3.35e+06 | **1.11e+06** | 3.83e+06 | **7.02e+05** | 2.34e+06 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **1.45e+03** | 2.56e+03 | **2.36e+03** | 4.82e+03 | **2.50e+03** | 4.89e+03 | **7.08e+02** | 1.33e+03 | <0.001 | W |
| CEC14_F23: Composition Function 1 | 2.36e+02 | **2.36e+02** | 2.37e+02 | **2.36e+02** | 2.37e+02 | **2.36e+02** | 1.14e+00 | **2.35e-01** | 0.013 | L |
| CEC14_F24: Composition Function 2 | 3.00e+02 | **2.43e+02** | 3.14e+02 | **2.64e+02** | 3.14e+02 | **2.63e+02** | 6.99e+00 | **5.77e+00** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.27e+02 | **2.20e+02** | 2.55e+02 | **2.31e+02** | 2.54e+02 | **2.31e+02** | 1.10e+01 | **6.24e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.01e+02 | 1.01e+02 | 1.11e+02 | 1.11e+02 | 3.10e+01 | 3.10e+01 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 1.06e+03 | **7.42e+02** | 1.32e+03 | **9.77e+02** | 1.30e+03 | **9.88e+02** | 1.22e+02 | **1.10e+02** | <0.001 | L |
| CEC14_F28: Composition Function 6 | **1.26e+03** | 1.51e+03 | **1.53e+03** | 1.90e+03 | **1.56e+03** | 2.21e+03 | **2.42e+02** | 6.70e+02 | <0.001 | W |
| CEC14_F29: Composition Function 7 | **3.23e+05** | 4.34e+05 | **3.85e+06** | 2.38e+07 | **4.94e+06** | 3.92e+07 | **4.51e+06** | 5.37e+07 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **3.11e+07** | 3.86e+08 | **1.14e+08** | 2.04e+09 | **1.62e+08** | 2.13e+09 | **1.38e+08** | 1.26e+09 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **1.32e+07** | 1.99e+07 | **4.45e+07** | 1.77e+08 | **4.65e+07** | 2.22e+08 | **2.70e+07** | 1.29e+08 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | 2.54e+04 | **2.32e+04** | 5.46e+04 | **3.58e+04** | 5.59e+04 | **3.75e+04** | 2.26e+04 | **8.75e+03** | 0.001 | L |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | 1.85e+02 | 1.88e+02 | 2.95e+02 | 3.17e+02 | 3.07e+02 | 3.29e+02 | 7.88e+01 | 1.09e+02 | 1.000 | T |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.10e+01 | 2.11e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 4.67e-02 | 4.01e-02 | 1.000 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 3.06e+01 | **1.99e+01** | 3.85e+01 | **2.85e+01** | 3.86e+01 | **2.79e+01** | 3.63e+00 | **3.69e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **1.30e+00** | 5.82e+00 | **2.40e+00** | 1.49e+01 | **2.59e+00** | 1.90e+01 | **9.32e-01** | 1.26e+01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 1.07e+02 | 8.57e+01 | 1.49e+02 | 1.60e+02 | 1.54e+02 | 1.72e+02 | 2.52e+01 | 6.94e+01 | 1.000 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 1.46e+02 | 1.29e+02 | 2.00e+02 | 1.76e+02 | 2.06e+02 | 2.04e+02 | 3.26e+01 | 8.46e+01 | 0.274 | T |

*Tabla A93. CEC2014, D = 50, perfil 50 × 1000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 3.78e+03 | 3.28e+03 | 1.21e+04 | 6.82e+03 | 1.08e+04 | 8.24e+03 | 3.19e+03 | 3.49e+03 | 0.088 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 1.31e+04 | **4.78e+03** | 1.40e+04 | **1.09e+04** | 1.40e+04 | **1.03e+04** | 3.87e+02 | **3.74e+03** | 0.009 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 3.39e+00 | 3.21e+00 | 3.99e+00 | 4.15e+00 | 3.97e+00 | 4.14e+00 | 3.01e-01 | 3.37e-01 | 0.172 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 4.14e-01 | 4.40e-01 | 6.11e-01 | 6.64e-01 | 6.04e-01 | 6.59e-01 | 9.41e-02 | 1.25e-01 | 0.481 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | **2.62e-01** | 2.74e-01 | **3.48e-01** | 3.91e-01 | **3.62e-01** | 8.88e-01 | **9.78e-02** | 1.57e+00 | 0.046 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 3.20e+01 | 3.05e+01 | 5.39e+01 | 6.56e+01 | 5.57e+01 | 9.69e+01 | 1.29e+01 | 9.92e+01 | 0.479 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 2.11e+01 | **2.03e+01** | 2.22e+01 | **2.17e+01** | 2.22e+01 | **2.16e+01** | 4.70e-01 | **4.73e-01** | <0.001 | L |
| CEC14_F17: Hybrid Function 1 | **2.42e+05** | 9.72e+05 | **6.64e+05** | 3.09e+06 | **8.54e+05** | 3.44e+06 | **5.05e+05** | 2.24e+06 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **8.50e+04** | 2.06e+05 | **1.22e+05** | 2.90e+05 | **1.26e+05** | 3.59e+05 | **2.50e+04** | 1.83e+05 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **3.27e+01** | 1.50e+02 | **5.31e+01** | 2.22e+03 | **2.29e+02** | 2.70e+04 | **4.92e+02** | 7.57e+04 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **4.29e+06** | 2.10e+07 | **1.07e+07** | 5.21e+07 | **1.23e+07** | 5.84e+07 | **6.28e+06** | 2.79e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **1.02e+05** | 1.64e+05 | **1.58e+05** | 2.26e+05 | **1.54e+05** | 2.94e+05 | **3.46e+04** | 3.76e+05 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **1.05e+05** | 4.59e+05 | **5.45e+05** | 2.63e+06 | **6.92e+05** | 3.17e+06 | **5.61e+05** | 2.70e+06 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **1.53e+03** | 2.80e+03 | **2.45e+03** | 4.88e+03 | **2.57e+03** | 5.03e+03 | **7.38e+02** | 1.07e+03 | <0.001 | W |
| CEC14_F23: Composition Function 1 | 2.35e+02 | 2.36e+02 | 2.36e+02 | 2.36e+02 | 2.36e+02 | 2.36e+02 | 1.51e+00 | 1.34e-01 | 0.099 | T |
| CEC14_F24: Composition Function 2 | 2.97e+02 | **2.02e+02** | 3.11e+02 | **2.05e+02** | 3.11e+02 | **2.10e+02** | 8.46e+00 | **1.28e+01** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.31e+02 | **2.18e+02** | 2.54e+02 | **2.29e+02** | 2.54e+02 | **2.29e+02** | 1.05e+01 | **5.02e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.01e+02 | 1.01e+02 | 1.01e+02 | 1.24e+02 | 1.21e+02 | 4.32e+01 | 4.09e+01 | 0.632 | T |
| CEC14_F27: Composition Function 5 | 1.18e+03 | **7.79e+02** | 1.37e+03 | **9.27e+02** | 1.38e+03 | **9.10e+02** | 1.15e+02 | **7.67e+01** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 1.25e+03 | 1.45e+03 | 1.67e+03 | 1.99e+03 | 1.78e+03 | 2.06e+03 | 4.94e+02 | 5.02e+02 | 0.147 | T |
| CEC14_F29: Composition Function 7 | **6.88e+04** | 1.31e+06 | **5.57e+05** | 1.16e+07 | **2.17e+06** | 3.25e+07 | **7.79e+06** | 4.33e+07 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **9.02e+05** | 7.54e+08 | **6.26e+06** | 1.72e+09 | **8.46e+06** | 2.15e+09 | **9.04e+06** | 1.10e+09 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **3.81e+06** | 1.66e+07 | **9.53e+06** | 1.43e+08 | **1.24e+07** | 1.65e+08 | **7.12e+06** | 1.05e+08 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | 8.32e+03 | 1.70e+04 | 4.03e+04 | 3.21e+04 | 3.89e+04 | 3.40e+04 | 1.66e+04 | 1.11e+04 | 0.632 | T |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **1.45e+02** | 1.55e+02 | **2.20e+02** | 3.02e+02 | **2.26e+02** | 3.13e+02 | **4.78e+01** | 1.09e+02 | 0.025 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.11e+01 | 2.11e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 4.10e-02 | 4.21e-02 | 0.947 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 3.20e+01 | **1.97e+01** | 3.95e+01 | **2.65e+01** | 3.96e+01 | **2.61e+01** | 3.61e+00 | **3.24e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **4.22e-01** | 7.09e+00 | **1.06e+00** | 1.64e+01 | **1.27e+00** | 2.03e+01 | **8.62e-01** | 1.48e+01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 8.88e+01 | 1.03e+02 | 1.54e+02 | 1.38e+02 | 1.50e+02 | 1.63e+02 | 2.70e+01 | 8.19e+01 | 0.632 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 1.36e+02 | 9.82e+01 | 2.20e+02 | 1.88e+02 | 2.25e+02 | 2.22e+02 | 4.69e+01 | 1.07e+02 | 0.165 | T |

*Tabla A94. CEC2014, D = 50, perfil 100 × 500.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 3.42e+03 | 3.79e+03 | 9.12e+03 | 5.24e+03 | 9.18e+03 | 7.08e+03 | 3.97e+03 | 3.75e+03 | 0.524 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 6.43e+03 | **5.31e+03** | 1.41e+04 | **7.22e+03** | 1.39e+04 | **8.87e+03** | 1.45e+03 | **3.58e+03** | <0.001 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 3.38e+00 | 3.43e+00 | 3.96e+00 | 4.03e+00 | 3.97e+00 | 4.04e+00 | 3.30e-01 | 3.40e-01 | 0.929 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | **4.38e-01** | 5.40e-01 | **5.89e-01** | 6.97e-01 | **5.81e-01** | 6.97e-01 | **9.22e-02** | 8.47e-02 | <0.001 | W |
| CEC14_F14: Shifted and Rotated HGBat Function | **2.63e-01** | 2.80e-01 | **3.51e-01** | 4.11e-01 | **3.67e-01** | 1.60e+00 | **9.51e-02** | 3.72e+00 | 0.018 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 1.82e+01 | 2.30e+01 | 5.69e+01 | 6.98e+01 | 5.96e+01 | 2.18e+02 | 2.09e+01 | 5.60e+02 | 0.524 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.94e+01 | 2.01e+01 | 2.19e+01 | 2.17e+01 | 2.19e+01 | 2.16e+01 | 8.65e-01 | 4.89e-01 | 0.524 | T |
| CEC14_F17: Hybrid Function 1 | **2.07e+05** | 5.36e+05 | **4.93e+05** | 2.41e+06 | **6.29e+05** | 2.91e+06 | **3.71e+05** | 1.80e+06 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **7.94e+04** | 1.54e+05 | **1.24e+05** | 2.35e+05 | **1.28e+05** | 2.56e+05 | **2.53e+04** | 7.97e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **3.52e+01** | 1.42e+02 | **5.67e+01** | 1.58e+03 | **3.56e+02** | 1.96e+04 | **9.17e+02** | 4.53e+04 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **3.92e+06** | 2.66e+07 | **7.30e+06** | 6.25e+07 | **8.30e+06** | 6.92e+07 | **3.33e+06** | 3.15e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **7.41e+04** | 1.44e+05 | **1.38e+05** | 2.71e+05 | **1.41e+05** | 1.32e+08 | **3.59e+04** | 6.71e+08 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **7.73e+04** | 3.89e+05 | **3.19e+05** | 1.58e+06 | **3.94e+05** | 2.53e+06 | **2.61e+05** | 2.84e+06 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **8.01e+02** | 2.44e+03 | **2.23e+03** | 4.45e+03 | **2.27e+03** | 4.71e+03 | **7.15e+02** | 1.26e+03 | <0.001 | W |
| CEC14_F23: Composition Function 1 | **2.35e+02** | 2.36e+02 | **2.35e+02** | 2.36e+02 | **2.36e+02** | 2.36e+02 | **6.41e-01** | 1.96e-01 | <0.001 | W |
| CEC14_F24: Composition Function 2 | 2.98e+02 | **2.00e+02** | 3.08e+02 | **2.00e+02** | 3.10e+02 | **2.01e+02** | 7.23e+00 | **2.37e-01** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.29e+02 | **2.20e+02** | 2.52e+02 | **2.30e+02** | 2.53e+02 | **2.30e+02** | 1.18e+01 | **5.55e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.01e+02 | 2.00e+02 | 1.44e+02 | 1.54e+02 | 5.05e+01 | 5.08e+01 | 0.524 | T |
| CEC14_F27: Composition Function 5 | 1.15e+03 | **7.54e+02** | 1.37e+03 | **8.73e+02** | 1.39e+03 | **9.03e+02** | 1.16e+02 | **1.11e+02** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 1.21e+03 | 1.36e+03 | 1.58e+03 | 1.70e+03 | 1.76e+03 | 1.95e+03 | 4.79e+02 | 5.38e+02 | 0.524 | T |
| CEC14_F29: Composition Function 7 | **4.94e+04** | 9.36e+05 | **1.74e+05** | 2.78e+07 | **2.17e+05** | 5.30e+07 | **1.48e+05** | 7.11e+07 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **4.92e+03** | 6.33e+08 | **5.51e+04** | 1.88e+09 | **1.69e+06** | 2.12e+09 | **7.70e+06** | 1.41e+09 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **1.77e+06** | 2.33e+07 | **4.66e+06** | 1.01e+08 | **4.58e+06** | 1.31e+08 | **2.08e+06** | 1.03e+08 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **3.03e+03** | 1.77e+04 | **2.28e+04** | 3.43e+04 | **2.36e+04** | 3.26e+04 | **1.14e+04** | 8.80e+03 | 0.018 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **8.62e+01** | 2.02e+02 | **1.85e+02** | 3.44e+02 | **1.90e+02** | 3.52e+02 | **4.55e+01** | 1.20e+02 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.11e+01 | 2.11e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.92e-02 | 3.70e-02 | 0.929 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 3.42e+01 | **1.96e+01** | 4.28e+01 | **2.70e+01** | 4.33e+01 | **2.68e+01** | 4.99e+00 | **4.43e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **2.42e-02** | 3.56e+00 | **2.67e-01** | 1.60e+01 | **3.10e-01** | 1.77e+01 | **2.31e-01** | 9.52e+00 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 1.17e+02 | **9.70e+01** | 1.71e+02 | **1.49e+02** | 1.69e+02 | **1.44e+02** | 2.49e+01 | **3.10e+01** | 0.005 | L |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 1.31e+02 | **1.16e+02** | 2.23e+02 | **1.78e+02** | 2.32e+02 | **2.02e+02** | 4.92e+01 | **8.70e+01** | 0.005 | L |

*Tabla A95. CEC2014, D = 50, perfil 200 × 250.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 2.61e+03 | 3.80e+03 | 6.77e+03 | 5.33e+03 | 8.21e+03 | 5.75e+03 | 4.27e+03 | 2.02e+03 | 1.000 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 5.73e+03 | **4.63e+03** | 1.41e+04 | **7.63e+03** | 1.38e+04 | **9.77e+03** | 1.62e+03 | **4.04e+03** | 0.002 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 3.41e+00 | 2.56e+00 | 4.10e+00 | 4.15e+00 | 4.06e+00 | 4.07e+00 | 3.23e-01 | 4.21e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | **4.22e-01** | 5.45e-01 | **6.08e-01** | 6.97e-01 | **5.95e-01** | 6.94e-01 | **7.83e-02** | 7.31e-02 | <0.001 | W |
| CEC14_F14: Shifted and Rotated HGBat Function | **2.87e-01** | 2.96e-01 | **3.42e-01** | 9.23e-01 | **3.57e-01** | 2.12e+00 | **8.04e-02** | 4.90e+00 | 0.001 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 2.47e+01 | 3.07e+01 | 5.42e+01 | 6.11e+01 | 5.80e+01 | 8.08e+01 | 2.54e+01 | 4.85e+01 | 0.734 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 2.06e+01 | **2.00e+01** | 2.20e+01 | **2.16e+01** | 2.20e+01 | **2.15e+01** | 6.23e-01 | **5.49e-01** | 0.041 | L |
| CEC14_F17: Hybrid Function 1 | **2.22e+05** | 5.92e+05 | **4.07e+05** | 3.38e+06 | **5.26e+05** | 3.29e+06 | **3.13e+05** | 1.82e+06 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **8.98e+04** | 1.31e+05 | **1.26e+05** | 2.02e+05 | **1.30e+05** | 2.99e+05 | **2.40e+04** | 3.75e+05 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **3.92e+01** | 5.00e+01 | **5.94e+01** | 1.12e+03 | **2.25e+02** | 1.88e+04 | **4.91e+02** | 5.71e+04 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **3.12e+06** | 2.08e+07 | **6.97e+06** | 5.49e+07 | **7.67e+06** | 6.33e+07 | **3.72e+06** | 3.26e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **8.30e+04** | 1.36e+05 | **1.34e+05** | 2.58e+05 | **1.39e+05** | 1.04e+07 | **3.33e+04** | 3.86e+07 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **1.19e+05** | 3.70e+05 | **3.45e+05** | 1.83e+06 | **4.18e+05** | 2.98e+06 | **2.17e+05** | 3.18e+06 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **9.32e+02** | 3.51e+03 | **2.26e+03** | 5.00e+03 | **2.21e+03** | 5.02e+03 | **7.03e+02** | 8.59e+02 | <0.001 | W |
| CEC14_F23: Composition Function 1 | **2.35e+02** | 2.36e+02 | **2.35e+02** | 2.36e+02 | **2.35e+02** | 2.36e+02 | **2.52e-02** | 2.08e-01 | <0.001 | W |
| CEC14_F24: Composition Function 2 | 2.91e+02 | **2.00e+02** | 3.06e+02 | **2.00e+02** | 3.06e+02 | **2.00e+02** | 7.98e+00 | **1.34e-01** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.21e+02 | **2.20e+02** | 2.52e+02 | **2.27e+02** | 2.53e+02 | **2.28e+02** | 1.34e+01 | **5.25e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 2.00e+02 | 1.01e+02 | 1.57e+02 | 1.47e+02 | 5.03e+01 | 5.09e+01 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 1.16e+03 | **7.92e+02** | 1.38e+03 | **9.48e+02** | 1.37e+03 | **9.66e+02** | 8.64e+01 | **9.25e+01** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 1.28e+03 | 1.30e+03 | 1.67e+03 | 1.69e+03 | 1.71e+03 | 1.85e+03 | 3.25e+02 | 4.68e+02 | 1.000 | T |
| CEC14_F29: Composition Function 7 | **3.85e+04** | 4.86e+05 | **1.19e+05** | 6.29e+06 | **1.84e+05** | 3.25e+07 | **2.77e+05** | 6.20e+07 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **8.57e+02** | 5.82e+08 | **2.66e+04** | 1.51e+09 | **1.17e+07** | 1.99e+09 | **4.88e+07** | 1.24e+09 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **1.10e+06** | 8.37e+06 | **3.61e+06** | 1.49e+08 | **4.26e+06** | 1.50e+08 | **2.74e+06** | 1.03e+08 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **3.67e+03** | 1.81e+04 | **1.88e+04** | 3.15e+04 | **2.16e+04** | 3.15e+04 | **1.12e+04** | 6.00e+03 | 0.004 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **9.48e+01** | 1.84e+02 | **1.68e+02** | 3.04e+02 | **1.70e+02** | 3.57e+02 | **3.59e+01** | 1.52e+02 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.11e+01 | 2.09e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 3.87e-02 | 6.19e-02 | 1.000 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 3.49e+01 | **1.84e+01** | 4.28e+01 | **2.47e+01** | 4.28e+01 | **2.49e+01** | 3.78e+00 | **4.15e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **3.24e-02** | 7.65e+00 | **1.41e-01** | 1.84e+01 | **2.72e-01** | 2.26e+01 | **2.80e-01** | 1.25e+01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 1.23e+02 | 1.01e+02 | 1.81e+02 | 1.55e+02 | 1.81e+02 | 1.90e+02 | 2.65e+01 | 9.45e+01 | 0.176 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 1.55e+02 | **1.12e+02** | 2.35e+02 | **1.77e+02** | 2.34e+02 | **2.09e+02** | 4.13e+01 | **1.08e+02** | 0.009 | L |

*Tabla A96. CEC2014, D = 50, perfil 250 × 200.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 3.02e+03 | 3.04e+03 | 4.99e+03 | 5.47e+03 | 6.48e+03 | 6.14e+03 | 3.80e+03 | 2.69e+03 | 0.904 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 7.78e+03 | **3.73e+03** | 1.39e+04 | **7.07e+03** | 1.35e+04 | **9.18e+03** | 1.61e+03 | **4.11e+03** | <0.001 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 3.15e+00 | 2.68e+00 | 4.00e+00 | 4.02e+00 | 3.91e+00 | 3.92e+00 | 3.69e-01 | 4.11e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | **3.71e-01** | 4.55e-01 | **5.54e-01** | 6.88e-01 | **5.67e-01** | 7.00e-01 | **1.04e-01** | 1.09e-01 | <0.001 | W |
| CEC14_F14: Shifted and Rotated HGBat Function | 2.55e-01 | 2.61e-01 | 3.40e-01 | 3.70e-01 | 4.05e-01 | 1.47e+00 | 2.13e-01 | 3.36e+00 | 0.778 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 2.11e+01 | 2.62e+01 | 7.08e+01 | 8.77e+01 | 8.92e+01 | 1.35e+02 | 7.20e+01 | 1.35e+02 | 0.904 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 2.00e+01 | 1.94e+01 | 2.19e+01 | 2.16e+01 | 2.19e+01 | 2.16e+01 | 7.33e-01 | 6.26e-01 | 0.271 | T |
| CEC14_F17: Hybrid Function 1 | **1.19e+05** | 6.65e+05 | **3.22e+05** | 2.35e+06 | **3.62e+05** | 2.82e+06 | **1.99e+05** | 1.66e+06 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **7.05e+04** | 1.51e+05 | **1.35e+05** | 1.96e+05 | **1.37e+05** | 2.24e+05 | **2.50e+04** | 1.43e+05 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **3.97e+01** | 5.59e+01 | **5.45e+01** | 1.28e+03 | **7.50e+01** | 7.69e+03 | **6.14e+01** | 1.70e+04 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **2.59e+06** | 1.82e+07 | **5.50e+06** | 6.19e+07 | **5.40e+06** | 6.10e+07 | **1.75e+06** | 2.89e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **5.58e+04** | 1.67e+05 | **9.85e+04** | 2.39e+05 | **1.09e+05** | 1.33e+07 | **3.52e+04** | 7.14e+07 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **7.68e+04** | 6.12e+05 | **2.74e+05** | 1.71e+06 | **3.69e+05** | 2.76e+06 | **2.93e+05** | 2.57e+06 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **1.15e+03** | 2.67e+03 | **2.24e+03** | 4.63e+03 | **2.39e+03** | 4.72e+03 | **7.97e+02** | 8.82e+02 | <0.001 | W |
| CEC14_F23: Composition Function 1 | **2.35e+02** | 2.36e+02 | **2.35e+02** | 2.36e+02 | **2.35e+02** | 2.36e+02 | **2.26e-02** | 1.53e-01 | <0.001 | W |
| CEC14_F24: Composition Function 2 | 2.96e+02 | **2.00e+02** | 3.11e+02 | **2.00e+02** | 3.14e+02 | **2.00e+02** | 1.33e+01 | **3.54e-02** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.23e+02 | **2.20e+02** | 2.53e+02 | **2.29e+02** | 2.51e+02 | **2.29e+02** | 1.30e+01 | **5.38e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 2.00e+02 | 2.00e+02 | 1.54e+02 | 1.60e+02 | 5.07e+01 | 6.36e+01 | 0.904 | T |
| CEC14_F27: Composition Function 5 | 1.23e+03 | **7.56e+02** | 1.46e+03 | **9.60e+02** | 1.48e+03 | **9.73e+02** | 1.23e+02 | **1.04e+02** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 1.30e+03 | 1.28e+03 | 1.85e+03 | 1.78e+03 | 1.95e+03 | 2.03e+03 | 4.52e+02 | 6.52e+02 | 1.000 | T |
| CEC14_F29: Composition Function 7 | **2.29e+04** | 9.91e+05 | **5.27e+04** | 7.83e+06 | **1.27e+05** | 3.05e+07 | **1.68e+05** | 4.28e+07 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **9.14e+01** | 4.19e+08 | **7.73e+03** | 2.49e+09 | **3.09e+04** | 2.62e+09 | **8.54e+04** | 1.51e+09 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **1.78e+05** | 2.60e+07 | **1.44e+06** | 9.97e+07 | **1.80e+06** | 1.24e+08 | **1.45e+06** | 9.33e+07 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **2.74e+03** | 1.25e+04 | **1.29e+04** | 2.96e+04 | **1.64e+04** | 3.21e+04 | **9.95e+03** | 1.00e+04 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **5.65e+01** | 2.16e+02 | **1.49e+02** | 3.49e+02 | **1.55e+02** | 4.30e+02 | **4.96e+01** | 2.12e+02 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.11e+01 | 2.11e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 4.15e-02 | 4.15e-02 | 0.271 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 3.77e+01 | **1.78e+01** | 4.49e+01 | **2.62e+01** | 4.50e+01 | **2.64e+01** | 4.21e+00 | **2.97e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **4.61e-04** | 9.49e+00 | **3.14e-02** | 2.30e+01 | **1.04e-01** | 2.77e+01 | **1.77e-01** | 1.62e+01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 1.50e+02 | **9.66e+01** | 1.96e+02 | **1.45e+02** | 1.98e+02 | **1.64e+02** | 3.32e+01 | **7.06e+01** | <0.001 | L |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 1.86e+02 | **1.23e+02** | 2.65e+02 | **1.71e+02** | 2.65e+02 | **2.06e+02** | 3.88e+01 | **9.60e+01** | <0.001 | L |

*Tabla A97. CEC2014, D = 50, perfil 500 × 100.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 3.42e+03 | 3.77e+03 | 4.84e+03 | 5.32e+03 | 4.84e+03 | 6.34e+03 | 9.15e+02 | 2.86e+03 | 0.327 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 5.11e+03 | **4.43e+03** | 1.40e+04 | **1.36e+04** | 1.30e+04 | **1.04e+04** | 2.71e+03 | **4.13e+03** | 0.016 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 2.61e+00 | 3.05e+00 | 4.06e+00 | 4.07e+00 | 3.94e+00 | 4.04e+00 | 4.22e-01 | 4.37e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | **3.74e-01** | 5.07e-01 | **5.64e-01** | 7.01e-01 | **5.81e-01** | 7.07e-01 | **1.14e-01** | 1.12e-01 | 0.003 | W |
| CEC14_F14: Shifted and Rotated HGBat Function | 2.18e-01 | 2.74e-01 | 3.49e-01 | 3.70e-01 | 3.97e-01 | 4.53e+00 | 1.80e-01 | 6.72e+00 | 0.141 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 2.91e+01 | 3.20e+01 | 1.10e+02 | 9.22e+01 | 1.37e+02 | 2.76e+02 | 1.17e+02 | 5.01e+02 | 1.000 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.87e+01 | 2.10e+01 | 2.15e+01 | 2.15e+01 | 2.13e+01 | 2.16e+01 | 1.11e+00 | 3.72e-01 | 1.000 | T |
| CEC14_F17: Hybrid Function 1 | **1.10e+05** | 5.30e+05 | **2.48e+05** | 2.91e+06 | **2.63e+05** | 3.73e+06 | **1.11e+05** | 4.24e+06 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **8.40e+04** | 1.37e+05 | **1.45e+05** | 1.96e+05 | **1.44e+05** | 4.18e+05 | **2.62e+04** | 6.61e+05 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **3.95e+01** | 5.68e+01 | **5.67e+01** | 3.47e+02 | **8.37e+01** | 1.49e+04 | **5.23e+01** | 3.69e+04 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **1.53e+06** | 1.74e+07 | **3.89e+06** | 6.05e+07 | **5.27e+06** | 6.86e+07 | **7.26e+06** | 3.69e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **3.22e+04** | 1.43e+05 | **7.70e+04** | 2.64e+05 | **7.88e+04** | 2.96e+07 | **2.79e+04** | 9.03e+07 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **7.54e+04** | 3.70e+05 | **2.22e+05** | 1.87e+06 | **3.21e+05** | 3.13e+06 | **2.45e+05** | 2.86e+06 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **1.08e+03** | 2.67e+03 | **1.90e+03** | 4.17e+03 | **2.00e+03** | 4.22e+03 | **7.29e+02** | 1.03e+03 | <0.001 | W |
| CEC14_F23: Composition Function 1 | **2.35e+02** | 2.36e+02 | **2.35e+02** | 2.36e+02 | **2.35e+02** | 2.36e+02 | **2.34e-04** | 1.85e-01 | <0.001 | W |
| CEC14_F24: Composition Function 2 | 2.97e+02 | **2.00e+02** | 3.17e+02 | **2.00e+02** | 3.16e+02 | **2.00e+02** | 1.15e+01 | **2.49e-02** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.14e+02 | **2.00e+02** | 2.54e+02 | **2.27e+02** | 2.54e+02 | **2.28e+02** | 1.66e+01 | **7.38e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 2.00e+02 | 2.00e+02 | 1.84e+02 | 1.72e+02 | 3.78e+01 | 5.83e+01 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 1.17e+03 | **7.75e+02** | 1.56e+03 | **9.85e+02** | 1.56e+03 | **1.00e+03** | 1.29e+02 | **1.29e+02** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 1.41e+03 | 1.52e+03 | 2.03e+03 | 1.81e+03 | 2.29e+03 | 1.94e+03 | 7.57e+02 | 3.80e+02 | 0.369 | T |
| CEC14_F29: Composition Function 7 | **1.27e+04** | 5.91e+04 | **3.96e+04** | 2.66e+07 | **2.16e+06** | 4.75e+07 | **8.01e+06** | 5.03e+07 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **1.11e+02** | 7.73e+08 | **9.08e+03** | 3.25e+09 | **1.61e+04** | 3.83e+09 | **3.42e+04** | 2.36e+09 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **2.18e+05** | 3.13e+07 | **8.30e+05** | 9.98e+07 | **9.14e+05** | 1.35e+08 | **5.08e+05** | 9.59e+07 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **3.26e+03** | 1.92e+04 | **1.36e+04** | 3.30e+04 | **1.41e+04** | 3.53e+04 | **7.44e+03** | 9.43e+03 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **7.37e+01** | 2.06e+02 | **1.44e+02** | 4.18e+02 | **1.43e+02** | 4.53e+02 | **4.53e+01** | 2.00e+02 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.11e+01 | 2.11e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 3.14e-02 | 3.84e-02 | 1.000 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 3.60e+01 | **1.93e+01** | 4.77e+01 | **2.59e+01** | 4.71e+01 | **2.63e+01** | 4.38e+00 | **4.38e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **2.86e-05** | 9.37e+00 | **5.64e-02** | 2.72e+01 | **1.53e-01** | 3.40e+01 | **2.91e-01** | 1.91e+01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 1.21e+02 | **1.26e+02** | 2.26e+02 | **1.55e+02** | 2.24e+02 | **1.66e+02** | 4.70e+01 | **5.96e+01** | <0.001 | L |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 1.73e+02 | **1.24e+02** | 2.90e+02 | **1.88e+02** | 2.99e+02 | **1.82e+02** | 6.76e+01 | **3.06e+01** | <0.001 | L |

*Tabla A98. CEC2014, D = 50, perfil 1000 × 50.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 3.33e+03 | 3.19e+03 | 5.52e+03 | 4.86e+03 | 5.47e+03 | 5.39e+03 | 9.41e+02 | 2.03e+03 | 0.261 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 5.51e+03 | 4.79e+03 | 1.35e+04 | 1.24e+04 | 1.08e+04 | 1.02e+04 | 3.83e+03 | 4.10e+03 | 1.000 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 3.51e+00 | 3.03e+00 | 3.97e+00 | 3.98e+00 | 3.99e+00 | 3.93e+00 | 2.27e-01 | 3.69e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | **3.84e-01** | 5.05e-01 | **5.77e-01** | 7.78e-01 | **6.05e-01** | 7.76e-01 | **1.24e-01** | 1.41e-01 | <0.001 | W |
| CEC14_F14: Shifted and Rotated HGBat Function | **2.56e-01** | 2.88e-01 | **3.50e-01** | 3.81e+00 | **4.01e-01** | 9.05e+00 | **1.76e-01** | 1.13e+01 | <0.001 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 5.99e+01 | 4.73e+01 | 2.00e+02 | 3.46e+02 | 3.47e+02 | 7.49e+02 | 4.39e+02 | 1.66e+03 | 0.857 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.99e+01 | 2.04e+01 | 2.19e+01 | 2.16e+01 | 2.18e+01 | 2.15e+01 | 8.45e-01 | 4.38e-01 | 0.261 | T |
| CEC14_F17: Hybrid Function 1 | **1.19e+05** | 5.65e+05 | **2.86e+05** | 3.28e+06 | **2.94e+05** | 3.23e+06 | **9.91e+04** | 2.11e+06 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **8.48e+04** | 1.37e+05 | **1.38e+05** | 1.91e+05 | **1.44e+05** | 3.30e+05 | **3.04e+04** | 4.76e+05 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **3.89e+01** | 4.33e+01 | **8.64e+01** | 4.43e+02 | **1.00e+02** | 3.71e+04 | **7.17e+01** | 1.65e+05 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **1.69e+06** | 2.28e+07 | **3.62e+06** | 7.20e+07 | **4.01e+06** | 7.65e+07 | **1.79e+06** | 3.86e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **3.24e+04** | 1.50e+05 | **5.82e+04** | 2.58e+05 | **6.17e+04** | 6.04e+06 | **2.23e+04** | 2.29e+07 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **5.00e+04** | 4.44e+05 | **2.14e+05** | 1.99e+06 | **2.75e+05** | 3.33e+06 | **2.14e+05** | 3.61e+06 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **5.85e+02** | 2.03e+03 | **2.53e+03** | 4.30e+03 | **2.47e+03** | 7.70e+04 | **9.30e+02** | 3.99e+05 | <0.001 | W |
| CEC14_F23: Composition Function 1 | **2.35e+02** | 2.36e+02 | **2.35e+02** | 2.36e+02 | **2.35e+02** | 2.36e+02 | **3.96e-03** | 8.63e-01 | <0.001 | W |
| CEC14_F24: Composition Function 2 | 3.01e+02 | **2.00e+02** | 3.19e+02 | **2.00e+02** | 3.19e+02 | **2.00e+02** | 1.10e+01 | **2.02e-02** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.31e+02 | **2.00e+02** | 2.54e+02 | **2.29e+02** | 2.57e+02 | **2.28e+02** | 1.63e+01 | **1.16e+01** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.01e+02 | 2.00e+02 | 2.00e+02 | 1.87e+02 | 1.79e+02 | 3.43e+01 | 5.69e+01 | 0.261 | T |
| CEC14_F27: Composition Function 5 | 1.48e+03 | **8.33e+02** | 1.73e+03 | **9.97e+02** | 1.72e+03 | **1.02e+03** | 1.32e+02 | **1.08e+02** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 1.44e+03 | 1.42e+03 | 2.21e+03 | 2.07e+03 | 2.34e+03 | 2.28e+03 | 7.03e+02 | 7.27e+02 | 1.000 | T |
| CEC14_F29: Composition Function 7 | **1.54e+04** | 1.19e+06 | **4.17e+04** | 2.59e+07 | **5.20e+05** | 3.27e+07 | **2.49e+06** | 3.08e+07 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **2.22e+01** | 5.91e+08 | **2.75e+03** | 6.15e+09 | **9.59e+03** | 7.45e+09 | **1.33e+04** | 4.63e+09 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **2.00e+05** | 1.37e+07 | **5.86e+05** | 1.57e+08 | **8.31e+05** | 2.12e+08 | **7.83e+05** | 2.15e+08 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **3.17e+03** | 1.84e+04 | **1.85e+04** | 4.20e+04 | **1.91e+04** | 4.35e+04 | **8.87e+03** | 1.19e+04 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **4.99e+00** | 2.65e+02 | **1.55e+02** | 5.28e+02 | **1.43e+02** | 5.95e+02 | **6.54e+01** | 2.94e+02 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.10e+01 | 2.11e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 4.30e-02 | 3.97e-02 | 1.000 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 4.15e+01 | **2.20e+01** | 5.19e+01 | **2.80e+01** | 5.17e+01 | **2.84e+01** | 4.80e+00 | **3.72e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **1.95e-06** | 1.56e+01 | **5.64e-02** | 5.21e+01 | **9.00e-01** | 5.82e+01 | **3.84e+00** | 3.24e+01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 1.44e+02 | **1.09e+02** | 2.42e+02 | **1.61e+02** | 2.31e+02 | **1.63e+02** | 5.04e+01 | **3.14e+01** | <0.001 | L |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 1.88e+02 | **1.10e+02** | 3.12e+02 | **2.02e+02** | 3.16e+02 | **2.23e+02** | 6.66e+01 | **8.41e+01** | <0.001 | L |

*Tabla A99. CEC2014, D = 50, perfil 2000 × 25.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 3.71e+03 | 3.96e+03 | 5.99e+03 | 5.73e+03 | 6.37e+03 | 6.08e+03 | 1.71e+03 | 2.07e+03 | 0.467 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 5.53e+03 | **2.85e+03** | 1.06e+04 | **6.52e+03** | 1.05e+04 | **7.74e+03** | 3.70e+03 | **3.44e+03** | 0.004 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 3.36e+00 | 3.15e+00 | 4.07e+00 | 3.95e+00 | 4.05e+00 | 3.92e+00 | 2.89e-01 | 3.55e-01 | 0.619 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | **3.72e-01** | 6.30e-01 | **6.16e-01** | 8.92e-01 | **7.68e-01** | 1.34e+00 | **6.29e-01** | 8.54e-01 | <0.001 | W |
| CEC14_F14: Shifted and Rotated HGBat Function | **2.48e-01** | 3.15e-01 | **3.39e-01** | 2.63e+01 | **4.56e-01** | 2.89e+01 | **2.52e-01** | 1.94e+01 | <0.001 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | **1.51e+02** | 2.70e+02 | **8.81e+02** | 3.31e+03 | **2.14e+03** | 7.98e+03 | **4.85e+03** | 1.21e+04 | 0.001 | W |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.93e+01 | 2.00e+01 | 2.17e+01 | 2.16e+01 | 2.16e+01 | 2.16e+01 | 7.24e-01 | 5.94e-01 | 0.877 | T |
| CEC14_F17: Hybrid Function 1 | **1.46e+05** | 3.28e+05 | **3.50e+05** | 3.19e+06 | **4.30e+05** | 4.27e+06 | **2.41e+05** | 2.64e+06 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | 1.23e+05 | 1.21e+05 | 1.77e+05 | 2.04e+05 | 1.81e+05 | 2.78e+05 | 3.51e+04 | 3.69e+05 | 0.467 | T |
| CEC14_F19: Hybrid Function 3 | **5.09e+01** | 5.99e+01 | **1.09e+02** | 1.41e+03 | **4.74e+02** | 9.63e+03 | **1.04e+03** | 2.56e+04 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **3.51e+06** | 2.77e+07 | **7.17e+06** | 9.33e+07 | **7.89e+06** | 1.08e+08 | **3.49e+06** | 6.12e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **3.84e+04** | 1.78e+05 | **1.07e+05** | 2.59e+05 | **1.10e+05** | 1.09e+08 | **3.99e+04** | 3.02e+08 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **9.54e+04** | 6.32e+05 | **6.16e+05** | 3.75e+06 | **1.01e+06** | 6.42e+06 | **1.92e+06** | 6.07e+06 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | 1.72e+03 | 2.52e+03 | 3.50e+03 | 4.04e+03 | 3.49e+03 | 4.06e+03 | 1.02e+03 | 8.25e+02 | 0.129 | T |
| CEC14_F23: Composition Function 1 | **2.35e+02** | 2.36e+02 | **2.35e+02** | 2.36e+02 | **2.36e+02** | 2.37e+02 | **2.97e+00** | 1.64e+00 | <0.001 | W |
| CEC14_F24: Composition Function 2 | 3.10e+02 | **2.00e+02** | 3.25e+02 | **2.00e+02** | 3.37e+02 | **2.00e+02** | 3.42e+01 | **1.74e-02** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.11e+02 | **2.00e+02** | 2.54e+02 | **2.32e+02** | 2.50e+02 | **2.26e+02** | 2.91e+01 | **1.51e+01** | 0.026 | L |
| CEC14_F26: Composition Function 4 | 1.01e+02 | 1.01e+02 | 2.01e+02 | 2.00e+02 | 1.89e+02 | 1.90e+02 | 7.75e+01 | 5.13e+01 | 0.125 | T |
| CEC14_F27: Composition Function 5 | 1.71e+03 | **9.32e+02** | 1.93e+03 | **1.10e+03** | 1.93e+03 | **1.13e+03** | 1.31e+02 | **1.35e+02** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 1.78e+03 | 1.76e+03 | 3.39e+03 | 2.71e+03 | 3.44e+03 | 2.90e+03 | 9.57e+02 | 9.53e+02 | 0.125 | T |
| CEC14_F29: Composition Function 7 | **9.94e+03** | 6.91e+05 | **8.24e+04** | 5.61e+07 | **5.34e+06** | 6.96e+07 | **1.17e+07** | 5.58e+07 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **1.72e+02** | 4.18e+09 | **5.01e+05** | 1.37e+10 | **6.77e+08** | 1.42e+10 | **2.08e+09** | 7.05e+09 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **2.96e+05** | 5.17e+07 | **1.03e+06** | 1.69e+08 | **1.82e+06** | 2.33e+08 | **1.95e+06** | 1.86e+08 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **1.11e+04** | 3.56e+04 | **3.02e+04** | 5.68e+04 | **3.60e+04** | 5.53e+04 | **2.29e+04** | 1.13e+04 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **7.52e+01** | 3.86e+02 | **1.63e+02** | 1.14e+03 | **1.56e+02** | 1.53e+03 | **4.09e+01** | 1.23e+03 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.11e+01 | 2.11e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.97e-02 | 2.94e-02 | 0.807 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 4.92e+01 | **2.26e+01** | 5.99e+01 | **3.19e+01** | 6.02e+01 | **3.15e+01** | 5.42e+00 | **3.65e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **9.99e-03** | 2.70e+01 | **2.70e-01** | 1.05e+02 | **7.73e-01** | 1.15e+02 | **1.13e+00** | 6.02e+01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 2.18e+02 | **1.57e+02** | 3.09e+02 | **2.07e+02** | 3.06e+02 | **2.17e+02** | 4.42e+01 | **5.54e+01** | <0.001 | L |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 2.77e+02 | **1.57e+02** | 4.32e+02 | **2.42e+02** | 4.38e+02 | **2.63e+02** | 8.66e+01 | **8.63e+01** | <0.001 | L |

*Tabla A100. CEC2014, D = 50, perfil 5000 × 10.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 2.28e+04 | 2.56e+04 | 2.98e+04 | 3.10e+04 | 2.92e+04 | 3.05e+04 | 2.31e+03 | 1.59e+03 | 0.130 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 3.04e+04 | 2.63e+04 | 3.15e+04 | 3.09e+04 | 3.15e+04 | 3.06e+04 | 6.64e+02 | 1.52e+03 | 0.122 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 4.27e+00 | 4.23e+00 | 4.75e+00 | 4.73e+00 | 4.74e+00 | 4.71e+00 | 2.19e-01 | 2.06e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 4.10e+00 | **3.49e+00** | 4.77e+00 | **4.37e+00** | 4.71e+00 | **4.29e+00** | 3.07e-01 | **3.25e-01** | <0.001 | L |
| CEC14_F14: Shifted and Rotated HGBat Function | 1.68e+02 | **1.36e+02** | 2.32e+02 | **1.94e+02** | 2.34e+02 | **1.96e+02** | 2.84e+01 | **3.06e+01** | <0.001 | L |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 8.17e+04 | **5.39e+04** | 3.63e+05 | **1.53e+05** | 3.91e+05 | **2.10e+05** | 1.88e+05 | **1.51e+05** | 0.001 | L |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 4.59e+01 | 4.57e+01 | 4.67e+01 | 4.67e+01 | 4.67e+01 | 4.67e+01 | 4.26e-01 | 4.87e-01 | 1.000 | T |
| CEC14_F17: Hybrid Function 1 | 2.35e+07 | 3.45e+07 | 7.70e+07 | 5.79e+07 | 7.59e+07 | 7.15e+07 | 3.33e+07 | 4.13e+07 | 1.000 | T |
| CEC14_F18: Hybrid Function 2 | 1.77e+08 | **5.84e+07** | 4.49e+08 | **1.44e+08** | 4.75e+08 | **1.65e+08** | 2.13e+08 | **1.02e+08** | <0.001 | L |
| CEC14_F19: Hybrid Function 3 | 3.23e+06 | **2.88e+05** | 9.02e+06 | **1.67e+06** | 1.24e+07 | **3.44e+06** | 9.33e+06 | **3.91e+06** | <0.001 | L |
| CEC14_F1: Rotated High Conditioned Elliptic Function | 3.14e+08 | 4.81e+08 | 8.04e+08 | 8.30e+08 | 8.15e+08 | 8.35e+08 | 1.83e+08 | 2.28e+08 | 1.000 | T |
| CEC14_F20: Hybrid Function 4 | 2.89e+10 | **6.25e+07** | 6.01e+11 | **1.93e+10** | 9.27e+11 | **2.71e+10** | 1.05e+12 | **3.45e+10** | <0.001 | L |
| CEC14_F21: Hybrid Function 5 | 8.31e+07 | 6.36e+07 | 2.53e+08 | 1.80e+08 | 2.75e+08 | 2.22e+08 | 1.27e+08 | 1.45e+08 | 0.571 | T |
| CEC14_F22: Hybrid Function 6 | 6.34e+04 | **8.47e+03** | 1.21e+07 | **6.30e+04** | 4.58e+07 | **9.22e+05** | 1.08e+08 | **2.62e+06** | <0.001 | L |
| CEC14_F23: Composition Function 1 | 2.78e+02 | 2.76e+02 | 3.11e+02 | 3.02e+02 | 3.16e+02 | 3.03e+02 | 2.20e+01 | 1.24e+01 | 0.210 | T |
| CEC14_F24: Composition Function 2 | 6.14e+02 | **5.58e+02** | 6.55e+02 | **6.01e+02** | 6.58e+02 | **5.98e+02** | 2.20e+01 | **2.36e+01** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 3.51e+02 | 3.41e+02 | 3.84e+02 | 3.74e+02 | 3.89e+02 | 3.78e+02 | 2.54e+01 | 2.35e+01 | 0.523 | T |
| CEC14_F26: Composition Function 4 | 1.06e+02 | 2.26e+02 | 2.38e+02 | 2.39e+02 | 2.35e+02 | 2.39e+02 | 2.63e+01 | 8.54e+00 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 2.99e+03 | **2.81e+03** | 3.40e+03 | **3.14e+03** | 3.38e+03 | **3.15e+03** | 1.41e+02 | **1.53e+02** | <0.001 | L |
| CEC14_F28: Composition Function 6 | **8.10e+03** | 1.07e+04 | **1.08e+04** | 1.47e+04 | **1.06e+04** | 1.44e+04 | **1.37e+03** | 1.53e+03 | <0.001 | W |
| CEC14_F29: Composition Function 7 | 2.49e+09 | 1.77e+09 | 3.92e+09 | 3.74e+09 | 3.99e+09 | 3.88e+09 | 6.64e+08 | 8.75e+08 | 1.000 | T |
| CEC14_F2: Rotated Bent Cigar Function | 6.71e+10 | **5.72e+10** | 8.60e+10 | **7.37e+10** | 8.69e+10 | **7.47e+10** | 1.06e+10 | **1.26e+10** | 0.004 | L |
| CEC14_F30: Composition Function 8 | 6.97e+09 | 6.83e+09 | 2.17e+10 | 2.27e+10 | 2.44e+10 | 2.73e+10 | 1.54e+10 | 1.66e+10 | 1.000 | T |
| CEC14_F3: Rotated Discus Function | 2.10e+05 | 1.86e+05 | 2.63e+05 | 2.46e+05 | 2.66e+05 | 2.43e+05 | 3.00e+04 | 2.70e+04 | 0.079 | T |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | 6.32e+03 | **3.29e+03** | 9.43e+03 | **7.09e+03** | 9.72e+03 | **7.00e+03** | 2.11e+03 | **1.65e+03** | <0.001 | L |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.13e+01 | 2.13e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.85e-02 | 2.87e-02 | 0.948 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 1.10e+02 | 9.82e+01 | 1.19e+02 | 1.18e+02 | 1.20e+02 | 1.17e+02 | 5.41e+00 | 6.38e+00 | 1.000 | T |
| CEC14_F7: Shifted and Rotated Griewank’s Function | 6.87e+02 | **4.88e+02** | 7.99e+02 | **6.75e+02** | 8.33e+02 | **6.85e+02** | 1.08e+02 | **1.35e+02** | <0.001 | L |
| CEC14_F8: Shifted Rastrigin’s Function | 7.87e+02 | 7.94e+02 | 9.30e+02 | 9.19e+02 | 9.25e+02 | 9.38e+02 | 8.70e+01 | 9.17e+01 | 1.000 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 8.20e+02 | 8.23e+02 | 1.05e+03 | 1.01e+03 | 1.06e+03 | 1.00e+03 | 1.12e+02 | 7.80e+01 | 0.409 | T |

*Tabla A101. CEC2014, D = 100, perfil 10 × 5000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 1.52e+04 | 1.73e+04 | 2.64e+04 | 2.46e+04 | 2.46e+04 | 2.51e+04 | 5.89e+03 | 5.44e+03 | 1.000 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 1.99e+04 | 1.89e+04 | 3.13e+04 | 3.10e+04 | 3.09e+04 | 2.85e+04 | 2.22e+03 | 4.27e+03 | 0.718 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 4.20e+00 | 4.19e+00 | 4.63e+00 | 4.72e+00 | 4.61e+00 | 4.69e+00 | 2.22e-01 | 2.52e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 5.64e-01 | 6.54e-01 | 1.93e+00 | 7.86e-01 | 1.64e+00 | 1.11e+00 | 9.65e-01 | 7.15e-01 | 1.000 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | 6.12e+01 | 2.34e+01 | 8.31e+01 | 6.59e+01 | 8.63e+01 | 7.23e+01 | 1.27e+01 | 2.29e+01 | 0.071 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 1.28e+04 | **4.78e+03** | 2.97e+04 | **1.53e+04** | 3.74e+04 | **1.85e+04** | 2.11e+04 | **1.34e+04** | <0.001 | L |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 4.57e+01 | **4.54e+01** | 4.68e+01 | **4.63e+01** | 4.68e+01 | **4.64e+01** | 4.19e-01 | **5.29e-01** | 0.022 | L |
| CEC14_F17: Hybrid Function 1 | 1.53e+07 | 9.67e+06 | 3.46e+07 | 2.68e+07 | 3.85e+07 | 2.98e+07 | 1.82e+07 | 1.19e+07 | 0.497 | T |
| CEC14_F18: Hybrid Function 2 | **1.19e+06** | 5.69e+06 | **4.78e+06** | 1.34e+07 | **6.28e+06** | 1.46e+07 | **5.51e+06** | 7.57e+06 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | 9.13e+02 | 6.03e+03 | 5.13e+04 | 1.25e+05 | 2.61e+05 | 4.18e+05 | 4.02e+05 | 5.92e+05 | 1.000 | T |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **2.10e+08** | 2.34e+08 | **3.30e+08** | 4.26e+08 | **3.30e+08** | 4.17e+08 | **7.50e+07** | 1.18e+08 | 0.044 | W |
| CEC14_F20: Hybrid Function 4 | 4.60e+05 | 4.13e+05 | 1.82e+08 | 5.21e+07 | 7.12e+08 | 6.64e+08 | 1.07e+09 | 1.53e+09 | 1.000 | T |
| CEC14_F21: Hybrid Function 5 | 2.90e+07 | 2.84e+07 | 5.30e+07 | 6.03e+07 | 5.39e+07 | 5.99e+07 | 1.78e+07 | 1.99e+07 | 1.000 | T |
| CEC14_F22: Hybrid Function 6 | 5.15e+03 | 6.12e+03 | 7.65e+03 | 8.83e+03 | 7.80e+03 | 9.08e+03 | 1.22e+03 | 2.02e+03 | 0.058 | T |
| CEC14_F23: Composition Function 1 | 2.49e+02 | **2.22e+02** | 2.63e+02 | **2.33e+02** | 2.63e+02 | **2.33e+02** | 6.84e+00 | **4.30e+00** | <0.001 | L |
| CEC14_F24: Composition Function 2 | 5.10e+02 | **4.55e+02** | 5.60e+02 | **4.72e+02** | 5.61e+02 | **4.72e+02** | 2.21e+01 | **1.13e+01** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 3.15e+02 | **3.01e+02** | 3.46e+02 | **3.19e+02** | 3.50e+02 | **3.22e+02** | 2.38e+01 | **1.35e+01** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 2.09e+02 | 1.01e+02 | 2.14e+02 | 2.18e+02 | 2.15e+02 | 2.14e+02 | 3.60e+00 | 2.17e+01 | 0.100 | T |
| CEC14_F27: Composition Function 5 | 2.73e+03 | **2.23e+03** | 3.03e+03 | **2.45e+03** | 3.03e+03 | **2.46e+03** | 1.25e+02 | **1.18e+02** | <0.001 | L |
| CEC14_F28: Composition Function 6 | **3.74e+03** | 6.76e+03 | **5.67e+03** | 8.74e+03 | **5.70e+03** | 8.67e+03 | **1.09e+03** | 8.81e+02 | <0.001 | W |
| CEC14_F29: Composition Function 7 | 6.24e+08 | 2.79e+08 | 1.52e+09 | 1.80e+09 | 1.53e+09 | 1.78e+09 | 4.66e+08 | 5.54e+08 | 0.537 | T |
| CEC14_F2: Rotated Bent Cigar Function | 2.24e+10 | **1.24e+10** | 3.31e+10 | **2.39e+10** | 3.30e+10 | **2.44e+10** | 5.03e+09 | **6.24e+09** | <0.001 | L |
| CEC14_F30: Composition Function 8 | **1.58e+09** | 3.98e+09 | **3.60e+09** | 9.39e+09 | **3.85e+09** | 9.11e+09 | **1.29e+09** | 2.90e+09 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | 1.64e+05 | **1.23e+05** | 2.04e+05 | **1.74e+05** | 2.16e+05 | **1.75e+05** | 3.93e+04 | **2.18e+04** | <0.001 | L |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | 1.81e+03 | **1.59e+03** | 3.19e+03 | **2.24e+03** | 3.19e+03 | **2.28e+03** | 7.52e+02 | **5.55e+02** | <0.001 | L |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.13e+01 | 2.13e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.30e-02 | 2.84e-02 | 1.000 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 9.63e+01 | **7.86e+01** | 1.07e+02 | **8.81e+01** | 1.08e+02 | **8.94e+01** | 5.67e+00 | **5.67e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | 1.63e+02 | 9.32e+01 | 3.12e+02 | 2.48e+02 | 3.15e+02 | 2.58e+02 | 7.84e+01 | 7.37e+01 | 0.091 | T |
| CEC14_F8: Shifted Rastrigin’s Function | 5.39e+02 | 4.62e+02 | 6.16e+02 | 5.87e+02 | 6.15e+02 | 6.09e+02 | 4.95e+01 | 1.04e+02 | 1.000 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 6.41e+02 | **5.34e+02** | 8.21e+02 | **6.90e+02** | 8.11e+02 | **7.27e+02** | 7.34e+01 | **1.40e+02** | 0.005 | L |

*Tabla A102. CEC2014, D = 100, perfil 25 × 2000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 1.23e+04 | 1.34e+04 | 2.20e+04 | 1.84e+04 | 2.24e+04 | 2.19e+04 | 7.38e+03 | 6.97e+03 | 1.000 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 2.10e+04 | **1.72e+04** | 3.17e+04 | **3.09e+04** | 3.13e+04 | **2.74e+04** | 2.05e+03 | **5.83e+03** | 0.023 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 4.12e+00 | 3.69e+00 | 4.60e+00 | 4.65e+00 | 4.63e+00 | 4.63e+00 | 2.45e-01 | 3.31e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | **5.18e-01** | 6.11e-01 | **6.54e-01** | 7.75e-01 | **6.43e-01** | 7.66e-01 | **6.77e-02** | 8.01e-02 | <0.001 | W |
| CEC14_F14: Shifted and Rotated HGBat Function | 3.55e-01 | 3.38e-01 | 3.14e+01 | 4.11e+01 | 3.25e+01 | 4.10e+01 | 1.70e+01 | 1.71e+01 | 0.561 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 1.40e+03 | **7.23e+02** | 6.84e+03 | **3.41e+03** | 7.50e+03 | **4.41e+03** | 5.13e+03 | **3.85e+03** | 0.028 | L |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 4.61e+01 | **4.43e+01** | 4.69e+01 | **4.63e+01** | 4.70e+01 | **4.63e+01** | 3.78e-01 | **6.24e-01** | <0.001 | L |
| CEC14_F17: Hybrid Function 1 | **8.09e+06** | 8.31e+06 | **1.65e+07** | 2.11e+07 | **1.66e+07** | 2.50e+07 | **5.61e+06** | 1.25e+07 | 0.028 | W |
| CEC14_F18: Hybrid Function 2 | **2.26e+05** | 3.03e+06 | **3.18e+05** | 5.44e+06 | **3.60e+05** | 8.15e+06 | **1.17e+05** | 5.87e+06 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **3.43e+02** | 1.72e+03 | **5.72e+03** | 3.39e+04 | **8.46e+04** | 2.79e+05 | **2.29e+05** | 5.55e+05 | 0.018 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **1.43e+08** | 1.81e+08 | **2.05e+08** | 2.77e+08 | **2.16e+08** | 2.98e+08 | **5.27e+07** | 8.34e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **2.70e+05** | 3.30e+05 | **4.92e+05** | 1.37e+06 | **1.64e+06** | 2.91e+08 | **3.49e+06** | 5.32e+08 | 0.020 | W |
| CEC14_F21: Hybrid Function 5 | **1.10e+07** | 1.17e+07 | **2.08e+07** | 3.89e+07 | **2.34e+07** | 4.76e+07 | **1.11e+07** | 2.76e+07 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **4.61e+03** | 6.55e+03 | **6.66e+03** | 8.06e+03 | **6.74e+03** | 4.26e+04 | **1.05e+03** | 1.40e+05 | <0.001 | W |
| CEC14_F23: Composition Function 1 | 2.31e+02 | **2.05e+02** | 2.43e+02 | **2.06e+02** | 2.43e+02 | **2.07e+02** | 4.25e+00 | **1.16e+00** | <0.001 | L |
| CEC14_F24: Composition Function 2 | 4.94e+02 | **3.41e+02** | 5.27e+02 | **4.10e+02** | 5.32e+02 | **4.06e+02** | 1.96e+01 | **2.11e+01** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.97e+02 | **2.84e+02** | 3.31e+02 | **3.04e+02** | 3.36e+02 | **3.04e+02** | 2.32e+01 | **1.13e+01** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 2.04e+02 | 1.01e+02 | 2.08e+02 | 2.09e+02 | 2.08e+02 | 2.06e+02 | 1.73e+00 | 2.02e+01 | 0.738 | T |
| CEC14_F27: Composition Function 5 | 2.64e+03 | **1.89e+03** | 2.94e+03 | **2.12e+03** | 2.97e+03 | **2.18e+03** | 1.52e+02 | **1.94e+02** | <0.001 | L |
| CEC14_F28: Composition Function 6 | **3.21e+03** | 5.16e+03 | **4.78e+03** | 7.22e+03 | **4.92e+03** | 7.15e+03 | **1.03e+03** | 1.19e+03 | <0.001 | W |
| CEC14_F29: Composition Function 7 | **2.92e+08** | 3.42e+08 | **5.84e+08** | 1.20e+09 | **6.23e+08** | 1.19e+09 | **1.73e+08** | 5.15e+08 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | 7.97e+09 | 8.26e+09 | 1.39e+10 | 1.51e+10 | 1.41e+10 | 1.57e+10 | 3.79e+09 | 4.86e+09 | 1.000 | T |
| CEC14_F30: Composition Function 8 | **6.58e+08** | 1.90e+09 | **1.68e+09** | 5.26e+09 | **1.74e+09** | 6.10e+09 | **7.32e+08** | 3.21e+09 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | 1.15e+05 | **9.71e+04** | 1.94e+05 | **1.48e+05** | 1.97e+05 | **1.47e+05** | 4.11e+04 | **2.34e+04** | <0.001 | L |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | 9.27e+02 | 9.02e+02 | 1.48e+03 | 1.37e+03 | 1.55e+03 | 1.48e+03 | 4.01e+02 | 4.04e+02 | 1.000 | T |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.13e+01 | 2.13e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.56e-02 | 2.04e-02 | 1.000 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 9.23e+01 | **6.65e+01** | 1.09e+02 | **7.95e+01** | 1.09e+02 | **7.91e+01** | 7.45e+00 | **5.46e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | 7.82e+01 | 5.62e+01 | 1.39e+02 | 1.57e+02 | 1.44e+02 | 1.54e+02 | 4.59e+01 | 5.82e+01 | 1.000 | T |
| CEC14_F8: Shifted Rastrigin’s Function | 3.97e+02 | **3.62e+02** | 5.25e+02 | **4.61e+02** | 5.30e+02 | **4.82e+02** | 5.38e+01 | **1.04e+02** | 0.004 | L |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 5.47e+02 | **4.76e+02** | 7.09e+02 | **5.62e+02** | 7.12e+02 | **6.27e+02** | 8.39e+01 | **1.80e+02** | <0.001 | L |

*Tabla A103. CEC2014, D = 100, perfil 50 × 1000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 1.15e+04 | 1.22e+04 | 1.39e+04 | 1.51e+04 | 1.71e+04 | 1.76e+04 | 6.30e+03 | 5.97e+03 | 0.333 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 1.57e+04 | **1.55e+04** | 3.18e+04 | **3.03e+04** | 3.12e+04 | **2.55e+04** | 3.02e+03 | **6.77e+03** | <0.001 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 3.86e+00 | 4.03e+00 | 4.73e+00 | 4.71e+00 | 4.67e+00 | 4.70e+00 | 2.94e-01 | 2.70e-01 | 0.947 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | **5.42e-01** | 5.90e-01 | **6.51e-01** | 7.58e-01 | **6.73e-01** | 7.70e-01 | **7.77e-02** | 1.08e-01 | 0.003 | W |
| CEC14_F14: Shifted and Rotated HGBat Function | **2.96e-01** | 3.78e-01 | **3.86e-01** | 3.25e+01 | **5.78e+00** | 2.83e+01 | **9.49e+00** | 1.70e+01 | <0.001 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 2.55e+02 | 5.33e+02 | 1.17e+03 | 2.12e+03 | 1.70e+03 | 3.30e+03 | 1.36e+03 | 3.60e+03 | 0.435 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 4.62e+01 | **4.47e+01** | 4.72e+01 | **4.63e+01** | 4.71e+01 | **4.61e+01** | 3.76e-01 | **6.39e-01** | <0.001 | L |
| CEC14_F17: Hybrid Function 1 | **3.99e+06** | 9.70e+06 | **8.83e+06** | 1.87e+07 | **9.65e+06** | 1.92e+07 | **5.27e+06** | 6.88e+06 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **1.97e+05** | 1.20e+06 | **2.70e+05** | 2.29e+06 | **2.64e+05** | 3.66e+06 | **3.47e+04** | 2.96e+06 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **1.14e+02** | 5.53e+02 | **3.14e+02** | 2.74e+04 | **2.10e+03** | 1.47e+05 | **5.21e+03** | 3.13e+05 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **7.01e+07** | 1.83e+08 | **1.48e+08** | 3.03e+08 | **1.47e+08** | 3.03e+08 | **3.58e+07** | 7.59e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **2.30e+05** | 2.59e+05 | **3.13e+05** | 5.02e+05 | **3.08e+05** | 6.07e+07 | **4.84e+04** | 1.43e+08 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **5.56e+06** | 1.49e+07 | **1.06e+07** | 3.65e+07 | **1.28e+07** | 3.86e+07 | **5.66e+06** | 1.35e+07 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **4.14e+03** | 6.23e+03 | **6.19e+03** | 8.94e+03 | **6.32e+03** | 9.30e+03 | **1.07e+03** | 2.82e+03 | <0.001 | W |
| CEC14_F23: Composition Function 1 | 2.22e+02 | **2.00e+02** | 2.29e+02 | **2.00e+02** | 2.30e+02 | **2.00e+02** | 5.21e+00 | **1.19e-01** | <0.001 | L |
| CEC14_F24: Composition Function 2 | 4.69e+02 | **2.46e+02** | 5.06e+02 | **2.91e+02** | 5.10e+02 | **2.94e+02** | 2.26e+01 | **2.97e+01** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 3.03e+02 | **2.72e+02** | 3.32e+02 | **2.97e+02** | 3.33e+02 | **2.97e+02** | 1.65e+01 | **1.30e+01** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.01e+02 | 2.02e+02 | 2.05e+02 | 2.07e+02 | 1.99e+02 | 2.16e+02 | 2.66e+01 | 5.08e+01 | 0.333 | T |
| CEC14_F27: Composition Function 5 | 2.54e+03 | **1.85e+03** | 3.04e+03 | **2.17e+03** | 3.04e+03 | **2.20e+03** | 2.40e+02 | **1.37e+02** | <0.001 | L |
| CEC14_F28: Composition Function 6 | **2.62e+03** | 4.19e+03 | **5.00e+03** | 6.43e+03 | **5.11e+03** | 6.35e+03 | **1.05e+03** | 1.26e+03 | 0.003 | W |
| CEC14_F29: Composition Function 7 | **8.40e+07** | 1.73e+08 | **2.26e+08** | 8.55e+08 | **2.55e+08** | 8.34e+08 | **1.33e+08** | 4.20e+08 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **1.94e+09** | 7.60e+09 | **5.89e+09** | 1.30e+10 | **6.53e+09** | 1.44e+10 | **3.25e+09** | 5.35e+09 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **1.34e+08** | 1.78e+09 | **4.60e+08** | 3.75e+09 | **5.37e+08** | 4.52e+09 | **3.24e+08** | 2.52e+09 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | 6.14e+04 | 8.05e+04 | 1.37e+05 | 1.22e+05 | 1.40e+05 | 1.26e+05 | 3.79e+04 | 2.43e+04 | 0.543 | T |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | 7.37e+02 | 8.73e+02 | 1.07e+03 | 1.12e+03 | 1.07e+03 | 1.32e+03 | 2.25e+02 | 4.88e+02 | 0.139 | T |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.13e+01 | 2.13e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.01e-02 | 2.43e-02 | 0.824 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 9.73e+01 | **6.42e+01** | 1.11e+02 | **7.49e+01** | 1.11e+02 | **7.57e+01** | 6.50e+00 | **5.74e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **1.76e+01** | 6.56e+01 | **6.34e+01** | 1.12e+02 | **6.82e+01** | 1.19e+02 | **3.65e+01** | 3.33e+01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 3.82e+02 | **3.47e+02** | 4.92e+02 | **4.44e+02** | 4.91e+02 | **4.62e+02** | 5.39e+01 | **1.15e+02** | 0.049 | L |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 5.34e+02 | **4.48e+02** | 6.84e+02 | **5.47e+02** | 6.80e+02 | **6.16e+02** | 7.43e+01 | **2.11e+02** | <0.001 | L |

*Tabla A104. CEC2014, D = 100, perfil 100 × 500.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 8.19e+03 | 1.11e+04 | 1.41e+04 | 1.52e+04 | 1.74e+04 | 1.94e+04 | 8.53e+03 | 7.97e+03 | 0.200 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 1.31e+04 | **1.16e+04** | 3.20e+04 | **3.07e+04** | 3.13e+04 | **2.68e+04** | 3.47e+03 | **6.83e+03** | <0.001 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 4.24e+00 | 3.53e+00 | 4.59e+00 | 4.60e+00 | 4.63e+00 | 4.52e+00 | 2.11e-01 | 3.87e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | **4.85e-01** | 6.39e-01 | **6.45e-01** | 7.94e-01 | **6.55e-01** | 8.08e-01 | **8.57e-02** | 8.79e-02 | <0.001 | W |
| CEC14_F14: Shifted and Rotated HGBat Function | **2.57e-01** | 3.38e-01 | **3.61e-01** | 3.57e+01 | **1.35e+00** | 3.76e+01 | **4.62e+00** | 2.63e+01 | <0.001 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | **1.97e+02** | 3.72e+02 | **6.08e+02** | 2.26e+03 | **8.76e+02** | 3.73e+03 | **6.82e+02** | 4.10e+03 | <0.001 | W |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 4.55e+01 | **4.48e+01** | 4.71e+01 | **4.62e+01** | 4.70e+01 | **4.61e+01** | 5.80e-01 | **6.19e-01** | <0.001 | L |
| CEC14_F17: Hybrid Function 1 | **1.22e+06** | 5.10e+06 | **5.14e+06** | 1.81e+07 | **5.31e+06** | 1.70e+07 | **2.21e+06** | 6.38e+06 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **1.86e+05** | 6.15e+05 | **2.57e+05** | 1.54e+06 | **2.58e+05** | 3.76e+06 | **3.53e+04** | 6.88e+06 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **8.82e+01** | 5.77e+02 | **2.15e+02** | 4.63e+04 | **6.29e+02** | 3.04e+05 | **1.06e+03** | 7.03e+05 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **4.87e+07** | 1.01e+08 | **1.01e+08** | 2.81e+08 | **1.09e+08** | 2.99e+08 | **5.04e+07** | 1.06e+08 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **2.51e+05** | 2.72e+05 | **2.99e+05** | 3.68e+05 | **3.00e+05** | 1.48e+06 | **2.56e+04** | 4.54e+06 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **3.31e+06** | 1.60e+07 | **9.30e+06** | 3.34e+07 | **9.53e+06** | 3.67e+07 | **4.03e+06** | 1.54e+07 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **3.32e+03** | 6.63e+03 | **6.05e+03** | 8.22e+03 | **5.95e+03** | 8.91e+03 | **1.14e+03** | 3.70e+03 | <0.001 | W |
| CEC14_F23: Composition Function 1 | 2.07e+02 | **2.00e+02** | 2.22e+02 | **2.00e+02** | 2.22e+02 | **2.00e+02** | 6.35e+00 | **7.23e-04** | <0.001 | L |
| CEC14_F24: Composition Function 2 | 4.64e+02 | **2.03e+02** | 4.85e+02 | **2.06e+02** | 4.89e+02 | **2.08e+02** | 1.88e+01 | **8.15e+00** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.92e+02 | **2.01e+02** | 3.28e+02 | **2.90e+02** | 3.30e+02 | **2.89e+02** | 1.89e+01 | **1.88e+01** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 2.02e+02 | 2.01e+02 | 2.04e+02 | 2.05e+02 | 2.05e+02 | 2.04e+02 | 1.73e+00 | 1.93e+00 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 2.79e+03 | **1.96e+03** | 3.14e+03 | **2.24e+03** | 3.14e+03 | **2.27e+03** | 1.86e+02 | **1.69e+02** | <0.001 | L |
| CEC14_F28: Composition Function 6 | **3.54e+03** | 4.49e+03 | **4.97e+03** | 6.49e+03 | **5.18e+03** | 6.55e+03 | **9.69e+02** | 1.32e+03 | <0.001 | W |
| CEC14_F29: Composition Function 7 | **2.49e+07** | 1.71e+08 | **8.64e+07** | 7.46e+08 | **1.06e+08** | 7.95e+08 | **7.02e+07** | 3.31e+08 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **5.17e+08** | 5.34e+09 | **2.72e+09** | 1.47e+10 | **3.97e+09** | 1.36e+10 | **3.21e+09** | 5.01e+09 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **3.37e+07** | 1.11e+09 | **1.56e+08** | 3.12e+09 | **2.08e+08** | 3.62e+09 | **1.93e+08** | 1.93e+09 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **4.41e+04** | 6.83e+04 | **6.64e+04** | 1.24e+05 | **6.89e+04** | 1.23e+05 | **1.55e+04** | 2.18e+04 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **6.14e+02** | 9.05e+02 | **8.40e+02** | 1.20e+03 | **8.49e+02** | 1.36e+03 | **1.61e+02** | 4.41e+02 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.13e+01 | 2.13e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 3.09e-02 | 2.13e-02 | 1.000 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 9.64e+01 | **6.42e+01** | 1.13e+02 | **7.70e+01** | 1.12e+02 | **7.66e+01** | 7.23e+00 | **6.11e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **6.91e+00** | 5.11e+01 | **2.65e+01** | 1.41e+02 | **2.75e+01** | 1.50e+02 | **1.52e+01** | 5.90e+01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 3.79e+02 | **3.31e+02** | 5.27e+02 | **4.27e+02** | 5.10e+02 | **4.59e+02** | 5.90e+01 | **1.25e+02** | <0.001 | L |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 4.71e+02 | **3.75e+02** | 6.78e+02 | **5.37e+02** | 6.79e+02 | **5.54e+02** | 1.04e+02 | **1.49e+02** | <0.001 | L |

*Tabla A105. CEC2014, D = 100, perfil 200 × 250.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | **9.31e+03** | 1.08e+04 | **1.19e+04** | 1.49e+04 | **1.36e+04** | 1.75e+04 | **5.33e+03** | 6.65e+03 | <0.001 | W |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 3.02e+04 | **1.36e+04** | 3.21e+04 | **2.48e+04** | 3.19e+04 | **2.39e+04** | 6.57e+02 | **8.06e+03** | <0.001 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 3.90e+00 | 4.04e+00 | 4.53e+00 | 4.69e+00 | 4.52e+00 | 4.70e+00 | 2.82e-01 | 3.04e-01 | 0.063 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | **5.73e-01** | 7.13e-01 | **6.90e-01** | 8.30e-01 | **6.83e-01** | 8.37e-01 | **7.23e-02** | 6.01e-02 | <0.001 | W |
| CEC14_F14: Shifted and Rotated HGBat Function | **2.66e-01** | 3.72e-01 | **3.43e-01** | 4.13e+01 | **3.96e-01** | 3.99e+01 | **1.78e-01** | 1.54e+01 | <0.001 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | **1.83e+02** | 3.64e+02 | **5.05e+02** | 2.50e+03 | **6.45e+02** | 3.86e+03 | **4.80e+02** | 3.35e+03 | <0.001 | W |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 4.40e+01 | 4.56e+01 | 4.67e+01 | 4.64e+01 | 4.66e+01 | 4.64e+01 | 7.83e-01 | 4.85e-01 | 0.316 | T |
| CEC14_F17: Hybrid Function 1 | **3.26e+06** | 7.51e+06 | **4.63e+06** | 1.67e+07 | **4.85e+06** | 1.75e+07 | **1.29e+06** | 6.46e+06 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **1.91e+05** | 5.69e+05 | **2.72e+05** | 1.40e+06 | **2.72e+05** | 2.12e+06 | **4.24e+04** | 2.26e+06 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **1.01e+02** | 4.37e+02 | **2.03e+02** | 1.18e+04 | **1.07e+03** | 1.37e+05 | **2.44e+03** | 2.19e+05 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **4.23e+07** | 1.39e+08 | **9.20e+07** | 2.91e+08 | **9.90e+07** | 2.94e+08 | **3.57e+07** | 8.73e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **2.27e+05** | 2.89e+05 | **3.02e+05** | 3.97e+05 | **3.03e+05** | 1.79e+07 | **4.19e+04** | 4.84e+07 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **2.88e+06** | 1.05e+07 | **8.83e+06** | 2.89e+07 | **1.04e+07** | 3.07e+07 | **5.51e+06** | 1.13e+07 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **3.48e+03** | 5.97e+03 | **5.75e+03** | 8.01e+03 | **5.83e+03** | 8.67e+03 | **1.23e+03** | 2.49e+03 | <0.001 | W |
| CEC14_F23: Composition Function 1 | 2.05e+02 | **2.00e+02** | 2.20e+02 | **2.00e+02** | 2.18e+02 | **2.00e+02** | 6.17e+00 | **4.60e-05** | <0.001 | L |
| CEC14_F24: Composition Function 2 | 4.46e+02 | **2.02e+02** | 4.86e+02 | **2.03e+02** | 4.85e+02 | **2.03e+02** | 2.01e+01 | **1.16e+00** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.98e+02 | **2.58e+02** | 3.37e+02 | **2.87e+02** | 3.32e+02 | **2.88e+02** | 1.99e+01 | **9.96e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 2.01e+02 | 2.01e+02 | 2.04e+02 | 2.03e+02 | 2.04e+02 | 2.12e+02 | 1.41e+00 | 4.65e+01 | 0.316 | T |
| CEC14_F27: Composition Function 5 | 2.86e+03 | **1.84e+03** | 3.12e+03 | **2.12e+03** | 3.13e+03 | **2.14e+03** | 1.85e+02 | **1.58e+02** | <0.001 | L |
| CEC14_F28: Composition Function 6 | **3.21e+03** | 3.73e+03 | **5.30e+03** | 5.87e+03 | **5.15e+03** | 5.97e+03 | **8.15e+02** | 9.68e+02 | 0.006 | W |
| CEC14_F29: Composition Function 7 | **2.09e+07** | 1.90e+08 | **5.16e+07** | 8.60e+08 | **6.66e+07** | 8.51e+08 | **4.92e+07** | 3.91e+08 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **2.60e+08** | 6.58e+09 | **1.81e+09** | 1.30e+10 | **2.95e+09** | 1.29e+10 | **3.01e+09** | 4.46e+09 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **2.83e+07** | 1.40e+09 | **1.28e+08** | 3.33e+09 | **1.55e+08** | 3.71e+09 | **1.21e+08** | 1.76e+09 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **3.19e+04** | 7.92e+04 | **6.34e+04** | 1.22e+05 | **6.62e+04** | 1.20e+05 | **2.38e+04** | 2.01e+04 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **4.66e+02** | 8.23e+02 | **7.20e+02** | 1.40e+03 | **7.70e+02** | 1.44e+03 | **1.91e+02** | 4.06e+02 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.13e+01 | 2.13e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.80e-02 | 1.81e-02 | 0.589 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 9.55e+01 | **6.41e+01** | 1.12e+02 | **7.53e+01** | 1.12e+02 | **7.70e+01** | 8.07e+00 | **7.44e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **1.93e+00** | 5.44e+01 | **2.20e+01** | 1.32e+02 | **3.21e+01** | 1.32e+02 | **2.84e+01** | 5.00e+01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 3.97e+02 | **3.60e+02** | 5.10e+02 | **4.44e+02** | 5.17e+02 | **4.48e+02** | 6.08e+01 | **4.42e+01** | <0.001 | L |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 5.28e+02 | **4.33e+02** | 7.03e+02 | **5.19e+02** | 7.06e+02 | **5.58e+02** | 9.23e+01 | **1.48e+02** | <0.001 | L |

*Tabla A106. CEC2014, D = 100, perfil 250 × 200.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | **9.05e+03** | 1.12e+04 | **1.16e+04** | 1.43e+04 | **1.19e+04** | 1.65e+04 | **1.85e+03** | 6.30e+03 | <0.001 | W |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 1.36e+04 | **1.33e+04** | 3.18e+04 | **1.61e+04** | 2.97e+04 | **2.18e+04** | 5.31e+03 | **8.23e+03** | <0.001 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 4.04e+00 | 3.85e+00 | 4.68e+00 | 4.68e+00 | 4.63e+00 | 4.63e+00 | 3.04e-01 | 3.06e-01 | 0.982 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | **4.77e-01** | 6.48e-01 | **6.43e-01** | 8.16e-01 | **6.43e-01** | 8.14e-01 | **9.45e-02** | 8.42e-02 | <0.001 | W |
| CEC14_F14: Shifted and Rotated HGBat Function | **2.66e-01** | 1.79e+01 | **3.52e-01** | 4.46e+01 | **3.69e-01** | 4.38e+01 | **9.48e-02** | 1.22e+01 | <0.001 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | **1.65e+02** | 1.16e+03 | **7.05e+02** | 5.12e+03 | **1.24e+03** | 7.13e+03 | **1.29e+03** | 5.46e+03 | <0.001 | W |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 4.25e+01 | **4.27e+01** | 4.67e+01 | **4.64e+01** | 4.67e+01 | **4.62e+01** | 9.88e-01 | **7.81e-01** | 0.021 | L |
| CEC14_F17: Hybrid Function 1 | **1.16e+06** | 6.74e+06 | **2.36e+06** | 1.82e+07 | **2.96e+06** | 2.05e+07 | **1.43e+06** | 1.08e+07 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **2.12e+05** | 3.70e+05 | **2.68e+05** | 9.46e+05 | **2.69e+05** | 2.45e+06 | **3.52e+04** | 5.30e+06 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **9.07e+01** | 7.50e+02 | **2.31e+02** | 7.32e+03 | **5.63e+02** | 3.71e+04 | **9.81e+02** | 7.52e+04 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **2.92e+07** | 1.82e+08 | **7.47e+07** | 2.76e+08 | **7.83e+07** | 2.91e+08 | **3.47e+07** | 7.80e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **1.77e+05** | 2.27e+05 | **2.93e+05** | 4.23e+05 | **2.87e+05** | 1.40e+07 | **5.07e+04** | 3.46e+07 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **3.19e+06** | 1.57e+07 | **5.89e+06** | 3.17e+07 | **6.79e+06** | 3.73e+07 | **3.41e+06** | 1.83e+07 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **3.23e+03** | 5.28e+03 | **5.46e+03** | 8.11e+03 | **5.51e+03** | 1.72e+04 | **1.16e+03** | 5.10e+04 | <0.001 | W |
| CEC14_F23: Composition Function 1 | 2.03e+02 | **2.00e+02** | 2.13e+02 | **2.00e+02** | 2.13e+02 | **2.00e+02** | 6.20e+00 | **0** | <0.001 | L |
| CEC14_F24: Composition Function 2 | 4.51e+02 | **2.00e+02** | 4.75e+02 | **2.01e+02** | 4.76e+02 | **2.01e+02** | 1.54e+01 | **1.57e-01** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 3.05e+02 | **2.00e+02** | 3.26e+02 | **2.90e+02** | 3.30e+02 | **2.70e+02** | 2.23e+01 | **3.93e+01** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 2.01e+02 | 2.00e+02 | 2.03e+02 | 2.02e+02 | 2.03e+02 | 2.03e+02 | 1.26e+00 | 1.70e+00 | 0.529 | T |
| CEC14_F27: Composition Function 5 | 2.86e+03 | **1.81e+03** | 3.32e+03 | **2.29e+03** | 3.31e+03 | **2.27e+03** | 2.14e+02 | **1.58e+02** | <0.001 | L |
| CEC14_F28: Composition Function 6 | **3.35e+03** | 4.44e+03 | **5.09e+03** | 6.07e+03 | **5.23e+03** | 6.03e+03 | **1.12e+03** | 9.43e+02 | 0.021 | W |
| CEC14_F29: Composition Function 7 | **5.09e+06** | 1.96e+08 | **1.92e+07** | 9.64e+08 | **2.46e+07** | 9.08e+08 | **2.38e+07** | 3.78e+08 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **7.00e+07** | 5.58e+09 | **9.76e+08** | 2.18e+10 | **1.88e+09** | 2.13e+10 | **2.06e+09** | 8.05e+09 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **1.41e+07** | 1.02e+09 | **5.63e+07** | 3.39e+09 | **5.78e+07** | 3.41e+09 | **2.54e+07** | 1.78e+09 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **2.49e+04** | 9.96e+04 | **4.51e+04** | 1.26e+05 | **4.92e+04** | 1.29e+05 | **2.15e+04** | 2.07e+04 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **4.23e+02** | 9.23e+02 | **5.83e+02** | 1.53e+03 | **5.93e+02** | 1.57e+03 | **1.29e+02** | 3.98e+02 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.13e+01 | 2.13e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.75e-02 | 2.32e-02 | 0.197 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 1.04e+02 | **6.86e+01** | 1.19e+02 | **7.70e+01** | 1.19e+02 | **7.82e+01** | 6.83e+00 | **5.42e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **1.31e+00** | 9.28e+01 | **8.54e+00** | 1.64e+02 | **1.25e+01** | 1.79e+02 | **1.31e+01** | 5.73e+01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 4.07e+02 | **3.56e+02** | 5.35e+02 | **4.58e+02** | 5.39e+02 | **4.60e+02** | 6.24e+01 | **5.06e+01** | <0.001 | L |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 5.74e+02 | **4.19e+02** | 7.21e+02 | **5.30e+02** | 7.24e+02 | **5.79e+02** | 8.54e+01 | **1.82e+02** | <0.001 | L |

*Tabla A107. CEC2014, D = 100, perfil 500 × 100.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | **9.36e+03** | 1.18e+04 | **1.15e+04** | 1.38e+04 | **1.17e+04** | 1.50e+04 | **1.35e+03** | 4.39e+03 | <0.001 | W |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 1.61e+04 | **1.23e+04** | 3.19e+04 | **1.59e+04** | 3.11e+04 | **2.14e+04** | 3.18e+03 | **8.34e+03** | <0.001 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 3.84e+00 | 4.29e+00 | 4.64e+00 | 4.84e+00 | 4.63e+00 | 4.77e+00 | 2.46e-01 | 2.44e-01 | 0.065 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | **5.08e-01** | 6.80e-01 | **6.27e-01** | 8.73e-01 | **6.47e-01** | 1.05e+00 | **8.81e-02** | 5.16e-01 | <0.001 | W |
| CEC14_F14: Shifted and Rotated HGBat Function | **2.42e-01** | 2.81e+01 | **3.38e-01** | 6.49e+01 | **3.96e-01** | 6.61e+01 | **1.66e-01** | 2.38e+01 | <0.001 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | **3.88e+02** | 8.80e+02 | **1.33e+03** | 5.85e+03 | **1.66e+03** | 8.41e+03 | **1.13e+03** | 7.68e+03 | <0.001 | W |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 4.46e+01 | 4.20e+01 | 4.66e+01 | 4.62e+01 | 4.66e+01 | 4.62e+01 | 6.97e-01 | 9.34e-01 | 0.058 | T |
| CEC14_F17: Hybrid Function 1 | **8.15e+05** | 7.94e+06 | **2.11e+06** | 1.59e+07 | **2.32e+06** | 1.73e+07 | **1.01e+06** | 5.50e+06 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **2.34e+05** | 3.95e+05 | **2.79e+05** | 1.54e+06 | **2.88e+05** | 3.41e+06 | **3.51e+04** | 6.19e+06 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **1.14e+02** | 6.26e+02 | **2.18e+02** | 6.06e+04 | **6.73e+02** | 1.44e+05 | **1.44e+03** | 1.84e+05 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **3.42e+07** | 1.80e+08 | **5.02e+07** | 3.18e+08 | **5.84e+07** | 3.25e+08 | **2.31e+07** | 1.03e+08 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **1.75e+05** | 2.72e+05 | **2.98e+05** | 3.96e+05 | **2.96e+05** | 1.52e+07 | **4.82e+04** | 5.57e+07 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **1.92e+06** | 1.11e+07 | **5.77e+06** | 2.37e+07 | **6.16e+06** | 2.71e+07 | **3.11e+06** | 1.49e+07 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **3.13e+03** | 5.62e+03 | **5.33e+03** | 8.34e+03 | **5.42e+03** | 6.71e+04 | **1.37e+03** | 3.12e+05 | <0.001 | W |
| CEC14_F23: Composition Function 1 | 2.01e+02 | **2.00e+02** | 2.12e+02 | **2.00e+02** | 2.13e+02 | **2.00e+02** | 9.40e+00 | **0** | <0.001 | L |
| CEC14_F24: Composition Function 2 | 4.46e+02 | **2.00e+02** | 4.79e+02 | **2.00e+02** | 4.82e+02 | **2.00e+02** | 2.74e+01 | **7.66e-02** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.92e+02 | **2.00e+02** | 3.26e+02 | **2.84e+02** | 3.28e+02 | **2.62e+02** | 2.18e+01 | **4.18e+01** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 2.01e+02 | **2.00e+02** | 2.02e+02 | **2.01e+02** | 2.02e+02 | **2.02e+02** | 7.30e-01 | **1.10e+00** | 0.002 | L |
| CEC14_F27: Composition Function 5 | 3.03e+03 | **1.98e+03** | 3.47e+03 | **2.26e+03** | 3.40e+03 | **2.26e+03** | 2.05e+02 | **1.45e+02** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 3.50e+03 | 4.36e+03 | 5.99e+03 | 6.31e+03 | 6.01e+03 | 6.43e+03 | 1.25e+03 | 1.21e+03 | 0.568 | T |
| CEC14_F29: Composition Function 7 | **2.51e+06** | 2.74e+08 | **8.00e+06** | 7.24e+08 | **1.42e+07** | 8.73e+08 | **1.35e+07** | 4.33e+08 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **1.35e+07** | 1.09e+10 | **7.10e+08** | 2.32e+10 | **2.15e+09** | 2.30e+10 | **3.71e+09** | 6.29e+09 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **5.61e+06** | 9.47e+08 | **2.32e+07** | 2.71e+09 | **2.19e+07** | 3.27e+09 | **1.03e+07** | 1.90e+09 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **1.81e+04** | 8.32e+04 | **4.21e+04** | 1.25e+05 | **4.38e+04** | 1.26e+05 | **1.69e+04** | 1.95e+04 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **3.88e+02** | 1.06e+03 | **5.30e+02** | 1.85e+03 | **5.39e+02** | 1.83e+03 | **8.78e+01** | 4.63e+02 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.13e+01 | 2.13e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 3.00e-02 | 2.92e-02 | 0.568 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 1.09e+02 | **6.41e+01** | 1.24e+02 | **8.05e+01** | 1.23e+02 | **7.95e+01** | 7.32e+00 | **6.65e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **1.05e+00** | 7.29e+01 | **3.91e+00** | 2.08e+02 | **1.35e+01** | 2.16e+02 | **1.77e+01** | 6.69e+01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 4.38e+02 | **3.80e+02** | 5.87e+02 | **4.70e+02** | 5.81e+02 | **4.85e+02** | 6.68e+01 | **1.12e+02** | <0.001 | L |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 5.51e+02 | **4.35e+02** | 7.47e+02 | **5.33e+02** | 7.42e+02 | **5.63e+02** | 9.08e+01 | **1.49e+02** | <0.001 | L |

*Tabla A108. CEC2014, D = 100, perfil 1000 × 50.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | **9.60e+03** | 1.15e+04 | **1.25e+04** | 1.41e+04 | **1.25e+04** | 1.47e+04 | **1.39e+03** | 2.97e+03 | <0.001 | W |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 1.37e+04 | 1.10e+04 | 3.00e+04 | 2.40e+04 | 2.38e+04 | 2.30e+04 | 8.48e+03 | 8.33e+03 | 0.959 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 4.02e+00 | 3.98e+00 | 4.64e+00 | 4.62e+00 | 4.65e+00 | 4.54e+00 | 2.07e-01 | 3.00e-01 | 0.959 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | **4.74e-01** | 7.65e-01 | **6.40e-01** | 8.98e-01 | **6.54e-01** | 1.56e+00 | **1.03e-01** | 1.08e+00 | <0.001 | W |
| CEC14_F14: Shifted and Rotated HGBat Function | **2.21e-01** | 4.79e+01 | **3.34e-01** | 8.96e+01 | **3.60e-01** | 9.23e+01 | **1.34e-01** | 2.84e+01 | <0.001 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | **6.94e+02** | 1.51e+03 | **1.96e+03** | 1.29e+04 | **2.55e+03** | 1.85e+04 | **1.85e+03** | 1.69e+04 | <0.001 | W |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 4.37e+01 | 4.33e+01 | 4.64e+01 | 4.61e+01 | 4.61e+01 | 4.61e+01 | 1.00e+00 | 6.99e-01 | 0.959 | T |
| CEC14_F17: Hybrid Function 1 | **3.97e+05** | 5.76e+06 | **2.00e+06** | 1.63e+07 | **2.05e+06** | 1.66e+07 | **9.04e+05** | 6.41e+06 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **2.34e+05** | 3.76e+05 | **2.84e+05** | 9.54e+05 | **2.95e+05** | 2.64e+06 | **4.68e+04** | 4.09e+06 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **1.69e+02** | 3.92e+02 | **2.36e+02** | 8.65e+03 | **8.90e+02** | 9.89e+04 | **2.47e+03** | 2.63e+05 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **2.59e+07** | 1.36e+08 | **5.11e+07** | 3.25e+08 | **5.32e+07** | 3.25e+08 | **2.15e+07** | 1.04e+08 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **1.88e+05** | 3.00e+05 | **2.92e+05** | 1.47e+06 | **2.91e+05** | 9.66e+08 | **4.47e+04** | 4.61e+09 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **2.03e+06** | 1.06e+07 | **4.42e+06** | 2.81e+07 | **5.12e+06** | 2.93e+07 | **2.47e+06** | 1.35e+07 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **4.18e+03** | 5.71e+03 | **6.02e+03** | 7.93e+03 | **6.14e+03** | 4.02e+08 | **1.08e+03** | 2.13e+09 | <0.001 | W |
| CEC14_F23: Composition Function 1 | 2.01e+02 | **2.00e+02** | 2.07e+02 | **2.00e+02** | 2.09e+02 | **2.00e+02** | 5.86e+00 | **0** | <0.001 | L |
| CEC14_F24: Composition Function 2 | 4.51e+02 | **2.00e+02** | 4.93e+02 | **2.00e+02** | 4.97e+02 | **2.00e+02** | 3.25e+01 | **6.48e-02** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.83e+02 | **2.00e+02** | 3.32e+02 | **2.34e+02** | 3.32e+02 | **2.44e+02** | 2.65e+01 | **4.52e+01** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 2.01e+02 | **2.00e+02** | 2.02e+02 | **2.01e+02** | 2.02e+02 | **2.01e+02** | 7.36e-01 | **1.37e+00** | <0.001 | L |
| CEC14_F27: Composition Function 5 | 3.20e+03 | **2.16e+03** | 3.67e+03 | **2.37e+03** | 3.65e+03 | **2.39e+03** | 1.98e+02 | **1.55e+02** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 3.35e+03 | 4.94e+03 | 6.89e+03 | 7.23e+03 | 6.68e+03 | 7.33e+03 | 1.19e+03 | 1.20e+03 | 0.386 | T |
| CEC14_F29: Composition Function 7 | **1.20e+06** | 1.65e+08 | **5.17e+06** | 9.26e+08 | **1.09e+07** | 9.08e+08 | **1.61e+07** | 4.98e+08 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **2.28e+07** | 1.61e+10 | **4.98e+08** | 3.29e+10 | **1.27e+09** | 3.45e+10 | **1.76e+09** | 9.80e+09 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **6.74e+06** | 9.73e+08 | **1.73e+07** | 2.95e+09 | **2.15e+07** | 3.13e+09 | **1.23e+07** | 1.27e+09 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **1.80e+04** | 1.10e+05 | **4.12e+04** | 1.43e+05 | **4.56e+04** | 1.42e+05 | **1.85e+04** | 1.60e+04 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **3.45e+02** | 9.66e+02 | **5.10e+02** | 2.49e+03 | **5.28e+02** | 2.67e+03 | **1.05e+02** | 1.03e+03 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.13e+01 | 2.13e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.08e-02 | 2.78e-02 | 0.959 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 1.20e+02 | **7.58e+01** | 1.29e+02 | **8.21e+01** | 1.29e+02 | **8.33e+01** | 5.33e+00 | **5.04e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **1.17e+00** | 1.78e+02 | **3.73e+00** | 3.26e+02 | **9.81e+00** | 3.27e+02 | **1.82e+01** | 7.90e+01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 4.90e+02 | **4.38e+02** | 6.24e+02 | **5.12e+02** | 6.39e+02 | **5.21e+02** | 8.15e+01 | **9.27e+01** | <0.001 | L |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 6.23e+02 | **4.87e+02** | 8.26e+02 | **5.89e+02** | 8.16e+02 | **6.01e+02** | 9.25e+01 | **1.10e+02** | <0.001 | L |

*Tabla A109. CEC2014, D = 100, perfil 2000 × 25.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | **1.09e+04** | 1.04e+04 | **1.35e+04** | 1.47e+04 | **1.34e+04** | 1.51e+04 | **1.47e+03** | 2.71e+03 | 0.014 | W |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 1.30e+04 | **1.16e+04** | 2.65e+04 | **1.52e+04** | 2.40e+04 | **1.76e+04** | 8.02e+03 | **6.30e+03** | 0.002 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 4.14e+00 | 3.92e+00 | 4.70e+00 | 4.61e+00 | 4.65e+00 | 4.59e+00 | 2.37e-01 | 2.89e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | **4.61e-01** | 9.52e-01 | **6.79e-01** | 3.98e+00 | **6.89e-01** | 3.69e+00 | **1.11e-01** | 8.76e-01 | <0.001 | W |
| CEC14_F14: Shifted and Rotated HGBat Function | **2.67e-01** | 1.06e+02 | **3.55e-01** | 1.49e+02 | **7.79e+00** | 1.49e+02 | **1.61e+01** | 3.12e+01 | <0.001 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | **1.60e+03** | 5.30e+03 | **6.44e+03** | 3.92e+04 | **1.39e+04** | 6.29e+04 | **2.23e+04** | 6.58e+04 | <0.001 | W |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 4.24e+01 | 4.51e+01 | 4.64e+01 | 4.63e+01 | 4.61e+01 | 4.62e+01 | 1.39e+00 | 5.20e-01 | 1.000 | T |
| CEC14_F17: Hybrid Function 1 | **1.14e+06** | 1.11e+07 | **2.84e+06** | 2.00e+07 | **3.13e+06** | 2.31e+07 | **1.82e+06** | 1.09e+07 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **2.63e+05** | 3.83e+05 | **3.54e+05** | 7.85e+06 | **3.59e+05** | 4.42e+07 | **5.63e+04** | 8.81e+07 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **1.93e+02** | 2.18e+02 | **3.26e+02** | 2.13e+04 | **1.44e+03** | 9.91e+04 | **3.05e+03** | 2.04e+05 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **4.12e+07** | 1.65e+08 | **1.06e+08** | 3.07e+08 | **1.24e+08** | 3.47e+08 | **7.94e+07** | 1.36e+08 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **2.84e+05** | 3.14e+05 | **4.10e+05** | 4.03e+07 | **4.12e+05** | 5.02e+09 | **7.82e+04** | 2.58e+10 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **1.30e+06** | 1.47e+07 | **8.62e+06** | 4.78e+07 | **8.75e+06** | 6.49e+07 | **3.87e+06** | 5.06e+07 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | 5.66e+03 | 5.54e+03 | 9.39e+03 | 8.57e+03 | 9.47e+03 | 5.50e+09 | 1.73e+03 | 3.01e+10 | 1.000 | T |
| CEC14_F23: Composition Function 1 | 2.10e+02 | **2.00e+02** | 2.27e+02 | **2.00e+02** | 2.31e+02 | **2.00e+02** | 2.15e+01 | **0** | <0.001 | L |
| CEC14_F24: Composition Function 2 | 4.66e+02 | **2.00e+02** | 5.20e+02 | **2.00e+02** | 5.20e+02 | **2.00e+02** | 2.49e+01 | **3.58e-02** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.98e+02 | **2.00e+02** | 3.35e+02 | **2.00e+02** | 3.36e+02 | **2.15e+02** | 2.37e+01 | **3.42e+01** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 2.02e+02 | **2.00e+02** | 2.05e+02 | **2.01e+02** | 2.05e+02 | **2.01e+02** | 3.13e+00 | **7.10e-01** | <0.001 | L |
| CEC14_F27: Composition Function 5 | 3.54e+03 | **2.22e+03** | 3.95e+03 | **2.54e+03** | 3.94e+03 | **2.54e+03** | 1.93e+02 | **1.44e+02** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 5.80e+03 | 5.33e+03 | 8.29e+03 | 8.26e+03 | 8.73e+03 | 8.44e+03 | 1.64e+03 | 1.41e+03 | 1.000 | T |
| CEC14_F29: Composition Function 7 | **4.11e+06** | 5.34e+08 | **3.04e+07** | 1.53e+09 | **7.15e+07** | 1.51e+09 | **8.44e+07** | 4.99e+08 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **6.75e+08** | 3.10e+10 | **5.85e+09** | 5.47e+10 | **9.53e+09** | 5.51e+10 | **1.01e+10** | 1.09e+10 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **6.90e+06** | 6.21e+08 | **3.77e+07** | 3.41e+09 | **4.70e+07** | 3.95e+09 | **3.92e+07** | 2.57e+09 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **2.53e+04** | 1.25e+05 | **6.32e+04** | 1.59e+05 | **7.69e+04** | 1.57e+05 | **4.57e+04** | 2.37e+04 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **5.09e+02** | 2.38e+03 | **8.11e+02** | 4.78e+03 | **1.01e+03** | 5.14e+03 | **6.46e+02** | 1.92e+03 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.13e+01 | 2.13e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.55e-02 | 2.24e-02 | 1.000 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 1.29e+02 | **7.07e+01** | 1.40e+02 | **8.56e+01** | 1.40e+02 | **8.62e+01** | 5.92e+00 | **6.90e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **3.61e+00** | 3.24e+02 | **1.07e+02** | 5.59e+02 | **1.23e+02** | 5.59e+02 | **1.10e+02** | 1.12e+02 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 5.44e+02 | **4.91e+02** | 7.67e+02 | **5.75e+02** | 7.43e+02 | **5.82e+02** | 8.65e+01 | **4.10e+01** | <0.001 | L |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 7.90e+02 | **5.15e+02** | 1.00e+03 | **6.32e+02** | 9.89e+02 | **6.81e+02** | 1.16e+02 | **1.79e+02** | <0.001 | L |

*Tabla A110. CEC2014, D = 100, perfil 5000 × 10.*

### Funciones matemáticas sin desplazar

30 corridas por algoritmo, 50,000 evaluaciones, las mismas semillas (1000-1029) para ambos algoritmos; los perfiles son épocas × población. LCGWO es el algoritmo estudiado y GWO la base. $p_\mathrm{Holm}$: prueba de suma de rangos de Wilcoxon (Mann-Whitney U), bilateral, sobre el valor final de las 30 corridas de cada algoritmo, ajustada por Holm dentro de suite, dimensión y perfil (en ingeniería, dentro de cada dimensión del problema); resultado W, T, L desde el lado de LCGWO con α = 0.05. La **negrita** marca todas las celdas de un brazo solo cuando ese brazo es significativamente mejor (resultado W: LCGWO; L: GWO); los empates no llevan negrita. Valores que se imprimen iguales pueden diferir más allá de las tres cifras mostradas. Mejor, Med., Media, DE: error $f - f^*$; por debajo de $10^{-8}$ se muestra 0. ° óptimo en el origen; ‡ óptimo declarado no confirmado: se muestran valores de la función objetivo en lugar de errores (menor es mejor).

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 1.91e-08 | 0 | 3.37e-08 | 0.180 | T |
| Ackley01 ° | 3.82e-02 | 2.98e-02 | 1.19e-01 | 1.21e-01 | 1.36e-01 | 1.79e-01 | 7.16e-02 | 2.76e-01 | 1.000 | T |
| Alpine01 ° | 4.40e-03 | 4.51e-03 | 1.02e-02 | 1.34e-02 | 7.93e-02 | 8.02e-02 | 2.08e-01 | 2.20e-01 | 1.000 | T |
| Alpine02 ‡ | **-2.37e+04** | -2.35e+04 | **-2.35e+04** | -2.21e+04 | **-2.07e+04** | -1.92e+04 | **4.30e+03** | 4.51e+03 | 0.028 | W |
| Brown ° | 3.25e-06 | 4.28e-06 | 5.20e-05 | 6.28e-05 | 7.21e-05 | 1.26e-04 | 6.42e-05 | 2.06e-04 | 1.000 | T |
| ChungReynolds ° | 6.01e-06 | 4.04e-05 | 7.82e-04 | 1.70e-03 | 2.84e-03 | 8.37e-03 | 5.10e-03 | 1.85e-02 | 1.000 | T |
| Cigar ° | 2.31e+03 | 1.69e+03 | 1.16e+04 | 1.04e+04 | 1.25e+04 | 2.72e+04 | 7.18e+03 | 3.98e+04 | 1.000 | T |
| CosineMixture | 0 | 0 | 0 | 0 | 0 | 6.19e-04 | 0 | 3.39e-03 | 1.000 | T |
| Csendes ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **2.09e-01** | 1.97e-01 | **2.87e-01** | 3.49e-01 | **2.91e-01** | 3.52e-01 | **4.28e-02** | 7.35e-02 | 0.026 | W |
| DeflectedCorrugatedSpring | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 2.23e-08 | 8.19e-08 | 0.179 | T |
| DixonPrice | 6.67e-01 | 6.15e-01 | 6.76e-01 | 6.72e-01 | 7.36e-01 | 6.84e-01 | 1.04e-01 | 2.94e-02 | 1.000 | T |
| DropWave ° | -9.36e-01 | -9.36e-01 | -9.36e-01 | -9.36e-01 | -9.31e-01 | -9.36e-01 | 2.75e-02 | 2.85e-08 | 0.755 | T |
| EggHolder ‡ | **-7.08e+03** | -5.74e+03 | **-5.67e+03** | -4.27e+03 | **-5.31e+03** | -4.32e+03 | **1.08e+03** | 7.09e+02 | 0.016 | W |
| Exponential ° | 6.76e-08 | 3.18e-07 | 1.32e-06 | 2.06e-06 | 1.87e-06 | 3.09e-06 | 1.65e-06 | 3.43e-06 | 1.000 | T |
| Griewank ° | 3.77e-02 | 4.96e-02 | 2.65e-01 | 3.94e-01 | 2.90e-01 | 3.52e-01 | 1.80e-01 | 2.42e-01 | 1.000 | T |
| Infinity ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| LennardJones ‡ | **-3.00e+00** | -3.00e+00 | **-3.00e+00** | -3.00e+00 | **-3.00e+00** | -2.99e+00 | **1.27e-02** | 9.65e-03 | 0.006 | W |
| Levy03 | 3.52e-06 | 1.36e-05 | 3.56e-05 | 6.55e-05 | 4.48e-05 | 7.37e-05 | 3.87e-05 | 3.67e-05 | 0.059 | T |
| Mishra01 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Mishra02 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 0 | 0 | 1.000 | T |
| Mishra07 ‡ | 2.42e+03 | 2.20e+01 | 1.76e+05 | 5.01e+05 | 3.61e+06 | 3.26e+06 | 1.12e+07 | 8.41e+06 | 1.000 | T |
| Mishra11 ° | 0 | 0 | 4.90e-08 | 2.31e-08 | 1.57e-07 | 1.33e-07 | 2.53e-07 | 3.08e-07 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 8.03e+02 | 8.04e+02 | 9.09e+02 | 9.12e+02 | 8.99e+02 | 8.99e+02 | 3.76e+01 | 3.74e+01 | 1.000 | T |
| OddSquare ‡ | -7.39e-01 | -7.39e-01 | -7.36e-01 | -7.37e-01 | -7.00e-01 | -7.37e-01 | 7.60e-02 | 1.10e-03 | 0.703 | T |
| Parsopoulos ‡ | **1.23e-15** | 9.56e-09 | **5.30e-09** | 1.98e-05 | **1.55e-05** | 5.41e-05 | **3.31e-05** | 7.33e-05 | 0.017 | W |
| Qing | 4.73e+00 | 1.25e+00 | 1.62e+01 | 2.20e+01 | 1.98e+01 | 3.27e+01 | 1.21e+01 | 3.01e+01 | 1.000 | T |
| Quintic | 2.05e-01 | 2.67e-01 | 1.34e+00 | 1.65e+00 | 1.62e+00 | 2.43e+00 | 1.29e+00 | 2.51e+00 | 1.000 | T |
| Rana ‡ | **-4.43e+03** | -3.56e+03 | **-4.30e+03** | -2.71e+03 | **-4.13e+03** | -2.74e+03 | **3.45e+02** | 3.71e+02 | <0.001 | W |
| Salomon ° | 9.99e-02 | 9.99e-02 | 1.42e-01 | 2.00e-01 | 1.49e-01 | 1.58e-01 | 4.65e-02 | 4.89e-02 | 1.000 | T |
| YaoLiu04 ° | 1.30e-02 | 1.36e-02 | 3.21e-02 | 3.43e-02 | 4.47e-02 | 4.05e-02 | 3.71e-02 | 2.31e-02 | 1.000 | T |
| Zacharov ° | 1.99e-03 | 7.09e-04 | 1.34e-02 | 8.09e-03 | 1.67e-02 | 1.07e-02 | 1.02e-02 | 7.99e-03 | 0.423 | T |
| ZeroSum ° | 0 | 1.21e+00 | 1.45e+00 | 1.71e+00 | 1.42e+00 | 1.75e+00 | 5.13e-01 | 3.45e-01 | 0.088 | T |

*Tabla A111. Funciones matemáticas sin desplazar, D = 10, perfil 10 × 5000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Ackley01 ° | **1.59e-05** | 4.13e-05 | **6.31e-05** | 2.45e-04 | **9.31e-05** | 3.16e-04 | **8.34e-05** | 3.25e-04 | <0.001 | W |
| Alpine01 ° | **4.50e-06** | 2.88e-04 | **2.12e-05** | 9.37e-04 | **4.88e-05** | 1.35e-03 | **6.42e-05** | 1.63e-03 | <0.001 | W |
| Alpine02 ‡ | **-2.37e+04** | -2.37e+04 | **-2.37e+04** | -2.36e+04 | **-2.07e+04** | -2.11e+04 | **4.77e+03** | 4.48e+03 | 0.011 | W |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.140 | T |
| ChungReynolds ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | 0.002 | W |
| Cigar ° | **4.89e-03** | 5.38e-02 | **5.99e-02** | 4.27e-01 | **1.06e+00** | 9.04e-01 | **2.51e+00** | 1.26e+00 | 0.008 | W |
| CosineMixture | 0 | 0 | 0 | 0 | 0 | 1.72e-03 | 0 | 9.41e-03 | 1.000 | T |
| Csendes ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | 0.008 | W |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **1.91e-01** | 1.83e-01 | **2.61e-01** | 3.04e-01 | **2.63e-01** | 2.96e-01 | **2.83e-02** | 4.06e-02 | 0.002 | W |
| DeflectedCorrugatedSpring | **1.57e-01** | 1.57e-01 | **1.57e-01** | 1.57e-01 | **1.57e-01** | 1.57e-01 | **0** | 4.61e-08 | <0.001 | W |
| DixonPrice | **6.67e-01** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **6.72e-01** | 6.67e-01 | **2.87e-02** | 7.43e-04 | <0.001 | W |
| DropWave ° | -9.36e-01 | **-9.36e-01** | -9.36e-01 | **-9.36e-01** | -9.31e-01 | **-9.36e-01** | 2.75e-02 | **2.60e-09** | 0.003 | L |
| EggHolder ‡ | **-7.48e+03** | -7.00e+03 | **-6.70e+03** | -5.59e+03 | **-6.53e+03** | -5.44e+03 | **7.14e+02** | 9.43e+02 | <0.001 | W |
| Exponential ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| Griewank ° | 9.32e-03 | 1.79e-02 | 1.20e-01 | 8.95e-02 | 1.67e-01 | 1.33e-01 | 1.50e-01 | 1.46e-01 | 0.995 | T |
| Infinity ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | 0.008 | W |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| LennardJones ‡ | **-3.00e+00** | -3.00e+00 | **-3.00e+00** | -3.00e+00 | **-3.00e+00** | -3.00e+00 | **4.43e-03** | 3.16e-03 | <0.001 | W |
| Levy03 | **0** | 5.17e-06 | **0** | 1.10e-05 | **0** | 1.17e-05 | **0** | 5.18e-06 | <0.001 | W |
| Mishra01 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Mishra02 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 0 | 0 | 1.000 | T |
| Mishra07 ‡ | 1.09e+02 | 1.92e+01 | 1.65e+05 | 1.81e+05 | 1.07e+06 | 3.79e+06 | 3.06e+06 | 1.08e+07 | 1.000 | T |
| Mishra11 ° | 0 | 0 | 2.04e-08 | 2.89e-08 | 1.04e-07 | 9.44e-08 | 2.90e-07 | 1.94e-07 | 1.000 | T |
| MultiModal ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| NeedleEye ° | 5.04e+02 | 7.04e+02 | 8.03e+02 | 9.01e+02 | 7.88e+02 | 8.58e+02 | 1.22e+02 | 5.82e+01 | 1.000 | T |
| OddSquare ‡ | -7.43e-01 | -1.00e+00 | -7.41e-01 | -7.40e-01 | -6.59e-01 | -7.66e-01 | 1.19e-01 | 8.08e-02 | 1.000 | T |
| Parsopoulos ‡ | **1.90e-25** | 2.19e-11 | **9.88e-13** | 4.00e-07 | **8.75e-06** | 4.98e-05 | **1.83e-05** | 5.88e-05 | <0.001 | W |
| Qing | **1.56e-05** | 8.78e-03 | **4.46e-04** | 6.89e-02 | **1.60e-02** | 6.73e-01 | **4.38e-02** | 9.90e-01 | <0.001 | W |
| Quintic | **1.47e-04** | 8.82e-02 | **1.02e-03** | 1.64e-01 | **2.46e-03** | 1.90e-01 | **5.46e-03** | 1.17e-01 | <0.001 | W |
| Rana ‡ | **-4.48e+03** | -3.94e+03 | **-4.41e+03** | -3.29e+03 | **-4.40e+03** | -3.22e+03 | **4.23e+01** | 5.04e+02 | <0.001 | W |
| Salomon ° | 9.99e-02 | **9.99e-02** | 9.99e-02 | **9.99e-02** | 1.17e-01 | **9.99e-02** | 3.79e-02 | **0** | <0.001 | L |
| YaoLiu04 ° | 3.34e-05 | 5.84e-05 | 3.80e-04 | 5.49e-04 | 4.79e-04 | 7.69e-04 | 3.88e-04 | 6.77e-04 | 1.000 | T |
| Zacharov ° | 6.63e-06 | **9.04e-07** | 3.95e-05 | **1.19e-05** | 7.95e-05 | **1.90e-05** | 9.18e-05 | **2.25e-05** | <0.001 | L |
| ZeroSum ° | 0 | 1.05e+00 | 1.59e+00 | 1.47e+00 | 1.58e+00 | 1.50e+00 | 5.45e-01 | 2.58e-01 | 0.898 | T |

*Tabla A112. Funciones matemáticas sin desplazar, D = 10, perfil 25 × 2000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| Ackley01 ° | **0** | 0 | **1.09e-08** | 1.03e-07 | **2.65e-08** | 1.53e-07 | **4.97e-08** | 1.57e-07 | <0.001 | W |
| Alpine01 ° | **0** | 5.08e-05 | **0** | 5.11e-04 | **4.66e-07** | 6.17e-04 | **2.48e-06** | 3.10e-04 | <0.001 | W |
| Alpine02 ‡ | **-2.37e+04** | -2.37e+04 | **-2.37e+04** | -2.37e+04 | **-2.07e+04** | -2.00e+04 | **4.36e+03** | 5.20e+03 | 0.011 | W |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.059 | T |
| ChungReynolds ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| Cigar ° | 0 | 0 | 0 | 0 | 3.16e-08 | 1.40e-07 | 8.70e-08 | 4.09e-07 | 1.000 | T |
| CosineMixture | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Csendes ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | 0.041 | W |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | 2.26e-01 | 1.73e-01 | 2.94e-01 | 2.80e-01 | 2.76e-01 | 2.87e-01 | 2.13e-02 | 5.88e-02 | 1.000 | T |
| DeflectedCorrugatedSpring | **1.57e-01** | 1.57e-01 | **1.57e-01** | 1.57e-01 | **1.57e-01** | 1.57e-01 | **0** | 4.31e-08 | <0.001 | W |
| DixonPrice | **3.76e-07** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **6.00e-01** | 6.67e-01 | **2.03e-01** | 3.23e-04 | <0.001 | W |
| DropWave ° | -9.36e-01 | -9.36e-01 | -9.36e-01 | -9.36e-01 | -9.31e-01 | -9.36e-01 | 2.75e-02 | 5.87e-10 | 1.000 | T |
| EggHolder ‡ | **-8.03e+03** | -7.29e+03 | **-6.96e+03** | -5.86e+03 | **-6.80e+03** | -5.83e+03 | **8.89e+02** | 6.49e+02 | <0.001 | W |
| Exponential ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| Griewank ° | 1.23e-02 | 1.08e-02 | 7.26e-02 | 7.54e-02 | 8.47e-02 | 1.13e-01 | 5.01e-02 | 1.42e-01 | 1.000 | T |
| Infinity ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | 0.041 | W |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| LennardJones ‡ | **-3.00e+00** | -3.00e+00 | **-3.00e+00** | -3.00e+00 | **-3.00e+00** | -3.00e+00 | **1.07e-04** | 2.39e-03 | <0.001 | W |
| Levy03 | **0** | 1.87e-06 | **0** | 4.04e-06 | **0** | 4.38e-06 | **0** | 1.63e-06 | <0.001 | W |
| Mishra01 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Mishra02 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 0 | 0 | 1.000 | T |
| Mishra07 ‡ | 5.44e+03 | 1.60e-01 | 2.53e+05 | 1.38e+04 | 6.67e+05 | 4.85e+06 | 1.47e+06 | 1.36e+07 | 0.474 | T |
| Mishra11 ° | 0 | 0 | 5.58e-08 | 1.16e-08 | 2.53e-07 | 6.87e-08 | 4.94e-07 | 1.15e-07 | 1.000 | T |
| MultiModal ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| NeedleEye ° | 2.07e+02 | 0 | 7.03e+02 | 6.53e+02 | 6.95e+02 | 5.83e+02 | 2.00e+02 | 2.53e+02 | 0.176 | T |
| OddSquare ‡ | -7.43e-01 | -1.01e+00 | -7.43e-01 | -7.41e-01 | -6.70e-01 | -7.60e-01 | 1.07e-01 | 6.77e-02 | 1.000 | T |
| Parsopoulos ‡ | **3.75e-33** | 1.82e-11 | **1.82e-26** | 6.33e-07 | **1.56e-05** | 3.00e-05 | **6.09e-05** | 5.70e-05 | 0.012 | W |
| Qing | **0** | 8.50e-03 | **0** | 6.31e-01 | **0** | 1.15e+00 | **0** | 1.85e+00 | <0.001 | W |
| Quintic | **1.02e-08** | 3.06e-02 | **1.00e-07** | 8.33e-02 | **3.05e-07** | 1.74e-01 | **4.94e-07** | 5.01e-01 | <0.001 | W |
| Rana ‡ | **-4.44e+03** | -4.30e+03 | **-4.37e+03** | -3.56e+03 | **-4.36e+03** | -3.45e+03 | **4.60e+01** | 5.37e+02 | <0.001 | W |
| Salomon ° | 9.99e-02 | 9.99e-02 | 9.99e-02 | 9.99e-02 | 9.99e-02 | 9.99e-02 | 6.05e-08 | 0 | 0.194 | T |
| YaoLiu04 ° | **7.87e-08** | 1.19e-07 | **5.71e-07** | 2.25e-06 | **1.32e-06** | 3.07e-06 | **3.00e-06** | 3.28e-06 | 0.002 | W |
| Zacharov ° | 0 | **0** | 9.06e-08 | **0** | 4.26e-07 | **0** | 9.41e-07 | **0** | <0.001 | L |
| ZeroSum ° | 0 | 1.15e+00 | 1.52e+00 | 1.43e+00 | 1.49e+00 | 1.48e+00 | 6.76e-01 | 2.79e-01 | 1.000 | T |

*Tabla A113. Funciones matemáticas sin desplazar, D = 10, perfil 50 × 1000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| Ackley01 ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| Alpine01 ° | **0** | 2.13e-05 | **0** | 5.61e-04 | **0** | 5.86e-04 | **0** | 3.64e-04 | <0.001 | W |
| Alpine02 ‡ | -2.37e+04 | -2.37e+04 | -1.90e+04 | -2.37e+04 | -1.83e+04 | -2.13e+04 | 5.83e+03 | 3.89e+03 | 1.000 | T |
| Brown ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | 0.006 | W |
| ChungReynolds ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| Cigar ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.258 | T |
| CosineMixture | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Csendes ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | 2.60e-01 | 2.13e-01 | 2.94e-01 | 2.90e-01 | 2.84e-01 | 2.91e-01 | 2.20e-02 | 4.25e-02 | 1.000 | T |
| DeflectedCorrugatedSpring | **1.57e-01** | 1.57e-01 | **1.57e-01** | 1.57e-01 | **1.72e-01** | 1.57e-01 | **8.58e-02** | 1.28e-08 | <0.001 | W |
| DixonPrice | **0** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **5.56e-01** | 6.67e-01 | **2.53e-01** | 2.29e-05 | <0.001 | W |
| DropWave ° | -9.36e-01 | -9.36e-01 | -9.36e-01 | -9.36e-01 | -9.31e-01 | -9.36e-01 | 2.75e-02 | 2.15e-10 | 1.000 | T |
| EggHolder ‡ | **-8.12e+03** | -7.50e+03 | **-6.77e+03** | -6.16e+03 | **-6.70e+03** | -6.04e+03 | **7.46e+02** | 8.74e+02 | 0.021 | W |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Griewank ° | 3.69e-02 | **0** | 7.75e-02 | **4.73e-02** | 7.82e-02 | **5.73e-02** | 2.61e-02 | **4.37e-02** | 0.026 | L |
| Infinity ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| LennardJones ‡ | **-3.00e+00** | -3.00e+00 | **-3.00e+00** | -3.00e+00 | **-3.00e+00** | -3.00e+00 | **2.21e-03** | 8.89e-03 | <0.001 | W |
| Levy03 | **0** | 2.86e-07 | **0** | 1.47e-06 | **0** | 1.52e-06 | **0** | 8.42e-07 | <0.001 | W |
| Mishra01 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Mishra02 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 0 | 0 | 1.000 | T |
| Mishra07 ‡ | 3.25e-02 | 1.46e-01 | 1.29e+05 | 2.87e+03 | 7.49e+05 | 3.53e+05 | 1.41e+06 | 9.14e+05 | 0.198 | T |
| Mishra11 ° | 0 | 0 | 1.80e-08 | 0 | 1.25e-07 | 3.37e-08 | 2.15e-07 | 8.15e-08 | 0.130 | T |
| MultiModal ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| NeedleEye ° | 0 | **0** | 6.03e+02 | **0** | 5.25e+02 | **6.69e+01** | 2.84e+02 | **2.05e+02** | <0.001 | L |
| OddSquare ‡ | -7.43e-01 | -1.01e+00 | -6.41e-01 | -7.41e-01 | -6.18e-01 | -7.43e-01 | 1.39e-01 | 6.19e-02 | 1.000 | T |
| Parsopoulos ‡ | **3.75e-33** | 9.23e-11 | **4.12e-32** | 1.03e-07 | **4.56e-06** | 2.10e-05 | **1.46e-05** | 4.93e-05 | <0.001 | W |
| Qing | **0** | 1.43e-03 | **0** | 5.62e-01 | **0** | 5.08e-01 | **0** | 4.43e-01 | <0.001 | W |
| Quintic | **0** | 2.87e-02 | **0** | 4.16e-02 | **0** | 5.21e-02 | **0** | 2.68e-02 | <0.001 | W |
| Rana ‡ | **-4.39e+03** | -4.19e+03 | **-4.29e+03** | -3.37e+03 | **-4.30e+03** | -3.39e+03 | **4.62e+01** | 4.24e+02 | <0.001 | W |
| Salomon ° | 9.99e-02 | 9.99e-02 | 9.99e-02 | 9.99e-02 | 1.07e-01 | 9.99e-02 | 2.54e-02 | 0 | 0.338 | T |
| YaoLiu04 ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | 0.015 | W |
| Zacharov ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| ZeroSum ° | 0 | 1.05e+00 | 1.48e+00 | 1.47e+00 | 1.33e+00 | 1.48e+00 | 6.97e-01 | 2.74e-01 | 1.000 | T |

*Tabla A114. Funciones matemáticas sin desplazar, D = 10, perfil 100 × 500.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| Ackley01 ° | 0 | 0 | 0 | 0 | 7.70e-02 | 0 | 2.93e-01 | 0 | 1.000 | T |
| Alpine01 ° | **0** | 0 | **0** | 3.28e-04 | **0** | 3.91e-04 | **0** | 4.38e-04 | <0.001 | W |
| Alpine02 ‡ | -2.37e+04 | -2.37e+04 | -1.43e+04 | -2.37e+04 | -1.75e+04 | -2.03e+04 | 6.09e+03 | 5.08e+03 | 1.000 | T |
| Brown ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| ChungReynolds ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| Cigar ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | 0.002 | W |
| CosineMixture | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Csendes ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | 0.040 | W |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | 1.90e-01 | 1.62e-01 | 2.94e-01 | 3.12e-01 | 2.85e-01 | 2.97e-01 | 2.38e-02 | 4.52e-02 | 0.199 | T |
| DeflectedCorrugatedSpring | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 2.51e-01 | 1.57e-01 | 1.91e-01 | 4.85e-08 | 0.610 | T |
| DixonPrice | **0** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **5.56e-01** | 6.67e-01 | **2.53e-01** | 6.45e-04 | <0.001 | W |
| DropWave ° | -9.36e-01 | -9.36e-01 | -9.36e-01 | -9.36e-01 | -9.06e-01 | -9.36e-01 | 6.12e-02 | 5.55e-11 | 1.000 | T |
| EggHolder ‡ | **-7.64e+03** | -7.80e+03 | **-6.86e+03** | -6.29e+03 | **-6.87e+03** | -6.21e+03 | **3.74e+02** | 7.87e+02 | 0.002 | W |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Griewank ° | 2.96e-02 | **0** | 7.01e-02 | **3.54e-02** | 8.32e-02 | **4.61e-02** | 4.50e-02 | **3.67e-02** | 0.003 | L |
| Infinity ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | 0.040 | W |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| LennardJones ‡ | **-3.00e+00** | -3.00e+00 | **-3.00e+00** | -3.00e+00 | **-3.00e+00** | -3.00e+00 | **0** | 2.45e-03 | <0.001 | W |
| Levy03 | **0** | 1.40e-07 | **0** | 6.09e-07 | **0** | 5.75e-07 | **0** | 2.40e-07 | <0.001 | W |
| Mishra01 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Mishra02 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 0 | 0 | 1.000 | T |
| Mishra07 ‡ | 1.04e+02 | **1.52e+00** | 1.57e+05 | **7.01e+02** | 6.90e+05 | **3.95e+05** | 1.19e+06 | **1.64e+06** | 0.002 | L |
| Mishra11 ° | 0 | **0** | 5.58e-08 | **0** | 1.25e-07 | **1.05e-08** | 1.81e-07 | **2.24e-08** | <0.001 | L |
| MultiModal ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| NeedleEye ° | 0 | 0 | 0 | 0 | 1.25e+02 | 6.04e+01 | 2.37e+02 | 2.30e+02 | 0.824 | T |
| OddSquare ‡ | -7.43e-01 | -7.43e-01 | -7.43e-01 | -7.41e-01 | -6.37e-01 | -7.34e-01 | 1.35e-01 | 3.68e-02 | 1.000 | T |
| Parsopoulos ‡ | **3.75e-33** | 5.74e-12 | **3.37e-32** | 1.86e-08 | **1.15e-05** | 1.83e-05 | **4.36e-05** | 4.25e-05 | <0.001 | W |
| Qing | **0** | 1.25e-03 | **0** | 1.05e-01 | **0** | 4.34e-01 | **0** | 6.99e-01 | <0.001 | W |
| Quintic | **0** | 1.47e-02 | **0** | 2.48e-02 | **0** | 3.23e-02 | **0** | 2.77e-02 | <0.001 | W |
| Rana ‡ | **-4.37e+03** | -4.37e+03 | **-4.27e+03** | -3.64e+03 | **-4.28e+03** | -3.65e+03 | **5.16e+01** | 4.55e+02 | <0.001 | W |
| Salomon ° | 9.99e-02 | 9.99e-02 | 9.99e-02 | 9.99e-02 | 1.27e-01 | 9.99e-02 | 4.50e-02 | 0 | 1.000 | T |
| YaoLiu04 ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Zacharov ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| ZeroSum ° | **0** | 1.02e+00 | **1.11e+00** | 1.38e+00 | **1.05e+00** | 1.38e+00 | **4.63e-01** | 2.41e-01 | 0.018 | W |

*Tabla A115. Funciones matemáticas sin desplazar, D = 10, perfil 200 × 250.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| Ackley01 ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Alpine01 ° | **0** | 0 | **0** | 2.93e-04 | **0** | 3.28e-04 | **0** | 2.47e-04 | <0.001 | W |
| Alpine02 ‡ | -2.37e+04 | -2.37e+04 | -1.43e+04 | -2.37e+04 | -1.70e+04 | -2.03e+04 | 5.74e+03 | 4.67e+03 | 1.000 | T |
| Brown ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| ChungReynolds ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| Cigar ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| CosineMixture | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Csendes ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.139 | T |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | 2.60e-01 | 1.58e-01 | 2.94e-01 | 3.00e-01 | 3.00e-01 | 2.95e-01 | 2.17e-02 | 4.30e-02 | 1.000 | T |
| DeflectedCorrugatedSpring | **1.57e-01** | 1.57e-01 | **1.57e-01** | 1.57e-01 | **2.51e-01** | 1.57e-01 | **1.91e-01** | 6.01e-08 | 0.004 | W |
| DixonPrice | **0** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **5.56e-01** | 6.67e-01 | **2.53e-01** | 1.02e-04 | <0.001 | W |
| DropWave ° | -9.36e-01 | -9.36e-01 | -9.36e-01 | -9.36e-01 | -9.01e-01 | -9.36e-01 | 6.47e-02 | 1.31e-10 | 1.000 | T |
| EggHolder ‡ | **-7.81e+03** | -7.00e+03 | **-6.90e+03** | -6.33e+03 | **-6.82e+03** | -6.08e+03 | **5.87e+02** | 7.96e+02 | <0.001 | W |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Griewank ° | 9.86e-03 | **0** | 7.26e-02 | **2.36e-02** | 8.88e-02 | **5.07e-02** | 6.02e-02 | **9.09e-02** | 0.002 | L |
| Infinity ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.139 | T |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| LennardJones ‡ | **-3.00e+00** | -3.00e+00 | **-3.00e+00** | -3.00e+00 | **-3.00e+00** | -3.00e+00 | **2.94e-03** | 3.86e-03 | <0.001 | W |
| Levy03 | **0** | 5.11e-08 | **0** | 3.42e-07 | **0** | 3.66e-07 | **0** | 1.38e-07 | <0.001 | W |
| Mishra01 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Mishra02 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 0 | 0 | 1.000 | T |
| Mishra07 ‡ | 2.82e+00 | **4.26e-01** | 1.11e+05 | **1.68e+03** | 4.40e+05 | **8.77e+04** | 1.02e+06 | **1.66e+05** | 0.026 | L |
| Mishra11 ° | 0 | 0 | 2.49e-08 | 0 | 5.22e-08 | 5.20e-08 | 7.00e-08 | 1.40e-07 | 0.194 | T |
| MultiModal ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| NeedleEye ° | 0 | 0 | 0 | 0 | 1.11e+02 | 0 | 2.29e+02 | 0 | 0.095 | T |
| OddSquare ‡ | -7.43e-01 | -8.40e-01 | -5.40e-01 | -7.41e-01 | -5.74e-01 | -7.44e-01 | 1.60e-01 | 1.83e-02 | 0.698 | T |
| Parsopoulos ‡ | **3.75e-33** | 1.48e-12 | **1.87e-32** | 1.31e-08 | **1.82e-07** | 4.68e-06 | **5.70e-07** | 1.74e-05 | <0.001 | W |
| Qing | **0** | 5.91e-04 | **0** | 5.27e-01 | **0** | 1.10e+00 | **0** | 1.71e+00 | <0.001 | W |
| Quintic | **0** | 1.19e-02 | **0** | 2.38e-02 | **0** | 2.73e-02 | **0** | 1.23e-02 | <0.001 | W |
| Rana ‡ | **-4.38e+03** | -4.33e+03 | **-4.30e+03** | -3.43e+03 | **-4.30e+03** | -3.45e+03 | **3.99e+01** | 5.11e+02 | <0.001 | W |
| Salomon ° | 9.99e-02 | 9.99e-02 | 9.99e-02 | 9.99e-02 | 1.23e-01 | 9.99e-02 | 4.30e-02 | 0 | 1.000 | T |
| YaoLiu04 ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Zacharov ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| ZeroSum ° | **0** | 1.04e+00 | **1.02e+00** | 1.30e+00 | **8.36e-01** | 1.35e+00 | **4.27e-01** | 2.12e-01 | <0.001 | W |

*Tabla A116. Funciones matemáticas sin desplazar, D = 10, perfil 250 × 200.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| Ackley01 ° | 0 | **0** | 0 | **0** | 3.19e-01 | **0** | 5.99e-01 | **0** | 0.006 | L |
| Alpine01 ° | **0** | 0 | **0** | 3.16e-04 | **0** | 3.32e-04 | **0** | 2.67e-04 | <0.001 | W |
| Alpine02 ‡ | -2.37e+04 | -2.37e+04 | -1.43e+04 | -2.37e+04 | -1.43e+04 | -2.01e+04 | 4.82e+03 | 5.44e+03 | 0.472 | T |
| Brown ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | 0.002 | W |
| ChungReynolds ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| Cigar ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| CosineMixture | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Csendes ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0.026 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | 2.60e-01 | 1.95e-01 | 2.94e-01 | 2.88e-01 | 3.05e-01 | 2.93e-01 | 2.03e-02 | 3.72e-02 | 1.000 | T |
| DeflectedCorrugatedSpring | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 2.98e-01 | 1.57e-01 | 2.19e-01 | 3.97e-08 | 0.472 | T |
| DixonPrice | **0** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **5.11e-01** | 6.67e-01 | **2.87e-01** | 3.33e-05 | <0.001 | W |
| DropWave ° | -9.36e-01 | -9.36e-01 | -9.36e-01 | -9.36e-01 | -8.81e-01 | -9.36e-01 | 7.38e-02 | 3.87e-11 | 1.000 | T |
| EggHolder ‡ | **-7.61e+03** | -7.26e+03 | **-6.75e+03** | -6.16e+03 | **-6.61e+03** | -6.03e+03 | **4.91e+02** | 7.64e+02 | 0.019 | W |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Griewank ° | 7.40e-03 | **0** | 8.00e-02 | **3.98e-02** | 8.41e-02 | **3.63e-02** | 4.61e-02 | **2.35e-02** | <0.001 | L |
| Infinity ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0.026 | L |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| LennardJones ‡ | **-3.00e+00** | -3.00e+00 | **-3.00e+00** | -3.00e+00 | **-3.00e+00** | -3.00e+00 | **0** | 1.24e-02 | <0.001 | W |
| Levy03 | **0** | 3.80e-08 | **0** | 1.67e-07 | **3.02e-02** | 1.96e-07 | **1.65e-01** | 1.26e-07 | <0.001 | W |
| Mishra01 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Mishra02 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 0 | 0 | 1.000 | T |
| Mishra07 ‡ | 5.15e+01 | **2.42e-01** | 2.32e+05 | **8.46e+02** | 9.54e+05 | **7.93e+04** | 1.90e+06 | **1.94e+05** | <0.001 | L |
| Mishra11 ° | 0 | 0 | 0 | 0 | 7.95e-08 | 4.79e-08 | 1.68e-07 | 1.63e-07 | 1.000 | T |
| MultiModal ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| NeedleEye ° | 0 | 0 | 0 | 0 | 1.71e+01 | 0 | 6.64e+01 | 0 | 1.000 | T |
| OddSquare ‡ | -7.43e-01 | -7.42e-01 | -5.40e-01 | -7.41e-01 | -5.48e-01 | -7.41e-01 | 1.96e-01 | 1.41e-03 | 1.000 | T |
| Parsopoulos ‡ | **3.75e-33** | 2.70e-12 | **3.37e-32** | 1.13e-08 | **2.01e-05** | 4.65e-06 | **9.68e-05** | 1.65e-05 | 0.002 | W |
| Qing | **0** | 3.21e-04 | **0** | 8.97e-01 | **0** | 7.43e-01 | **0** | 9.40e-01 | <0.001 | W |
| Quintic | **0** | 6.24e-03 | **0** | 1.17e-02 | **0** | 1.27e-02 | **0** | 4.79e-03 | <0.001 | W |
| Rana ‡ | **-4.32e+03** | -4.29e+03 | **-4.22e+03** | -3.50e+03 | **-4.23e+03** | -3.55e+03 | **3.22e+01** | 4.08e+02 | <0.001 | W |
| Salomon ° | 9.99e-02 | 9.99e-02 | 2.00e-01 | 9.99e-02 | 1.67e-01 | 9.99e-02 | 5.47e-02 | 0 | 0.063 | T |
| YaoLiu04 ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Zacharov ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| ZeroSum ° | **0** | 1.09e+00 | **0** | 1.33e+00 | **3.33e-01** | 1.35e+00 | **4.80e-01** | 1.40e-01 | <0.001 | W |

*Tabla A117. Funciones matemáticas sin desplazar, D = 10, perfil 500 × 100.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| Ackley01 ° | 0 | **0** | 0 | **0** | 7.83e-01 | **0** | 1.06e+00 | **0** | <0.001 | L |
| Alpine01 ° | **0** | 0 | **0** | 2.33e-04 | **0** | 2.78e-04 | **0** | 2.47e-04 | <0.001 | W |
| Alpine02 ‡ | -2.37e+04 | -2.37e+04 | -1.43e+04 | -2.37e+04 | -1.37e+04 | -2.03e+04 | 6.34e+03 | 5.26e+03 | 0.469 | T |
| Brown ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| ChungReynolds ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0.003 | L |
| Cigar ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| CosineMixture | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Csendes ° | 0 | **0** | 0 | **0** | 0 | **0** | 2.09e-08 | **0** | 0.002 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | 2.60e-01 | **2.01e-01** | 3.28e-01 | **3.03e-01** | 3.22e-01 | **2.93e-01** | 2.31e-02 | **4.01e-02** | 0.002 | L |
| DeflectedCorrugatedSpring | 1.57e-01 | 1.57e-01 | 6.27e-01 | 1.57e-01 | 4.75e-01 | 1.57e-01 | 3.43e-01 | 4.09e-08 | 1.000 | T |
| DixonPrice | **0** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **5.78e-01** | 6.67e-01 | **2.30e-01** | 3.91e-04 | <0.001 | W |
| DropWave ° | -9.36e-01 | **-9.36e-01** | -7.86e-01 | **-9.36e-01** | -7.94e-01 | **-9.36e-01** | 1.07e-01 | **5.76e-11** | <0.001 | L |
| EggHolder ‡ | **-7.41e+03** | -7.18e+03 | **-6.46e+03** | -5.59e+03 | **-6.51e+03** | -5.74e+03 | **4.83e+02** | 8.16e+02 | 0.002 | W |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Griewank ° | 2.21e-02 | **0** | 9.22e-02 | **2.03e-02** | 9.33e-02 | **3.14e-02** | 4.72e-02 | **3.42e-02** | <0.001 | L |
| Infinity ° | 0 | **0** | 0 | **0** | 0 | **0** | 2.09e-08 | **0** | 0.002 | L |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| LennardJones ‡ | **-3.00e+00** | -3.00e+00 | **-3.00e+00** | -3.00e+00 | **-3.00e+00** | -3.00e+00 | **0** | 3.94e-03 | <0.001 | W |
| Levy03 | **0** | 2.44e-08 | **0** | 7.53e-08 | **6.04e-02** | 7.56e-08 | **2.30e-01** | 3.21e-08 | <0.001 | W |
| Mishra01 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Mishra02 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 0 | 0 | 1.000 | T |
| Mishra07 ‡ | 0 | 1.00e-02 | 1.63e+04 | 6.05e+02 | 2.92e+05 | 1.77e+05 | 5.06e+05 | 5.65e+05 | 1.000 | T |
| Mishra11 ° | 0 | 0 | 0 | 0 | 5.00e-08 | 2.02e-08 | 1.06e-07 | 5.73e-08 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 0 | 0 | 0 | 0 | 0 | 2.34e+01 | 0 | 1.28e+02 | 1.000 | T |
| OddSquare ‡ | -7.43e-01 | **-7.43e-01** | -3.93e-01 | **-7.41e-01** | -3.90e-01 | **-7.34e-01** | 2.32e-01 | **3.68e-02** | 0.002 | L |
| Parsopoulos ‡ | **3.75e-33** | 1.96e-13 | **1.87e-32** | 1.56e-09 | **6.42e-06** | 4.80e-07 | **3.46e-05** | 1.99e-06 | <0.001 | W |
| Qing | **0** | 2.75e-04 | **0** | 5.08e-01 | **0** | 8.34e-01 | **0** | 1.32e+00 | <0.001 | W |
| Quintic | **0** | 4.93e-03 | **0** | 7.38e-03 | **0** | 8.07e-03 | **0** | 2.63e-03 | <0.001 | W |
| Rana ‡ | **-4.35e+03** | -4.17e+03 | **-4.21e+03** | -3.52e+03 | **-4.21e+03** | -3.46e+03 | **6.86e+01** | 3.37e+02 | <0.001 | W |
| Salomon ° | 9.99e-02 | **9.99e-02** | 2.00e-01 | **9.99e-02** | 2.07e-01 | **9.99e-02** | 7.85e-02 | **0** | <0.001 | L |
| YaoLiu04 ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Zacharov ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| ZeroSum ° | **0** | 1.10e+00 | **0** | 1.32e+00 | **0** | 1.32e+00 | **0** | 1.61e-01 | <0.001 | W |

*Tabla A118. Funciones matemáticas sin desplazar, D = 10, perfil 1000 × 50.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| Ackley01 ° | 0 | **0** | 1.83e+00 | **0** | 1.69e+00 | **0** | 1.42e+00 | **0** | <0.001 | L |
| Alpine01 ° | **0** | 0 | **0** | 8.57e-05 | **0** | 2.01e-04 | **0** | 2.38e-04 | 0.012 | W |
| Alpine02 ‡ | -2.37e+04 | **-2.37e+04** | -8.65e+03 | **-1.87e+04** | -9.82e+03 | **-1.82e+04** | 5.39e+03 | **5.50e+03** | <0.001 | L |
| Brown ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Cigar ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| CosineMixture | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Csendes ° | 0 | **0** | 0 | **0** | 1.27e-08 | **0** | 4.65e-08 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | 2.60e-01 | **1.92e-01** | 3.28e-01 | **2.98e-01** | 3.28e-01 | **2.89e-01** | 2.37e-02 | **3.86e-02** | <0.001 | L |
| DeflectedCorrugatedSpring | 1.57e-01 | **1.57e-01** | 6.27e-01 | **1.57e-01** | 6.11e-01 | **1.57e-01** | 3.30e-01 | **1.24e-08** | <0.001 | L |
| DixonPrice | **0** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **4.89e-01** | 6.67e-01 | **3.00e-01** | 3.61e-05 | <0.001 | W |
| DropWave ° | -9.36e-01 | **-9.36e-01** | -7.86e-01 | **-9.36e-01** | -6.76e-01 | **-9.36e-01** | 1.99e-01 | **1.89e-10** | <0.001 | L |
| EggHolder ‡ | -7.07e+03 | -7.41e+03 | -6.16e+03 | -5.82e+03 | -6.16e+03 | -5.73e+03 | 6.56e+02 | 7.45e+02 | 0.187 | T |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Griewank ° | 1.97e-02 | **0** | 9.60e-02 | **2.37e-02** | 1.10e-01 | **2.84e-02** | 8.26e-02 | **3.05e-02** | <0.001 | L |
| Infinity ° | 0 | **0** | 0 | **0** | 1.27e-08 | **0** | 4.65e-08 | **0** | <0.001 | L |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| LennardJones ‡ | **-3.00e+00** | -3.00e+00 | **-3.00e+00** | -3.00e+00 | **-3.00e+00** | -3.00e+00 | **0** | 5.79e-03 | <0.001 | W |
| Levy03 | **0** | 0 | **0** | 4.09e-08 | **1.26e-01** | 4.77e-08 | **5.46e-01** | 3.20e-08 | <0.001 | W |
| Mishra01 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Mishra02 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 0 | 0 | 1.000 | T |
| Mishra07 ‡ | 0 | 2.16e-03 | 3.97e+04 | 8.16e+02 | 3.52e+05 | 5.50e+04 | 5.67e+05 | 1.93e+05 | 0.064 | T |
| Mishra11 ° | 0 | 0 | 0 | 0 | 5.21e-08 | 1.11e-08 | 1.13e-07 | 2.71e-08 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| OddSquare ‡ | -5.40e-01 | **-7.43e-01** | -2.66e-02 | **-7.41e-01** | -9.24e-02 | **-6.74e-01** | 1.41e-01 | **1.28e-01** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 9.26e-12 | **1.87e-32** | 6.29e-09 | **4.35e-10** | 2.36e-05 | **2.38e-09** | 8.97e-05 | <0.001 | W |
| Qing | **0** | 1.20e-04 | **0** | 1.88e-01 | **0** | 1.13e+00 | **0** | 2.95e+00 | <0.001 | W |
| Quintic | **0** | 2.78e-03 | **0** | 6.01e-03 | **0** | 1.72e-01 | **0** | 7.21e-01 | <0.001 | W |
| Rana ‡ | **-4.27e+03** | -4.10e+03 | **-4.19e+03** | -3.43e+03 | **-4.20e+03** | -3.36e+03 | **2.50e+01** | 4.07e+02 | <0.001 | W |
| Salomon ° | 2.00e-01 | **9.99e-02** | 3.00e-01 | **9.99e-02** | 5.17e-01 | **9.99e-02** | 6.58e-01 | **0** | <0.001 | L |
| YaoLiu04 ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Zacharov ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| ZeroSum ° | **0** | 1.06e+00 | **0** | 1.26e+00 | **0** | 1.31e+00 | **0** | 1.71e-01 | <0.001 | W |

*Tabla A119. Funciones matemáticas sin desplazar, D = 10, perfil 2000 × 25.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| Ackley01 ° | 1.65e+00 | **0** | 5.24e+00 | **0** | 7.03e+00 | **0** | 4.62e+00 | **0** | <0.001 | L |
| Alpine01 ° | 0 | 0 | 0 | 9.71e-06 | 1.48e-01 | 1.11e-04 | 8.11e-01 | 1.84e-04 | 1.000 | T |
| Alpine02 ‡ | -1.43e+04 | **-2.37e+04** | -5.23e+03 | **-2.12e+04** | -6.14e+03 | **-1.77e+04** | 3.75e+03 | **6.95e+03** | <0.001 | L |
| Brown ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.461 | T |
| Cigar ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| CosineMixture | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Csendes ° | 0 | **0** | 0 | **0** | 1.55e-07 | **0** | 2.94e-07 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | 2.60e-01 | **1.57e-01** | 3.28e-01 | **2.67e-01** | 3.33e-01 | **2.66e-01** | 2.74e-02 | **4.05e-02** | <0.001 | L |
| DeflectedCorrugatedSpring | 1.57e-01 | **1.57e-01** | 6.27e-01 | **1.57e-01** | 9.66e-01 | **1.57e-01** | 5.55e-01 | **1.58e-08** | <0.001 | L |
| DixonPrice | **0** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **4.44e-01** | 6.67e-01 | **3.20e-01** | 1.19e-05 | <0.001 | W |
| DropWave ° | -9.36e-01 | **-9.36e-01** | -4.78e-01 | **-9.36e-01** | -4.50e-01 | **-9.36e-01** | 2.07e-01 | **1.99e-10** | <0.001 | L |
| EggHolder ‡ | -7.36e+03 | -7.13e+03 | -5.86e+03 | -5.65e+03 | -5.95e+03 | -5.58e+03 | 6.46e+02 | 8.52e+02 | 1.000 | T |
| Exponential ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Griewank ° | 2.46e-02 | **0** | 7.38e-02 | **1.77e-02** | 1.16e-01 | **2.08e-02** | 9.73e-02 | **1.90e-02** | <0.001 | L |
| Infinity ° | 0 | **0** | 0 | **0** | 1.55e-07 | **0** | 2.94e-07 | **0** | <0.001 | L |
| Katsuura ° | 0 | **0** | 0 | **0** | 4.91e+03 | **0** | 9.79e+03 | **0** | 0.033 | L |
| LennardJones ‡ | **-3.00e+00** | -3.00e+00 | **-3.00e+00** | -3.00e+00 | **-3.00e+00** | -3.00e+00 | **0** | 3.75e-03 | <0.001 | W |
| Levy03 | **0** | 0 | **0** | 3.04e-08 | **1.84e-01** | 3.49e-08 | **4.49e-01** | 2.74e-08 | <0.001 | W |
| Mishra01 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Mishra02 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 6.51e-02 | 6.45e-02 | 3.57e-01 | 3.53e-01 | 1.000 | T |
| Mishra07 ‡ | 0 | 3.97e-02 | 1.43e+04 | 5.11e+02 | 5.21e+05 | 2.30e+04 | 1.17e+06 | 7.42e+04 | 1.000 | T |
| Mishra11 ° | 0 | 0 | 0 | 0 | 5.03e-08 | 0 | 1.22e-07 | 1.06e-08 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 0 | 0 | 0 | 0 | 3.10e+01 | 0 | 1.70e+02 | 0 | 1.000 | T |
| OddSquare ‡ | -3.93e-01 | **-7.43e-01** | -2.16e-09 | **-5.38e-01** | -1.80e-02 | **-5.18e-01** | 7.37e-02 | **1.78e-01** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 6.58e-11 | **4.12e-32** | 6.06e-09 | **2.68e-03** | 4.13e-06 | **1.47e-02** | 1.57e-05 | <0.001 | W |
| Qing | **0** | 4.07e-05 | **0** | 7.47e-01 | **0** | 5.91e+00 | **0** | 1.06e+01 | <0.001 | W |
| Quintic | **0** | 2.23e-03 | **0** | 5.90e-03 | **0** | 6.86e-01 | **0** | 1.54e+00 | <0.001 | W |
| Rana ‡ | **-4.26e+03** | -3.92e+03 | **-4.18e+03** | -3.11e+03 | **-4.11e+03** | -3.20e+03 | **1.42e+02** | 4.17e+02 | <0.001 | W |
| Salomon ° | 2.00e-01 | **9.99e-02** | 1.40e+00 | **9.99e-02** | 1.91e+00 | **9.99e-02** | 1.43e+00 | **0** | <0.001 | L |
| YaoLiu04 ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Zacharov ° | 0 | **0** | 0 | **0** | 6.29e+00 | **0** | 2.02e+01 | **0** | <0.001 | L |
| ZeroSum ° | **0** | 1.06e+00 | **0** | 1.24e+00 | **0** | 1.27e+00 | **0** | 1.65e-01 | <0.001 | W |

*Tabla A120. Funciones matemáticas sin desplazar, D = 10, perfil 5000 × 10.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **0** | 0 | **2.74e-08** | 6.95e-07 | **5.11e-08** | 7.76e-07 | **5.61e-08** | 5.69e-07 | <0.001 | W |
| Ackley01 ° | 2.34e+00 | 2.50e+00 | 3.46e+00 | 3.39e+00 | 3.58e+00 | 3.36e+00 | 6.09e-01 | 4.26e-01 | 1.000 | T |
| Alpine01 ° | 1.52e-01 | 7.49e-01 | 1.29e+00 | 1.85e+00 | 1.29e+00 | 2.26e+00 | 7.61e-01 | 1.38e+00 | 0.073 | T |
| Alpine02 ‡ | **-3.63e+08** | -2.12e+08 | **-9.13e+07** | -2.57e+07 | **-1.12e+08** | -4.90e+07 | **7.61e+07** | 6.03e+07 | 0.006 | W |
| Brown ° | 2.33e-02 | 1.72e-02 | 7.37e-02 | 6.18e-02 | 8.05e-02 | 6.78e-02 | 4.00e-02 | 4.26e-02 | 1.000 | T |
| ChungReynolds ° | 7.99e+01 | 1.41e+02 | 9.59e+02 | 9.09e+02 | 1.44e+03 | 1.86e+03 | 1.39e+03 | 2.99e+03 | 1.000 | T |
| Cigar ° | 6.00e+06 | 2.64e+06 | 1.91e+07 | 2.01e+07 | 2.24e+07 | 2.37e+07 | 1.55e+07 | 1.85e+07 | 1.000 | T |
| CosineMixture | **0** | 1.07e-01 | **4.08e-02** | 4.52e-01 | **6.32e-02** | 6.65e-01 | **6.19e-02** | 9.21e-01 | <0.001 | W |
| Csendes ° | 0 | 0 | 7.00e-08 | 2.42e-08 | 4.17e-07 | 5.54e-08 | 1.56e-06 | 6.99e-08 | 0.170 | T |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **3.20e-01** | 3.50e-01 | **3.84e-01** | 5.30e-01 | **3.94e-01** | 5.12e-01 | **5.29e-02** | 9.13e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 1.57e-01 | **1.57e-01** | 6.27e-01 | **1.57e-01** | 5.76e-01 | **2.23e-01** | 1.38e-01 | **1.62e-01** | <0.001 | L |
| DixonPrice | 3.46e+00 | 2.18e+00 | 8.45e+00 | 6.35e+00 | 1.06e+01 | 6.58e+00 | 7.86e+00 | 2.78e+00 | 0.331 | T |
| DropWave ° | -7.86e-01 | **-9.36e-01** | -7.86e-01 | **-7.86e-01** | -7.43e-01 | **-7.90e-01** | 7.11e-02 | **6.51e-02** | 0.002 | L |
| EggHolder ‡ | -9.06e+03 | -9.93e+03 | -6.20e+03 | -5.49e+03 | -6.55e+03 | -6.08e+03 | 1.14e+03 | 1.36e+03 | 0.355 | T |
| Exponential ° | 3.16e-04 | 5.94e-04 | 1.46e-03 | 1.51e-03 | 1.66e-03 | 1.85e-03 | 9.48e-04 | 1.12e-03 | 1.000 | T |
| Griewank ° | 3.14e-01 | 4.53e-01 | 8.76e-01 | 8.25e-01 | 7.99e-01 | 8.04e-01 | 1.83e-01 | 1.47e-01 | 1.000 | T |
| Infinity ° | 0 | 0 | 7.00e-08 | 2.42e-08 | 4.17e-07 | 5.54e-08 | 1.56e-06 | 6.99e-08 | 0.170 | T |
| Katsuura ° | **0** | 7.13e+14 | **0** | 3.97e+24 | **4.97e+00** | 4.53e+30 | **1.85e+01** | 1.96e+31 | <0.001 | W |
| LennardJones ‡ | -1.18e+01 | -1.14e+01 | -9.35e+00 | -8.72e+00 | -9.19e+00 | -8.71e+00 | 1.88e+00 | 1.45e+00 | 1.000 | T |
| Levy03 | 1.04e-02 | 4.01e-03 | 4.18e-02 | 4.30e-02 | 7.09e-02 | 7.74e-02 | 7.17e-02 | 8.44e-02 | 1.000 | T |
| Mishra01 | **8.94e-07** | 2.72e-02 | **2.65e-03** | 1.32e-01 | **4.19e-03** | 1.25e-01 | **4.07e-03** | 5.12e-02 | <0.001 | W |
| Mishra02 | **8.10e-05** | 6.46e-02 | **6.49e-03** | 1.75e-01 | **8.48e-03** | 2.46e-01 | **6.42e-03** | 3.62e-01 | <0.001 | W |
| Mishra07 ‡ | 1.12e+27 | **1.21e+25** | 5.67e+30 | **3.89e+27** | 3.19e+31 | **7.08e+35** | 6.50e+31 | **1.84e+36** | <0.001 | L |
| Mishra11 ° | 0 | 0 | 4.64e-08 | 4.42e-08 | 2.99e-07 | 8.97e-07 | 8.23e-07 | 4.37e-06 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 1.83e+03 | 1.82e+03 | 1.93e+03 | 1.93e+03 | 1.93e+03 | 1.93e+03 | 2.23e+01 | 2.45e+01 | 1.000 | T |
| OddSquare ‡ | -9.32e-02 | **-4.86e-01** | -7.90e-06 | **-3.40e-02** | -3.59e-03 | **-8.59e-02** | 1.70e-02 | **1.17e-01** | <0.001 | L |
| Parsopoulos ‡ | **1.26e-16** | 2.41e-10 | **8.30e-08** | 1.88e-05 | **1.69e-05** | 6.06e-05 | **3.57e-05** | 8.38e-05 | 0.025 | W |
| Qing | 1.55e+04 | 6.70e+03 | 3.30e+05 | 1.84e+05 | 5.71e+05 | 3.98e+05 | 5.96e+05 | 5.10e+05 | 1.000 | T |
| Quintic | **8.78e+00** | 9.09e+00 | **1.97e+01** | 3.56e+01 | **2.11e+01** | 3.48e+01 | **8.65e+00** | 1.12e+01 | <0.001 | W |
| Rana ‡ | **-8.29e+03** | -4.39e+03 | **-5.85e+03** | -3.54e+03 | **-5.77e+03** | -3.60e+03 | **1.06e+03** | 3.44e+02 | <0.001 | W |
| Salomon ° | 6.00e-01 | **5.00e-01** | 1.10e+00 | **8.07e-01** | 1.07e+00 | **8.85e-01** | 2.71e-01 | **1.83e-01** | 0.025 | L |
| YaoLiu04 ° | 5.64e-01 | **3.01e-01** | 9.42e-01 | **6.03e-01** | 9.73e-01 | **6.22e-01** | 2.55e-01 | **2.14e-01** | <0.001 | L |
| Zacharov ° | 1.12e+00 | **7.76e-01** | 4.70e+00 | **1.81e+00** | 5.56e+00 | **1.93e+00** | 3.47e+00 | **7.45e-01** | <0.001 | L |
| ZeroSum ° | 1.05e+00 | 1.06e+00 | 1.63e+00 | 1.66e+00 | 1.63e+00 | 1.71e+00 | 4.07e-01 | 4.97e-01 | 1.000 | T |

*Tabla A121. Funciones matemáticas sin desplazar, D = 20, perfil 10 × 5000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **0** | 0 | **0** | 0 | **0** | 1.03e-08 | **0** | 2.39e-08 | <0.001 | W |
| Ackley01 ° | 2.53e-02 | 2.39e-02 | 1.25e-01 | 7.72e-02 | 5.41e-01 | 7.83e-02 | 6.26e-01 | 3.60e-02 | 0.069 | T |
| Alpine01 ° | 2.00e-03 | 5.59e-03 | 9.68e-03 | 1.20e-02 | 3.86e-02 | 5.40e-02 | 1.60e-01 | 9.75e-02 | 0.237 | T |
| Alpine02 ‡ | -4.36e+08 | -6.90e+08 | -1.56e+08 | -1.20e+08 | -1.60e+08 | -1.72e+08 | 1.08e+08 | 1.70e+08 | 1.000 | T |
| Brown ° | 1.21e-05 | 1.81e-05 | 5.79e-05 | 7.52e-05 | 9.22e-05 | 1.08e-04 | 8.31e-05 | 9.13e-05 | 1.000 | T |
| ChungReynolds ° | **1.70e-05** | 9.56e-05 | **2.60e-04** | 2.16e-03 | **5.72e-04** | 5.16e-03 | **1.25e-03** | 7.44e-03 | <0.001 | W |
| Cigar ° | **9.35e+02** | 4.53e+03 | **1.08e+04** | 2.48e+04 | **1.19e+04** | 3.52e+04 | **6.89e+03** | 3.21e+04 | <0.001 | W |
| CosineMixture | **0** | 1.81e-02 | **0** | 8.11e-02 | **0** | 9.79e-02 | **0** | 9.36e-02 | <0.001 | W |
| Csendes ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0.022 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **2.69e-01** | 2.86e-01 | **3.12e-01** | 3.79e-01 | **3.11e-01** | 4.06e-01 | **1.21e-02** | 8.98e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 1.57e-01 | 1.57e-01 | 6.27e-01 | 1.57e-01 | 5.59e-01 | 2.82e-01 | 2.49e-01 | 2.11e-01 | 0.242 | T |
| DixonPrice | 6.73e-01 | **6.69e-01** | 1.05e+00 | **7.08e-01** | 1.36e+00 | **7.75e-01** | 7.28e-01 | **1.24e-01** | <0.001 | L |
| DropWave ° | -7.86e-01 | **-9.36e-01** | -7.86e-01 | **-7.86e-01** | -7.41e-01 | **-8.46e-01** | 7.48e-02 | **7.50e-02** | <0.001 | L |
| EggHolder ‡ | **-1.36e+04** | -1.28e+04 | **-8.57e+03** | -6.06e+03 | **-9.25e+03** | -7.51e+03 | **2.66e+03** | 2.36e+03 | 0.049 | W |
| Exponential ° | **9.79e-08** | 4.89e-07 | **8.07e-07** | 2.32e-06 | **9.72e-07** | 2.89e-06 | **7.34e-07** | 2.17e-06 | <0.001 | W |
| Griewank ° | 6.18e-04 | 9.85e-04 | 1.49e-02 | 2.46e-02 | 1.81e-02 | 2.78e-02 | 1.54e-02 | 2.59e-02 | 1.000 | T |
| Infinity ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0.022 | L |
| Katsuura ° | **0** | 0 | **0** | 4.03e-03 | **0** | 2.36e-01 | **0** | 6.29e-01 | <0.001 | W |
| LennardJones ‡ | -1.23e+01 | -1.27e+01 | -1.13e+01 | -1.07e+01 | -1.02e+01 | -1.03e+01 | 2.04e+00 | 1.78e+00 | 1.000 | T |
| Levy03 | **3.44e-06** | 4.32e-05 | **3.37e-05** | 9.36e-05 | **5.90e-05** | 9.85e-05 | **7.34e-05** | 3.15e-05 | <0.001 | W |
| Mishra01 | **0** | 0 | **0** | 6.77e-02 | **0** | 6.16e-02 | **0** | 2.71e-02 | <0.001 | W |
| Mishra02 | **4.53e-08** | 1.93e-02 | **4.53e-08** | 7.56e-02 | **4.53e-08** | 7.81e-02 | **0** | 3.04e-02 | <0.001 | W |
| Mishra07 ‡ | 1.50e+27 | **2.70e+22** | 4.81e+29 | **5.62e+26** | 1.93e+30 | **3.10e+30** | 4.06e+30 | **1.70e+31** | <0.001 | L |
| Mishra11 ° | 0 | 0 | 3.09e-08 | 2.06e-08 | 1.16e-07 | 1.39e-07 | 2.45e-07 | 2.39e-07 | 1.000 | T |
| MultiModal ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| NeedleEye ° | 1.62e+03 | 1.81e+03 | 1.93e+03 | 1.91e+03 | 1.87e+03 | 1.89e+03 | 9.81e+01 | 5.35e+01 | 1.000 | T |
| OddSquare ‡ | -3.89e-01 | **-7.37e-01** | -2.22e-02 | **-3.90e-01** | -5.25e-02 | **-3.86e-01** | 9.00e-02 | **1.60e-01** | <0.001 | L |
| Parsopoulos ‡ | 6.44e-27 | 3.94e-10 | 3.63e-15 | 1.93e-07 | 2.47e-05 | 1.97e-05 | 6.11e-05 | 4.20e-05 | 0.663 | T |
| Qing | 1.58e+00 | 8.06e-01 | 3.48e+01 | 6.23e+01 | 3.38e+01 | 7.95e+01 | 2.30e+01 | 7.35e+01 | 0.212 | T |
| Quintic | **3.23e-01** | 4.57e-01 | **5.89e-01** | 5.41e+00 | **1.06e+00** | 6.09e+00 | **2.04e+00** | 4.67e+00 | <0.001 | W |
| Rana ‡ | **-9.16e+03** | -5.91e+03 | **-9.07e+03** | -3.89e+03 | **-8.91e+03** | -4.09e+03 | **8.40e+02** | 8.12e+02 | <0.001 | W |
| Salomon ° | 2.00e-01 | **2.00e-01** | 3.00e-01 | **2.00e-01** | 3.30e-01 | **2.40e-01** | 6.51e-02 | **4.98e-02** | <0.001 | L |
| YaoLiu04 ° | 7.59e-02 | **2.32e-02** | 4.50e-01 | **6.72e-02** | 4.74e-01 | **7.53e-02** | 2.49e-01 | **3.42e-02** | <0.001 | L |
| Zacharov ° | 1.87e-01 | **1.74e-02** | 1.24e+00 | **5.09e-02** | 1.12e+00 | **6.30e-02** | 5.92e-01 | **4.23e-02** | <0.001 | L |
| ZeroSum ° | 1.06e+00 | 1.06e+00 | 1.60e+00 | 1.52e+00 | 1.67e+00 | 1.58e+00 | 3.75e-01 | 3.97e-01 | 1.000 | T |

*Tabla A122. Funciones matemáticas sin desplazar, D = 20, perfil 25 × 2000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| Ackley01 ° | 1.06e-04 | 1.20e-04 | 1.08e-03 | 4.97e-04 | 3.28e-01 | 5.32e-04 | 6.14e-01 | 2.36e-04 | 0.258 | T |
| Alpine01 ° | **1.32e-05** | 1.19e-03 | **1.23e-04** | 3.22e-03 | **1.49e-04** | 3.12e-03 | **1.15e-04** | 1.00e-03 | <0.001 | W |
| Alpine02 ‡ | -3.44e+08 | -4.33e+08 | -9.63e+07 | -1.08e+08 | -1.24e+08 | -1.33e+08 | 8.59e+07 | 1.08e+08 | 1.000 | T |
| Brown ° | 0 | 0 | 0 | 0 | 1.19e-08 | 0 | 2.12e-08 | 0 | 1.000 | T |
| ChungReynolds ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | 0.029 | W |
| Cigar ° | 6.42e-02 | 4.89e-01 | 4.67e+00 | 2.51e+00 | 3.84e+02 | 2.83e+00 | 1.24e+03 | 1.96e+00 | 0.718 | T |
| CosineMixture | **0** | 1.86e-02 | **0** | 5.30e-02 | **0** | 5.90e-02 | **0** | 2.83e-02 | <0.001 | W |
| Csendes ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **2.94e-01** | 2.93e-01 | **3.11e-01** | 3.66e-01 | **3.12e-01** | 3.68e-01 | **1.04e-02** | 4.57e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 1.57e-01 | 1.57e-01 | 6.27e-01 | 1.57e-01 | 6.01e-01 | 3.29e-01 | 2.82e-01 | 2.30e-01 | 1.000 | T |
| DixonPrice | 9.68e-02 | 6.67e-01 | 6.69e-01 | 6.67e-01 | 8.46e-01 | 6.68e-01 | 4.09e-01 | 2.19e-03 | 0.303 | T |
| DropWave ° | -7.86e-01 | **-9.36e-01** | -7.86e-01 | **-9.36e-01** | -7.30e-01 | **-8.86e-01** | 7.97e-02 | **7.22e-02** | <0.001 | L |
| EggHolder ‡ | **-1.51e+04** | -1.15e+04 | **-1.26e+04** | -8.82e+03 | **-1.21e+04** | -8.11e+03 | **2.00e+03** | 2.15e+03 | <0.001 | W |
| Exponential ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| Griewank ° | 1.66e-08 | 1.04e-07 | 1.48e-02 | 9.05e-03 | 2.09e-02 | 9.70e-03 | 2.20e-02 | 1.15e-02 | 0.718 | T |
| Infinity ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.89e-08 | 1.000 | T |
| LennardJones ‡ | -1.23e+01 | -1.27e+01 | -1.19e+01 | -1.21e+01 | -1.13e+01 | -1.13e+01 | 1.57e+00 | 1.44e+00 | 1.000 | T |
| Levy03 | **0** | 1.27e-05 | **0** | 3.06e-05 | **0** | 1.17e-03 | **0** | 6.21e-03 | <0.001 | W |
| Mishra01 | **0** | 4.63e-03 | **0** | 4.37e-02 | **0** | 4.15e-02 | **0** | 1.53e-02 | <0.001 | W |
| Mishra02 | **4.53e-08** | 1.93e-02 | **4.53e-08** | 5.04e-02 | **4.53e-08** | 5.36e-02 | **0** | 1.67e-02 | <0.001 | W |
| Mishra07 ‡ | 2.72e+24 | **1.94e+24** | 8.15e+28 | **4.88e+26** | 9.23e+29 | **1.12e+31** | 2.92e+30 | **4.94e+31** | <0.001 | L |
| Mishra11 ° | 0 | 0 | 2.17e-08 | 1.41e-08 | 9.68e-08 | 1.12e-07 | 1.77e-07 | 2.55e-07 | 1.000 | T |
| MultiModal ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| NeedleEye ° | 1.41e+03 | 1.41e+03 | 1.81e+03 | 1.75e+03 | 1.79e+03 | 1.74e+03 | 1.28e+02 | 1.38e+02 | 0.258 | T |
| OddSquare ‡ | -2.07e-01 | **-7.39e-01** | -5.00e-02 | **-5.37e-01** | -6.03e-02 | **-5.37e-01** | 5.81e-02 | **1.42e-01** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 3.31e-13 | **1.34e-21** | 3.15e-07 | **1.94e-05** | 5.94e-05 | **6.19e-05** | 1.35e-04 | 0.028 | W |
| Qing | **1.90e-04** | 7.36e-01 | **5.59e-03** | 3.09e+01 | **1.59e-02** | 3.94e+01 | **2.15e-02** | 3.69e+01 | <0.001 | W |
| Quintic | **6.62e-04** | 2.36e-01 | **6.78e-03** | 7.32e-01 | **1.06e-02** | 2.49e+00 | **1.28e-02** | 3.28e+00 | <0.001 | W |
| Rana ‡ | **-9.15e+03** | -5.40e+03 | **-8.99e+03** | -4.11e+03 | **-9.01e+03** | -4.13e+03 | **5.70e+01** | 5.71e+02 | <0.001 | W |
| Salomon ° | 2.00e-01 | **9.99e-02** | 3.00e-01 | **2.00e-01** | 2.63e-01 | **1.93e-01** | 6.69e-02 | **2.54e-02** | <0.001 | L |
| YaoLiu04 ° | 2.38e-02 | **2.11e-03** | 1.65e-01 | **5.39e-03** | 1.99e-01 | **5.55e-03** | 1.40e-01 | **2.21e-03** | <0.001 | L |
| Zacharov ° | 8.89e-03 | **1.87e-04** | 2.14e-01 | **1.41e-03** | 3.17e-01 | **1.43e-03** | 3.81e-01 | **1.01e-03** | <0.001 | L |
| ZeroSum ° | 1.06e+00 | **1.05e+00** | 1.83e+00 | **1.40e+00** | 1.93e+00 | **1.48e+00** | 6.39e-01 | **2.49e-01** | 0.021 | L |

*Tabla A123. Funciones matemáticas sin desplazar, D = 20, perfil 50 × 1000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| Ackley01 ° | 1.78e-08 | **4.08e-08** | 1.79e-06 | **1.25e-07** | 5.96e-01 | **1.37e-07** | 8.37e-01 | **6.80e-08** | <0.001 | L |
| Alpine01 ° | **0** | 1.26e-03 | **4.92e-08** | 2.27e-03 | **3.57e-07** | 2.34e-03 | **6.55e-07** | 5.64e-04 | <0.001 | W |
| Alpine02 ‡ | -4.37e+08 | -4.36e+08 | -9.63e+07 | -9.63e+07 | -1.40e+08 | -1.28e+08 | 1.05e+08 | 9.62e+07 | 1.000 | T |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.361 | T |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Cigar ° | 0 | **0** | 3.64e-07 | **4.87e-08** | 2.80e-06 | **1.31e-07** | 6.35e-06 | **2.08e-07** | 0.005 | L |
| CosineMixture | **0** | 0 | **0** | 3.17e-02 | **0** | 4.19e-02 | **0** | 3.67e-02 | <0.001 | W |
| Csendes ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **2.94e-01** | 2.79e-01 | **3.28e-01** | 3.48e-01 | **3.22e-01** | 3.46e-01 | **1.33e-02** | 3.94e-02 | 0.033 | W |
| DeflectedCorrugatedSpring | 6.27e-01 | 1.57e-01 | 6.27e-01 | 6.27e-01 | 7.31e-01 | 4.39e-01 | 2.71e-01 | 2.34e-01 | 1.000 | T |
| DixonPrice | **7.53e-03** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **7.21e-01** | 6.67e-01 | **3.49e-01** | 1.13e-03 | 0.018 | W |
| DropWave ° | -7.86e-01 | **-9.36e-01** | -7.86e-01 | **-9.36e-01** | -7.25e-01 | **-8.91e-01** | 8.15e-02 | **7.01e-02** | <0.001 | L |
| EggHolder ‡ | **-1.47e+04** | -1.28e+04 | **-1.24e+04** | -9.79e+03 | **-1.17e+04** | -9.42e+03 | **2.58e+03** | 2.08e+03 | 0.001 | W |
| Exponential ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| Griewank ° | 0 | 0 | 1.11e-02 | 8.39e-03 | 1.33e-02 | 1.03e-02 | 1.26e-02 | 1.18e-02 | 1.000 | T |
| Infinity ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| LennardJones ‡ | **-1.27e+01** | -1.27e+01 | **-1.23e+01** | -1.19e+01 | **-1.18e+01** | -1.09e+01 | **1.57e+00** | 1.66e+00 | <0.001 | W |
| Levy03 | **0** | 5.71e-06 | **0** | 1.05e-05 | **0** | 1.20e-05 | **0** | 5.18e-06 | <0.001 | W |
| Mishra01 | **0** | 0 | **0** | 2.80e-02 | **0** | 2.92e-02 | **0** | 1.20e-02 | <0.001 | W |
| Mishra02 | **4.53e-08** | 2.66e-02 | **4.53e-08** | 3.85e-02 | **4.53e-08** | 4.33e-02 | **0** | 1.76e-02 | <0.001 | W |
| Mishra07 ‡ | 8.72e+25 | **4.35e+23** | 9.99e+28 | **4.75e+26** | 3.46e+29 | **8.98e+27** | 5.36e+29 | **4.30e+28** | <0.001 | L |
| Mishra11 ° | 0 | 0 | 6.12e-08 | 2.38e-08 | 1.61e-07 | 1.11e-07 | 4.25e-07 | 2.33e-07 | 1.000 | T |
| MultiModal ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| NeedleEye ° | 1.41e+03 | **8.11e+02** | 1.71e+03 | **1.45e+03** | 1.70e+03 | **1.48e+03** | 1.46e+02 | **3.22e+02** | 0.022 | L |
| OddSquare ‡ | -3.93e-01 | **-7.38e-01** | -3.07e-02 | **-5.36e-01** | -7.91e-02 | **-4.91e-01** | 9.80e-02 | **1.17e-01** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 1.33e-13 | **3.37e-32** | 1.82e-08 | **1.27e-05** | 2.47e-05 | **4.10e-05** | 5.91e-05 | 0.004 | W |
| Qing | **0** | 3.68e-01 | **0** | 1.38e+01 | **0** | 2.78e+01 | **1.12e-08** | 3.65e+01 | <0.001 | W |
| Quintic | **8.73e-08** | 1.29e-01 | **1.02e-06** | 2.83e-01 | **1.69e-02** | 8.13e-01 | **9.26e-02** | 1.73e+00 | <0.001 | W |
| Rana ‡ | **-9.11e+03** | -6.69e+03 | **-8.95e+03** | -4.17e+03 | **-8.95e+03** | -4.40e+03 | **5.65e+01** | 8.98e+02 | <0.001 | W |
| Salomon ° | 2.00e-01 | **9.99e-02** | 3.00e-01 | **2.00e-01** | 2.80e-01 | **1.73e-01** | 7.61e-02 | **4.50e-02** | <0.001 | L |
| YaoLiu04 ° | 7.79e-03 | **1.95e-05** | 1.23e-01 | **5.02e-05** | 1.61e-01 | **5.53e-05** | 1.51e-01 | **2.43e-05** | <0.001 | L |
| Zacharov ° | 2.27e-04 | **6.03e-08** | 7.21e-03 | **7.29e-07** | 2.54e-02 | **1.19e-06** | 8.14e-02 | **1.26e-06** | <0.001 | L |
| ZeroSum ° | 1.23e+00 | **1.15e+00** | 1.79e+00 | **1.50e+00** | 1.95e+00 | **1.53e+00** | 5.43e-01 | **2.98e-01** | 0.004 | L |

*Tabla A124. Funciones matemáticas sin desplazar, D = 20, perfil 100 × 500.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| Ackley01 ° | 0 | **0** | 1.16e+00 | **0** | 8.80e-01 | **0** | 9.65e-01 | **0** | <0.001 | L |
| Alpine01 ° | **0** | 0 | **0** | 1.38e-03 | **6.04e-07** | 1.34e-03 | **3.31e-06** | 8.13e-04 | <0.001 | W |
| Alpine02 ‡ | -3.44e+08 | -4.36e+08 | -5.83e+07 | -7.58e+07 | -7.59e+07 | -1.35e+08 | 6.28e+07 | 1.14e+08 | 0.212 | T |
| Brown ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| ChungReynolds ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Cigar ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| CosineMixture | **0** | 1.25e-02 | **0** | 2.23e-02 | **0** | 6.03e-02 | **0** | 1.47e-01 | <0.001 | W |
| Csendes ° | 0 | **0** | 0 | **0** | 0 | **0** | 2.08e-08 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | 2.78e-01 | 2.59e-01 | 3.28e-01 | 3.26e-01 | 3.24e-01 | 3.34e-01 | 1.82e-02 | 4.87e-02 | 1.000 | T |
| DeflectedCorrugatedSpring | 1.57e-01 | 1.57e-01 | 6.27e-01 | 6.27e-01 | 8.72e-01 | 4.70e-01 | 3.96e-01 | 2.25e-01 | 1.000 | T |
| DixonPrice | **7.01e-06** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **6.44e-01** | 6.67e-01 | **1.22e-01** | 2.24e-04 | <0.001 | W |
| DropWave ° | -7.86e-01 | **-9.36e-01** | -6.19e-01 | **-9.36e-01** | -6.72e-01 | **-8.96e-01** | 1.03e-01 | **6.77e-02** | <0.001 | L |
| EggHolder ‡ | **-1.51e+04** | -1.22e+04 | **-1.31e+04** | -9.68e+03 | **-1.29e+04** | -9.74e+03 | **1.08e+03** | 1.64e+03 | <0.001 | W |
| Exponential ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Griewank ° | 0 | **0** | 9.86e-03 | **0** | 1.36e-02 | **5.64e-03** | 1.42e-02 | **9.78e-03** | 0.049 | L |
| Infinity ° | 0 | **0** | 0 | **0** | 0 | **0** | 2.08e-08 | **0** | <0.001 | L |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| LennardJones ‡ | **-1.23e+01** | -1.27e+01 | **-1.23e+01** | -1.21e+01 | **-1.17e+01** | -1.13e+01 | **1.63e+00** | 1.55e+00 | 0.004 | W |
| Levy03 | **0** | 1.58e-06 | **0** | 3.76e-06 | **0** | 4.11e-06 | **0** | 1.59e-06 | <0.001 | W |
| Mishra01 | **0** | 5.47e-03 | **0** | 2.25e-02 | **0** | 2.31e-02 | **0** | 8.45e-03 | <0.001 | W |
| Mishra02 | **4.53e-08** | 1.47e-02 | **4.53e-08** | 2.96e-02 | **4.53e-08** | 7.10e-02 | **0** | 2.32e-01 | <0.001 | W |
| Mishra07 ‡ | 1.38e+24 | **1.15e+24** | 1.38e+29 | **3.09e+26** | 2.66e+29 | **7.62e+27** | 4.41e+29 | **2.81e+28** | <0.001 | L |
| Mishra11 ° | 0 | 0 | 3.61e-08 | 1.44e-08 | 4.53e-07 | 1.39e-07 | 1.93e-06 | 3.25e-07 | 0.768 | T |
| MultiModal ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| NeedleEye ° | 9.11e+02 | **0** | 1.51e+03 | **0** | 1.49e+03 | **1.20e+02** | 2.49e+02 | **4.59e+02** | <0.001 | L |
| OddSquare ‡ | -5.39e-01 | **-7.40e-01** | -1.24e-02 | **-5.37e-01** | -5.48e-02 | **-5.39e-01** | 1.06e-01 | **1.60e-01** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 9.13e-12 | **1.87e-32** | 1.14e-08 | **3.33e-06** | 1.07e-05 | **1.06e-05** | 3.18e-05 | <0.001 | W |
| Qing | **0** | 6.82e-01 | **0** | 1.56e+01 | **0** | 3.83e+01 | **0** | 4.26e+01 | <0.001 | W |
| Quintic | **0** | 5.71e-02 | **0** | 1.48e-01 | **0** | 5.52e-01 | **0** | 1.44e+00 | <0.001 | W |
| Rana ‡ | **-9.00e+03** | -6.47e+03 | **-8.89e+03** | -4.64e+03 | **-8.90e+03** | -4.82e+03 | **4.33e+01** | 1.01e+03 | <0.001 | W |
| Salomon ° | 2.00e-01 | **9.99e-02** | 3.00e-01 | **2.00e-01** | 3.20e-01 | **1.63e-01** | 8.05e-02 | **4.90e-02** | <0.001 | L |
| YaoLiu04 ° | 1.86e-03 | **0** | 8.95e-02 | **2.53e-08** | 1.17e-01 | **3.23e-08** | 1.17e-01 | **2.66e-08** | <0.001 | L |
| Zacharov ° | 1.41e-06 | **0** | 1.27e-04 | **0** | 5.85e-04 | **0** | 1.04e-03 | **0** | <0.001 | L |
| ZeroSum ° | 1.00e+00 | 1.06e+00 | 1.23e+00 | 1.42e+00 | 1.39e+00 | 1.47e+00 | 4.04e-01 | 2.80e-01 | 0.394 | T |

*Tabla A125. Funciones matemáticas sin desplazar, D = 20, perfil 200 × 250.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| Ackley01 ° | 0 | **0** | 1.65e+00 | **0** | 1.62e+00 | **0** | 9.43e-01 | **0** | <0.001 | L |
| Alpine01 ° | **0** | 2.97e-05 | **0** | 9.35e-04 | **0** | 1.02e-03 | **0** | 6.81e-04 | <0.001 | W |
| Alpine02 ‡ | -2.64e+08 | -7.22e+08 | -5.72e+07 | -7.57e+07 | -6.73e+07 | -1.55e+08 | 5.78e+07 | 1.65e+08 | 0.219 | T |
| Brown ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| ChungReynolds ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Cigar ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| CosineMixture | **0** | 1.42e-02 | **0** | 2.44e-02 | **0** | 3.89e-02 | **0** | 3.23e-02 | <0.001 | W |
| Csendes ° | 0 | **0** | 0 | **0** | 0 | **0** | 2.08e-08 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | 3.11e-01 | 2.68e-01 | 3.28e-01 | 3.29e-01 | 3.26e-01 | 3.36e-01 | 1.21e-02 | 4.54e-02 | 1.000 | T |
| DeflectedCorrugatedSpring | 6.27e-01 | **1.57e-01** | 6.27e-01 | **1.57e-01** | 9.14e-01 | **3.60e-01** | 3.84e-01 | **2.37e-01** | 0.003 | L |
| DixonPrice | **0** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **6.44e-01** | 6.67e-01 | **1.22e-01** | 3.21e-04 | <0.001 | W |
| DropWave ° | -7.86e-01 | **-9.36e-01** | -6.19e-01 | **-9.36e-01** | -6.41e-01 | **-9.11e-01** | 1.11e-01 | **5.70e-02** | <0.001 | L |
| EggHolder ‡ | **-1.47e+04** | -1.28e+04 | **-1.25e+04** | -1.02e+04 | **-1.22e+04** | -9.65e+03 | **1.91e+03** | 1.99e+03 | <0.001 | W |
| Exponential ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Griewank ° | 0 | 0 | 1.35e-02 | 8.03e-03 | 1.79e-02 | 9.05e-03 | 1.97e-02 | 1.25e-02 | 0.244 | T |
| Infinity ° | 0 | **0** | 0 | **0** | 0 | **0** | 2.08e-08 | **0** | <0.001 | L |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| LennardJones ‡ | **-1.27e+01** | -1.27e+01 | **-1.23e+01** | -1.17e+01 | **-1.19e+01** | -1.11e+01 | **1.45e+00** | 1.84e+00 | <0.001 | W |
| Levy03 | **0** | 1.60e-06 | **0** | 2.81e-06 | **6.31e-02** | 3.28e-06 | **3.46e-01** | 1.26e-06 | <0.001 | W |
| Mishra01 | **0** | 0 | **0** | 1.91e-02 | **0** | 1.67e-02 | **0** | 7.08e-03 | <0.001 | W |
| Mishra02 | **4.53e-08** | 4.53e-08 | **4.53e-08** | 2.32e-02 | **4.53e-08** | 2.41e-02 | **0** | 9.55e-03 | <0.001 | W |
| Mishra07 ‡ | 2.35e+25 | **1.06e+22** | 1.27e+29 | **1.88e+26** | 2.07e+29 | **7.35e+26** | 2.28e+29 | **1.06e+27** | <0.001 | L |
| Mishra11 ° | 0 | 0 | 1.70e-08 | 2.27e-08 | 6.00e-08 | 1.04e-07 | 8.56e-08 | 2.25e-07 | 1.000 | T |
| MultiModal ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| NeedleEye ° | 4.15e+02 | **0** | 1.36e+03 | **0** | 1.28e+03 | **4.19e+02** | 4.18e+02 | **7.75e+02** | <0.001 | L |
| OddSquare ‡ | -2.85e-01 | **-7.40e-01** | -1.02e-02 | **-5.37e-01** | -3.12e-02 | **-5.28e-01** | 5.45e-02 | **1.42e-01** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 3.22e-11 | **1.87e-32** | 6.15e-09 | **5.03e-06** | 6.65e-06 | **1.22e-05** | 2.07e-05 | 0.003 | W |
| Qing | **0** | 3.68e-01 | **0** | 3.43e+01 | **0** | 3.76e+01 | **0** | 2.88e+01 | <0.001 | W |
| Quintic | **0** | 5.72e-02 | **0** | 1.16e-01 | **0** | 5.05e-01 | **0** | 1.43e+00 | <0.001 | W |
| Rana ‡ | **-8.98e+03** | -7.28e+03 | **-8.92e+03** | -4.60e+03 | **-8.91e+03** | -4.61e+03 | **4.33e+01** | 8.39e+02 | <0.001 | W |
| Salomon ° | 2.00e-01 | **9.99e-02** | 3.00e-01 | **2.00e-01** | 3.40e-01 | **1.53e-01** | 8.94e-02 | **5.07e-02** | <0.001 | L |
| YaoLiu04 ° | 8.67e-03 | **0** | 5.48e-02 | **0** | 1.10e-01 | **0** | 1.08e-01 | **0** | <0.001 | L |
| Zacharov ° | 1.01e-07 | **0** | 1.73e-05 | **0** | 1.89e-04 | **0** | 4.38e-04 | **0** | <0.001 | L |
| ZeroSum ° | **1.00e+00** | 1.17e+00 | **1.06e+00** | 1.40e+00 | **1.10e+00** | 1.49e+00 | **1.32e-01** | 2.56e-01 | <0.001 | W |

*Tabla A126. Funciones matemáticas sin desplazar, D = 20, perfil 250 × 200.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| Ackley01 ° | 0 | **0** | 2.09e+00 | **0** | 2.14e+00 | **0** | 1.38e+00 | **0** | <0.001 | L |
| Alpine01 ° | **0** | 0 | **0** | 5.18e-04 | **0** | 7.49e-04 | **0** | 6.61e-04 | <0.001 | W |
| Alpine02 ‡ | -2.08e+08 | -3.36e+08 | -4.59e+07 | -9.65e+07 | -6.42e+07 | -1.17e+08 | 4.81e+07 | 8.44e+07 | 0.081 | T |
| Brown ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| ChungReynolds ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Cigar ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| CosineMixture | **0** | 9.91e-03 | **0** | 1.93e-02 | **0** | 2.53e-02 | **0** | 1.95e-02 | <0.001 | W |
| Csendes ° | 0 | **0** | 0 | **0** | 3.47e-08 | **0** | 9.79e-08 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | 3.28e-01 | 2.75e-01 | 3.44e-01 | 3.48e-01 | 3.37e-01 | 3.53e-01 | 8.12e-03 | 3.81e-02 | 0.350 | T |
| DeflectedCorrugatedSpring | 6.27e-01 | **1.57e-01** | 1.41e+00 | **6.27e-01** | 1.25e+00 | **4.70e-01** | 4.96e-01 | **2.25e-01** | <0.001 | L |
| DixonPrice | **0** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **6.44e-01** | 6.67e-01 | **1.22e-01** | 1.12e-05 | <0.001 | W |
| DropWave ° | -7.86e-01 | **-9.36e-01** | -6.19e-01 | **-9.36e-01** | -5.76e-01 | **-9.16e-01** | 9.91e-02 | **5.20e-02** | <0.001 | L |
| EggHolder ‡ | **-1.55e+04** | -1.23e+04 | **-1.27e+04** | -9.72e+03 | **-1.25e+04** | -9.37e+03 | **1.30e+03** | 1.81e+03 | <0.001 | W |
| Exponential ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Griewank ° | 0 | **0** | 2.21e-02 | **0** | 2.79e-02 | **4.96e-03** | 2.19e-02 | **8.42e-03** | <0.001 | L |
| Infinity ° | 0 | **0** | 0 | **0** | 3.47e-08 | **0** | 9.79e-08 | **0** | <0.001 | L |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| LennardJones ‡ | **-1.23e+01** | -1.23e+01 | **-1.23e+01** | -1.23e+01 | **-1.17e+01** | -1.13e+01 | **1.74e+00** | 1.67e+00 | <0.001 | W |
| Levy03 | **0** | 4.68e-07 | **0** | 1.42e-06 | **3.02e-02** | 2.11e-03 | **1.65e-01** | 1.16e-02 | <0.001 | W |
| Mishra01 | **0** | 6.84e-03 | **0** | 1.44e-02 | **0** | 2.49e-01 | **0** | 1.28e+00 | <0.001 | W |
| Mishra02 | **4.53e-08** | 1.08e-02 | **4.53e-08** | 1.74e-02 | **4.53e-08** | 8.66e-02 | **0** | 3.62e-01 | <0.001 | W |
| Mishra07 ‡ | 4.76e+25 | **1.35e+22** | 1.55e+29 | **7.12e+25** | 4.36e+29 | **8.13e+26** | 7.33e+29 | **1.74e+27** | <0.001 | L |
| Mishra11 ° | 0 | 0 | 1.83e-08 | 1.79e-08 | 9.68e-08 | 6.85e-08 | 2.18e-07 | 1.47e-07 | 1.000 | T |
| MultiModal ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| NeedleEye ° | 0 | **0** | 0 | **0** | 2.96e+02 | **0** | 5.72e+02 | **0** | 0.008 | L |
| OddSquare ‡ | -1.51e-01 | **-7.41e-01** | -2.14e-05 | **-3.91e-01** | -1.65e-02 | **-4.39e-01** | 3.43e-02 | **1.77e-01** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 1.74e-12 | **1.87e-32** | 1.35e-08 | **1.95e-06** | 9.96e-06 | **8.03e-06** | 2.14e-05 | <0.001 | W |
| Qing | **0** | 1.56e-02 | **0** | 1.53e+01 | **0** | 3.58e+01 | **0** | 4.85e+01 | <0.001 | W |
| Quintic | **0** | 3.20e-02 | **0** | 7.92e-02 | **0** | 1.04e-01 | **0** | 6.43e-02 | <0.001 | W |
| Rana ‡ | **-9.01e+03** | -6.65e+03 | **-8.88e+03** | -4.86e+03 | **-8.88e+03** | -4.98e+03 | **5.67e+01** | 9.17e+02 | <0.001 | W |
| Salomon ° | 2.00e-01 | **9.99e-02** | 5.00e-01 | **2.00e-01** | 5.10e-01 | **1.53e-01** | 2.59e-01 | **5.07e-02** | <0.001 | L |
| YaoLiu04 ° | 9.79e-03 | **0** | 6.68e-02 | **0** | 1.18e-01 | **0** | 1.42e-01 | **0** | <0.001 | L |
| Zacharov ° | 0 | **0** | 1.92e-08 | **0** | 6.06e-06 | **0** | 2.43e-05 | **0** | <0.001 | L |
| ZeroSum ° | **0** | 1.06e+00 | **0** | 1.40e+00 | **3.33e-01** | 1.44e+00 | **4.80e-01** | 2.02e-01 | <0.001 | W |

*Tabla A127. Funciones matemáticas sin desplazar, D = 20, perfil 500 × 100.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| Ackley01 ° | 0 | **0** | 3.02e+00 | **0** | 3.07e+00 | **0** | 1.57e+00 | **0** | <0.001 | L |
| Alpine01 ° | **0** | 0 | **0** | 3.11e-04 | **0** | 4.79e-04 | **0** | 4.88e-04 | <0.001 | W |
| Alpine02 ‡ | -9.68e+07 | **-4.37e+08** | -2.72e+07 | **-1.10e+08** | -3.15e+07 | **-1.23e+08** | 2.41e+07 | **9.57e+07** | <0.001 | L |
| Brown ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| ChungReynolds ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Cigar ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| CosineMixture | **0** | 0 | **0** | 1.21e-02 | **0** | 5.27e-02 | **0** | 1.58e-01 | <0.001 | W |
| Csendes ° | 0 | **0** | 8.28e-08 | **0** | 1.46e-07 | **0** | 1.85e-07 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **3.11e-01** | 2.77e-01 | **3.44e-01** | 3.62e-01 | **3.39e-01** | 3.71e-01 | **9.72e-03** | 5.51e-02 | 0.014 | W |
| DeflectedCorrugatedSpring | 6.27e-01 | **1.57e-01** | 1.41e+00 | **6.27e-01** | 1.82e+00 | **4.86e-01** | 7.51e-01 | **2.19e-01** | <0.001 | L |
| DixonPrice | **6.67e-01** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **0** | 5.37e-05 | <0.001 | W |
| DropWave ° | -7.86e-01 | **-9.36e-01** | -4.78e-01 | **-9.36e-01** | -4.60e-01 | **-9.16e-01** | 1.40e-01 | **5.20e-02** | <0.001 | L |
| EggHolder ‡ | **-1.44e+04** | -1.22e+04 | **-1.20e+04** | -9.75e+03 | **-1.16e+04** | -9.62e+03 | **1.83e+03** | 1.62e+03 | <0.001 | W |
| Exponential ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Griewank ° | 0 | **0** | 3.32e-02 | **0** | 4.14e-02 | **5.52e-03** | 3.42e-02 | **1.18e-02** | <0.001 | L |
| Infinity ° | 0 | **0** | 8.28e-08 | **0** | 1.46e-07 | **0** | 1.85e-07 | **0** | <0.001 | L |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| LennardJones ‡ | **-1.23e+01** | -1.27e+01 | **-1.23e+01** | -1.22e+01 | **-1.18e+01** | -1.06e+01 | **1.64e+00** | 2.38e+00 | 0.010 | W |
| Levy03 | **0** | 3.10e-07 | **0** | 5.43e-07 | **1.23e-01** | 4.23e-03 | **4.05e-01** | 1.61e-02 | <0.001 | W |
| Mishra01 | **0** | 1.08e-03 | **0** | 1.30e-02 | **0** | 2.28e-01 | **0** | 1.18e+00 | <0.001 | W |
| Mishra02 | **4.53e-08** | 4.39e-03 | **4.53e-08** | 1.56e-02 | **4.53e-08** | 8.44e-02 | **0** | 3.57e-01 | <0.001 | W |
| Mishra07 ‡ | 6.69e+25 | **1.14e+24** | 3.24e+28 | **1.95e+26** | 2.40e+29 | **8.97e+26** | 7.15e+29 | **1.78e+27** | <0.001 | L |
| Mishra11 ° | 0 | 0 | 0 | 1.46e-08 | 7.58e-08 | 7.89e-08 | 1.41e-07 | 2.18e-07 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 0 | 0 | 0 | 0 | 1.15e+02 | 0 | 4.13e+02 | 0 | 0.408 | T |
| OddSquare ‡ | -5.82e-02 | **-7.39e-01** | -2.24e-08 | **-3.91e-01** | -1.94e-03 | **-4.05e-01** | 1.06e-02 | **1.29e-01** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 4.65e-12 | **1.87e-32** | 3.17e-09 | **8.00e-06** | 2.70e-05 | **4.38e-05** | 1.30e-04 | <0.001 | W |
| Qing | **0** | 1.17e-01 | **0** | 2.59e+01 | **0** | 4.14e+01 | **0** | 3.90e+01 | <0.001 | W |
| Quintic | **0** | 2.53e-02 | **0** | 6.01e-02 | **0** | 5.14e-01 | **0** | 1.37e+00 | <0.001 | W |
| Rana ‡ | **-8.89e+03** | -6.04e+03 | **-8.83e+03** | -4.52e+03 | **-8.82e+03** | -4.61e+03 | **5.01e+01** | 7.38e+02 | <0.001 | W |
| Salomon ° | 2.00e-01 | **9.99e-02** | 8.00e-01 | **9.99e-02** | 7.83e-01 | **1.43e-01** | 3.53e-01 | **5.04e-02** | <0.001 | L |
| YaoLiu04 ° | 1.53e-03 | **0** | 3.25e-02 | **0** | 1.29e-01 | **0** | 2.85e-01 | **0** | <0.001 | L |
| Zacharov ° | 0 | **0** | 2.21e-06 | **0** | 9.66e-03 | **0** | 4.74e-02 | **0** | <0.001 | L |
| ZeroSum ° | **0** | 1.04e+00 | **0** | 1.36e+00 | **0** | 1.40e+00 | **0** | 1.83e-01 | <0.001 | W |

*Tabla A128. Funciones matemáticas sin desplazar, D = 20, perfil 1000 × 50.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| Ackley01 ° | 0 | **0** | 5.11e+00 | **0** | 5.86e+00 | **0** | 3.72e+00 | **0** | <0.001 | L |
| Alpine01 ° | **0** | 0 | **0** | 3.40e-04 | **0** | 5.32e-04 | **0** | 6.32e-04 | <0.001 | W |
| Alpine02 ‡ | -9.90e+07 | **-4.37e+08** | -2.42e+07 | **-5.15e+07** | -2.60e+07 | **-7.70e+07** | 2.38e+07 | **8.71e+07** | 0.004 | L |
| Brown ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| ChungReynolds ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Cigar ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| CosineMixture | **0** | 8.02e-03 | **0** | 1.54e-02 | **0** | 1.14e-01 | **0** | 2.47e-01 | <0.001 | W |
| Csendes ° | 0 | **0** | 1.55e-07 | **0** | 3.03e-07 | **0** | 3.29e-07 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | 2.94e-01 | 2.99e-01 | 3.44e-01 | 3.65e-01 | 3.43e-01 | 3.61e-01 | 1.42e-02 | 3.51e-02 | 0.114 | T |
| DeflectedCorrugatedSpring | 6.27e-01 | **1.57e-01** | 2.51e+00 | **6.27e-01** | 2.20e+00 | **5.33e-01** | 9.15e-01 | **1.91e-01** | <0.001 | L |
| DixonPrice | **0** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **5.78e-01** | 6.67e-01 | **2.30e-01** | 6.68e-06 | <0.001 | W |
| DropWave ° | -6.19e-01 | **-9.36e-01** | -2.30e-01 | **-9.36e-01** | -2.47e-01 | **-9.16e-01** | 1.27e-01 | **5.20e-02** | <0.001 | L |
| EggHolder ‡ | **-1.35e+04** | -1.17e+04 | **-1.12e+04** | -9.89e+03 | **-1.13e+04** | -9.75e+03 | **9.40e+02** | 1.10e+03 | <0.001 | W |
| Exponential ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Griewank ° | 0 | **0** | 2.71e-02 | **0** | 5.70e-02 | **6.05e-03** | 6.66e-02 | **1.56e-02** | <0.001 | L |
| Infinity ° | 0 | **0** | 1.55e-07 | **0** | 3.03e-07 | **0** | 3.29e-07 | **0** | <0.001 | L |
| Katsuura ° | 0 | 0 | 0 | 0 | 5.26e+07 | 0 | 2.88e+08 | 0 | 0.408 | T |
| LennardJones ‡ | **-1.23e+01** | -1.27e+01 | **-1.23e+01** | -1.23e+01 | **-1.14e+01** | -1.12e+01 | **2.06e+00** | 2.09e+00 | 0.035 | W |
| Levy03 | **0** | 9.14e-08 | **0** | 4.51e-07 | **9.05e-02** | 6.00e-03 | **2.76e-01** | 1.84e-02 | <0.001 | W |
| Mishra01 | **0** | 0 | **0** | 1.01e-02 | **0** | 2.46e+00 | **0** | 1.10e+01 | <0.001 | W |
| Mishra02 | **4.53e-08** | 6.33e-03 | **4.53e-08** | 1.27e-02 | **4.53e-08** | 3.13e-01 | **0** | 1.30e+00 | <0.001 | W |
| Mishra07 ‡ | 1.20e+26 | **1.78e+23** | 1.17e+29 | **6.87e+25** | 4.67e+29 | **3.65e+26** | 7.54e+29 | **6.65e+26** | <0.001 | L |
| Mishra11 ° | 0 | 0 | 2.20e-08 | 0 | 8.13e-08 | 3.17e-08 | 1.54e-07 | 6.81e-08 | 0.643 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 0 | 0 | 0 | 0 | 8.82e+01 | 0 | 3.72e+02 | 0 | 0.643 | T |
| OddSquare ‡ | -1.76e-03 | **-5.38e-01** | -3.38e-15 | **-2.85e-01** | -5.87e-05 | **-2.78e-01** | 3.20e-04 | **1.32e-01** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 2.12e-12 | **1.87e-32** | 1.83e-09 | **2.68e-03** | 1.22e-05 | **1.47e-02** | 3.30e-05 | <0.001 | W |
| Qing | **0** | 9.14e-02 | **0** | 3.31e+01 | **0** | 4.87e+01 | **0** | 5.96e+01 | <0.001 | W |
| Quintic | **0** | 1.76e-02 | **0** | 3.50e-02 | **0** | 1.45e+00 | **0** | 3.13e+00 | <0.001 | W |
| Rana ‡ | **-8.89e+03** | -6.17e+03 | **-8.82e+03** | -4.48e+03 | **-8.71e+03** | -4.55e+03 | **3.19e+02** | 7.68e+02 | <0.001 | W |
| Salomon ° | 6.00e-01 | **9.99e-02** | 1.55e+00 | **9.99e-02** | 1.85e+00 | **1.23e-01** | 9.62e-01 | **4.30e-02** | <0.001 | L |
| YaoLiu04 ° | 3.86e-03 | **0** | 9.04e-02 | **0** | 1.22e-01 | **0** | 1.18e-01 | **0** | <0.001 | L |
| Zacharov ° | 6.82e-08 | **0** | 4.64e-05 | **0** | 9.90e-01 | **0** | 4.85e+00 | **0** | <0.001 | L |
| ZeroSum ° | **0** | 1.02e+00 | **0** | 1.32e+00 | **3.33e-02** | 1.34e+00 | **1.83e-01** | 2.23e-01 | <0.001 | W |

*Tabla A129. Funciones matemáticas sin desplazar, D = 20, perfil 2000 × 25.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| Ackley01 ° | 8.68e+00 | **0** | 1.39e+01 | **0** | 1.39e+01 | **0** | 3.35e+00 | **0** | <0.001 | L |
| Alpine01 ° | 0 | 0 | 0 | 1.20e-04 | 1.48e-01 | 4.76e-04 | 8.11e-01 | 6.08e-04 | 0.333 | T |
| Alpine02 ‡ | -2.08e+08 | **-1.56e+08** | -5.89e+06 | **-4.41e+07** | -1.64e+07 | **-4.87e+07** | 3.74e+07 | **4.36e+07** | 0.002 | L |
| Brown ° | 0 | **0** | 0 | **0** | 1.33e-01 | **0** | 5.07e-01 | **0** | <0.001 | L |
| ChungReynolds ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Cigar ° | 0 | **0** | 0 | **0** | 1.67e+03 | **0** | 3.79e+03 | **0** | <0.001 | L |
| CosineMixture | **0** | 5.33e-03 | **0** | 8.15e-02 | **0** | 4.48e-01 | **0** | 5.07e-01 | <0.001 | W |
| Csendes ° | 0 | **0** | 4.86e-07 | **0** | 4.58e-07 | **0** | 3.75e-07 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | 2.60e-01 | 2.46e-01 | 3.44e-01 | 3.25e-01 | 3.44e-01 | 3.28e-01 | 2.79e-02 | 4.08e-02 | 0.333 | T |
| DeflectedCorrugatedSpring | 1.41e+00 | **1.57e-01** | 3.92e+00 | **6.27e-01** | 3.70e+00 | **4.53e-01** | 1.47e+00 | **2.29e-01** | <0.001 | L |
| DixonPrice | **0** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **3.26e+00** | 6.67e-01 | **1.47e+01** | 2.87e-05 | <0.001 | W |
| DropWave ° | -2.89e-01 | **-9.36e-01** | -1.08e-01 | **-9.36e-01** | -1.27e-01 | **-9.31e-01** | 6.98e-02 | **2.75e-02** | <0.001 | L |
| EggHolder ‡ | **-1.29e+04** | -1.21e+04 | **-1.06e+04** | -9.34e+03 | **-1.06e+04** | -9.27e+03 | **1.26e+03** | 1.34e+03 | 0.004 | W |
| Exponential ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Griewank ° | 0 | **0** | 1.02e-01 | **0** | 2.02e-01 | **6.34e-03** | 2.64e-01 | **1.01e-02** | <0.001 | L |
| Infinity ° | 0 | **0** | 4.86e-07 | **0** | 4.58e-07 | **0** | 3.75e-07 | **0** | <0.001 | L |
| Katsuura ° | 0 | **0** | 0 | **0** | 1.28e+08 | **0** | 5.80e+08 | **0** | 0.003 | L |
| LennardJones ‡ | -1.27e+01 | -1.27e+01 | -1.23e+01 | -1.22e+01 | -1.03e+01 | -1.10e+01 | 2.65e+00 | 2.07e+00 | 1.000 | T |
| Levy03 | **0** | 6.30e-08 | **0** | 6.23e-02 | **5.11e-01** | 5.89e-02 | **1.37e+00** | 4.94e-02 | <0.001 | W |
| Mishra01 | **0** | 0 | **0** | 9.23e-03 | **0** | 1.32e+00 | **0** | 2.68e+00 | <0.001 | W |
| Mishra02 | **4.53e-08** | 4.53e-08 | **4.53e-08** | 1.23e-02 | **2.98e-01** | 6.33e-01 | **1.31e+00** | 1.78e+00 | <0.001 | W |
| Mishra07 ‡ | 0 | **4.42e+23** | 1.96e+28 | **2.06e+26** | 1.48e+29 | **5.83e+26** | 3.56e+29 | **1.06e+27** | <0.001 | L |
| Mishra11 ° | 0 | 0 | 0 | 0 | 3.20e-08 | 4.49e-08 | 8.14e-08 | 1.00e-07 | 0.199 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| OddSquare ‡ | -2.34e-24 | **-2.85e-01** | -2.91e-69 | **-4.54e-03** | -7.82e-26 | **-9.03e-02** | 4.28e-25 | **1.14e-01** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 1.88e-12 | **1.87e-32** | 3.24e-09 | **1.38e-05** | 2.40e-06 | **7.48e-05** | 7.60e-06 | <0.001 | W |
| Qing | **0** | 3.80e+01 | **0** | 1.56e+02 | **0** | 2.18e+02 | **0** | 2.01e+02 | <0.001 | W |
| Quintic | **0** | 1.89e-02 | **0** | 4.88e+00 | **7.09e-07** | 5.92e+00 | **2.97e-06** | 4.23e+00 | <0.001 | W |
| Rana ‡ | **-8.87e+03** | -6.16e+03 | **-8.72e+03** | -4.54e+03 | **-8.55e+03** | -4.65e+03 | **3.59e+02** | 8.42e+02 | <0.001 | W |
| Salomon ° | 2.90e+00 | **9.99e-02** | 5.45e+00 | **9.99e-02** | 5.99e+00 | **1.30e-01** | 1.76e+00 | **4.66e-02** | <0.001 | L |
| YaoLiu04 ° | 1.85e-01 | **0** | 6.25e-01 | **0** | 7.52e-01 | **0** | 5.18e-01 | **0** | <0.001 | L |
| Zacharov ° | 1.17e-08 | **0** | 1.34e-04 | **0** | 1.11e+01 | **0** | 2.63e+01 | **0** | <0.001 | L |
| ZeroSum ° | **0** | 1.03e+00 | **0** | 1.37e+00 | **6.67e-02** | 1.36e+00 | **2.54e-01** | 1.77e-01 | <0.001 | W |

*Tabla A130. Funciones matemáticas sin desplazar, D = 20, perfil 5000 × 10.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 1.11e-06 | 7.10e-07 | 7.68e-06 | 7.84e-06 | 8.40e-06 | 8.25e-06 | 6.80e-06 | 4.79e-06 | 1.000 | T |
| Ackley01 ° | 5.03e+00 | **4.46e+00** | 6.73e+00 | **5.65e+00** | 6.65e+00 | **5.81e+00** | 7.27e-01 | **7.28e-01** | 0.003 | L |
| Alpine01 ° | **2.18e+00** | 3.47e+00 | **4.23e+00** | 7.24e+00 | **5.08e+00** | 7.46e+00 | **2.58e+00** | 1.50e+00 | 0.002 | W |
| Alpine02 ‡ | **-7.50e+11** | -1.37e+11 | **-1.42e+11** | -2.71e+09 | **-2.14e+11** | -1.80e+10 | **1.98e+11** | 3.36e+10 | <0.001 | W |
| Brown ° | 4.63e-01 | **4.39e-01** | 1.14e+00 | **8.09e-01** | 1.28e+00 | **8.76e-01** | 5.26e-01 | **3.14e-01** | 0.015 | L |
| ChungReynolds ° | 3.47e+04 | 1.92e+04 | 1.34e+05 | 9.16e+04 | 1.58e+05 | 1.16e+05 | 1.01e+05 | 8.50e+04 | 0.893 | T |
| Cigar ° | 1.12e+08 | 9.55e+07 | 3.21e+08 | 2.63e+08 | 3.27e+08 | 2.85e+08 | 1.34e+08 | 1.11e+08 | 1.000 | T |
| CosineMixture | **1.84e-01** | 8.45e-01 | **7.22e-01** | 3.01e+00 | **7.06e-01** | 3.07e+00 | **3.01e-01** | 1.32e+00 | <0.001 | W |
| Csendes ° | 1.43e-06 | **5.90e-08** | 2.58e-05 | **5.16e-06** | 3.53e-05 | **8.64e-06** | 2.83e-05 | **9.02e-06** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **3.40e-01** | 4.01e-01 | **4.60e-01** | 5.40e-01 | **4.62e-01** | 5.60e-01 | **6.02e-02** | 8.75e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 6.27e-01 | **1.57e-01** | 1.41e+00 | **6.27e-01** | 1.24e+00 | **5.34e-01** | 4.24e-01 | **1.72e-01** | <0.001 | L |
| DixonPrice | 7.48e+01 | **3.11e+01** | 2.37e+02 | **1.23e+02** | 3.05e+02 | **1.37e+02** | 2.48e+02 | **8.56e+01** | 0.003 | L |
| DropWave ° | -6.19e-01 | **-6.19e-01** | -4.78e-01 | **-6.19e-01** | -5.09e-01 | **-5.60e-01** | 7.92e-02 | **6.99e-02** | 0.002 | L |
| EggHolder ‡ | -1.12e+04 | -9.56e+03 | -7.43e+03 | -6.98e+03 | -7.46e+03 | -7.04e+03 | 1.04e+03 | 9.85e+02 | 0.471 | T |
| Exponential ° | 1.03e-02 | 6.91e-03 | 1.81e-02 | 1.50e-02 | 1.96e-02 | 1.60e-02 | 6.84e-03 | 5.59e-03 | 0.302 | T |
| Griewank ° | 1.04e+00 | 1.03e+00 | 1.10e+00 | 1.08e+00 | 1.10e+00 | 1.08e+00 | 2.77e-02 | 2.85e-02 | 0.237 | T |
| Infinity ° | 1.43e-06 | **5.90e-08** | 2.58e-05 | **5.16e-06** | 3.53e-05 | **8.64e-06** | 2.83e-05 | **9.02e-06** | <0.001 | L |
| Katsuura ° | **5.09e+05** | 2.44e+50 | **6.66e+19** | 1.64e+62 | **3.13e+32** | 2.03e+73 | **1.71e+33** | 1.11e+74 | <0.001 | W |
| LennardJones ‡ | -1.95e+01 | -1.84e+01 | -1.28e+01 | -1.31e+01 | -1.29e+01 | -1.35e+01 | 2.90e+00 | 2.59e+00 | 1.000 | T |
| Levy03 | 4.01e-01 | 1.94e-01 | 1.58e+00 | 9.69e-01 | 1.97e+00 | 1.18e+00 | 1.46e+00 | 9.22e-01 | 0.302 | T |
| Mishra01 | **1.05e-01** | 6.33e-01 | **2.28e-01** | 1.14e+00 | **2.73e-01** | 1.86e+00 | **1.21e-01** | 1.73e+00 | <0.001 | W |
| Mishra02 | **1.72e-01** | 5.77e-01 | **3.00e-01** | 1.55e+00 | **3.23e-01** | 2.20e+00 | **1.22e-01** | 2.03e+00 | <0.001 | W |
| Mishra07 ‡ | **6.98e+64** | 7.01e+64 | **7.01e+64** | 7.03e+64 | **7.01e+64** | 7.03e+64 | **1.05e+62** | 5.96e+61 | <0.001 | W |
| Mishra11 ° | 0 | 0 | 4.31e-08 | 1.52e-07 | 2.22e-07 | 1.05e-06 | 4.69e-07 | 3.32e-06 | 0.484 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 2.84e+03 | 2.84e+03 | 2.96e+03 | 2.96e+03 | 2.95e+03 | 2.96e+03 | 3.29e+01 | 3.27e+01 | 1.000 | T |
| Parsopoulos ‡ | 2.32e-15 | 5.47e-10 | 7.29e-07 | 2.33e-06 | 3.94e-05 | 3.01e-05 | 7.58e-05 | 5.16e-05 | 1.000 | T |
| Qing | 3.38e+06 | **1.72e+06** | 2.61e+07 | **1.27e+07** | 2.96e+07 | **1.50e+07** | 2.15e+07 | **1.23e+07** | 0.020 | L |
| Quintic | **3.98e+01** | 6.07e+01 | **7.25e+01** | 8.60e+01 | **6.94e+01** | 8.77e+01 | **1.55e+01** | 1.58e+01 | <0.001 | W |
| Rana ‡ | **-9.64e+03** | -5.32e+03 | **-6.67e+03** | -4.22e+03 | **-6.73e+03** | -4.21e+03 | **8.62e+02** | 3.21e+02 | <0.001 | W |
| Salomon ° | 2.00e+00 | **1.47e+00** | 2.90e+00 | **2.35e+00** | 2.88e+00 | **2.40e+00** | 5.02e-01 | **4.80e-01** | 0.007 | L |
| YaoLiu04 ° | 1.27e+00 | **9.11e-01** | 1.87e+00 | **1.18e+00** | 1.85e+00 | **1.20e+00** | 4.32e-01 | **1.89e-01** | <0.001 | L |
| Zacharov ° | 1.64e+01 | **9.07e+00** | 3.59e+01 | **1.72e+01** | 3.50e+01 | **1.83e+01** | 1.04e+01 | **5.51e+00** | <0.001 | L |
| ZeroSum ° | 1.09e+00 | 1.09e+00 | 1.67e+00 | 1.92e+00 | 1.68e+00 | 1.90e+00 | 4.07e-01 | 4.86e-01 | 0.951 | T |

*Tabla A131. Funciones matemáticas sin desplazar, D = 30, perfil 10 × 5000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **0** | 0 | **0** | 3.22e-08 | **0** | 5.53e-08 | **0** | 6.28e-08 | <0.001 | W |
| Ackley01 ° | 1.37e+00 | **2.39e-01** | 2.26e+00 | **8.93e-01** | 2.36e+00 | **1.16e+00** | 5.83e-01 | **7.04e-01** | <0.001 | L |
| Alpine01 ° | **3.02e-02** | 3.96e-02 | **1.82e-01** | 7.94e-01 | **2.49e-01** | 7.72e-01 | **1.84e-01** | 4.25e-01 | <0.001 | W |
| Alpine02 ‡ | -4.74e+12 | -1.80e+12 | -4.91e+11 | -3.75e+11 | -6.95e+11 | -4.96e+11 | 8.78e+11 | 4.73e+11 | 1.000 | T |
| Brown ° | 7.26e-03 | **2.47e-03** | 2.20e-02 | **5.51e-03** | 2.85e-02 | **6.54e-03** | 1.92e-02 | **2.79e-03** | <0.001 | L |
| ChungReynolds ° | 4.85e-01 | 3.53e-01 | 1.44e+01 | 7.71e+00 | 2.00e+01 | 8.44e+00 | 2.21e+01 | 6.40e+00 | 0.365 | T |
| Cigar ° | 1.01e+06 | **6.87e+05** | 2.57e+06 | **1.73e+06** | 2.74e+06 | **1.88e+06** | 1.37e+06 | **1.01e+06** | 0.040 | L |
| CosineMixture | **0** | 2.35e-01 | **0** | 4.06e-01 | **2.14e-03** | 5.40e-01 | **8.69e-03** | 3.80e-01 | <0.001 | W |
| Csendes ° | 0 | **0** | 1.41e-08 | **0** | 9.42e-08 | **0** | 3.13e-07 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **3.07e-01** | 3.45e-01 | **3.32e-01** | 4.07e-01 | **3.32e-01** | 4.46e-01 | **7.91e-03** | 9.28e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 6.27e-01 | **1.57e-01** | 1.41e+00 | **6.27e-01** | 1.39e+00 | **6.21e-01** | 4.79e-01 | **1.91e-01** | <0.001 | L |
| DixonPrice | 1.91e+00 | **1.03e+00** | 7.90e+00 | **2.25e+00** | 8.49e+00 | **2.56e+00** | 4.39e+00 | **1.39e+00** | <0.001 | L |
| DropWave ° | -7.86e-01 | **-7.86e-01** | -4.78e-01 | **-7.86e-01** | -5.31e-01 | **-7.70e-01** | 1.10e-01 | **4.88e-02** | <0.001 | L |
| EggHolder ‡ | **-1.69e+04** | -1.40e+04 | **-9.23e+03** | -7.31e+03 | **-1.07e+04** | -8.44e+03 | **3.26e+03** | 2.82e+03 | 0.005 | W |
| Exponential ° | 6.73e-05 | 2.97e-05 | 1.64e-04 | 1.39e-04 | 1.93e-04 | 1.33e-04 | 1.06e-04 | 5.86e-05 | 0.303 | T |
| Griewank ° | 8.39e-02 | 3.66e-02 | 1.51e-01 | 1.41e-01 | 1.67e-01 | 1.44e-01 | 7.21e-02 | 4.91e-02 | 1.000 | T |
| Infinity ° | 0 | **0** | 1.41e-08 | **0** | 9.42e-08 | **0** | 3.13e-07 | **0** | <0.001 | L |
| Katsuura ° | **0** | 2.96e+11 | **0** | 2.89e+22 | **0** | 6.08e+41 | **0** | 2.32e+42 | <0.001 | W |
| LennardJones ‡ | -2.11e+01 | -2.18e+01 | -1.63e+01 | -1.76e+01 | -1.59e+01 | -1.70e+01 | 3.12e+00 | 3.23e+00 | 1.000 | T |
| Levy03 | 1.71e-03 | 1.87e-04 | 1.18e-02 | 4.80e-02 | 4.06e-01 | 6.72e-02 | 1.08e+00 | 8.05e-02 | 1.000 | T |
| Mishra01 | **0** | 2.38e-01 | **0** | 3.78e-01 | **5.74e-06** | 3.80e-01 | **1.28e-05** | 7.61e-02 | <0.001 | W |
| Mishra02 | **2.46e-08** | 3.10e-01 | **1.39e-07** | 4.54e-01 | **6.51e-06** | 7.78e-01 | **1.21e-05** | 6.87e-01 | <0.001 | W |
| Mishra07 ‡ | **6.98e+64** | 6.99e+64 | **6.98e+64** | 6.99e+64 | **6.98e+64** | 6.99e+64 | **7.05e+60** | 8.40e+61 | <0.001 | W |
| Mishra11 ° | 0 | 0 | 2.07e-08 | 2.11e-08 | 1.47e-07 | 2.37e-07 | 3.03e-07 | 5.86e-07 | 1.000 | T |
| MultiModal ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| NeedleEye ° | 2.72e+03 | 2.81e+03 | 2.94e+03 | 2.90e+03 | 2.90e+03 | 2.89e+03 | 8.28e+01 | 6.32e+01 | 1.000 | T |
| Parsopoulos ‡ | **5.91e-26** | 1.28e-11 | **5.11e-15** | 3.81e-07 | **1.09e-05** | 2.03e-05 | **2.35e-05** | 4.22e-05 | 0.021 | W |
| Qing | 3.33e+03 | **3.46e+02** | 2.15e+04 | **1.12e+03** | 3.46e+04 | **1.75e+03** | 3.39e+04 | **2.27e+03** | <0.001 | L |
| Quintic | **4.73e+00** | 1.73e+01 | **9.96e+00** | 3.21e+01 | **1.14e+01** | 3.42e+01 | **5.20e+00** | 1.10e+01 | <0.001 | W |
| Rana ‡ | **-1.38e+04** | -7.07e+03 | **-1.36e+04** | -4.44e+03 | **-1.33e+04** | -4.51e+03 | **6.48e+02** | 6.94e+02 | <0.001 | W |
| Salomon ° | 5.01e-01 | **3.00e-01** | 8.52e-01 | **5.00e-01** | 8.77e-01 | **5.20e-01** | 1.97e-01 | **1.10e-01** | <0.001 | L |
| YaoLiu04 ° | 8.20e-01 | **1.31e-01** | 1.43e+00 | **3.11e-01** | 1.39e+00 | **3.29e-01** | 3.10e-01 | **8.97e-02** | <0.001 | L |
| Zacharov ° | 5.33e+00 | **5.66e-01** | 1.40e+01 | **1.47e+00** | 1.60e+01 | **1.58e+00** | 6.66e+00 | **7.68e-01** | <0.001 | L |
| ZeroSum ° | 1.09e+00 | 1.09e+00 | 1.68e+00 | 1.55e+00 | 1.72e+00 | 1.60e+00 | 4.08e-01 | 4.00e-01 | 1.000 | T |

*Tabla A132. Funciones matemáticas sin desplazar, D = 30, perfil 25 × 2000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 1.36e-08 | <0.001 | W |
| Ackley01 ° | 1.71e-02 | **3.98e-03** | 1.91e+00 | **9.37e-03** | 1.87e+00 | **1.00e-02** | 5.59e-01 | **3.77e-03** | <0.001 | L |
| Alpine01 ° | 2.81e-03 | 6.89e-03 | 1.07e-02 | 1.11e-02 | 1.46e-02 | 5.13e-02 | 1.38e-02 | 1.29e-01 | 1.000 | T |
| Alpine02 ‡ | -2.31e+12 | -2.83e+12 | -2.36e+11 | -3.69e+11 | -3.89e+11 | -6.66e+11 | 5.06e+11 | 7.91e+11 | 1.000 | T |
| Brown ° | 6.62e-06 | **6.29e-07** | 5.99e-05 | **3.14e-06** | 8.82e-05 | **3.64e-06** | 1.17e-04 | **1.96e-06** | <0.001 | L |
| ChungReynolds ° | 1.42e-06 | **2.25e-07** | 5.08e-05 | **3.05e-06** | 1.61e-04 | **4.81e-06** | 3.08e-04 | **5.11e-06** | <0.001 | L |
| Cigar ° | 1.10e+03 | **2.43e+02** | 7.54e+03 | **1.16e+03** | 1.17e+04 | **1.21e+03** | 1.33e+04 | **5.28e+02** | <0.001 | L |
| CosineMixture | **0** | 1.53e-01 | **0** | 2.56e-01 | **0** | 2.99e-01 | **0** | 1.37e-01 | <0.001 | W |
| Csendes ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **3.17e-01** | 3.41e-01 | **3.28e-01** | 3.74e-01 | **3.29e-01** | 4.01e-01 | **7.55e-03** | 7.81e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 6.27e-01 | **1.57e-01** | 1.41e+00 | **6.27e-01** | 1.61e+00 | **5.95e-01** | 5.38e-01 | **1.19e-01** | <0.001 | L |
| DixonPrice | 6.81e-01 | **6.67e-01** | 3.09e+00 | **6.72e-01** | 3.23e+00 | **6.76e-01** | 2.00e+00 | **1.18e-02** | <0.001 | L |
| DropWave ° | -7.86e-01 | **-7.86e-01** | -4.78e-01 | **-7.86e-01** | -5.29e-01 | **-7.86e-01** | 9.69e-02 | **2.16e-10** | <0.001 | L |
| EggHolder ‡ | **-1.90e+04** | -1.51e+04 | **-1.41e+04** | -8.72e+03 | **-1.33e+04** | -9.89e+03 | **4.12e+03** | 3.33e+03 | 0.003 | W |
| Exponential ° | 5.46e-08 | **2.37e-08** | 3.05e-07 | **8.72e-08** | 5.94e-07 | **9.47e-08** | 6.93e-07 | **5.62e-08** | <0.001 | L |
| Griewank ° | 8.47e-05 | 2.91e-05 | 4.50e-03 | 1.30e-02 | 9.11e-03 | 1.37e-02 | 1.16e-02 | 1.73e-02 | 1.000 | T |
| Infinity ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Katsuura ° | **0** | 4.88e-05 | **0** | 8.26e-03 | **0** | 2.01e-01 | **0** | 7.06e-01 | <0.001 | W |
| LennardJones ‡ | -2.37e+01 | -2.58e+01 | -1.97e+01 | -1.94e+01 | -1.86e+01 | -1.90e+01 | 3.49e+00 | 3.66e+00 | 1.000 | T |
| Levy03 | 2.41e-06 | 6.82e-05 | 4.79e-05 | 1.20e-04 | 1.57e-01 | 1.03e-02 | 5.64e-01 | 2.92e-02 | 0.090 | T |
| Mishra01 | **0** | 1.61e-01 | **0** | 2.17e-01 | **0** | 2.27e-01 | **0** | 3.65e-02 | <0.001 | W |
| Mishra02 | **6.92e-08** | 1.96e-01 | **6.92e-08** | 2.86e-01 | **6.92e-08** | 4.31e-01 | **0** | 4.83e-01 | <0.001 | W |
| Mishra07 ‡ | **6.98e+64** | 6.99e+64 | **6.98e+64** | 6.99e+64 | **6.98e+64** | 6.99e+64 | **1.25e+60** | 6.83e+60 | <0.001 | W |
| Mishra11 ° | 0 | 0 | 8.03e-08 | 1.78e-08 | 2.06e-07 | 4.81e-08 | 2.85e-07 | 7.60e-08 | 0.339 | T |
| MultiModal ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| NeedleEye ° | 2.62e+03 | 2.70e+03 | 2.83e+03 | 2.81e+03 | 2.81e+03 | 2.83e+03 | 1.02e+02 | 8.16e+01 | 1.000 | T |
| Parsopoulos ‡ | 3.75e-33 | 3.08e-12 | 9.55e-27 | 1.68e-07 | 1.72e-05 | 2.29e-05 | 4.14e-05 | 4.96e-05 | 0.070 | T |
| Qing | **9.87e+00** | 1.03e+01 | **3.58e+01** | 2.03e+02 | **5.08e+01** | 3.27e+02 | **5.48e+01** | 3.40e+02 | <0.001 | W |
| Quintic | **1.95e-01** | 1.13e+00 | **1.76e+00** | 1.24e+01 | **3.08e+00** | 1.28e+01 | **4.10e+00** | 7.24e+00 | <0.001 | W |
| Rana ‡ | **-1.38e+04** | -7.93e+03 | **-1.36e+04** | -4.64e+03 | **-1.36e+04** | -4.96e+03 | **5.48e+01** | 9.73e+02 | <0.001 | W |
| Salomon ° | 3.00e-01 | **2.00e-01** | 5.00e-01 | **3.00e-01** | 5.47e-01 | **2.93e-01** | 1.38e-01 | **4.50e-02** | <0.001 | L |
| YaoLiu04 ° | 4.83e-01 | **3.24e-02** | 1.27e+00 | **5.58e-02** | 1.26e+00 | **6.01e-02** | 3.32e-01 | **2.13e-02** | <0.001 | L |
| Zacharov ° | 3.22e+00 | **1.79e-02** | 9.07e+00 | **1.02e-01** | 9.59e+00 | **1.05e-01** | 4.02e+00 | **5.02e-02** | <0.001 | L |
| ZeroSum ° | 1.11e+00 | **1.11e+00** | 1.97e+00 | **1.66e+00** | 2.03e+00 | **1.66e+00** | 4.98e-01 | **3.08e-01** | 0.007 | L |

*Tabla A133. Funciones matemáticas sin desplazar, D = 30, perfil 50 × 1000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| Ackley01 ° | 2.64e-04 | **5.61e-06** | 2.01e+00 | **1.49e-05** | 1.91e+00 | **1.59e-05** | 1.27e+00 | **6.60e-06** | <0.001 | L |
| Alpine01 ° | **2.94e-05** | 2.48e-03 | **3.83e-04** | 4.85e-03 | **1.81e-03** | 5.03e-03 | **2.94e-03** | 1.53e-03 | <0.001 | W |
| Alpine02 ‡ | -1.08e+12 | **-7.87e+12** | -1.62e+11 | **-6.34e+11** | -2.79e+11 | **-1.16e+12** | 2.70e+11 | **1.63e+12** | 0.008 | L |
| Brown ° | 0 | **0** | 0 | **0** | 0 | **0** | 1.11e-08 | **0** | <0.001 | L |
| ChungReynolds ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Cigar ° | 1.55e-01 | **6.03e-04** | 1.76e+00 | **2.36e-03** | 3.70e+02 | **3.36e-03** | 9.25e+02 | **2.95e-03** | <0.001 | L |
| CosineMixture | **0** | 1.20e-01 | **0** | 2.39e-01 | **0** | 2.64e-01 | **0** | 1.92e-01 | <0.001 | W |
| Csendes ° | 0 | **0** | 0 | **0** | 1.48e-08 | **0** | 3.62e-08 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **3.17e-01** | 3.03e-01 | **3.38e-01** | 3.65e-01 | **3.35e-01** | 3.90e-01 | **8.73e-03** | 7.57e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 6.27e-01 | **6.27e-01** | 1.41e+00 | **6.27e-01** | 1.61e+00 | **6.79e-01** | 5.38e-01 | **1.99e-01** | <0.001 | L |
| DixonPrice | 6.67e-01 | **6.67e-01** | 1.15e+00 | **6.67e-01** | 1.90e+00 | **6.75e-01** | 1.46e+00 | **4.37e-02** | <0.001 | L |
| DropWave ° | -7.86e-01 | **-9.36e-01** | -6.19e-01 | **-7.86e-01** | -5.56e-01 | **-7.93e-01** | 1.19e-01 | **2.97e-02** | <0.001 | L |
| EggHolder ‡ | **-2.01e+04** | -1.69e+04 | **-1.74e+04** | -1.21e+04 | **-1.60e+04** | -1.09e+04 | **4.06e+03** | 3.38e+03 | <0.001 | W |
| Exponential ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Griewank ° | 0 | **0** | 8.63e-03 | **0** | 1.34e-02 | **5.12e-03** | 1.97e-02 | **8.37e-03** | 0.002 | L |
| Infinity ° | 0 | **0** | 0 | **0** | 1.48e-08 | **0** | 3.62e-08 | **0** | <0.001 | L |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 1.91e-07 | 0 | 1.03e-06 | 0.168 | T |
| LennardJones ‡ | -2.74e+01 | -2.58e+01 | -2.09e+01 | -2.12e+01 | -2.12e+01 | -1.98e+01 | 3.43e+00 | 5.01e+00 | 1.000 | T |
| Levy03 | **0** | 2.05e-05 | **1.33e-08** | 3.39e-05 | **1.51e-01** | 4.19e-03 | **3.43e-01** | 1.58e-02 | <0.001 | W |
| Mishra01 | **0** | 9.97e-02 | **0** | 1.49e-01 | **0** | 3.43e-01 | **0** | 1.06e+00 | <0.001 | W |
| Mishra02 | **6.92e-08** | 1.17e-01 | **6.92e-08** | 1.65e-01 | **6.92e-08** | 2.66e-01 | **0** | 3.30e-01 | <0.001 | W |
| Mishra07 ‡ | **6.98e+64** | 6.99e+64 | **6.98e+64** | 6.99e+64 | **6.98e+64** | 6.99e+64 | **2.38e+49** | 5.09e+60 | <0.001 | W |
| Mishra11 ° | 0 | 0 | 4.42e-08 | 2.23e-08 | 1.53e-07 | 1.00e-07 | 2.28e-07 | 2.90e-07 | 0.685 | T |
| MultiModal ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| NeedleEye ° | 2.41e+03 | **1.91e+03** | 2.73e+03 | **2.50e+03** | 2.72e+03 | **2.53e+03** | 1.61e+02 | **2.43e+02** | 0.002 | L |
| Parsopoulos ‡ | **3.75e-33** | 2.65e-11 | **1.87e-32** | 7.10e-08 | **1.88e-05** | 2.34e-05 | **6.25e-05** | 6.47e-05 | 0.004 | W |
| Qing | **1.63e-04** | 2.01e+01 | **3.22e-03** | 1.77e+02 | **5.05e-03** | 2.49e+02 | **5.97e-03** | 2.77e+02 | <0.001 | W |
| Quintic | **1.85e-03** | 3.40e-01 | **2.06e-02** | 4.13e+00 | **3.84e-01** | 5.68e+00 | **1.75e+00** | 6.37e+00 | <0.001 | W |
| Rana ‡ | **-1.37e+04** | -7.62e+03 | **-1.36e+04** | -4.75e+03 | **-1.36e+04** | -4.95e+03 | **5.41e+01** | 8.92e+02 | <0.001 | W |
| Salomon ° | 3.00e-01 | **2.00e-01** | 5.50e-01 | **2.00e-01** | 6.10e-01 | **2.30e-01** | 2.19e-01 | **4.65e-02** | <0.001 | L |
| YaoLiu04 ° | 6.40e-01 | **1.20e-03** | 9.83e-01 | **3.59e-03** | 1.17e+00 | **3.64e-03** | 4.01e-01 | **1.64e-03** | <0.001 | L |
| Zacharov ° | 4.74e-01 | **2.27e-04** | 3.07e+00 | **1.90e-03** | 3.93e+00 | **2.76e-03** | 3.07e+00 | **1.86e-03** | <0.001 | L |
| ZeroSum ° | 1.19e+00 | **1.07e+00** | 2.10e+00 | **1.53e+00** | 2.23e+00 | **1.53e+00** | 7.42e-01 | **2.50e-01** | <0.001 | L |

*Tabla A134. Funciones matemáticas sin desplazar, D = 30, perfil 100 × 500.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| Ackley01 ° | 1.50e+00 | **0** | 2.89e+00 | **0** | 3.13e+00 | **0** | 1.49e+00 | **0** | <0.001 | L |
| Alpine01 ° | **4.63e-08** | 6.61e-04 | **7.61e-07** | 2.79e-03 | **4.73e-05** | 2.76e-03 | **1.91e-04** | 1.05e-03 | <0.001 | W |
| Alpine02 ‡ | -6.48e+11 | -1.39e+12 | -1.41e+11 | -1.11e+11 | -1.92e+11 | -3.52e+11 | 1.57e+11 | 4.34e+11 | 1.000 | T |
| Brown ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| ChungReynolds ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Cigar ° | 1.98e-08 | **0** | 4.26e-07 | **0** | 3.36e-05 | **0** | 1.16e-04 | **0** | <0.001 | L |
| CosineMixture | **0** | 6.35e-02 | **0** | 1.88e-01 | **0** | 2.39e-01 | **0** | 1.80e-01 | <0.001 | W |
| Csendes ° | 0 | **0** | 0 | **0** | 8.94e-08 | **0** | 2.05e-07 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | 3.28e-01 | 2.83e-01 | 3.38e-01 | 3.63e-01 | 3.37e-01 | 3.78e-01 | 8.23e-03 | 6.56e-02 | 0.133 | T |
| DeflectedCorrugatedSpring | 6.27e-01 | **6.27e-01** | 1.41e+00 | **6.27e-01** | 1.91e+00 | **6.53e-01** | 6.93e-01 | **1.43e-01** | <0.001 | L |
| DixonPrice | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 8.14e-01 | 6.67e-01 | 4.41e-01 | 1.21e-03 | 1.000 | T |
| DropWave ° | -6.19e-01 | **-9.36e-01** | -3.69e-01 | **-7.86e-01** | -4.02e-01 | **-8.11e-01** | 1.03e-01 | **5.70e-02** | <0.001 | L |
| EggHolder ‡ | **-2.09e+04** | -1.67e+04 | **-1.82e+04** | -1.27e+04 | **-1.80e+04** | -1.20e+04 | **2.17e+03** | 2.86e+03 | <0.001 | W |
| Exponential ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Griewank ° | 0 | **0** | 1.60e-02 | **0** | 1.97e-02 | **4.04e-03** | 2.57e-02 | **7.26e-03** | <0.001 | L |
| Infinity ° | 0 | **0** | 0 | **0** | 8.94e-08 | **0** | 2.05e-07 | **0** | <0.001 | L |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| LennardJones ‡ | -2.84e+01 | -2.68e+01 | -2.50e+01 | -2.35e+01 | -2.30e+01 | -2.20e+01 | 4.02e+00 | 3.79e+00 | 1.000 | T |
| Levy03 | **0** | 5.08e-06 | **0** | 1.58e-05 | **9.05e-02** | 1.25e-02 | **2.76e-01** | 3.02e-02 | <0.001 | W |
| Mishra01 | **0** | 6.55e-02 | **0** | 9.58e-02 | **0** | 1.01e-01 | **0** | 2.18e-02 | <0.001 | W |
| Mishra02 | **6.92e-08** | 8.02e-02 | **6.92e-08** | 1.19e-01 | **6.92e-08** | 1.44e-01 | **0** | 9.72e-02 | <0.001 | W |
| Mishra07 ‡ | **6.98e+64** | 6.98e+64 | **6.98e+64** | 6.99e+64 | **6.98e+64** | 6.99e+64 | **2.38e+49** | 3.85e+60 | <0.001 | W |
| Mishra11 ° | 0 | 0 | 3.20e-08 | 1.61e-08 | 1.37e-07 | 5.56e-08 | 3.79e-07 | 9.79e-08 | 1.000 | T |
| MultiModal ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| NeedleEye ° | 1.62e+03 | **0** | 2.56e+03 | **6.23e+02** | 2.49e+03 | **1.07e+03** | 2.96e+02 | **1.14e+03** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 7.62e-12 | **1.87e-32** | 4.81e-08 | **9.98e-06** | 2.00e-05 | **3.58e-05** | 4.34e-05 | <0.001 | W |
| Qing | **0** | 9.45e+00 | **0** | 1.97e+02 | **0** | 2.73e+02 | **1.63e-08** | 1.98e+02 | <0.001 | W |
| Quintic | **1.61e-06** | 1.67e-01 | **1.43e-04** | 2.55e+00 | **6.91e-02** | 3.39e+00 | **3.22e-01** | 3.54e+00 | <0.001 | W |
| Rana ‡ | **-1.37e+04** | -8.18e+03 | **-1.35e+04** | -5.06e+03 | **-1.36e+04** | -5.41e+03 | **6.14e+01** | 1.12e+03 | <0.001 | W |
| Salomon ° | 4.00e-01 | **2.00e-01** | 6.00e-01 | **2.00e-01** | 6.67e-01 | **2.00e-01** | 2.14e-01 | **0** | <0.001 | L |
| YaoLiu04 ° | 5.91e-01 | **6.64e-06** | 1.15e+00 | **1.61e-05** | 1.29e+00 | **2.84e-05** | 5.09e-01 | **2.64e-05** | <0.001 | L |
| Zacharov ° | 7.29e-02 | **9.93e-07** | 9.81e-01 | **3.97e-06** | 2.13e+00 | **7.17e-06** | 3.82e+00 | **1.03e-05** | <0.001 | L |
| ZeroSum ° | **1.00e+00** | 1.06e+00 | **1.25e+00** | 1.56e+00 | **1.35e+00** | 1.59e+00 | **4.02e-01** | 2.73e-01 | <0.001 | W |

*Tabla A135. Funciones matemáticas sin desplazar, D = 30, perfil 200 × 250.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| Ackley01 ° | 1.34e+00 | **0** | 2.74e+00 | **0** | 3.03e+00 | **0** | 1.24e+00 | **0** | <0.001 | L |
| Alpine01 ° | **0** | 0 | **6.12e-08** | 2.27e-03 | **3.60e-07** | 2.18e-03 | **8.08e-07** | 1.11e-03 | <0.001 | W |
| Alpine02 ‡ | -1.77e+12 | -2.91e+12 | -1.40e+11 | -2.39e+11 | -2.35e+11 | -5.44e+11 | 3.36e+11 | 7.60e+11 | 1.000 | T |
| Brown ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| ChungReynolds ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Cigar ° | 0 | **0** | 0 | **0** | 1.49e-06 | **0** | 7.91e-06 | **0** | <0.001 | L |
| CosineMixture | **0** | 6.08e-02 | **0** | 1.63e-01 | **0** | 2.06e-01 | **0** | 1.42e-01 | <0.001 | W |
| Csendes ° | 0 | **0** | 1.15e-07 | **0** | 2.39e-07 | **0** | 3.41e-07 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | 3.28e-01 | 2.59e-01 | 3.38e-01 | 3.52e-01 | 3.39e-01 | 3.59e-01 | 7.79e-03 | 4.25e-02 | 0.065 | T |
| DeflectedCorrugatedSpring | 6.27e-01 | **6.27e-01** | 2.51e+00 | **6.27e-01** | 2.18e+00 | **7.05e-01** | 8.22e-01 | **2.39e-01** | <0.001 | L |
| DixonPrice | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 1.08e+00 | 6.67e-01 | 1.07e+00 | 6.35e-04 | 1.000 | T |
| DropWave ° | -6.19e-01 | **-9.36e-01** | -3.69e-01 | **-7.86e-01** | -4.05e-01 | **-7.91e-01** | 1.07e-01 | **2.75e-02** | <0.001 | L |
| EggHolder ‡ | **-2.23e+04** | -1.67e+04 | **-1.78e+04** | -1.31e+04 | **-1.79e+04** | -1.25e+04 | **1.49e+03** | 3.11e+03 | <0.001 | W |
| Exponential ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Griewank ° | 0 | **0** | 8.63e-03 | **0** | 1.94e-02 | **2.01e-03** | 2.30e-02 | **4.63e-03** | <0.001 | L |
| Infinity ° | 0 | **0** | 1.15e-07 | **0** | 2.39e-07 | **0** | 3.41e-07 | **0** | <0.001 | L |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| LennardJones ‡ | -2.84e+01 | -2.73e+01 | -2.22e+01 | -2.15e+01 | -2.25e+01 | -2.16e+01 | 3.94e+00 | 3.89e+00 | 1.000 | T |
| Levy03 | **0** | 5.79e-06 | **0** | 1.32e-05 | **6.04e-02** | 1.16e-02 | **2.30e-01** | 2.38e-02 | <0.001 | W |
| Mishra01 | **0** | 4.98e-02 | **0** | 8.52e-02 | **0** | 3.07e-01 | **0** | 1.20e+00 | <0.001 | W |
| Mishra02 | **6.92e-08** | 6.12e-02 | **6.92e-08** | 1.04e-01 | **6.92e-08** | 6.46e-01 | **0** | 1.98e+00 | <0.001 | W |
| Mishra07 ‡ | **6.98e+64** | 6.98e+64 | **6.98e+64** | 6.99e+64 | **6.98e+64** | 6.99e+64 | **2.38e+49** | 4.37e+60 | <0.001 | W |
| Mishra11 ° | 0 | 0 | 1.15e-08 | 1.48e-08 | 1.20e-07 | 8.06e-08 | 2.51e-07 | 2.54e-07 | 1.000 | T |
| MultiModal ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| NeedleEye ° | 1.72e+03 | **0** | 2.41e+03 | **0** | 2.42e+03 | **2.89e+02** | 3.31e+02 | **7.84e+02** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 1.13e-11 | **3.37e-32** | 2.68e-08 | **5.46e-06** | 6.61e-06 | **2.29e-05** | 2.29e-05 | <0.001 | W |
| Qing | **0** | 8.92e+00 | **0** | 1.62e+02 | **0** | 2.43e+02 | **0** | 1.94e+02 | <0.001 | W |
| Quintic | **7.30e-08** | 1.88e-01 | **8.92e-06** | 1.60e+00 | **3.55e-02** | 2.59e+00 | **1.82e-01** | 2.58e+00 | <0.001 | W |
| Rana ‡ | **-1.37e+04** | -8.49e+03 | **-1.35e+04** | -4.92e+03 | **-1.35e+04** | -5.24e+03 | **4.88e+01** | 1.10e+03 | <0.001 | W |
| Salomon ° | 4.00e-01 | **2.00e-01** | 7.00e-01 | **2.00e-01** | 8.97e-01 | **2.10e-01** | 5.08e-01 | **3.05e-02** | <0.001 | L |
| YaoLiu04 ° | 3.46e-01 | **4.11e-07** | 1.20e+00 | **1.63e-06** | 1.19e+00 | **2.64e-06** | 4.06e-01 | **2.58e-06** | <0.001 | L |
| Zacharov ° | 1.18e-01 | **1.67e-08** | 1.33e+00 | **2.49e-07** | 2.19e+00 | **5.80e-07** | 2.34e+00 | **1.26e-06** | <0.001 | L |
| ZeroSum ° | **1.01e+00** | 1.13e+00 | **1.05e+00** | 1.42e+00 | **1.09e+00** | 1.48e+00 | **7.98e-02** | 2.67e-01 | <0.001 | W |

*Tabla A136. Funciones matemáticas sin desplazar, D = 30, perfil 250 × 200.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| Ackley01 ° | 1.90e+00 | **0** | 3.96e+00 | **0** | 4.29e+00 | **0** | 1.57e+00 | **0** | <0.001 | L |
| Alpine01 ° | **0** | 3.23e-05 | **0** | 1.09e-03 | **1.24e-08** | 1.39e-03 | **6.12e-08** | 1.20e-03 | <0.001 | W |
| Alpine02 ‡ | -4.99e+11 | **-2.30e+12** | -7.52e+10 | **-2.31e+11** | -1.28e+11 | **-4.40e+11** | 1.30e+11 | **5.28e+11** | 0.017 | L |
| Brown ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| ChungReynolds ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Cigar ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| CosineMixture | **0** | 4.43e-02 | **0** | 1.37e-01 | **0** | 1.87e-01 | **0** | 2.10e-01 | <0.001 | W |
| Csendes ° | 0 | **0** | 1.36e-07 | **0** | 2.66e-07 | **0** | 2.85e-07 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | 2.94e-01 | 2.79e-01 | 3.38e-01 | 3.54e-01 | 3.42e-01 | 3.79e-01 | 1.16e-02 | 6.71e-02 | 0.278 | T |
| DeflectedCorrugatedSpring | 1.41e+00 | **6.27e-01** | 2.51e+00 | **6.27e-01** | 2.84e+00 | **6.53e-01** | 9.20e-01 | **1.43e-01** | <0.001 | L |
| DixonPrice | **6.67e-01** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **6.67e-01** | 6.69e-01 | **2.60e-08** | 1.12e-02 | <0.001 | W |
| DropWave ° | -6.19e-01 | **-9.36e-01** | -3.69e-01 | **-7.86e-01** | -3.35e-01 | **-8.26e-01** | 1.10e-01 | **6.77e-02** | <0.001 | L |
| EggHolder ‡ | **-2.05e+04** | -1.59e+04 | **-1.72e+04** | -1.32e+04 | **-1.69e+04** | -1.26e+04 | **2.29e+03** | 2.49e+03 | <0.001 | W |
| Exponential ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Griewank ° | 0 | **0** | 8.63e-03 | **0** | 2.22e-02 | **3.03e-03** | 2.96e-02 | **8.73e-03** | <0.001 | L |
| Infinity ° | 0 | **0** | 1.36e-07 | **0** | 2.66e-07 | **0** | 2.85e-07 | **0** | <0.001 | L |
| Katsuura ° | 0 | 0 | 0 | 0 | 2.13e+03 | 0 | 1.17e+04 | 0 | 0.667 | T |
| LennardJones ‡ | -2.77e+01 | -2.74e+01 | -2.55e+01 | -2.31e+01 | -2.35e+01 | -2.31e+01 | 4.72e+00 | 3.00e+00 | 0.336 | T |
| Levy03 | **0** | 2.38e-06 | **0** | 5.91e-06 | **1.87e-01** | 1.36e-02 | **5.79e-01** | 2.53e-02 | <0.001 | W |
| Mishra01 | **0** | 3.70e-02 | **0** | 6.54e-02 | **0** | 6.75e-02 | **0** | 1.42e-02 | <0.001 | W |
| Mishra02 | **6.92e-08** | 5.09e-02 | **6.92e-08** | 8.85e-02 | **6.92e-08** | 8.12e-01 | **0** | 2.47e+00 | <0.001 | W |
| Mishra07 ‡ | **6.98e+64** | 6.98e+64 | **6.98e+64** | 6.98e+64 | **6.98e+64** | 6.98e+64 | **2.38e+49** | 3.53e+60 | <0.001 | W |
| Mishra11 ° | 0 | 0 | 2.45e-08 | 0 | 1.65e-07 | 4.92e-08 | 2.90e-07 | 1.10e-07 | 0.278 | T |
| MultiModal ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| NeedleEye ° | 2.27e+02 | **0** | 1.07e+03 | **0** | 1.28e+03 | **1.89e+02** | 7.06e+02 | **7.19e+02** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 4.40e-12 | **1.87e-32** | 1.22e-08 | **3.60e-06** | 1.36e-05 | **1.96e-05** | 4.23e-05 | <0.001 | W |
| Qing | **0** | 3.15e+01 | **0** | 3.04e+02 | **0** | 3.58e+02 | **0** | 2.74e+02 | <0.001 | W |
| Quintic | **0** | 9.16e-02 | **0** | 5.44e-01 | **2.03e-05** | 2.17e+00 | **7.91e-05** | 2.68e+00 | <0.001 | W |
| Rana ‡ | **-1.36e+04** | -9.00e+03 | **-1.35e+04** | -5.39e+03 | **-1.35e+04** | -5.86e+03 | **7.33e+01** | 1.31e+03 | <0.001 | W |
| Salomon ° | 4.00e-01 | **9.99e-02** | 8.00e-01 | **2.00e-01** | 1.06e+00 | **1.93e-01** | 6.55e-01 | **2.54e-02** | <0.001 | L |
| YaoLiu04 ° | 4.99e-01 | **0** | 1.42e+00 | **0** | 1.36e+00 | **0** | 4.21e-01 | **0** | <0.001 | L |
| Zacharov ° | 7.58e-02 | **0** | 4.48e+00 | **0** | 7.19e+00 | **0** | 9.21e+00 | **0** | <0.001 | L |
| ZeroSum ° | **0** | 1.03e+00 | **0** | 1.55e+00 | **3.67e-01** | 1.55e+00 | **4.91e-01** | 3.40e-01 | <0.001 | W |

*Tabla A137. Funciones matemáticas sin desplazar, D = 30, perfil 500 × 100.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| Ackley01 ° | 2.32e+00 | **0** | 6.12e+00 | **0** | 6.62e+00 | **0** | 2.84e+00 | **0** | <0.001 | L |
| Alpine01 ° | **0** | 0 | **0** | 4.61e-04 | **0** | 7.67e-04 | **0** | 8.89e-04 | <0.001 | W |
| Alpine02 ‡ | -8.45e+11 | **-2.93e+12** | -5.29e+10 | **-2.05e+11** | -1.11e+11 | **-4.04e+11** | 1.70e+11 | **5.88e+11** | 0.009 | L |
| Brown ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| ChungReynolds ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Cigar ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| CosineMixture | **0** | 5.49e-02 | **0** | 1.79e-01 | **0** | 3.21e-01 | **0** | 3.36e-01 | <0.001 | W |
| Csendes ° | 0 | **0** | 4.03e-07 | **0** | 4.31e-07 | **0** | 4.29e-07 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **3.17e-01** | 2.96e-01 | **3.38e-01** | 3.67e-01 | **3.44e-01** | 3.73e-01 | **9.73e-03** | 5.02e-02 | 0.026 | W |
| DeflectedCorrugatedSpring | 1.41e+00 | **6.27e-01** | 3.92e+00 | **6.27e-01** | 3.57e+00 | **6.53e-01** | 1.26e+00 | **1.43e-01** | <0.001 | L |
| DixonPrice | **6.67e-01** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **1.48e-07** | 4.75e-06 | <0.001 | W |
| DropWave ° | -3.69e-01 | **-9.36e-01** | -2.30e-01 | **-7.86e-01** | -2.06e-01 | **-8.26e-01** | 7.04e-02 | **6.77e-02** | <0.001 | L |
| EggHolder ‡ | **-1.95e+04** | -1.80e+04 | **-1.68e+04** | -1.31e+04 | **-1.68e+04** | -1.24e+04 | **1.30e+03** | 3.03e+03 | <0.001 | W |
| Exponential ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Griewank ° | 0 | **0** | 2.95e-02 | **0** | 4.20e-02 | **1.54e-03** | 4.26e-02 | **5.11e-03** | <0.001 | L |
| Infinity ° | 0 | **0** | 4.03e-07 | **0** | 4.31e-07 | **0** | 4.29e-07 | **0** | <0.001 | L |
| Katsuura ° | 0 | 0 | 0 | 0 | 4.59e+03 | 0 | 1.57e+04 | 0 | 0.408 | T |
| LennardJones ‡ | -2.84e+01 | -2.78e+01 | -2.64e+01 | -2.32e+01 | -2.35e+01 | -2.28e+01 | 4.15e+00 | 3.02e+00 | 1.000 | T |
| Levy03 | **0** | 1.90e-06 | **0** | 5.13e-06 | **2.77e-01** | 3.31e-02 | **5.56e-01** | 4.09e-02 | 0.004 | W |
| Mishra01 | **0** | 2.91e-02 | **0** | 4.82e-02 | **0** | 7.45e-01 | **0** | 1.89e+00 | <0.001 | W |
| Mishra02 | **6.92e-08** | 3.25e-02 | **6.92e-08** | 1.28e-01 | **6.92e-08** | 7.94e-01 | **0** | 9.50e-01 | <0.001 | W |
| Mishra07 ‡ | **6.98e+64** | 6.98e+64 | **6.98e+64** | 6.98e+64 | **6.98e+64** | 6.98e+64 | **2.38e+49** | 4.72e+60 | <0.001 | W |
| Mishra11 ° | 0 | 0 | 2.36e-08 | 1.79e-08 | 1.11e-07 | 1.01e-07 | 1.63e-07 | 1.83e-07 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 0 | 0 | 0 | 0 | 4.91e+02 | 9.36e+01 | 9.10e+02 | 5.12e+02 | 0.094 | T |
| Parsopoulos ‡ | **3.75e-33** | 1.94e-12 | **2.62e-32** | 3.29e-09 | **9.39e-06** | 1.83e-05 | **2.61e-05** | 4.28e-05 | <0.001 | W |
| Qing | **0** | 4.61e+01 | **0** | 3.79e+02 | **0** | 4.18e+02 | **0** | 2.87e+02 | <0.001 | W |
| Quintic | **0** | 7.58e-02 | **0** | 3.96e+00 | **0** | 3.12e+00 | **0** | 2.89e+00 | <0.001 | W |
| Rana ‡ | **-1.36e+04** | -9.10e+03 | **-1.35e+04** | -5.48e+03 | **-1.35e+04** | -5.98e+03 | **7.45e+01** | 1.53e+03 | <0.001 | W |
| Salomon ° | 8.00e-01 | **9.99e-02** | 2.25e+00 | **2.00e-01** | 2.12e+00 | **1.90e-01** | 8.58e-01 | **3.05e-02** | <0.001 | L |
| YaoLiu04 ° | 6.11e-01 | **0** | 1.47e+00 | **0** | 1.61e+00 | **0** | 5.98e-01 | **0** | <0.001 | L |
| Zacharov ° | 8.85e-01 | **0** | 1.01e+01 | **0** | 1.95e+01 | **0** | 2.51e+01 | **0** | <0.001 | L |
| ZeroSum ° | **0** | 1.13e+00 | **0** | 1.46e+00 | **0** | 1.50e+00 | **0** | 2.74e-01 | <0.001 | W |

*Tabla A138. Funciones matemáticas sin desplazar, D = 30, perfil 1000 × 50.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| Ackley01 ° | 5.13e+00 | **0** | 1.00e+01 | **0** | 1.05e+01 | **0** | 3.41e+00 | **0** | <0.001 | L |
| Alpine01 ° | **0** | 0 | **0** | 3.81e-05 | **0** | 4.94e-04 | **1.07e-08** | 7.57e-04 | 0.014 | W |
| Alpine02 ‡ | -3.10e+11 | **-1.66e+12** | -3.50e+10 | **-1.38e+11** | -6.64e+10 | **-2.28e+11** | 7.77e+10 | **3.17e+11** | 0.003 | L |
| Brown ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| ChungReynolds ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Cigar ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| CosineMixture | **0** | 2.29e-02 | **0** | 1.32e-01 | **0** | 3.93e-01 | **0** | 4.68e-01 | <0.001 | W |
| Csendes ° | 4.37e-08 | **0** | 3.14e-07 | **0** | 4.45e-07 | **0** | 3.69e-07 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | 2.72e-01 | 2.82e-01 | 3.49e-01 | 3.45e-01 | 3.43e-01 | 3.53e-01 | 1.70e-02 | 4.22e-02 | 1.000 | T |
| DeflectedCorrugatedSpring | 2.51e+00 | **6.27e-01** | 3.92e+00 | **6.27e-01** | 4.65e+00 | **7.94e-01** | 2.02e+00 | **4.21e-01** | <0.001 | L |
| DixonPrice | **0** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **3.77e+00** | 6.67e-01 | **1.74e+01** | 2.06e-04 | <0.001 | W |
| DropWave ° | -1.86e-01 | **-9.36e-01** | -1.08e-01 | **-7.86e-01** | -1.10e-01 | **-8.21e-01** | 3.86e-02 | **6.47e-02** | <0.001 | L |
| EggHolder ‡ | **-1.93e+04** | -1.61e+04 | **-1.64e+04** | -1.32e+04 | **-1.66e+04** | -1.31e+04 | **1.44e+03** | 2.04e+03 | <0.001 | W |
| Exponential ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Griewank ° | 0 | **0** | 6.94e-02 | **0** | 1.04e-01 | **3.79e-03** | 1.02e-01 | **6.84e-03** | <0.001 | L |
| Infinity ° | 4.37e-08 | **0** | 3.14e-07 | **0** | 4.45e-07 | **0** | 3.69e-07 | **0** | <0.001 | L |
| Katsuura ° | 0 | **0** | 0 | **0** | 7.37e+07 | **0** | 4.04e+08 | **0** | 0.005 | L |
| LennardJones ‡ | -2.76e+01 | -2.69e+01 | -2.03e+01 | -2.35e+01 | -2.18e+01 | -2.24e+01 | 4.60e+00 | 4.30e+00 | 1.000 | T |
| Levy03 | **0** | 1.21e-06 | **0** | 6.34e-02 | **4.09e-01** | 8.12e-02 | **1.13e+00** | 6.06e-02 | 0.004 | W |
| Mishra01 | **0** | 2.53e-02 | **0** | 4.16e-02 | **0** | 4.91e+00 | **0** | 1.53e+01 | <0.001 | W |
| Mishra02 | **6.92e-08** | 2.47e-02 | **6.92e-08** | 5.58e-02 | **6.92e-08** | 1.78e+00 | **0** | 4.04e+00 | <0.001 | W |
| Mishra07 ‡ | **6.98e+64** | 6.98e+64 | **6.98e+64** | 6.98e+64 | **6.98e+64** | 6.98e+64 | **2.38e+49** | 2.06e+60 | <0.001 | W |
| Mishra11 ° | 0 | 0 | 0 | 1.05e-08 | 8.52e-08 | 2.53e-07 | 2.72e-07 | 9.24e-07 | 0.350 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 0 | 0 | 0 | 0 | 1.14e+02 | 0 | 5.16e+02 | 0 | 0.252 | T |
| Parsopoulos ‡ | **3.75e-33** | 7.59e-13 | **1.87e-32** | 3.47e-09 | **1.54e-05** | 1.31e-05 | **8.43e-05** | 4.51e-05 | <0.001 | W |
| Qing | **0** | 5.79e+01 | **0** | 4.24e+02 | **0** | 5.85e+02 | **0** | 4.55e+02 | <0.001 | W |
| Quintic | **0** | 6.58e-02 | **0** | 4.06e+00 | **8.93e-06** | 3.93e+00 | **4.86e-05** | 3.79e+00 | <0.001 | W |
| Rana ‡ | **-1.36e+04** | -8.71e+03 | **-1.34e+04** | -5.39e+03 | **-1.33e+04** | -5.62e+03 | **2.84e+02** | 1.25e+03 | <0.001 | W |
| Salomon ° | 1.70e+00 | **9.99e-02** | 4.10e+00 | **2.00e-01** | 3.80e+00 | **1.97e-01** | 1.44e+00 | **1.83e-02** | <0.001 | L |
| YaoLiu04 ° | 8.16e-01 | **0** | 1.81e+00 | **0** | 1.76e+00 | **0** | 5.34e-01 | **0** | <0.001 | L |
| Zacharov ° | 1.01e+00 | **0** | 2.24e+01 | **0** | 2.31e+01 | **0** | 1.76e+01 | **0** | <0.001 | L |
| ZeroSum ° | **0** | 1.07e+00 | **0** | 1.38e+00 | **1.33e-01** | 1.40e+00 | **3.46e-01** | 2.75e-01 | <0.001 | W |

*Tabla A139. Funciones matemáticas sin desplazar, D = 30, perfil 2000 × 25.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| Ackley01 ° | 5.62e+00 | **0** | 1.55e+01 | **0** | 1.50e+01 | **0** | 2.47e+00 | **0** | <0.001 | L |
| Alpine01 ° | 0 | 0 | 1.39e-07 | 3.12e-05 | 1.40e-03 | 2.48e-04 | 6.07e-03 | 4.29e-04 | 1.000 | T |
| Alpine02 ‡ | -1.11e+11 | -6.34e+11 | -1.42e+10 | -4.97e+10 | -2.40e+10 | -8.24e+10 | 2.67e+10 | 1.31e+11 | 0.252 | T |
| Brown ° | 0 | **0** | 0 | **0** | 1.33e-01 | **0** | 5.07e-01 | **0** | <0.001 | L |
| ChungReynolds ° | 0 | **0** | 0 | **0** | 9.24e-03 | **0** | 5.06e-02 | **0** | <0.001 | L |
| Cigar ° | 0 | **0** | 0 | **0** | 1.67e+03 | **0** | 3.79e+03 | **0** | <0.001 | L |
| CosineMixture | **0** | 2.49e-02 | **0** | 9.04e-01 | **0** | 1.13e+00 | **0** | 7.67e-01 | <0.001 | W |
| Csendes ° | 2.41e-08 | **0** | 5.75e-07 | **0** | 1.02e-04 | **0** | 5.52e-04 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | 2.72e-01 | 3.00e-01 | 3.49e-01 | 3.59e-01 | 3.38e-01 | 3.83e-01 | 3.18e-02 | 5.86e-02 | 0.051 | T |
| DeflectedCorrugatedSpring | 3.92e+00 | **6.27e-01** | 5.64e+00 | **6.27e-01** | 5.94e+00 | **1.20e+00** | 1.68e+00 | **1.24e+00** | <0.001 | L |
| DixonPrice | 0 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 1.07e+00 | 6.67e-01 | 9.36e-01 | 8.20e-05 | 1.000 | T |
| DropWave ° | -1.53e-01 | **-9.36e-01** | -5.39e-02 | **-8.61e-01** | -5.58e-02 | **-8.61e-01** | 2.34e-02 | **7.65e-02** | <0.001 | L |
| EggHolder ‡ | **-1.81e+04** | -1.58e+04 | **-1.51e+04** | -1.27e+04 | **-1.51e+04** | -1.24e+04 | **1.64e+03** | 2.04e+03 | <0.001 | W |
| Exponential ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Griewank ° | 0 | **0** | 1.32e-01 | **0** | 2.37e-01 | **2.13e-03** | 3.17e-01 | **7.07e-03** | <0.001 | L |
| Infinity ° | 2.41e-08 | **0** | 5.75e-07 | **0** | 1.02e-04 | **0** | 5.52e-04 | **0** | <0.001 | L |
| Katsuura ° | 0 | **0** | 5.44e+04 | **0** | 1.08e+13 | **0** | 4.71e+13 | **0** | <0.001 | L |
| LennardJones ‡ | -2.74e+01 | **-2.72e+01** | -1.85e+01 | **-2.46e+01** | -1.93e+01 | **-2.38e+01** | 3.60e+00 | **2.59e+00** | <0.001 | L |
| Levy03 | **0** | 6.52e-07 | **0** | 1.30e-01 | **4.16e-01** | 1.72e-01 | **1.16e+00** | 1.13e-01 | 0.004 | W |
| Mishra01 | **0** | 1.99e-02 | **0** | 3.81e+00 | **7.00e-01** | 2.37e+01 | **2.14e+00** | 8.45e+01 | <0.001 | W |
| Mishra02 | **6.92e-08** | 1.66e-02 | **6.92e-08** | 3.93e+00 | **4.67e-01** | 6.65e+01 | **1.78e+00** | 2.29e+02 | <0.001 | W |
| Mishra07 ‡ | **6.98e+64** | 6.98e+64 | **6.98e+64** | 6.98e+64 | **6.98e+64** | 6.98e+64 | **2.38e+49** | 2.30e+60 | <0.001 | W |
| Mishra11 ° | 0 | 0 | 0 | 1.35e-08 | 4.08e-08 | 6.78e-08 | 8.06e-08 | 1.59e-07 | 0.083 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 0 | 0 | 0 | 0 | 8.87e+00 | 0 | 3.38e+01 | 0 | 0.804 | T |
| Parsopoulos ‡ | **3.75e-33** | 9.88e-12 | **1.87e-32** | 3.35e-09 | **1.18e-31** | 1.26e-05 | **1.98e-31** | 4.78e-05 | <0.001 | W |
| Qing | **0** | 5.27e+01 | **0** | 8.19e+02 | **8.71e+04** | 9.55e+02 | **4.77e+05** | 5.77e+02 | <0.001 | W |
| Quintic | **0** | 1.29e-01 | **1.82e-07** | 1.57e+01 | **2.21e-02** | 1.45e+01 | **7.11e-02** | 5.35e+00 | <0.001 | W |
| Rana ‡ | **-1.35e+04** | -8.05e+03 | **-1.28e+04** | -5.27e+03 | **-1.28e+04** | -5.63e+03 | **6.46e+02** | 1.09e+03 | <0.001 | W |
| Salomon ° | 5.40e+00 | **9.99e-02** | 8.70e+00 | **2.00e-01** | 9.13e+00 | **1.70e-01** | 2.06e+00 | **4.66e-02** | <0.001 | L |
| YaoLiu04 ° | 1.54e+00 | **0** | 2.81e+00 | **0** | 2.90e+00 | **0** | 9.20e-01 | **0** | <0.001 | L |
| Zacharov ° | 3.64e-02 | **0** | 2.32e+01 | **0** | 4.56e+01 | **0** | 6.40e+01 | **0** | <0.001 | L |
| ZeroSum ° | **0** | 1.04e+00 | **0** | 1.31e+00 | **6.67e-02** | 1.37e+00 | **2.54e-01** | 2.52e-01 | <0.001 | W |

*Tabla A140. Funciones matemáticas sin desplazar, D = 30, perfil 5000 × 10.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 7.85e-05 | **5.07e-05** | 2.37e-04 | **9.67e-05** | 2.61e-04 | **1.08e-04** | 1.15e-04 | **5.65e-05** | <0.001 | L |
| Ackley01 ° | 9.36e+00 | **8.25e+00** | 1.13e+01 | **9.43e+00** | 1.14e+01 | **9.55e+00** | 1.08e+00 | **7.48e-01** | <0.001 | L |
| Alpine01 ° | 1.16e+01 | 1.42e+01 | 2.06e+01 | 2.35e+01 | 2.01e+01 | 2.32e+01 | 5.20e+00 | 5.01e+00 | 0.134 | T |
| Alpine02 ‡ | **-9.21e+17** | -1.03e+16 | **-1.92e+16** | -1.23e+14 | **-9.36e+16** | -9.88e+14 | **1.89e+17** | 2.14e+15 | <0.001 | W |
| Brown ° | 9.20e+00 | **4.83e+00** | 1.61e+01 | **8.48e+00** | 1.71e+01 | **8.49e+00** | 7.21e+00 | **1.96e+00** | <0.001 | L |
| ChungReynolds ° | 3.31e+06 | **5.71e+05** | 1.04e+07 | **5.36e+06** | 1.16e+07 | **5.93e+06** | 5.55e+06 | **3.08e+06** | <0.001 | L |
| Cigar ° | 2.21e+09 | **1.21e+09** | 3.47e+09 | **2.25e+09** | 3.43e+09 | **2.29e+09** | 7.14e+08 | **5.73e+08** | <0.001 | L |
| CosineMixture | **1.99e+00** | 7.48e+00 | **3.42e+00** | 1.16e+01 | **3.34e+00** | 1.22e+01 | **6.59e-01** | 3.30e+00 | <0.001 | W |
| Csendes ° | 2.87e-04 | **8.53e-05** | 1.30e-03 | **3.93e-04** | 1.31e-03 | **4.52e-04** | 9.62e-04 | **2.65e-04** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 6.93e-108 | 6.93e-108 | 1.000 | T |
| Deceptive | **5.11e-01** | 5.20e-01 | **5.64e-01** | 6.94e-01 | **5.72e-01** | 6.70e-01 | **4.08e-02** | 5.79e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 1.41e+00 | **6.69e-01** | 2.51e+00 | **2.20e+00** | 3.15e+00 | **1.91e+00** | 9.40e-01 | **6.34e-01** | <0.001 | L |
| DixonPrice | 4.00e+03 | **1.77e+03** | 9.52e+03 | **5.00e+03** | 1.06e+04 | **5.23e+03** | 4.65e+03 | **2.25e+03** | <0.001 | L |
| DropWave ° | -2.80e-01 | **-2.89e-01** | -1.51e-01 | **-2.17e-01** | -1.55e-01 | **-2.13e-01** | 4.21e-02 | **2.95e-02** | <0.001 | L |
| EggHolder ‡ | **-1.57e+04** | -1.37e+04 | **-9.32e+03** | -8.22e+03 | **-9.57e+03** | -8.60e+03 | **1.49e+03** | 1.21e+03 | 0.001 | W |
| Exponential ° | 9.12e-02 | **3.71e-02** | 1.58e-01 | **1.09e-01** | 1.60e-01 | **1.10e-01** | 3.82e-02 | **2.85e-02** | <0.001 | L |
| Griewank ° | 1.48e+00 | **1.19e+00** | 1.88e+00 | **1.58e+00** | 1.84e+00 | **1.59e+00** | 1.95e-01 | **1.60e-01** | <0.001 | L |
| Infinity ° | 2.87e-04 | **8.53e-05** | 1.30e-03 | **3.93e-04** | 1.31e-03 | **4.52e-04** | 9.62e-04 | **2.65e-04** | <0.001 | L |
| Katsuura ° | **4.39e+61** | 1.65e+123 | **1.17e+79** | 2.75e+142 | **1.49e+91** | 3.04e+147 | **8.17e+91** | 1.38e+148 | <0.001 | W |
| LennardJones ‡ | -2.59e+01 | -2.48e+01 | -1.76e+01 | -1.69e+01 | -1.83e+01 | -1.70e+01 | 3.56e+00 | 2.76e+00 | 1.000 | T |
| Levy03 | 6.70e+00 | **2.64e+00** | 1.67e+01 | **8.88e+00** | 1.69e+01 | **9.12e+00** | 5.46e+00 | **3.58e+00** | <0.001 | L |
| Mishra01 | **4.24e+00** | 4.03e+01 | **1.31e+01** | 4.81e+02 | **1.86e+01** | 1.91e+03 | **1.83e+01** | 4.18e+03 | <0.001 | W |
| Mishra02 | **4.26e+00** | 6.21e+01 | **1.45e+01** | 5.42e+02 | **2.36e+01** | 2.58e+03 | **2.54e+01** | 9.24e+03 | <0.001 | W |
| Mishra07 ‡ | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 3.13e+113 | 3.13e+113 | 1.000 | T |
| Mishra11 ° | 0 | 0 | 7.98e-08 | 5.89e-08 | 1.89e-06 | 3.38e-07 | 8.37e-06 | 5.29e-07 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 4.90e+03 | 4.94e+03 | 5.01e+03 | 5.02e+03 | 5.00e+03 | 5.02e+03 | 3.75e+01 | 2.72e+01 | 0.102 | T |
| Parsopoulos ‡ | **9.20e-16** | 2.32e-10 | **6.39e-11** | 2.56e-05 | **2.10e-05** | 5.88e-05 | **4.79e-05** | 7.77e-05 | <0.001 | W |
| Qing | 2.37e+08 | **1.23e+08** | 5.60e+08 | **2.64e+08** | 6.99e+08 | **3.07e+08** | 3.98e+08 | **1.23e+08** | <0.001 | L |
| Quintic | 1.97e+02 | **1.47e+02** | 3.10e+02 | **1.99e+02** | 3.66e+02 | **1.99e+02** | 2.10e+02 | **2.97e+01** | <0.001 | L |
| Rana ‡ | **-9.70e+03** | -5.90e+03 | **-8.01e+03** | -5.34e+03 | **-8.06e+03** | -5.37e+03 | **8.88e+02** | 2.99e+02 | <0.001 | W |
| Salomon ° | 5.96e+00 | **4.50e+00** | 7.61e+00 | **5.96e+00** | 7.55e+00 | **5.84e+00** | 8.32e-01 | **6.66e-01** | <0.001 | L |
| YaoLiu04 ° | 2.33e+00 | **1.75e+00** | 3.33e+00 | **2.39e+00** | 3.22e+00 | **2.40e+00** | 4.54e-01 | **3.54e-01** | <0.001 | L |
| Zacharov ° | 7.99e+01 | **5.27e+01** | 1.55e+02 | **8.84e+01** | 1.57e+02 | **8.81e+01** | 3.71e+01 | **1.91e+01** | <0.001 | L |
| ZeroSum ° | 1.07e+00 | 1.11e+00 | 1.81e+00 | 2.08e+00 | 1.91e+00 | 2.05e+00 | 5.28e-01 | 4.62e-01 | 1.000 | T |

*Tabla A141. Funciones matemáticas sin desplazar, D = 50, perfil 10 × 5000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 8.27e-07 | 7.98e-07 | 3.73e-06 | 2.19e-06 | 4.62e-06 | 2.88e-06 | 3.18e-06 | 1.91e-06 | 0.106 | T |
| Ackley01 ° | 4.52e+00 | **3.22e+00** | 6.35e+00 | **3.58e+00** | 6.42e+00 | **3.56e+00** | 1.01e+00 | **1.91e-01** | <0.001 | L |
| Alpine01 ° | **2.38e+00** | 2.59e+00 | **4.14e+00** | 5.77e+00 | **4.19e+00** | 6.02e+00 | **1.22e+00** | 2.19e+00 | <0.001 | W |
| Alpine02 ‡ | **-6.99e+19** | -7.82e+18 | **-1.60e+18** | -2.77e+16 | **-5.03e+18** | -3.85e+17 | **1.26e+19** | 1.42e+18 | <0.001 | W |
| Brown ° | 9.55e-01 | **1.13e-01** | 1.99e+00 | **2.35e-01** | 2.28e+00 | **2.67e-01** | 9.10e-01 | **1.13e-01** | <0.001 | L |
| ChungReynolds ° | 2.56e+04 | **1.69e+03** | 7.75e+04 | **4.61e+03** | 1.00e+05 | **6.21e+03** | 7.19e+04 | **4.56e+03** | <0.001 | L |
| Cigar ° | 1.03e+08 | **3.62e+07** | 3.56e+08 | **6.25e+07** | 3.41e+08 | **6.70e+07** | 1.36e+08 | **2.47e+07** | <0.001 | L |
| CosineMixture | **0** | 1.21e+00 | **4.78e-01** | 2.78e+00 | **5.68e-01** | 2.94e+00 | **3.82e-01** | 1.04e+00 | <0.001 | W |
| Csendes ° | 3.60e-06 | **3.47e-08** | 3.04e-05 | **1.87e-07** | 3.73e-05 | **2.74e-07** | 3.11e-05 | **2.65e-07** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 6.93e-108 | 6.93e-108 | 1.000 | T |
| Deceptive | **3.50e-01** | 4.17e-01 | **3.69e-01** | 4.71e-01 | **3.79e-01** | 5.42e-01 | **2.65e-02** | 1.20e-01 | <0.001 | W |
| DeflectedCorrugatedSpring | 2.51e+00 | **6.27e-01** | 3.92e+00 | **1.41e+00** | 3.57e+00 | **1.13e+00** | 9.69e-01 | **3.79e-01** | <0.001 | L |
| DixonPrice | 1.17e+02 | **1.83e+01** | 4.29e+02 | **4.77e+01** | 5.42e+02 | **5.35e+01** | 4.00e+02 | **2.67e+01** | <0.001 | L |
| DropWave ° | -3.69e-01 | **-6.19e-01** | -2.30e-01 | **-4.78e-01** | -2.53e-01 | **-4.69e-01** | 6.08e-02 | **5.78e-02** | <0.001 | L |
| EggHolder ‡ | **-2.36e+04** | -1.75e+04 | **-1.11e+04** | -8.29e+03 | **-1.30e+04** | -9.55e+03 | **4.14e+03** | 2.74e+03 | <0.001 | W |
| Exponential ° | 7.55e-03 | **2.05e-03** | 1.44e-02 | **3.39e-03** | 1.77e-02 | **3.73e-03** | 8.67e-03 | **1.26e-03** | <0.001 | L |
| Griewank ° | 1.04e+00 | **6.92e-01** | 1.08e+00 | **8.86e-01** | 1.09e+00 | **8.76e-01** | 3.29e-02 | **1.01e-01** | <0.001 | L |
| Infinity ° | 3.60e-06 | **3.47e-08** | 3.04e-05 | **1.87e-07** | 3.73e-05 | **2.74e-07** | 3.11e-05 | **2.65e-07** | <0.001 | L |
| Katsuura ° | **0** | 5.35e+86 | **0** | 5.40e+106 | **9.17e+13** | 3.33e+129 | **3.53e+14** | 1.82e+130 | <0.001 | W |
| LennardJones ‡ | -2.72e+01 | **-3.15e+01** | -2.05e+01 | **-2.47e+01** | -1.94e+01 | **-2.34e+01** | 4.70e+00 | **5.16e+00** | 0.023 | L |
| Levy03 | 2.37e+00 | **4.22e-01** | 6.02e+00 | **7.74e-01** | 7.00e+00 | **1.00e+00** | 4.07e+00 | **5.72e-01** | <0.001 | L |
| Mishra01 | **4.63e-03** | 2.09e+00 | **1.87e-02** | 4.21e+00 | **2.20e-02** | 1.11e+01 | **1.31e-02** | 1.43e+01 | <0.001 | W |
| Mishra02 | **5.44e-03** | 2.87e+00 | **2.11e-02** | 5.72e+00 | **2.27e-02** | 9.92e+00 | **1.15e-02** | 9.20e+00 | <0.001 | W |
| Mishra07 ‡ | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 3.13e+113 | 3.13e+113 | 1.000 | T |
| Mishra11 ° | 0 | 0 | 7.80e-08 | 3.97e-08 | 3.44e-07 | 3.90e-07 | 6.84e-07 | 1.00e-06 | 1.000 | T |
| MultiModal ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| NeedleEye ° | 4.86e+03 | 4.84e+03 | 4.91e+03 | 4.98e+03 | 4.93e+03 | 4.96e+03 | 5.21e+01 | 6.04e+01 | 0.706 | T |
| Parsopoulos ‡ | **4.58e-26** | 6.93e-12 | **3.50e-13** | 3.40e-08 | **1.86e-05** | 2.93e-05 | **5.24e-05** | 6.59e-05 | 0.023 | W |
| Qing | 6.72e+06 | **2.54e+05** | 2.48e+07 | **6.74e+05** | 3.11e+07 | **9.60e+05** | 2.32e+07 | **8.80e+05** | <0.001 | L |
| Quintic | **4.36e+01** | 8.70e+01 | **7.13e+01** | 1.13e+02 | **7.62e+01** | 1.14e+02 | **1.77e+01** | 1.32e+01 | <0.001 | W |
| Rana ‡ | **-1.86e+04** | -1.07e+04 | **-1.42e+04** | -5.54e+03 | **-1.40e+04** | -5.77e+03 | **2.70e+03** | 1.06e+03 | <0.001 | W |
| Salomon ° | 2.00e+00 | **1.30e+00** | 3.41e+00 | **1.55e+00** | 3.53e+00 | **1.58e+00** | 7.60e-01 | **2.12e-01** | <0.001 | L |
| YaoLiu04 ° | 1.92e+00 | **8.10e-01** | 2.75e+00 | **1.21e+00** | 2.79e+00 | **1.26e+00** | 4.55e-01 | **3.09e-01** | <0.001 | L |
| Zacharov ° | 6.68e+01 | **1.09e+01** | 1.14e+02 | **2.01e+01** | 1.21e+02 | **2.05e+01** | 3.77e+01 | **6.88e+00** | <0.001 | L |
| ZeroSum ° | 1.19e+00 | 1.26e+00 | 1.75e+00 | 1.71e+00 | 1.93e+00 | 1.71e+00 | 6.06e-01 | 2.45e-01 | 1.000 | T |

*Tabla A142. Funciones matemáticas sin desplazar, D = 50, perfil 25 × 2000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **0** | 4.51e-08 | **4.17e-08** | 1.83e-07 | **1.23e-07** | 2.12e-07 | **2.46e-07** | 1.50e-07 | <0.001 | W |
| Ackley01 ° | 3.50e+00 | **1.00e-01** | 5.09e+00 | **1.49e-01** | 5.27e+00 | **1.55e-01** | 1.23e+00 | **3.85e-02** | <0.001 | L |
| Alpine01 ° | 2.07e-01 | **2.94e-02** | 1.19e+00 | **2.21e-01** | 1.37e+00 | **6.46e-01** | 9.53e-01 | **7.87e-01** | 0.003 | L |
| Alpine02 ‡ | -2.14e+19 | -2.28e+19 | -2.26e+18 | -1.12e+18 | -4.26e+18 | -2.79e+18 | 5.26e+18 | 5.01e+18 | 0.452 | T |
| Brown ° | 5.25e-02 | **3.76e-04** | 1.32e-01 | **9.47e-04** | 2.38e-01 | **1.06e-03** | 3.08e-01 | **5.73e-04** | <0.001 | L |
| ChungReynolds ° | 2.71e+01 | **2.58e-02** | 2.98e+02 | **1.08e-01** | 2.92e+03 | **1.83e-01** | 6.77e+03 | **1.86e-01** | <0.001 | L |
| Cigar ° | 4.79e+06 | **1.57e+05** | 1.24e+07 | **2.76e+05** | 3.20e+07 | **2.97e+05** | 5.53e+07 | **1.00e+05** | <0.001 | L |
| CosineMixture | **0** | 8.95e-01 | **7.61e-03** | 1.70e+00 | **6.16e-02** | 1.74e+00 | **1.14e-01** | 6.92e-01 | <0.001 | W |
| Csendes ° | 1.57e-07 | **0** | 1.11e-06 | **0** | 1.34e-06 | **0** | 1.23e-06 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 6.93e-108 | 6.93e-108 | 1.000 | T |
| Deceptive | **3.25e-01** | 3.68e-01 | **3.41e-01** | 4.24e-01 | **3.41e-01** | 4.62e-01 | **5.87e-03** | 1.01e-01 | <0.001 | W |
| DeflectedCorrugatedSpring | 2.51e+00 | **6.27e-01** | 3.92e+00 | **1.41e+00** | 3.72e+00 | **1.48e+00** | 9.94e-01 | **5.98e-01** | <0.001 | L |
| DixonPrice | 2.17e+01 | **8.86e-01** | 5.36e+01 | **1.41e+00** | 6.61e+01 | **1.53e+00** | 4.06e+01 | **5.36e-01** | <0.001 | L |
| DropWave ° | -3.69e-01 | **-7.86e-01** | -2.30e-01 | **-6.19e-01** | -2.42e-01 | **-6.17e-01** | 6.50e-02 | **7.50e-02** | <0.001 | L |
| EggHolder ‡ | **-2.69e+04** | -2.19e+04 | **-2.11e+04** | -8.96e+03 | **-1.87e+04** | -1.28e+04 | **6.10e+03** | 5.16e+03 | <0.001 | W |
| Exponential ° | 1.59e-04 | **8.03e-06** | 2.11e-03 | **1.64e-05** | 3.24e-03 | **1.92e-05** | 3.72e-03 | **9.64e-06** | <0.001 | L |
| Griewank ° | 2.48e-01 | **5.38e-03** | 4.37e-01 | **1.62e-02** | 4.90e-01 | **2.39e-02** | 1.84e-01 | **1.91e-02** | <0.001 | L |
| Infinity ° | 1.57e-07 | **0** | 1.11e-06 | **0** | 1.34e-06 | **0** | 1.23e-06 | **0** | <0.001 | L |
| Katsuura ° | **0** | 1.89e+16 | **0** | 4.36e+31 | **4.05e+03** | 1.16e+100 | **1.89e+04** | 6.36e+100 | <0.001 | W |
| LennardJones ‡ | -3.52e+01 | -3.73e+01 | -2.46e+01 | -2.77e+01 | -2.49e+01 | -2.78e+01 | 4.99e+00 | 5.35e+00 | 0.134 | T |
| Levy03 | 1.44e-02 | **5.30e-04** | 2.03e+00 | **2.66e-01** | 2.73e+00 | **2.60e-01** | 2.80e+00 | **1.53e-01** | 0.004 | L |
| Mishra01 | **0** | 8.36e-01 | **5.82e-06** | 1.80e+00 | **1.64e-05** | 3.44e+00 | **3.39e-05** | 3.60e+00 | <0.001 | W |
| Mishra02 | **1.49e-07** | 1.33e+00 | **1.49e-05** | 3.13e+00 | **2.62e-05** | 5.53e+00 | **4.49e-05** | 7.72e+00 | <0.001 | W |
| Mishra07 ‡ | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 3.13e+113 | 3.13e+113 | 1.000 | T |
| Mishra11 ° | 0 | 0 | 2.47e-08 | 3.99e-08 | 3.09e-07 | 8.90e-07 | 7.02e-07 | 2.77e-06 | 1.000 | T |
| MultiModal ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| NeedleEye ° | 4.66e+03 | 4.61e+03 | 4.87e+03 | 4.83e+03 | 4.85e+03 | 4.84e+03 | 9.45e+01 | 1.07e+02 | 1.000 | T |
| Parsopoulos ‡ | **3.75e-33** | 6.30e-11 | **2.27e-19** | 6.66e-08 | **1.14e-05** | 3.11e-05 | **5.56e-05** | 9.91e-05 | 0.003 | W |
| Qing | 1.86e+04 | **2.41e+02** | 3.21e+05 | **2.66e+03** | 5.61e+05 | **3.34e+03** | 1.13e+06 | **2.05e+03** | <0.001 | L |
| Quintic | **1.59e+01** | 3.94e+01 | **3.76e+01** | 7.47e+01 | **3.97e+01** | 7.36e+01 | **1.24e+01** | 1.53e+01 | <0.001 | W |
| Rana ‡ | **-2.32e+04** | -8.88e+03 | **-2.29e+04** | -5.97e+03 | **-2.29e+04** | -6.07e+03 | **8.54e+01** | 8.04e+02 | <0.001 | W |
| Salomon ° | 1.10e+00 | **5.00e-01** | 2.15e+00 | **6.00e-01** | 2.20e+00 | **5.57e-01** | 6.11e-01 | **5.68e-02** | <0.001 | L |
| YaoLiu04 ° | 1.91e+00 | **3.43e-01** | 2.65e+00 | **5.76e-01** | 2.73e+00 | **5.86e-01** | 4.56e-01 | **1.57e-01** | <0.001 | L |
| Zacharov ° | 7.76e+01 | **3.40e+00** | 1.20e+02 | **5.84e+00** | 1.25e+02 | **6.57e+00** | 3.57e+01 | **1.95e+00** | <0.001 | L |
| ZeroSum ° | 1.11e+00 | 1.16e+00 | 2.01e+00 | 1.84e+00 | 2.17e+00 | 1.77e+00 | 7.02e-01 | 2.79e-01 | 0.063 | T |

*Tabla A143. Funciones matemáticas sin desplazar, D = 50, perfil 50 × 1000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **0** | 0 | **0** | 2.03e-08 | **0** | 2.59e-08 | **3.33e-08** | 1.80e-08 | <0.001 | W |
| Ackley01 ° | 3.47e+00 | **4.57e-04** | 5.22e+00 | **9.20e-04** | 5.35e+00 | **9.48e-04** | 9.52e-01 | **2.68e-04** | <0.001 | L |
| Alpine01 ° | 1.97e-02 | **1.00e-02** | 2.21e-01 | **1.26e-02** | 6.46e-01 | **1.34e-02** | 9.64e-01 | **2.99e-03** | <0.001 | L |
| Alpine02 ‡ | -4.76e+19 | -2.81e+19 | -9.47e+17 | -7.29e+17 | -3.84e+18 | -4.36e+18 | 9.00e+18 | 7.87e+18 | 1.000 | T |
| Brown ° | 3.94e-04 | **2.05e-08** | 1.43e-03 | **5.96e-08** | 1.12e-02 | **7.24e-08** | 3.32e-02 | **3.97e-08** | <0.001 | L |
| ChungReynolds ° | 2.10e-03 | **0** | 1.15e-01 | **0** | 7.45e+00 | **0** | 2.43e+01 | **0** | <0.001 | L |
| Cigar ° | 3.70e+04 | **6.40e+00** | 7.41e+05 | **1.77e+01** | 3.55e+06 | **2.00e+01** | 9.84e+06 | **8.96e+00** | <0.001 | L |
| CosineMixture | **0** | 6.35e-01 | **0** | 1.52e+00 | **1.07e-02** | 1.48e+00 | **5.87e-02** | 5.47e-01 | <0.001 | W |
| Csendes ° | 1.83e-08 | **0** | 4.42e-07 | **0** | 4.42e-07 | **0** | 3.56e-07 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 6.93e-108 | 6.93e-108 | 1.000 | T |
| Deceptive | **3.28e-01** | 3.67e-01 | **3.41e-01** | 4.01e-01 | **3.41e-01** | 4.25e-01 | **5.70e-03** | 7.24e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 2.51e+00 | **1.41e+00** | 3.92e+00 | **1.41e+00** | 4.09e+00 | **1.71e+00** | 1.09e+00 | **9.08e-01** | <0.001 | L |
| DixonPrice | 9.86e+00 | **6.67e-01** | 1.78e+01 | **6.67e-01** | 2.11e+01 | **6.70e-01** | 1.76e+01 | **1.26e-02** | <0.001 | L |
| DropWave ° | -3.69e-01 | **-7.86e-01** | -2.30e-01 | **-6.19e-01** | -2.28e-01 | **-6.80e-01** | 6.52e-02 | **8.15e-02** | <0.001 | L |
| EggHolder ‡ | **-2.98e+04** | -2.02e+04 | **-2.52e+04** | -1.35e+04 | **-2.26e+04** | -1.36e+04 | **5.95e+03** | 5.22e+03 | <0.001 | W |
| Exponential ° | 1.66e-06 | **0** | 5.07e-05 | **0** | 1.98e-04 | **0** | 4.94e-04 | **0** | <0.001 | L |
| Griewank ° | 3.78e-03 | **1.94e-07** | 5.22e-02 | **9.49e-07** | 7.60e-02 | **3.50e-03** | 8.45e-02 | **6.66e-03** | <0.001 | L |
| Infinity ° | 1.83e-08 | **0** | 4.42e-07 | **0** | 4.42e-07 | **0** | 3.56e-07 | **0** | <0.001 | L |
| Katsuura ° | **0** | 1.16e-03 | **0** | 5.01e-02 | **9.49e+03** | 7.40e-02 | **3.02e+04** | 8.00e-02 | <0.001 | W |
| LennardJones ‡ | -4.07e+01 | **-4.35e+01** | -2.95e+01 | **-3.61e+01** | -2.81e+01 | **-3.43e+01** | 7.14e+00 | **6.94e+00** | 0.007 | L |
| Levy03 | **3.55e-04** | 2.39e-04 | **6.06e-03** | 1.43e-01 | **2.72e-01** | 1.50e-01 | **5.49e-01** | 8.55e-02 | 0.010 | W |
| Mishra01 | **0** | 6.18e-01 | **0** | 9.56e-01 | **0** | 6.14e+00 | **0** | 1.51e+01 | <0.001 | W |
| Mishra02 | **1.17e-07** | 6.32e-01 | **1.17e-07** | 1.48e+00 | **1.17e-07** | 4.83e+00 | **0** | 1.26e+01 | <0.001 | W |
| Mishra07 ‡ | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 3.13e+113 | 3.13e+113 | 1.000 | T |
| Mishra11 ° | 0 | 0 | 3.28e-08 | 1.95e-08 | 2.47e-07 | 1.62e-07 | 7.50e-07 | 3.76e-07 | 1.000 | T |
| MultiModal ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| NeedleEye ° | 4.45e+03 | **4.31e+03** | 4.75e+03 | **4.70e+03** | 4.77e+03 | **4.67e+03** | 1.36e+02 | **1.60e+02** | 0.032 | L |
| Parsopoulos ‡ | 3.75e-33 | 6.40e-12 | 4.87e-32 | 2.54e-08 | 2.22e-05 | 1.83e-05 | 4.98e-05 | 4.57e-05 | 0.060 | T |
| Qing | **1.25e+02** | 9.25e+02 | **1.16e+03** | 3.87e+03 | **2.16e+03** | 3.83e+03 | **2.59e+03** | 1.50e+03 | <0.001 | W |
| Quintic | **2.19e+00** | 2.16e+01 | **1.79e+01** | 4.49e+01 | **1.71e+01** | 4.47e+01 | **9.10e+00** | 1.33e+01 | <0.001 | W |
| Rana ‡ | **-2.31e+04** | -1.15e+04 | **-2.28e+04** | -5.90e+03 | **-2.28e+04** | -6.03e+03 | **9.69e+01** | 1.16e+03 | <0.001 | W |
| Salomon ° | 7.00e-01 | **3.00e-01** | 1.90e+00 | **4.00e-01** | 2.01e+00 | **3.53e-01** | 7.39e-01 | **5.07e-02** | <0.001 | L |
| YaoLiu04 ° | 1.72e+00 | **5.60e-02** | 2.79e+00 | **1.26e-01** | 2.77e+00 | **1.33e-01** | 4.41e-01 | **5.76e-02** | <0.001 | L |
| Zacharov ° | 3.19e+01 | **6.25e-01** | 1.04e+02 | **1.39e+00** | 1.05e+02 | **1.50e+00** | 3.64e+01 | **6.30e-01** | <0.001 | L |
| ZeroSum ° | 1.04e+00 | **1.09e+00** | 2.05e+00 | **1.49e+00** | 2.22e+00 | **1.53e+00** | 8.21e-01 | **3.30e-01** | 0.001 | L |

*Tabla A144. Funciones matemáticas sin desplazar, D = 50, perfil 100 × 500.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| Ackley01 ° | 2.43e+00 | **8.24e-08** | 6.27e+00 | **2.01e-07** | 6.09e+00 | **2.14e-07** | 2.28e+00 | **8.89e-08** | <0.001 | L |
| Alpine01 ° | 2.53e-03 | **3.51e-03** | 2.07e-02 | **6.58e-03** | 1.50e-01 | **6.84e-03** | 3.40e-01 | **1.77e-03** | <0.001 | L |
| Alpine02 ‡ | -6.35e+18 | -5.60e+19 | -5.79e+17 | -7.31e+17 | -1.18e+18 | -4.42e+18 | 1.66e+18 | 1.10e+19 | 1.000 | T |
| Brown ° | 3.70e-07 | **0** | 1.70e-05 | **0** | 2.10e-04 | **0** | 6.09e-04 | **0** | <0.001 | L |
| ChungReynolds ° | 0 | **0** | 2.67e-06 | **0** | 1.10e-03 | **0** | 3.44e-03 | **0** | <0.001 | L |
| Cigar ° | 7.66e+01 | **2.14e-07** | 1.22e+03 | **9.33e-07** | 1.63e+04 | **1.03e-06** | 6.72e+04 | **5.92e-07** | <0.001 | L |
| CosineMixture | **0** | 5.00e-01 | **0** | 1.35e+00 | **0** | 1.34e+00 | **0** | 7.53e-01 | <0.001 | W |
| Csendes ° | 4.94e-08 | **0** | 3.23e-07 | **0** | 5.60e-07 | **0** | 5.87e-07 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 6.93e-108 | 6.93e-108 | 1.000 | T |
| Deceptive | **3.28e-01** | 3.36e-01 | **3.47e-01** | 3.85e-01 | **3.44e-01** | 4.01e-01 | **7.37e-03** | 6.36e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 2.51e+00 | **1.41e+00** | 3.92e+00 | **1.41e+00** | 4.70e+00 | **1.48e+00** | 1.26e+00 | **2.78e-01** | <0.001 | L |
| DixonPrice | 2.84e+00 | **6.67e-01** | 9.91e+00 | **6.67e-01** | 1.04e+01 | **6.67e-01** | 4.32e+00 | **1.27e-03** | <0.001 | L |
| DropWave ° | -2.89e-01 | **-7.86e-01** | -1.86e-01 | **-7.86e-01** | -1.75e-01 | **-7.41e-01** | 4.20e-02 | **7.48e-02** | <0.001 | L |
| EggHolder ‡ | **-3.20e+04** | -2.36e+04 | **-2.65e+04** | -1.88e+04 | **-2.59e+04** | -1.67e+04 | **4.36e+03** | 5.35e+03 | <0.001 | W |
| Exponential ° | 0 | **0** | 2.03e-07 | **0** | 8.62e-05 | **0** | 4.69e-04 | **0** | <0.001 | L |
| Griewank ° | 1.68e-06 | **0** | 4.19e-02 | **0** | 6.16e-02 | **1.60e-03** | 6.49e-02 | **4.37e-03** | <0.001 | L |
| Infinity ° | 4.94e-08 | **0** | 3.23e-07 | **0** | 5.60e-07 | **0** | 5.87e-07 | **0** | <0.001 | L |
| Katsuura ° | 0 | 0 | 0 | 0 | 1.00e+04 | 0 | 3.51e+04 | 1.57e-08 | 1.000 | T |
| LennardJones ‡ | -4.29e+01 | -4.48e+01 | -3.45e+01 | -3.55e+01 | -3.39e+01 | -3.37e+01 | 5.01e+00 | 8.26e+00 | 1.000 | T |
| Levy03 | **3.66e-07** | 5.38e-05 | **1.17e-04** | 1.30e-01 | **6.36e-02** | 1.45e-01 | **2.36e-01** | 9.75e-02 | <0.001 | W |
| Mishra01 | **0** | 3.40e-01 | **0** | 7.06e-01 | **0** | 4.74e+00 | **0** | 6.36e+00 | <0.001 | W |
| Mishra02 | **1.17e-07** | 4.83e-01 | **1.17e-07** | 1.19e+00 | **1.17e-07** | 6.92e+00 | **0** | 9.47e+00 | <0.001 | W |
| Mishra07 ‡ | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 3.13e+113 | 3.13e+113 | 1.000 | T |
| Mishra11 ° | 0 | 0 | 3.02e-08 | 7.94e-08 | 1.99e-07 | 2.83e-07 | 4.21e-07 | 4.17e-07 | 0.322 | T |
| MultiModal ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| NeedleEye ° | 3.82e+03 | **3.22e+03** | 4.74e+03 | **4.31e+03** | 4.61e+03 | **4.22e+03** | 2.44e+02 | **4.30e+02** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 2.20e-11 | **1.87e-32** | 3.92e-08 | **4.12e-06** | 1.83e-05 | **1.54e-05** | 4.55e-05 | 0.001 | W |
| Qing | **2.20e-01** | 4.25e+02 | **4.44e+00** | 2.81e+03 | **4.50e+01** | 3.40e+03 | **1.36e+02** | 2.15e+03 | <0.001 | W |
| Quintic | **2.01e-01** | 5.05e+00 | **7.97e+00** | 2.42e+01 | **9.85e+00** | 2.41e+01 | **1.13e+01** | 1.18e+01 | <0.001 | W |
| Rana ‡ | **-2.29e+04** | -1.24e+04 | **-2.28e+04** | -5.97e+03 | **-2.28e+04** | -6.59e+03 | **1.94e+02** | 1.93e+03 | <0.001 | W |
| Salomon ° | 8.00e-01 | **3.00e-01** | 1.90e+00 | **3.00e-01** | 2.23e+00 | **3.13e-01** | 1.14e+00 | **3.46e-02** | <0.001 | L |
| YaoLiu04 ° | 1.43e+00 | **1.94e-03** | 2.71e+00 | **6.77e-03** | 2.63e+00 | **9.39e-03** | 4.92e-01 | **8.82e-03** | <0.001 | L |
| Zacharov ° | 2.97e+01 | **1.68e-02** | 1.03e+02 | **1.28e-01** | 9.95e+01 | **1.34e-01** | 3.93e+01 | **7.74e-02** | <0.001 | L |
| ZeroSum ° | 1.07e+00 | 1.12e+00 | 1.39e+00 | 1.63e+00 | 1.47e+00 | 1.65e+00 | 3.26e-01 | 2.86e-01 | 0.139 | T |

*Tabla A145. Funciones matemáticas sin desplazar, D = 50, perfil 200 × 250.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| Ackley01 ° | 2.43e+00 | **0** | 7.43e+00 | **0** | 7.60e+00 | **0** | 2.55e+00 | **0** | <0.001 | L |
| Alpine01 ° | 4.91e-04 | 8.26e-04 | 8.11e-03 | 5.70e-03 | 2.32e-01 | 5.53e-03 | 5.60e-01 | 1.73e-03 | 1.000 | T |
| Alpine02 ‡ | -4.90e+18 | -3.31e+19 | -3.93e+17 | -2.03e+17 | -1.25e+18 | -2.15e+18 | 1.48e+18 | 6.24e+18 | 0.756 | T |
| Brown ° | 1.06e-07 | **0** | 1.63e-06 | **0** | 4.28e-05 | **0** | 2.03e-04 | **0** | <0.001 | L |
| ChungReynolds ° | 0 | **0** | 2.08e-08 | **0** | 1.02e-05 | **0** | 4.34e-05 | **0** | <0.001 | L |
| Cigar ° | 3.22e+00 | **0** | 4.02e+02 | **0** | 2.82e+04 | **0** | 8.54e+04 | **0** | <0.001 | L |
| CosineMixture | **0** | 3.93e-01 | **0** | 1.11e+00 | **0** | 1.09e+00 | **0** | 4.25e-01 | <0.001 | W |
| Csendes ° | 0 | **0** | 6.47e-07 | **0** | 7.21e-07 | **0** | 5.94e-07 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 6.93e-108 | 6.93e-108 | 1.000 | T |
| Deceptive | **3.28e-01** | 3.47e-01 | **3.47e-01** | 3.93e-01 | **3.45e-01** | 4.30e-01 | **6.51e-03** | 9.05e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 2.51e+00 | **6.27e-01** | 5.64e+00 | **1.41e+00** | 5.46e+00 | **1.67e+00** | 1.72e+00 | **8.01e-01** | <0.001 | L |
| DixonPrice | 1.19e+00 | **6.67e-01** | 7.43e+00 | **6.67e-01** | 7.54e+00 | **6.67e-01** | 3.95e+00 | **2.38e-05** | <0.001 | L |
| DropWave ° | -2.89e-01 | **-7.86e-01** | -1.53e-01 | **-7.86e-01** | -1.55e-01 | **-7.41e-01** | 5.01e-02 | **7.48e-02** | <0.001 | L |
| EggHolder ‡ | **-3.18e+04** | -2.43e+04 | **-2.74e+04** | -1.84e+04 | **-2.70e+04** | -1.67e+04 | **3.61e+03** | 4.76e+03 | <0.001 | W |
| Exponential ° | 0 | **0** | 2.04e-08 | **0** | 4.17e-07 | **0** | 1.21e-06 | **0** | <0.001 | L |
| Griewank ° | 3.18e-08 | **0** | 4.30e-02 | **0** | 6.64e-02 | **1.35e-03** | 8.13e-02 | **4.19e-03** | <0.001 | L |
| Infinity ° | 0 | **0** | 6.47e-07 | **0** | 7.21e-07 | **0** | 5.94e-07 | **0** | <0.001 | L |
| Katsuura ° | 0 | 0 | 0 | 0 | 7.68e+03 | 0 | 2.56e+04 | 0 | 0.571 | T |
| LennardJones ‡ | -4.34e+01 | -4.67e+01 | -3.41e+01 | -3.71e+01 | -3.37e+01 | -3.47e+01 | 4.62e+00 | 9.98e+00 | 0.812 | T |
| Levy03 | **5.75e-08** | 5.41e-05 | **8.52e-06** | 1.30e-01 | **1.21e-01** | 1.47e-01 | **3.13e-01** | 7.84e-02 | <0.001 | W |
| Mishra01 | **0** | 3.19e-01 | **0** | 5.62e-01 | **0** | 4.87e+00 | **0** | 1.39e+01 | <0.001 | W |
| Mishra02 | **1.17e-07** | 3.54e-01 | **1.17e-07** | 1.18e+00 | **1.17e-07** | 7.63e+00 | **0** | 1.60e+01 | <0.001 | W |
| Mishra07 ‡ | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 3.13e+113 | 3.13e+113 | 1.000 | T |
| Mishra11 ° | 0 | 0 | 3.98e-08 | 4.50e-08 | 3.05e-07 | 2.01e-07 | 6.94e-07 | 3.59e-07 | 1.000 | T |
| MultiModal ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| NeedleEye ° | 4.03e+03 | **0** | 4.49e+03 | **3.71e+03** | 4.52e+03 | **3.18e+03** | 3.22e+02 | **1.53e+03** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 8.06e-12 | **3.75e-33** | 3.85e-09 | **5.83e-06** | 9.43e-06 | **2.35e-05** | 3.67e-05 | <0.001 | W |
| Qing | **3.63e-03** | 1.01e+03 | **2.56e-01** | 3.19e+03 | **1.36e+00** | 3.56e+03 | **5.03e+00** | 1.76e+03 | <0.001 | W |
| Quintic | **4.03e-02** | 5.49e+00 | **1.38e+00** | 2.39e+01 | **3.83e+00** | 2.19e+01 | **4.83e+00** | 1.06e+01 | <0.001 | W |
| Rana ‡ | **-2.29e+04** | -1.23e+04 | **-2.28e+04** | -6.03e+03 | **-2.27e+04** | -6.54e+03 | **2.25e+02** | 1.73e+03 | <0.001 | W |
| Salomon ° | 1.00e+00 | **2.00e-01** | 2.35e+00 | **3.00e-01** | 2.33e+00 | **2.93e-01** | 8.17e-01 | **4.50e-02** | <0.001 | L |
| YaoLiu04 ° | 1.72e+00 | **3.41e-04** | 2.73e+00 | **2.61e-03** | 2.74e+00 | **4.14e-03** | 5.24e-01 | **3.70e-03** | <0.001 | L |
| Zacharov ° | 3.33e+01 | **7.19e-03** | 9.92e+01 | **3.08e-02** | 9.88e+01 | **3.60e-02** | 3.97e+01 | **2.43e-02** | <0.001 | L |
| ZeroSum ° | **1.00e+00** | 1.12e+00 | **1.06e+00** | 1.59e+00 | **1.10e+00** | 1.62e+00 | **1.12e-01** | 3.17e-01 | <0.001 | W |

*Tabla A146. Funciones matemáticas sin desplazar, D = 50, perfil 250 × 200.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| Ackley01 ° | 4.42e+00 | **0** | 1.04e+01 | **0** | 9.59e+00 | **0** | 2.76e+00 | **0** | <0.001 | L |
| Alpine01 ° | **2.97e-06** | 8.01e-05 | **3.77e-04** | 2.71e-03 | **3.49e-03** | 2.82e-03 | **1.03e-02** | 1.72e-03 | 0.002 | W |
| Alpine02 ‡ | -4.90e+18 | -2.75e+19 | -2.33e+17 | -2.29e+17 | -6.77e+17 | -1.81e+18 | 1.15e+18 | 5.01e+18 | 1.000 | T |
| Brown ° | 0 | **0** | 0 | **0** | 4.33e-07 | **0** | 2.15e-06 | **0** | <0.001 | L |
| ChungReynolds ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Cigar ° | 6.50e-05 | **0** | 2.68e-01 | **0** | 3.74e+00 | **0** | 1.34e+01 | **0** | <0.001 | L |
| CosineMixture | **0** | 2.97e-01 | **0** | 1.10e+00 | **0** | 1.12e+00 | **0** | 6.36e-01 | <0.001 | W |
| Csendes ° | 7.34e-08 | **0** | 7.25e-07 | **0** | 8.51e-07 | **0** | 5.73e-07 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 6.93e-108 | 6.93e-108 | 1.000 | T |
| Deceptive | **3.41e-01** | 3.27e-01 | **3.54e-01** | 3.74e-01 | **3.51e-01** | 3.91e-01 | **5.55e-03** | 6.15e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 3.92e+00 | **6.27e-01** | 5.64e+00 | **1.41e+00** | 6.39e+00 | **1.67e+00** | 1.72e+00 | **8.01e-01** | <0.001 | L |
| DixonPrice | 6.67e-01 | **6.67e-01** | 6.17e+00 | **6.67e-01** | 5.76e+00 | **6.67e-01** | 3.60e+00 | **9.02e-05** | <0.001 | L |
| DropWave ° | -1.86e-01 | **-7.86e-01** | -9.21e-02 | **-7.86e-01** | -9.73e-02 | **-7.75e-01** | 3.23e-02 | **4.22e-02** | <0.001 | L |
| EggHolder ‡ | **-3.27e+04** | -2.25e+04 | **-2.65e+04** | -1.89e+04 | **-2.68e+04** | -1.81e+04 | **2.12e+03** | 3.49e+03 | <0.001 | W |
| Exponential ° | 0 | **0** | 0 | **0** | 0 | **0** | 3.13e-08 | **0** | <0.001 | L |
| Griewank ° | 0 | **0** | 6.49e-02 | **0** | 6.81e-02 | **2.20e-03** | 6.71e-02 | **5.93e-03** | <0.001 | L |
| Infinity ° | 7.34e-08 | **0** | 7.25e-07 | **0** | 8.51e-07 | **0** | 5.73e-07 | **0** | <0.001 | L |
| Katsuura ° | 0 | **0** | 0 | **0** | 4.10e+07 | **0** | 2.24e+08 | **0** | 0.017 | L |
| LennardJones ‡ | -5.07e+01 | -5.00e+01 | -3.79e+01 | -4.11e+01 | -3.83e+01 | -3.99e+01 | 5.70e+00 | 5.59e+00 | 0.560 | T |
| Levy03 | **0** | 2.00e-05 | **0** | 1.91e-01 | **4.78e-01** | 2.03e-01 | **1.37e+00** | 1.42e-01 | <0.001 | W |
| Mishra01 | **0** | 2.61e-01 | **0** | 3.47e-01 | **0** | 3.42e+01 | **0** | 1.42e+02 | <0.001 | W |
| Mishra02 | **1.17e-07** | 2.49e-01 | **1.17e-07** | 1.88e+00 | **1.17e-07** | 1.29e+01 | **0** | 3.38e+01 | <0.001 | W |
| Mishra07 ‡ | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 3.13e+113 | 3.13e+113 | 1.000 | T |
| Mishra11 ° | 0 | 0 | 1.74e-08 | 2.06e-08 | 1.11e-07 | 1.07e-07 | 2.29e-07 | 2.75e-07 | 1.000 | T |
| MultiModal ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| NeedleEye ° | 2.05e+03 | **0** | 3.78e+03 | **0** | 3.78e+03 | **0** | 7.79e+02 | **0** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 2.40e-11 | **1.87e-32** | 1.15e-08 | **3.29e-07** | 7.45e-06 | **1.72e-06** | 1.88e-05 | <0.001 | W |
| Qing | **9.99e-07** | 9.74e+02 | **1.34e-04** | 3.04e+03 | **9.59e-03** | 3.31e+03 | **4.59e-02** | 1.60e+03 | <0.001 | W |
| Quintic | **7.89e-04** | 7.26e-01 | **1.01e-01** | 1.73e+01 | **1.17e+00** | 2.28e+01 | **2.57e+00** | 1.83e+01 | <0.001 | W |
| Rana ‡ | **-2.29e+04** | -1.25e+04 | **-2.28e+04** | -6.21e+03 | **-2.27e+04** | -6.96e+03 | **2.48e+02** | 2.18e+03 | <0.001 | W |
| Salomon ° | 2.00e+00 | **2.00e-01** | 3.30e+00 | **3.00e-01** | 3.55e+00 | **2.70e-01** | 1.25e+00 | **4.66e-02** | <0.001 | L |
| YaoLiu04 ° | 1.89e+00 | **4.71e-06** | 3.02e+00 | **2.12e-05** | 2.95e+00 | **6.36e-05** | 4.19e-01 | **1.26e-04** | <0.001 | L |
| Zacharov ° | 6.07e+01 | **1.36e-05** | 1.53e+02 | **1.07e-04** | 1.58e+02 | **1.92e-04** | 7.04e+01 | **2.20e-04** | <0.001 | L |
| ZeroSum ° | **0** | 1.07e+00 | **0** | 1.50e+00 | **3.00e-01** | 1.52e+00 | **4.67e-01** | 2.90e-01 | <0.001 | W |

*Tabla A147. Funciones matemáticas sin desplazar, D = 50, perfil 500 × 100.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| Ackley01 ° | 3.40e+00 | **0** | 1.28e+01 | **0** | 1.19e+01 | **0** | 3.31e+00 | **0** | <0.001 | L |
| Alpine01 ° | 3.59e-08 | 0 | 1.53e-05 | 7.48e-05 | 1.31e-03 | 7.86e-04 | 4.65e-03 | 1.18e-03 | 0.614 | T |
| Alpine02 ‡ | -3.77e+18 | -1.33e+19 | -1.77e+17 | -1.25e+17 | -4.78e+17 | -1.59e+18 | 7.50e+17 | 3.26e+18 | 1.000 | T |
| Brown ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| ChungReynolds ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Cigar ° | 4.17e-08 | **0** | 2.67e-04 | **0** | 5.69e-03 | **0** | 1.81e-02 | **0** | <0.001 | L |
| CosineMixture | **0** | 3.24e-01 | **0** | 1.34e+00 | **0** | 1.35e+00 | **0** | 6.89e-01 | <0.001 | W |
| Csendes ° | 1.42e-07 | **0** | 8.98e-07 | **0** | 1.03e-06 | **0** | 6.27e-07 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 6.93e-108 | 6.93e-108 | 1.000 | T |
| Deceptive | **3.34e-01** | 3.34e-01 | **3.54e-01** | 3.82e-01 | **3.51e-01** | 4.00e-01 | **5.56e-03** | 6.10e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 5.64e+00 | **1.41e+00** | 7.68e+00 | **1.80e+00** | 8.15e+00 | **2.69e+00** | 1.88e+00 | **1.84e+00** | <0.001 | L |
| DixonPrice | 6.67e-01 | **6.67e-01** | 3.07e+00 | **6.67e-01** | 3.82e+00 | **6.67e-01** | 3.28e+00 | **1.19e-05** | <0.001 | L |
| DropWave ° | -1.08e-01 | **-7.86e-01** | -6.09e-02 | **-7.86e-01** | -6.74e-02 | **-7.64e-01** | 2.00e-02 | **5.75e-02** | <0.001 | L |
| EggHolder ‡ | **-3.00e+04** | -2.29e+04 | **-2.44e+04** | -1.85e+04 | **-2.42e+04** | -1.73e+04 | **3.29e+03** | 4.40e+03 | <0.001 | W |
| Exponential ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Griewank ° | 0 | **0** | 9.03e-02 | **0** | 1.65e-01 | **3.92e-03** | 3.45e-01 | **7.34e-03** | <0.001 | L |
| Infinity ° | 1.42e-07 | **0** | 8.98e-07 | **0** | 1.03e-06 | **0** | 6.27e-07 | **0** | <0.001 | L |
| Katsuura ° | 0 | **0** | 1.60e+04 | **0** | 7.10e+11 | **0** | 3.88e+12 | **0** | <0.001 | L |
| LennardJones ‡ | -5.27e+01 | -5.14e+01 | -3.86e+01 | -3.96e+01 | -3.90e+01 | -3.93e+01 | 8.07e+00 | 7.11e+00 | 1.000 | T |
| Levy03 | 0 | 6.25e-02 | 0 | 1.88e-01 | 5.02e-01 | 2.22e-01 | 1.06e+00 | 1.23e-01 | 0.064 | T |
| Mishra01 | **0** | 1.78e-01 | **0** | 4.86e-01 | **0** | 6.42e+01 | **0** | 1.80e+02 | <0.001 | W |
| Mishra02 | **1.17e-07** | 2.04e-01 | **1.17e-07** | 8.02e+00 | **1.17e-07** | 5.72e+01 | **0** | 1.66e+02 | <0.001 | W |
| Mishra07 ‡ | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 3.13e+113 | 3.13e+113 | 1.000 | T |
| Mishra11 ° | 0 | 0 | 2.01e-08 | 5.21e-08 | 1.42e-07 | 1.76e-07 | 2.35e-07 | 2.46e-07 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 1.48e+02 | **0** | 2.20e+03 | **0** | 2.42e+03 | **0** | 1.24e+03 | **0** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 5.44e-13 | **3.37e-32** | 4.18e-09 | **7.37e-07** | 1.16e-05 | **3.98e-06** | 4.82e-05 | <0.001 | W |
| Qing | **0** | 7.36e+02 | **7.53e-08** | 3.32e+03 | **2.52e-06** | 3.64e+03 | **1.05e-05** | 1.74e+03 | <0.001 | W |
| Quintic | **4.46e-06** | 3.61e+00 | **1.21e-03** | 1.88e+01 | **5.26e-01** | 1.85e+01 | **1.89e+00** | 7.49e+00 | <0.001 | W |
| Rana ‡ | **-2.29e+04** | -1.36e+04 | **-2.26e+04** | -6.74e+03 | **-2.24e+04** | -7.10e+03 | **4.20e+02** | 1.73e+03 | <0.001 | W |
| Salomon ° | 2.10e+00 | **2.00e-01** | 6.10e+00 | **2.50e-01** | 5.77e+00 | **2.50e-01** | 2.30e+00 | **5.09e-02** | <0.001 | L |
| YaoLiu04 ° | 2.42e+00 | **0** | 3.48e+00 | **3.92e-08** | 3.40e+00 | **1.90e-07** | 6.02e-01 | **5.61e-07** | <0.001 | L |
| Zacharov ° | 1.09e+02 | **0** | 1.91e+02 | **8.99e-08** | 1.94e+02 | **1.90e-07** | 7.11e+01 | **3.23e-07** | <0.001 | L |
| ZeroSum ° | **0** | 1.19e+00 | **0** | 1.47e+00 | **0** | 1.55e+00 | **0** | 3.19e-01 | <0.001 | W |

*Tabla A148. Funciones matemáticas sin desplazar, D = 50, perfil 1000 × 50.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | <0.001 | W |
| Ackley01 ° | 1.01e+01 | **0** | 1.56e+01 | **0** | 1.51e+01 | **0** | 2.08e+00 | **0** | <0.001 | L |
| Alpine01 ° | 0 | 0 | 4.66e-07 | 3.89e-04 | 8.35e-05 | 7.06e-04 | 3.49e-04 | 8.27e-04 | 0.374 | T |
| Alpine02 ‡ | -8.47e+18 | -7.48e+18 | -1.60e+17 | -1.86e+17 | -6.06e+17 | -8.13e+17 | 1.63e+18 | 1.69e+18 | 1.000 | T |
| Brown ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| ChungReynolds ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Cigar ° | 0 | **0** | 2.65e-05 | **0** | 9.00e+00 | **0** | 4.92e+01 | **0** | <0.001 | L |
| CosineMixture | **0** | 5.31e-01 | **0** | 2.07e+00 | **0** | 2.15e+00 | **0** | 8.54e-01 | <0.001 | W |
| Csendes ° | 1.53e-07 | **0** | 1.15e-06 | **0** | 9.97e-07 | **0** | 4.95e-07 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 6.93e-108 | 6.93e-108 | 1.000 | T |
| Deceptive | 3.28e-01 | 3.12e-01 | 3.54e-01 | 3.71e-01 | 3.55e-01 | 3.79e-01 | 1.24e-02 | 4.59e-02 | 0.149 | T |
| DeflectedCorrugatedSpring | 5.64e+00 | **1.41e+00** | 1.00e+01 | **1.41e+00** | 9.60e+00 | **2.37e+00** | 2.43e+00 | **1.29e+00** | <0.001 | L |
| DixonPrice | 1.52e-02 | **6.67e-01** | 4.66e+00 | **6.67e-01** | 4.59e+00 | **6.67e-01** | 3.67e+00 | **2.25e-06** | <0.001 | L |
| DropWave ° | -7.95e-02 | **-8.47e-01** | -3.52e-02 | **-7.86e-01** | -3.95e-02 | **-7.88e-01** | 1.35e-02 | **1.13e-02** | <0.001 | L |
| EggHolder ‡ | **-2.83e+04** | -2.24e+04 | **-2.39e+04** | -1.95e+04 | **-2.39e+04** | -1.83e+04 | **2.19e+03** | 3.95e+03 | <0.001 | W |
| Exponential ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| Griewank ° | 0 | **0** | 1.15e-01 | **0** | 1.71e-01 | **1.36e-03** | 1.76e-01 | **4.19e-03** | <0.001 | L |
| Infinity ° | 1.53e-07 | **0** | 1.15e-06 | **0** | 9.97e-07 | **0** | 4.95e-07 | **0** | <0.001 | L |
| Katsuura ° | 0 | **0** | 4.96e+04 | **0** | 5.99e+13 | **0** | 3.28e+14 | **0** | <0.001 | L |
| LennardJones ‡ | -4.94e+01 | **-4.88e+01** | -3.53e+01 | **-4.09e+01** | -3.66e+01 | **-4.08e+01** | 6.30e+00 | **4.16e+00** | 0.047 | L |
| Levy03 | **0** | 6.36e-02 | **0** | 3.41e-01 | **2.20e-01** | 3.45e-01 | **6.46e-01** | 1.89e-01 | <0.001 | W |
| Mishra01 | **0** | 2.02e-01 | **0** | 1.58e+01 | **0** | 4.85e+02 | **0** | 1.56e+03 | <0.001 | W |
| Mishra02 | **1.17e-07** | 1.29e-01 | **1.17e-07** | 4.11e+01 | **2.33e-01** | 1.51e+02 | **1.28e+00** | 2.51e+02 | <0.001 | W |
| Mishra07 ‡ | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 3.13e+113 | 3.13e+113 | 1.000 | T |
| Mishra11 ° | 0 | 0 | 2.14e-08 | 5.21e-08 | 7.13e-08 | 3.63e-07 | 1.48e-07 | 8.35e-07 | 0.149 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 0 | **0** | 2.02e+02 | **0** | 7.94e+02 | **0** | 1.30e+03 | **0** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 2.96e-11 | **1.87e-32** | 2.22e-09 | **3.46e-09** | 7.83e-06 | **1.65e-08** | 2.66e-05 | <0.001 | W |
| Qing | **0** | 1.98e+03 | **4.08e-08** | 4.93e+03 | **2.48e-04** | 4.77e+03 | **1.34e-03** | 1.87e+03 | <0.001 | W |
| Quintic | **2.27e-07** | 1.21e+01 | **2.59e-05** | 2.79e+01 | **2.50e-01** | 2.93e+01 | **1.35e+00** | 1.19e+01 | <0.001 | W |
| Rana ‡ | **-2.28e+04** | -1.33e+04 | **-2.21e+04** | -6.08e+03 | **-2.21e+04** | -6.96e+03 | **6.42e+02** | 2.07e+03 | <0.001 | W |
| Salomon ° | 4.10e+00 | **2.00e-01** | 9.55e+00 | **2.00e-01** | 9.55e+00 | **2.37e-01** | 2.37e+00 | **4.90e-02** | <0.001 | L |
| YaoLiu04 ° | 2.39e+00 | **0** | 3.66e+00 | **0** | 3.69e+00 | **0** | 6.06e-01 | **0** | <0.001 | L |
| Zacharov ° | 6.28e+01 | **0** | 2.65e+02 | **0** | 2.60e+02 | **0** | 9.90e+01 | **0** | <0.001 | L |
| ZeroSum ° | **0** | 1.06e+00 | **0** | 1.56e+00 | **1.00e-01** | 1.51e+00 | **3.05e-01** | 2.51e-01 | <0.001 | W |

*Tabla A149. Funciones matemáticas sin desplazar, D = 50, perfil 2000 × 25.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 0 | 0 | 4.52e-06 | 0 | 1.97e-05 | 0 | 0.345 | T |
| Ackley01 ° | 1.57e+01 | **0** | 1.76e+01 | **0** | 1.78e+01 | **0** | 1.14e+00 | **0** | <0.001 | L |
| Alpine01 ° | 2.14e-05 | **0** | 1.41e-03 | **0** | 1.74e-01 | **1.04e-04** | 3.66e-01 | **2.55e-04** | <0.001 | L |
| Alpine02 ‡ | -1.76e+18 | -3.58e+18 | -4.95e+16 | -2.62e+16 | -1.21e+17 | -3.01e+17 | 3.22e+17 | 8.08e+17 | 1.000 | T |
| Brown ° | 0 | **0** | 1.31e-02 | **0** | 1.33e+00 | **0** | 1.80e+00 | **0** | <0.001 | L |
| ChungReynolds ° | 0 | **0** | 0 | **0** | 7.25e+05 | **0** | 3.14e+06 | **0** | <0.001 | L |
| Cigar ° | 6.35e-03 | **0** | 2.56e+01 | **0** | 8.29e+06 | **0** | 3.11e+07 | **0** | <0.001 | L |
| CosineMixture | **0** | 1.01e+00 | **0** | 3.51e+00 | **0** | 3.81e+00 | **0** | 1.48e+00 | <0.001 | W |
| Csendes ° | 2.81e-07 | **0** | 1.17e-06 | **0** | 8.32e-06 | **0** | 2.66e-05 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 6.93e-108 | 6.93e-108 | 1.000 | T |
| Deceptive | 2.88e-01 | 3.30e-01 | 3.54e-01 | 3.68e-01 | 3.56e-01 | 3.74e-01 | 2.43e-02 | 2.67e-02 | 0.066 | T |
| DeflectedCorrugatedSpring | 1.00e+01 | **1.41e+00** | 1.27e+01 | **2.51e+00** | 1.44e+01 | **3.10e+00** | 2.36e+00 | **2.02e+00** | <0.001 | L |
| DixonPrice | 1.02e+00 | **6.67e-01** | 8.41e+00 | **6.67e-01** | 8.66e+01 | **6.67e-01** | 3.26e+02 | **1.30e-06** | <0.001 | L |
| DropWave ° | -3.89e-02 | **-9.36e-01** | -2.28e-02 | **-7.86e-01** | -2.33e-02 | **-7.91e-01** | 5.51e-03 | **2.75e-02** | <0.001 | L |
| EggHolder ‡ | **-2.90e+04** | -2.19e+04 | **-2.26e+04** | -1.79e+04 | **-2.26e+04** | -1.74e+04 | **2.32e+03** | 3.42e+03 | <0.001 | W |
| Exponential ° | 0 | **0** | 1.40e-05 | **0** | 7.73e-03 | **0** | 2.05e-02 | **0** | <0.001 | L |
| Griewank ° | 0 | **0** | 2.36e-01 | **0** | 3.28e-01 | **2.64e-03** | 3.16e-01 | **6.59e-03** | <0.001 | L |
| Infinity ° | 2.81e-07 | **0** | 1.17e-06 | **0** | 8.32e-06 | **0** | 2.66e-05 | **0** | <0.001 | L |
| Katsuura ° | 2.24e+04 | **0** | 1.15e+17 | **0** | 2.29e+32 | **0** | 1.24e+33 | **0** | <0.001 | L |
| LennardJones ‡ | -4.70e+01 | **-4.82e+01** | -3.15e+01 | **-4.10e+01** | -3.16e+01 | **-4.13e+01** | 6.80e+00 | **4.12e+00** | <0.001 | L |
| Levy03 | 0 | 2.54e-01 | 4.31e-03 | 6.35e-01 | 1.15e+00 | 7.02e-01 | 1.73e+00 | 2.87e-01 | 1.000 | T |
| Mishra01 | **0** | 1.35e-01 | **0** | 1.87e+02 | **9.33e-01** | 3.90e+05 | **2.42e+00** | 2.06e+06 | <0.001 | W |
| Mishra02 | **1.17e-07** | 1.41e-01 | **1.17e-07** | 2.69e+02 | **5.32e-01** | 3.90e+06 | **1.79e+00** | 2.09e+07 | <0.001 | W |
| Mishra07 ‡ | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 3.13e+113 | 3.13e+113 | 1.000 | T |
| Mishra11 ° | **0** | 0 | **0** | 0 | **1.77e-08** | 2.98e-07 | **3.67e-08** | 1.05e-06 | 0.021 | W |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 0 | **0** | 2.48e+02 | **0** | 4.60e+02 | **1.61e+02** | 8.84e+02 | **8.83e+02** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 1.65e-11 | **3.37e-32** | 3.08e-09 | **5.36e-03** | 9.17e-07 | **2.04e-02** | 2.74e-06 | <0.001 | W |
| Qing | **1.74e-05** | 2.30e+03 | **8.19e-02** | 7.31e+03 | **6.78e+06** | 7.32e+03 | **3.01e+07** | 2.39e+03 | <0.001 | W |
| Quintic | **3.33e-04** | 1.62e+01 | **5.26e-01** | 4.06e+01 | **1.57e+02** | 4.09e+01 | **5.42e+02** | 9.32e+00 | <0.001 | W |
| Rana ‡ | **-2.26e+04** | -1.26e+04 | **-2.08e+04** | -6.36e+03 | **-2.10e+04** | -7.56e+03 | **1.15e+03** | 2.39e+03 | <0.001 | W |
| Salomon ° | 1.51e+01 | **2.00e-01** | 1.87e+01 | **2.00e-01** | 1.84e+01 | **2.07e-01** | 1.72e+00 | **2.54e-02** | <0.001 | L |
| YaoLiu04 ° | 3.64e+00 | **0** | 5.38e+00 | **0** | 5.41e+00 | **0** | 7.76e-01 | **0** | <0.001 | L |
| Zacharov ° | 6.75e+01 | **0** | 2.06e+02 | **0** | 2.11e+02 | **0** | 8.76e+01 | **0** | <0.001 | L |
| ZeroSum ° | **0** | 1.19e+00 | **0** | 1.46e+00 | **1.72e-01** | 1.49e+00 | **6.21e-01** | 2.14e-01 | <0.001 | W |

*Tabla A150. Funciones matemáticas sin desplazar, D = 50, perfil 5000 × 10.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 1.14e-03 | **6.32e-04** | 1.71e-03 | **1.39e-03** | 1.98e-03 | **1.37e-03** | 7.32e-04 | **4.61e-04** | 0.016 | L |
| Ackley01 ° | 1.36e+01 | **1.15e+01** | 1.51e+01 | **1.30e+01** | 1.50e+01 | **1.30e+01** | 7.39e-01 | **7.10e-01** | <0.001 | L |
| Alpine01 ° | **3.48e+01** | 4.08e+01 | **4.81e+01** | 5.32e+01 | **4.69e+01** | 5.30e+01 | **6.43e+00** | 6.59e+00 | 0.023 | W |
| Alpine02 ‡ | **-3.14e+25** | -4.79e+20 | **-5.38e+22** | -1.61e+17 | **-3.19e+24** | -3.97e+19 | **7.80e+24** | 1.17e+20 | <0.001 | W |
| Brown ° | 7.44e+01 | **3.56e+01** | 1.30e+02 | **5.29e+01** | 1.36e+02 | **5.40e+01** | 4.24e+01 | **1.27e+01** | <0.001 | L |
| ChungReynolds ° | 7.17e+07 | **5.68e+07** | 2.45e+08 | **1.12e+08** | 2.42e+08 | **1.11e+08** | 7.95e+07 | **3.80e+07** | <0.001 | L |
| Cigar ° | 9.71e+09 | **7.56e+09** | 1.48e+10 | **9.85e+09** | 1.45e+10 | **1.02e+10** | 2.20e+09 | **1.66e+09** | <0.001 | L |
| CosineMixture | **5.66e+00** | 2.15e+01 | **7.50e+00** | 2.56e+01 | **7.53e+00** | 2.69e+01 | **8.58e-01** | 4.37e+00 | <0.001 | W |
| Csendes ° | 2.86e-03 | **2.38e-03** | 2.32e-02 | **9.22e-03** | 2.35e-02 | **1.03e-02** | 1.05e-02 | **5.33e-03** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **5.82e-01** | 6.10e-01 | **6.38e-01** | 7.25e-01 | **6.45e-01** | 7.15e-01 | **3.69e-02** | 3.40e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 5.64e+00 | **3.92e+00** | 7.68e+00 | **5.43e+00** | 7.45e+00 | **5.28e+00** | 1.56e+00 | **1.38e+00** | <0.001 | L |
| DixonPrice | 6.85e+04 | **2.63e+04** | 1.31e+05 | **7.12e+04** | 1.32e+05 | **6.97e+04** | 4.94e+04 | **1.95e+04** | <0.001 | L |
| DropWave ° | -7.86e-02 | **-1.08e-01** | -5.39e-02 | **-7.95e-02** | -5.41e-02 | **-7.91e-02** | 8.73e-03 | **1.10e-02** | <0.001 | L |
| EggHolder ‡ | **-1.57e+04** | -1.91e+04 | **-1.14e+04** | -1.04e+04 | **-1.15e+04** | -1.08e+04 | **1.26e+03** | 1.72e+03 | 0.016 | W |
| Exponential ° | 3.90e-01 | **3.14e-01** | 5.57e-01 | **4.11e-01** | 5.47e-01 | **4.04e-01** | 5.97e-02 | **5.20e-02** | <0.001 | L |
| Griewank ° | 3.76e+00 | **2.88e+00** | 4.82e+00 | **3.65e+00** | 4.86e+00 | **3.60e+00** | 5.43e-01 | **4.42e-01** | <0.001 | L |
| Infinity ° | 2.86e-03 | **2.38e-03** | 2.32e-02 | **9.22e-03** | 2.35e-02 | **1.03e-02** | 1.05e-02 | **5.33e-03** | <0.001 | L |
| Levy03 | 2.95e+01 | 2.41e+01 | 5.05e+01 | 4.46e+01 | 5.17e+01 | 4.73e+01 | 1.14e+01 | 1.48e+01 | 0.430 | T |
| Mishra01 | **8.19e+03** | 8.78e+07 | **1.54e+06** | 1.54e+12 | **2.95e+07** | 3.22e+14 | **1.29e+08** | 1.69e+15 | <0.001 | W |
| Mishra02 | **3.02e+04** | 6.74e+08 | **3.17e+06** | 1.43e+12 | **1.86e+07** | 2.43e+13 | **4.57e+07** | 7.07e+13 | <0.001 | W |
| Mishra07 ‡ | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | inf | inf | 1.000 | T |
| Mishra11 ° | 0 | 0 | 5.93e-07 | 2.06e-07 | 3.75e-06 | 3.56e-06 | 1.08e-05 | 1.48e-05 | 0.929 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 4.34e-08 | 1.000 | T |
| NeedleEye ° | 7.96e+03 | 8.00e+03 | 8.07e+03 | 8.09e+03 | 8.06e+03 | 8.08e+03 | 3.85e+01 | 3.24e+01 | 0.193 | T |
| Parsopoulos ‡ | 7.07e-16 | 2.39e-11 | 3.21e-07 | 1.77e-05 | 4.12e-05 | 5.97e-05 | 9.38e-05 | 1.17e-04 | 0.486 | T |
| Qing | 2.34e+09 | **1.61e+09** | 6.09e+09 | **2.74e+09** | 6.69e+09 | **3.06e+09** | 2.43e+09 | **8.30e+08** | <0.001 | L |
| Quintic | 1.34e+03 | **3.59e+02** | 2.38e+03 | **1.29e+03** | 2.72e+03 | **1.33e+03** | 1.01e+03 | **4.58e+02** | <0.001 | L |
| Rana ‡ | **-1.27e+04** | -8.21e+03 | **-1.01e+04** | -6.79e+03 | **-1.01e+04** | -6.92e+03 | **1.14e+03** | 4.55e+02 | <0.001 | W |
| Salomon ° | 1.30e+01 | **1.00e+01** | 1.48e+01 | **1.14e+01** | 1.48e+01 | **1.13e+01** | 1.13e+00 | **9.29e-01** | <0.001 | L |
| YaoLiu04 ° | 3.46e+00 | 2.78e+00 | 4.20e+00 | 3.86e+00 | 4.25e+00 | 3.88e+00 | 4.02e-01 | 4.46e-01 | 0.050 | T |
| Zacharov ° | 3.58e+02 | **2.12e+02** | 5.28e+02 | **2.97e+02** | 5.32e+02 | **3.01e+02** | 1.03e+02 | **5.20e+01** | <0.001 | L |
| ZeroSum ° | 1.24e+00 | 1.14e+00 | 1.86e+00 | 2.04e+00 | 1.95e+00 | 2.04e+00 | 6.17e-01 | 6.18e-01 | 1.000 | T |

*Tabla A151. Funciones matemáticas sin desplazar, D = 80, perfil 10 × 5000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 3.85e-05 | **1.23e-05** | 1.91e-04 | **2.68e-05** | 2.17e-04 | **2.72e-05** | 1.22e-04 | **1.07e-05** | <0.001 | L |
| Ackley01 ° | 9.67e+00 | **4.97e+00** | 1.16e+01 | **5.63e+00** | 1.17e+01 | **5.72e+00** | 1.23e+00 | **4.36e-01** | <0.001 | L |
| Alpine01 ° | 1.44e+01 | 1.32e+01 | 1.79e+01 | 2.04e+01 | 1.85e+01 | 2.10e+01 | 2.61e+00 | 4.55e+00 | 0.124 | T |
| Alpine02 ‡ | **-4.32e+28** | -6.89e+27 | **-1.16e+27** | -2.37e+24 | **-5.11e+27** | -3.65e+26 | **1.00e+28** | 1.38e+27 | <0.001 | W |
| Brown ° | 1.15e+01 | **1.69e+00** | 2.90e+01 | **2.87e+00** | 3.15e+01 | **3.14e+00** | 1.34e+01 | **1.05e+00** | <0.001 | L |
| ChungReynolds ° | 4.38e+06 | **1.52e+05** | 1.47e+07 | **6.34e+05** | 1.55e+07 | **6.57e+05** | 8.57e+06 | **3.20e+05** | <0.001 | L |
| Cigar ° | 1.96e+09 | **4.78e+08** | 3.72e+09 | **7.74e+08** | 3.90e+09 | **7.62e+08** | 1.13e+09 | **1.80e+08** | <0.001 | L |
| CosineMixture | **1.42e+00** | 6.98e+00 | **3.01e+00** | 1.04e+01 | **2.89e+00** | 1.05e+01 | **6.61e-01** | 2.22e+00 | <0.001 | W |
| Csendes ° | 6.48e-04 | **8.32e-06** | 1.89e-03 | **3.37e-05** | 2.19e-03 | **3.96e-05** | 1.28e-03 | **2.59e-05** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **3.85e-01** | 4.82e-01 | **4.40e-01** | 5.36e-01 | **4.43e-01** | 6.04e-01 | **3.40e-02** | 1.11e-01 | <0.001 | W |
| DeflectedCorrugatedSpring | 5.64e+00 | **1.41e+00** | 7.68e+00 | **2.51e+00** | 7.58e+00 | **3.38e+00** | 1.27e+00 | **1.27e+00** | <0.001 | L |
| DixonPrice | 7.59e+03 | **8.45e+02** | 1.58e+04 | **1.31e+03** | 1.93e+04 | **1.45e+03** | 1.01e+04 | **5.26e+02** | <0.001 | L |
| DropWave ° | -1.27e-01 | **-2.30e-01** | -9.21e-02 | **-2.30e-01** | -9.27e-02 | **-2.07e-01** | 1.85e-02 | **2.76e-02** | <0.001 | L |
| EggHolder ‡ | **-2.62e+04** | -2.01e+04 | **-1.36e+04** | -1.03e+04 | **-1.50e+04** | -1.07e+04 | **4.39e+03** | 1.95e+03 | <0.001 | W |
| Exponential ° | 1.06e-01 | **1.93e-02** | 1.99e-01 | **3.90e-02** | 2.01e-01 | **3.87e-02** | 4.41e-02 | **9.01e-03** | <0.001 | L |
| Griewank ° | 1.62e+00 | **1.10e+00** | 1.94e+00 | **1.20e+00** | 1.98e+00 | **1.20e+00** | 2.31e-01 | **4.70e-02** | <0.001 | L |
| Infinity ° | 6.48e-04 | **8.32e-06** | 1.89e-03 | **3.37e-05** | 2.19e-03 | **3.96e-05** | 1.28e-03 | **2.59e-05** | <0.001 | L |
| Levy03 | 1.39e+01 | **2.75e+00** | 2.59e+01 | **6.70e+00** | 2.77e+01 | **7.11e+00** | 7.22e+00 | **2.65e+00** | <0.001 | L |
| Mishra01 | **4.27e-01** | 5.16e+02 | **8.45e-01** | 1.90e+04 | **8.91e-01** | 2.85e+06 | **3.51e-01** | 1.32e+07 | <0.001 | W |
| Mishra02 | **4.60e-01** | 1.03e+03 | **9.07e-01** | 2.21e+04 | **9.26e-01** | 3.22e+07 | **3.45e-01** | 1.71e+08 | <0.001 | W |
| Mishra07 ‡ | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | inf | inf | 1.000 | T |
| Mishra11 ° | 0 | 0 | 3.98e-07 | 9.84e-08 | 7.54e-07 | 4.72e-07 | 1.01e-06 | 9.77e-07 | 0.234 | T |
| MultiModal ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| NeedleEye ° | 7.77e+03 | 7.71e+03 | 7.96e+03 | 8.00e+03 | 7.96e+03 | 7.98e+03 | 8.22e+01 | 8.92e+01 | 1.000 | T |
| Parsopoulos ‡ | **1.15e-27** | 3.18e-11 | **3.47e-21** | 2.21e-07 | **1.20e-05** | 4.31e-05 | **3.61e-05** | 1.12e-04 | 0.020 | W |
| Qing | 3.92e+08 | **1.18e+07** | 8.90e+08 | **3.26e+07** | 1.01e+09 | **3.98e+07** | 4.22e+08 | **2.34e+07** | <0.001 | L |
| Quintic | 2.72e+02 | **1.59e+02** | 3.64e+02 | **2.33e+02** | 4.01e+02 | **2.36e+02** | 1.35e+02 | **2.97e+01** | <0.001 | L |
| Rana ‡ | **-2.11e+04** | -9.46e+03 | **-1.72e+04** | -6.96e+03 | **-1.74e+04** | -7.09e+03 | **1.84e+03** | 6.58e+02 | <0.001 | W |
| Salomon ° | 6.80e+00 | **3.20e+00** | 9.00e+00 | **3.70e+00** | 8.98e+00 | **3.77e+00** | 1.02e+00 | **3.68e-01** | <0.001 | L |
| YaoLiu04 ° | 2.87e+00 | **2.10e+00** | 3.67e+00 | **2.73e+00** | 3.76e+00 | **2.81e+00** | 4.85e-01 | **4.50e-01** | <0.001 | L |
| Zacharov ° | 2.96e+02 | **6.74e+01** | 4.30e+02 | **1.25e+02** | 4.54e+02 | **1.25e+02** | 8.84e+01 | **2.26e+01** | <0.001 | L |
| ZeroSum ° | 1.10e+00 | 1.13e+00 | 1.97e+00 | 2.08e+00 | 2.11e+00 | 1.92e+00 | 7.77e-01 | 4.72e-01 | 1.000 | T |

*Tabla A152. Funciones matemáticas sin desplazar, D = 80, perfil 25 × 2000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 1.63e-06 | **7.02e-07** | 2.41e-05 | **1.42e-06** | 3.37e-05 | **1.69e-06** | 3.18e-05 | **8.47e-07** | <0.001 | L |
| Ackley01 ° | 7.02e+00 | **1.50e+00** | 9.89e+00 | **2.50e+00** | 1.02e+01 | **2.40e+00** | 1.49e+00 | **4.56e-01** | <0.001 | L |
| Alpine01 ° | 5.45e+00 | **1.47e+00** | 1.09e+01 | **4.24e+00** | 1.07e+01 | **4.47e+00** | 2.02e+00 | **1.80e+00** | <0.001 | L |
| Alpine02 ‡ | **-6.02e+29** | -1.14e+28 | **-1.65e+28** | -5.35e+25 | **-4.92e+28** | -5.59e+26 | **1.11e+29** | 2.08e+27 | <0.001 | W |
| Brown ° | 3.25e+00 | **2.26e-02** | 9.34e+00 | **5.40e-02** | 9.84e+00 | **5.27e-02** | 3.76e+00 | **1.84e-02** | <0.001 | L |
| ChungReynolds ° | 9.13e+04 | **7.76e+01** | 1.07e+06 | **1.67e+02** | 1.58e+06 | **1.92e+02** | 1.72e+06 | **8.53e+01** | <0.001 | L |
| Cigar ° | 3.25e+08 | **6.51e+06** | 1.10e+09 | **1.06e+07** | 1.22e+09 | **1.18e+07** | 4.90e+08 | **4.04e+06** | <0.001 | L |
| CosineMixture | **9.96e-02** | 3.55e+00 | **1.21e+00** | 7.77e+00 | **1.31e+00** | 8.18e+00 | **7.80e-01** | 4.30e+00 | <0.001 | W |
| Csendes ° | 2.41e-05 | **0** | 1.49e-04 | **0** | 2.11e-04 | **1.79e-08** | 2.41e-04 | **2.35e-08** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **3.45e-01** | 4.15e-01 | **3.56e-01** | 4.80e-01 | **3.61e-01** | 5.42e-01 | **1.48e-02** | 1.17e-01 | <0.001 | W |
| DeflectedCorrugatedSpring | 5.64e+00 | **1.41e+00** | 7.68e+00 | **2.51e+00** | 8.13e+00 | **3.44e+00** | 1.70e+00 | **1.68e+00** | <0.001 | L |
| DixonPrice | 8.01e+02 | **1.25e+01** | 3.69e+03 | **2.85e+01** | 3.97e+03 | **3.07e+01** | 2.01e+03 | **1.20e+01** | <0.001 | L |
| DropWave ° | -1.27e-01 | **-4.78e-01** | -7.95e-02 | **-3.69e-01** | -8.11e-02 | **-3.72e-01** | 1.56e-02 | **3.60e-02** | <0.001 | L |
| EggHolder ‡ | **-3.73e+04** | -2.88e+04 | **-1.73e+04** | -1.18e+04 | **-2.09e+04** | -1.53e+04 | **9.05e+03** | 6.63e+03 | 0.005 | W |
| Exponential ° | 3.59e-02 | **4.40e-04** | 6.21e-02 | **6.45e-04** | 7.38e-02 | **6.79e-04** | 3.20e-02 | **1.39e-04** | <0.001 | L |
| Griewank ° | 1.10e+00 | **1.64e-01** | 1.32e+00 | **2.13e-01** | 1.33e+00 | **2.32e-01** | 1.58e-01 | **5.54e-02** | <0.001 | L |
| Infinity ° | 2.41e-05 | **0** | 1.49e-04 | **0** | 2.11e-04 | **1.79e-08** | 2.41e-04 | **2.35e-08** | <0.001 | L |
| Levy03 | 5.82e+00 | **7.76e-01** | 1.45e+01 | **1.38e+00** | 1.68e+01 | **1.56e+00** | 5.74e+00 | **6.40e-01** | <0.001 | L |
| Mishra01 | **2.14e-03** | 1.69e+01 | **1.18e-02** | 5.37e+02 | **1.17e-02** | 4.35e+03 | **6.86e-03** | 1.04e+04 | <0.001 | W |
| Mishra02 | **3.25e-03** | 3.70e+01 | **1.65e-02** | 9.80e+02 | **2.06e-02** | 4.42e+04 | **1.33e-02** | 2.00e+05 | <0.001 | W |
| Mishra07 ‡ | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | inf | inf | 1.000 | T |
| Mishra11 ° | 0 | 0 | 1.74e-08 | 1.24e-07 | 1.29e-07 | 1.09e-06 | 2.56e-07 | 2.73e-06 | 0.065 | T |
| MultiModal ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| NeedleEye ° | 7.71e+03 | 7.65e+03 | 7.93e+03 | 7.85e+03 | 7.91e+03 | 7.86e+03 | 1.01e+02 | 1.05e+02 | 0.316 | T |
| Parsopoulos ‡ | **3.75e-33** | 3.05e-11 | **1.59e-31** | 8.23e-08 | **2.10e-05** | 4.52e-05 | **5.89e-05** | 9.20e-05 | <0.001 | W |
| Qing | 5.20e+07 | **1.20e+04** | 1.19e+08 | **2.76e+04** | 1.53e+08 | **2.76e+04** | 8.30e+07 | **7.84e+03** | <0.001 | L |
| Quintic | **1.29e+02** | 1.47e+02 | **1.64e+02** | 1.92e+02 | **1.83e+02** | 1.96e+02 | **7.59e+01** | 2.57e+01 | 0.016 | W |
| Rana ‡ | **-3.68e+04** | -1.52e+04 | **-3.12e+04** | -7.07e+03 | **-3.07e+04** | -8.08e+03 | **3.73e+03** | 2.76e+03 | <0.001 | W |
| Salomon ° | 4.90e+00 | **1.00e+00** | 6.00e+00 | **1.20e+00** | 6.17e+00 | **1.16e+00** | 8.63e-01 | **8.50e-02** | <0.001 | L |
| YaoLiu04 ° | 2.97e+00 | **1.30e+00** | 3.83e+00 | **1.90e+00** | 3.78e+00 | **1.89e+00** | 3.91e-01 | **3.95e-01** | <0.001 | L |
| Zacharov ° | 2.89e+02 | **4.15e+01** | 4.57e+02 | **6.60e+01** | 4.77e+02 | **6.69e+01** | 1.09e+02 | **1.79e+01** | <0.001 | L |
| ZeroSum ° | 1.14e+00 | **1.12e+00** | 2.70e+00 | **1.84e+00** | 2.55e+00 | **1.85e+00** | 8.19e-01 | **4.34e-01** | 0.004 | L |

*Tabla A153. Funciones matemáticas sin desplazar, D = 80, perfil 50 × 1000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 4.87e-08 | **9.54e-08** | 2.68e-06 | **2.21e-07** | 7.97e-06 | **2.32e-07** | 1.35e-05 | **1.16e-07** | <0.001 | L |
| Ackley01 ° | 6.41e+00 | **7.30e-03** | 1.05e+01 | **1.31e-02** | 1.06e+01 | **1.33e-02** | 1.88e+00 | **2.23e-03** | <0.001 | L |
| Alpine01 ° | 2.02e+00 | **3.10e-02** | 4.53e+00 | **4.21e-02** | 4.58e+00 | **2.05e-01** | 1.80e+00 | **4.42e-01** | <0.001 | L |
| Alpine02 ‡ | **-4.14e+29** | -1.50e+29 | **-1.09e+28** | -4.16e+26 | **-3.40e+28** | -9.26e+27 | **7.63e+28** | 2.86e+28 | <0.001 | W |
| Brown ° | 5.94e-01 | **9.07e-06** | 2.48e+00 | **2.56e-05** | 4.36e+00 | **2.98e-05** | 4.93e+00 | **1.49e-05** | <0.001 | L |
| ChungReynolds ° | 4.84e+03 | **1.75e-05** | 1.17e+05 | **9.17e-05** | 3.01e+05 | **9.83e-05** | 4.62e+05 | **5.76e-05** | <0.001 | L |
| Cigar ° | 6.18e+07 | **3.67e+03** | 2.26e+08 | **7.10e+03** | 3.49e+08 | **7.93e+03** | 3.58e+08 | **3.63e+03** | <0.001 | L |
| CosineMixture | **0** | 2.83e+00 | **3.34e-01** | 5.36e+00 | **3.98e-01** | 5.31e+00 | **4.73e-01** | 1.25e+00 | <0.001 | W |
| Csendes ° | 1.70e-06 | **0** | 1.11e-05 | **0** | 1.55e-05 | **0** | 1.66e-05 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **3.36e-01** | 3.86e-01 | **3.48e-01** | 4.33e-01 | **3.48e-01** | 4.59e-01 | **3.88e-03** | 8.06e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 7.68e+00 | **2.51e+00** | 7.68e+00 | **3.92e+00** | 8.78e+00 | **4.27e+00** | 1.37e+00 | **1.91e+00** | <0.001 | L |
| DixonPrice | 1.54e+02 | **6.83e-01** | 4.79e+02 | **7.21e-01** | 6.64e+02 | **7.94e-01** | 6.24e+02 | **1.50e-01** | <0.001 | L |
| DropWave ° | -1.08e-01 | **-6.19e-01** | -7.44e-02 | **-4.78e-01** | -7.31e-02 | **-5.06e-01** | 1.84e-02 | **5.77e-02** | <0.001 | L |
| EggHolder ‡ | **-4.26e+04** | -2.86e+04 | **-3.41e+04** | -1.16e+04 | **-3.15e+04** | -1.71e+04 | **9.46e+03** | 7.84e+03 | <0.001 | W |
| Exponential ° | 3.06e-03 | **2.09e-07** | 2.21e-02 | **4.79e-07** | 2.65e-02 | **4.74e-07** | 1.76e-02 | **1.47e-07** | <0.001 | L |
| Griewank ° | 5.80e-01 | **1.01e-04** | 1.05e+00 | **1.52e-04** | 1.04e+00 | **1.70e-03** | 1.79e-01 | **5.86e-03** | <0.001 | L |
| Infinity ° | 1.70e-06 | **0** | 1.11e-05 | **0** | 1.55e-05 | **0** | 1.66e-05 | **0** | <0.001 | L |
| Levy03 | 7.17e-01 | **3.66e-01** | 8.70e+00 | **8.54e-01** | 8.58e+00 | **8.96e-01** | 4.07e+00 | **2.79e-01** | <0.001 | L |
| Mishra01 | **1.73e-06** | 5.01e+00 | **8.02e-06** | 3.33e+02 | **1.07e-05** | 6.13e+03 | **9.49e-06** | 2.36e+04 | <0.001 | W |
| Mishra02 | **6.70e-07** | 1.06e+01 | **1.17e-05** | 3.84e+02 | **1.93e-05** | 8.74e+05 | **1.97e-05** | 4.75e+06 | <0.001 | W |
| Mishra07 ‡ | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | inf | inf | 1.000 | T |
| Mishra11 ° | 0 | 0 | 8.99e-08 | 6.24e-08 | 6.36e-07 | 1.10e-07 | 1.74e-06 | 1.29e-07 | 0.224 | T |
| MultiModal ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| NeedleEye ° | 7.40e+03 | **7.41e+03** | 7.82e+03 | **7.61e+03** | 7.80e+03 | **7.65e+03** | 1.22e+02 | **1.59e+02** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 2.17e-12 | **2.62e-32** | 5.74e-08 | **5.88e-06** | 2.45e-05 | **1.95e-05** | 6.67e-05 | <0.001 | W |
| Qing | 9.83e+05 | **8.89e+03** | 7.01e+06 | **2.40e+04** | 1.41e+07 | **2.43e+04** | 2.13e+07 | **6.71e+03** | <0.001 | L |
| Quintic | **7.28e+01** | 9.32e+01 | **1.07e+02** | 1.50e+02 | **1.09e+02** | 1.45e+02 | **2.76e+01** | 2.55e+01 | <0.001 | W |
| Rana ‡ | **-3.69e+04** | -1.59e+04 | **-3.67e+04** | -7.21e+03 | **-3.67e+04** | -7.69e+03 | **1.13e+02** | 1.75e+03 | <0.001 | W |
| Salomon ° | 3.80e+00 | **4.00e-01** | 5.65e+00 | **6.00e-01** | 5.78e+00 | **5.57e-01** | 1.24e+00 | **6.79e-02** | <0.001 | L |
| YaoLiu04 ° | 3.01e+00 | **4.72e-01** | 3.83e+00 | **9.32e-01** | 3.80e+00 | **9.84e-01** | 3.40e-01 | **3.76e-01** | <0.001 | L |
| Zacharov ° | 3.02e+02 | **1.45e+01** | 4.21e+02 | **3.10e+01** | 4.29e+02 | **3.29e+01** | 6.95e+01 | **1.15e+01** | <0.001 | L |
| ZeroSum ° | 1.40e+00 | **1.18e+00** | 2.47e+00 | **1.97e+00** | 2.59e+00 | **1.91e+00** | 7.59e-01 | **4.62e-01** | <0.001 | L |

*Tabla A154. Funciones matemáticas sin desplazar, D = 80, perfil 100 × 500.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 5.52e-08 | 1.75e-08 | 8.87e-07 | 2.77e-08 | 3.81e-06 | 2.42e-08 | 0.374 | T |
| Ackley01 ° | 7.32e+00 | **1.12e-05** | 1.13e+01 | **2.01e-05** | 1.16e+01 | **2.03e-05** | 1.98e+00 | **4.05e-06** | <0.001 | L |
| Alpine01 ° | 4.27e-01 | **9.87e-03** | 2.41e+00 | **1.36e-02** | 2.99e+00 | **1.45e-02** | 2.05e+00 | **3.64e-03** | <0.001 | L |
| Alpine02 ‡ | **-3.21e+29** | -5.20e+29 | **-9.04e+27** | -1.51e+26 | **-3.42e+28** | -1.96e+28 | **6.39e+28** | 9.48e+28 | <0.001 | W |
| Brown ° | 2.22e-02 | **0** | 6.84e-01 | **0** | 1.65e+00 | **0** | 2.56e+00 | **0** | <0.001 | L |
| ChungReynolds ° | 5.55e+00 | **0** | 8.14e+02 | **0** | 1.36e+05 | **0** | 4.48e+05 | **0** | <0.001 | L |
| Cigar ° | 1.36e+06 | **6.78e-03** | 4.19e+07 | **1.60e-02** | 1.44e+08 | **1.69e-02** | 2.35e+08 | **6.52e-03** | <0.001 | L |
| CosineMixture | **0** | 3.28e+00 | **0** | 6.08e+00 | **1.30e-02** | 6.17e+00 | **4.64e-02** | 1.58e+00 | <0.001 | W |
| Csendes ° | 6.55e-07 | **0** | 1.57e-06 | **0** | 1.78e-06 | **0** | 9.73e-07 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **3.40e-01** | 3.56e-01 | **3.48e-01** | 4.22e-01 | **3.49e-01** | 4.27e-01 | **4.01e-03** | 4.15e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 7.68e+00 | **2.51e+00** | 1.00e+01 | **3.92e+00** | 9.93e+00 | **4.88e+00** | 1.73e+00 | **2.41e+00** | <0.001 | L |
| DixonPrice | 6.55e+01 | **6.67e-01** | 1.87e+02 | **6.67e-01** | 4.27e+02 | **6.67e-01** | 5.62e+02 | **1.47e-03** | <0.001 | L |
| DropWave ° | -7.95e-02 | **-6.19e-01** | -5.39e-02 | **-6.19e-01** | -5.79e-02 | **-5.91e-01** | 1.12e-02 | **5.77e-02** | <0.001 | L |
| EggHolder ‡ | **-4.28e+04** | -3.12e+04 | **-3.76e+04** | -2.73e+04 | **-3.65e+04** | -2.22e+04 | **5.42e+03** | 8.30e+03 | <0.001 | W |
| Exponential ° | 1.74e-04 | **0** | 3.24e-03 | **0** | 1.09e-02 | **0** | 1.71e-02 | **0** | <0.001 | L |
| Griewank ° | 1.33e-01 | **0** | 5.42e-01 | **0** | 5.92e-01 | **3.69e-03** | 3.02e-01 | **1.32e-02** | <0.001 | L |
| Infinity ° | 6.55e-07 | **0** | 1.57e-06 | **0** | 1.78e-06 | **0** | 9.73e-07 | **0** | <0.001 | L |
| Levy03 | 4.13e-02 | **2.39e-01** | 2.88e+00 | **7.86e-01** | 3.87e+00 | **7.53e-01** | 3.74e+00 | **2.20e-01** | <0.001 | L |
| Mishra01 | **0** | 5.12e+00 | **0** | 1.95e+02 | **0** | 4.38e+03 | **0** | 1.46e+04 | <0.001 | W |
| Mishra02 | **1.88e-07** | 6.44e+00 | **1.89e-07** | 4.34e+02 | **1.88e-07** | 5.64e+03 | **0** | 1.88e+04 | <0.001 | W |
| Mishra07 ‡ | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | inf | inf | 1.000 | T |
| Mishra11 ° | 0 | 0 | 6.87e-08 | 5.78e-08 | 3.19e-07 | 3.48e-07 | 5.10e-07 | 7.66e-07 | 1.000 | T |
| MultiModal ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| NeedleEye ° | 7.24e+03 | **6.32e+03** | 7.69e+03 | **7.31e+03** | 7.69e+03 | **7.26e+03** | 2.30e+02 | **4.45e+02** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 2.72e-11 | **1.87e-32** | 7.93e-09 | **1.69e-05** | 9.88e-06 | **6.84e-05** | 4.61e-05 | <0.001 | W |
| Qing | 1.08e+04 | **1.51e+04** | 1.01e+05 | **2.86e+04** | 3.24e+05 | **2.82e+04** | 4.75e+05 | **6.43e+03** | <0.001 | L |
| Quintic | **2.52e+01** | 4.69e+01 | **5.75e+01** | 9.38e+01 | **7.20e+01** | 9.13e+01 | **4.50e+01** | 2.58e+01 | 0.021 | W |
| Rana ‡ | **-3.68e+04** | -1.69e+04 | **-3.67e+04** | -7.46e+03 | **-3.66e+04** | -8.43e+03 | **3.30e+02** | 2.91e+03 | <0.001 | W |
| Salomon ° | 2.90e+00 | **3.00e-01** | 5.85e+00 | **4.00e-01** | 6.09e+00 | **4.17e-01** | 1.77e+00 | **5.31e-02** | <0.001 | L |
| YaoLiu04 ° | 2.86e+00 | **1.44e-01** | 3.85e+00 | **3.31e-01** | 3.89e+00 | **4.14e-01** | 4.33e-01 | **2.96e-01** | <0.001 | L |
| Zacharov ° | 2.63e+02 | **6.51e+00** | 4.47e+02 | **1.02e+01** | 4.64e+02 | **1.23e+01** | 1.27e+02 | **4.64e+00** | <0.001 | L |
| ZeroSum ° | 1.00e+00 | 1.14e+00 | 1.51e+00 | 1.59e+00 | 1.66e+00 | 1.64e+00 | 5.08e-01 | 3.35e-01 | 1.000 | T |

*Tabla A155. Funciones matemáticas sin desplazar, D = 80, perfil 200 × 250.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 2.43e-08 | 1.20e-08 | 1.70e-06 | 1.42e-08 | 5.77e-06 | 0 | 1.000 | T |
| Ackley01 ° | 7.18e+00 | **5.17e-07** | 1.15e+01 | **1.14e-06** | 1.18e+01 | **1.15e-06** | 1.86e+00 | **3.16e-07** | <0.001 | L |
| Alpine01 ° | 1.54e-01 | **4.81e-03** | 2.19e+00 | **1.04e-02** | 2.28e+00 | **9.83e-03** | 1.28e+00 | **2.34e-03** | <0.001 | L |
| Alpine02 ‡ | **-2.37e+29** | -2.11e+29 | **-6.23e+27** | -2.22e+26 | **-4.52e+28** | -9.40e+27 | **6.85e+28** | 3.83e+28 | <0.001 | W |
| Brown ° | 1.77e-02 | **0** | 3.54e-01 | **0** | 1.33e+00 | **0** | 1.86e+00 | **0** | <0.001 | L |
| ChungReynolds ° | 7.73e-01 | **0** | 7.64e+02 | **0** | 8.17e+04 | **0** | 2.47e+05 | **0** | <0.001 | L |
| Cigar ° | 2.92e+06 | **1.08e-05** | 1.23e+07 | **4.21e-05** | 7.46e+07 | **5.39e-05** | 1.39e+08 | **6.10e-05** | <0.001 | L |
| CosineMixture | **0** | 2.21e+00 | **0** | 5.78e+00 | **3.04e-02** | 5.60e+00 | **8.77e-02** | 1.60e+00 | <0.001 | W |
| Csendes ° | 3.27e-07 | **0** | 1.46e-06 | **0** | 1.61e-06 | **0** | 1.13e-06 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **3.44e-01** | 3.59e-01 | **3.52e-01** | 4.15e-01 | **3.50e-01** | 4.41e-01 | **4.18e-03** | 7.47e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 7.68e+00 | **2.51e+00** | 1.00e+01 | **5.64e+00** | 1.10e+01 | **5.56e+00** | 2.11e+00 | **2.76e+00** | <0.001 | L |
| DixonPrice | 3.44e+01 | **6.67e-01** | 1.07e+02 | **6.67e-01** | 2.11e+02 | **6.67e-01** | 1.95e+02 | **1.61e-04** | <0.001 | L |
| DropWave ° | -7.95e-02 | **-7.86e-01** | -4.81e-02 | **-6.19e-01** | -4.82e-02 | **-5.92e-01** | 1.14e-02 | **7.08e-02** | <0.001 | L |
| EggHolder ‡ | **-4.33e+04** | -3.17e+04 | **-3.80e+04** | -1.39e+04 | **-3.69e+04** | -1.90e+04 | **6.33e+03** | 8.37e+03 | <0.001 | W |
| Exponential ° | 2.59e-05 | **0** | 2.02e-03 | **0** | 4.85e-03 | **0** | 9.21e-03 | **0** | <0.001 | L |
| Griewank ° | 6.24e-02 | **0** | 2.50e-01 | **0** | 3.79e-01 | **3.11e-03** | 3.08e-01 | **7.96e-03** | <0.001 | L |
| Infinity ° | 3.27e-07 | **0** | 1.46e-06 | **0** | 1.61e-06 | **0** | 1.13e-06 | **0** | <0.001 | L |
| Levy03 | 7.34e-03 | **4.76e-01** | 2.74e+00 | **7.74e-01** | 3.83e+00 | **7.87e-01** | 3.51e+00 | **2.38e-01** | <0.001 | L |
| Mishra01 | **0** | 2.72e+00 | **0** | 7.44e+02 | **0** | 1.39e+06 | **0** | 6.12e+06 | <0.001 | W |
| Mishra02 | **1.89e-07** | 4.06e+00 | **1.89e-07** | 6.25e+02 | **1.89e-07** | 2.07e+05 | **0** | 9.58e+05 | <0.001 | W |
| Mishra07 ‡ | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | inf | inf | 1.000 | T |
| Mishra11 ° | 0 | 0 | 7.02e-08 | 5.09e-08 | 4.89e-07 | 1.81e-07 | 1.18e-06 | 3.00e-07 | 1.000 | T |
| MultiModal ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| NeedleEye ° | 6.69e+03 | **5.62e+03** | 7.63e+03 | **7.01e+03** | 7.59e+03 | **7.00e+03** | 2.52e+02 | **5.15e+02** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 9.04e-13 | **3.37e-32** | 9.84e-09 | **3.29e-06** | 2.24e-08 | **1.35e-05** | 3.05e-08 | <0.001 | W |
| Qing | 4.41e+03 | 8.29e+03 | 2.40e+04 | 2.68e+04 | 1.63e+05 | 2.66e+04 | 3.81e+05 | 7.48e+03 | 1.000 | T |
| Quintic | **2.00e+01** | 4.84e+01 | **4.70e+01** | 9.78e+01 | **5.68e+01** | 9.63e+01 | **3.09e+01** | 2.74e+01 | <0.001 | W |
| Rana ‡ | **-3.68e+04** | -1.72e+04 | **-3.67e+04** | -7.55e+03 | **-3.65e+04** | -8.33e+03 | **4.35e+02** | 2.87e+03 | <0.001 | W |
| Salomon ° | 3.10e+00 | **3.00e-01** | 6.90e+00 | **4.00e-01** | 6.39e+00 | **4.03e-01** | 1.95e+00 | **6.15e-02** | <0.001 | L |
| YaoLiu04 ° | 2.98e+00 | **5.88e-02** | 3.94e+00 | **2.27e-01** | 4.01e+00 | **2.43e-01** | 5.18e-01 | **1.18e-01** | <0.001 | L |
| Zacharov ° | 3.37e+02 | **3.51e+00** | 5.09e+02 | **8.91e+00** | 5.18e+02 | **9.24e+00** | 1.08e+02 | **4.07e+00** | <0.001 | L |
| ZeroSum ° | **1.02e+00** | 1.21e+00 | **1.11e+00** | 1.58e+00 | **1.20e+00** | 1.64e+00 | **2.52e-01** | 3.21e-01 | <0.001 | W |

*Tabla A156. Funciones matemáticas sin desplazar, D = 80, perfil 250 × 200.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 0 | 0 | 1.07e-06 | 0 | 3.53e-06 | 0 | 1.000 | T |
| Ackley01 ° | 9.72e+00 | **0** | 1.43e+01 | **0** | 1.40e+01 | **0** | 1.57e+00 | **0** | <0.001 | L |
| Alpine01 ° | 3.86e-02 | **1.42e-04** | 1.35e+00 | **4.44e-03** | 1.64e+00 | **4.18e-03** | 1.61e+00 | **1.73e-03** | <0.001 | L |
| Alpine02 ‡ | **-1.98e+29** | -6.17e+28 | **-4.98e+27** | -1.12e+26 | **-2.06e+28** | -2.76e+27 | **4.00e+28** | 1.13e+28 | <0.001 | W |
| Brown ° | 1.98e-04 | **0** | 1.47e-02 | **0** | 3.32e-01 | **0** | 1.06e+00 | **0** | <0.001 | L |
| ChungReynolds ° | 1.16e-03 | **0** | 3.87e-01 | **0** | 4.51e+02 | **0** | 2.28e+03 | **0** | <0.001 | L |
| Cigar ° | 5.08e+03 | **0** | 6.31e+05 | **0** | 2.49e+07 | **0** | 6.12e+07 | **0** | <0.001 | L |
| CosineMixture | **0** | 3.31e+00 | **0** | 5.89e+00 | **0** | 5.87e+00 | **0** | 1.23e+00 | <0.001 | W |
| Csendes ° | 2.44e-07 | **0** | 1.45e-06 | **0** | 1.34e-06 | **0** | 7.36e-07 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **3.40e-01** | 3.61e-01 | **3.52e-01** | 4.08e-01 | **3.52e-01** | 4.21e-01 | **5.98e-03** | 6.83e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 7.68e+00 | **2.51e+00** | 1.27e+01 | **4.78e+00** | 1.17e+01 | **5.52e+00** | 2.29e+00 | **2.52e+00** | <0.001 | L |
| DixonPrice | 2.15e+01 | **6.67e-01** | 6.26e+01 | **6.67e-01** | 9.03e+01 | **6.67e-01** | 7.44e+01 | **8.92e-06** | <0.001 | L |
| DropWave ° | -6.09e-02 | **-7.86e-01** | -3.52e-02 | **-6.19e-01** | -3.62e-02 | **-6.42e-01** | 7.77e-03 | **5.75e-02** | <0.001 | L |
| EggHolder ‡ | **-4.51e+04** | -3.24e+04 | **-3.81e+04** | -2.64e+04 | **-3.85e+04** | -2.39e+04 | **2.95e+03** | 7.04e+03 | <0.001 | W |
| Exponential ° | 1.27e-06 | **0** | 9.88e-05 | **0** | 7.64e-03 | **0** | 1.96e-02 | **0** | <0.001 | L |
| Griewank ° | 3.40e-03 | **0** | 3.59e-01 | **0** | 4.22e-01 | **1.88e-03** | 2.83e-01 | **4.97e-03** | <0.001 | L |
| Infinity ° | 2.44e-07 | **0** | 1.45e-06 | **0** | 1.34e-06 | **0** | 7.36e-07 | **0** | <0.001 | L |
| Levy03 | 5.40e-04 | 4.44e-01 | 9.10e-01 | 9.61e-01 | 1.58e+00 | 1.03e+00 | 2.20e+00 | 3.61e-01 | 1.000 | T |
| Mishra01 | **0** | 4.90e+00 | **0** | 6.12e+02 | **2.33e-01** | 5.10e+04 | **1.28e+00** | 2.50e+05 | <0.001 | W |
| Mishra02 | **1.89e-07** | 1.16e+01 | **1.89e-07** | 1.78e+03 | **1.89e-07** | 6.22e+04 | **0** | 2.07e+05 | <0.001 | W |
| Mishra07 ‡ | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | inf | inf | 1.000 | T |
| Mishra11 ° | 0 | 0 | 2.95e-08 | 4.37e-08 | 1.29e-07 | 2.48e-07 | 2.01e-07 | 7.50e-07 | 1.000 | T |
| MultiModal ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| NeedleEye ° | 5.89e+03 | **0** | 6.90e+03 | **0** | 6.92e+03 | **5.97e+02** | 5.60e+02 | **1.55e+03** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 1.60e-12 | **1.87e-32** | 6.18e-09 | **2.45e-06** | 1.46e-06 | **8.97e-06** | 5.45e-06 | <0.001 | W |
| Qing | **6.55e+01** | 1.29e+04 | **3.57e+03** | 2.88e+04 | **1.78e+04** | 2.98e+04 | **4.79e+04** | 7.66e+03 | <0.001 | W |
| Quintic | **6.39e+00** | 3.86e+01 | **2.65e+01** | 7.71e+01 | **4.03e+01** | 8.05e+01 | **4.61e+01** | 2.33e+01 | <0.001 | W |
| Rana ‡ | **-3.67e+04** | -1.72e+04 | **-3.64e+04** | -7.87e+03 | **-3.62e+04** | -8.93e+03 | **5.16e+02** | 3.33e+03 | <0.001 | W |
| Salomon ° | 5.70e+00 | **3.00e-01** | 8.90e+00 | **4.00e-01** | 8.56e+00 | **3.53e-01** | 1.60e+00 | **5.07e-02** | <0.001 | L |
| YaoLiu04 ° | 3.13e+00 | **6.17e-03** | 4.28e+00 | **5.91e-02** | 4.23e+00 | **7.44e-02** | 4.51e-01 | **5.52e-02** | <0.001 | L |
| Zacharov ° | 3.34e+02 | **4.30e-01** | 5.47e+02 | **1.54e+00** | 5.88e+02 | **2.00e+00** | 1.46e+02 | **1.35e+00** | <0.001 | L |
| ZeroSum ° | **0** | 1.04e+00 | **0** | 1.54e+00 | **4.00e-01** | 1.60e+00 | **4.98e-01** | 3.63e-01 | <0.001 | W |

*Tabla A157. Funciones matemáticas sin desplazar, D = 80, perfil 500 × 100.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **0** | 0 | **0** | 0 | **1.66e-06** | 0 | **6.36e-06** | 0 | 0.003 | W |
| Ackley01 ° | 1.39e+01 | **0** | 1.55e+01 | **0** | 1.56e+01 | **0** | 8.06e-01 | **0** | <0.001 | L |
| Alpine01 ° | 6.67e-03 | **0** | 1.81e-01 | **1.31e-04** | 9.27e-01 | **9.59e-04** | 1.40e+00 | **1.31e-03** | <0.001 | L |
| Alpine02 ‡ | **-3.18e+28** | -6.77e+27 | **-1.58e+27** | -4.78e+25 | **-6.86e+27** | -6.42e+26 | **1.04e+28** | 1.39e+27 | <0.001 | W |
| Brown ° | 2.13e-05 | **0** | 1.85e-03 | **0** | 5.07e-01 | **0** | 1.73e+00 | **0** | <0.001 | L |
| ChungReynolds ° | 3.44e-06 | **0** | 9.03e-02 | **0** | 3.53e+04 | **0** | 1.21e+05 | **0** | <0.001 | L |
| Cigar ° | 1.27e+03 | **0** | 5.92e+04 | **0** | 4.79e+07 | **0** | 1.89e+08 | **0** | <0.001 | L |
| CosineMixture | **0** | 2.90e+00 | **0** | 6.24e+00 | **0** | 6.20e+00 | **0** | 1.41e+00 | <0.001 | W |
| Csendes ° | 4.70e-07 | **0** | 1.43e-06 | **0** | 1.47e-06 | **0** | 7.22e-07 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **3.36e-01** | 3.52e-01 | **3.52e-01** | 3.99e-01 | **3.52e-01** | 4.02e-01 | **7.77e-03** | 3.74e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 1.00e+01 | **3.92e+00** | 1.57e+01 | **7.68e+00** | 1.50e+01 | **7.51e+00** | 3.23e+00 | **2.47e+00** | <0.001 | L |
| DixonPrice | 1.46e+01 | **6.67e-01** | 3.67e+01 | **6.67e-01** | 4.69e+01 | **6.67e-01** | 2.76e+01 | **1.61e-05** | <0.001 | L |
| DropWave ° | -3.52e-02 | **-7.86e-01** | -2.68e-02 | **-6.19e-01** | -2.69e-02 | **-6.69e-01** | 4.95e-03 | **7.75e-02** | <0.001 | L |
| EggHolder ‡ | **-4.41e+04** | -3.20e+04 | **-3.79e+04** | -2.80e+04 | **-3.77e+04** | -2.56e+04 | **2.74e+03** | 6.74e+03 | <0.001 | W |
| Exponential ° | 1.95e-08 | **0** | 9.87e-06 | **0** | 6.16e-03 | **0** | 1.99e-02 | **0** | <0.001 | L |
| Griewank ° | 4.02e-05 | **0** | 1.81e-01 | **0** | 2.24e-01 | **1.34e-03** | 2.38e-01 | **4.13e-03** | <0.001 | L |
| Infinity ° | 4.70e-07 | **0** | 1.43e-06 | **0** | 1.47e-06 | **0** | 7.22e-07 | **0** | <0.001 | L |
| Levy03 | **1.17e-05** | 5.48e-01 | **9.95e-03** | 1.02e+00 | **1.14e+00** | 1.11e+00 | **1.95e+00** | 4.26e-01 | 0.036 | W |
| Mishra01 | **0** | 1.33e+00 | **0** | 1.40e+04 | **4.67e-01** | 8.03e+06 | **1.78e+00** | 4.06e+07 | <0.001 | W |
| Mishra02 | **1.89e-07** | 8.15e+02 | **1.89e-07** | 1.99e+04 | **2.98e-01** | 2.89e+07 | **1.31e+00** | 1.51e+08 | <0.001 | W |
| Mishra07 ‡ | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | inf | inf | 1.000 | T |
| Mishra11 ° | 0 | 0 | 3.47e-08 | 1.55e-07 | 2.15e-07 | 1.48e-06 | 3.29e-07 | 5.04e-06 | 0.743 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 3.59e+03 | **0** | 5.35e+03 | **0** | 5.50e+03 | **5.21e+02** | 1.16e+03 | **1.98e+03** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 7.78e-13 | **1.87e-32** | 4.41e-09 | **4.12e-32** | 7.41e-06 | **9.04e-32** | 2.88e-05 | <0.001 | W |
| Qing | **8.47e+00** | 1.72e+04 | **6.48e+02** | 2.89e+04 | **1.43e+04** | 2.94e+04 | **3.50e+04** | 7.29e+03 | <0.001 | W |
| Quintic | **6.33e-02** | 4.38e+01 | **1.04e+01** | 7.56e+01 | **1.73e+01** | 8.15e+01 | **2.19e+01** | 2.19e+01 | <0.001 | W |
| Rana ‡ | **-3.68e+04** | -1.82e+04 | **-3.58e+04** | -7.81e+03 | **-3.58e+04** | -9.08e+03 | **7.71e+02** | 3.26e+03 | <0.001 | W |
| Salomon ° | 8.60e+00 | **2.00e-01** | 1.18e+01 | **3.00e-01** | 1.19e+01 | **3.17e-01** | 2.19e+00 | **4.61e-02** | <0.001 | L |
| YaoLiu04 ° | 3.75e+00 | **4.00e-04** | 4.78e+00 | **5.94e-03** | 4.75e+00 | **1.30e-02** | 5.19e-01 | **1.79e-02** | <0.001 | L |
| Zacharov ° | 5.05e+02 | **2.66e-02** | 7.91e+02 | **1.23e-01** | 8.31e+02 | **1.54e-01** | 2.22e+02 | **1.19e-01** | <0.001 | L |
| ZeroSum ° | **0** | 1.04e+00 | **0** | 1.49e+00 | **1.00e-01** | 1.50e+00 | **3.05e-01** | 3.05e-01 | <0.001 | W |

*Tabla A158. Funciones matemáticas sin desplazar, D = 80, perfil 1000 × 50.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 0 | 0 | 2.31e-07 | 0 | 1.20e-06 | 0 | 1.000 | T |
| Ackley01 ° | 1.38e+01 | **0** | 1.68e+01 | **0** | 1.67e+01 | **0** | 1.11e+00 | **0** | <0.001 | L |
| Alpine01 ° | 2.20e-03 | **0** | 7.23e-02 | **9.95e-05** | 7.43e-01 | **6.28e-04** | 1.76e+00 | **1.06e-03** | <0.001 | L |
| Alpine02 ‡ | **-1.96e+28** | -6.44e+27 | **-8.28e+26** | -9.60e+24 | **-3.31e+27** | -5.48e+26 | **5.30e+27** | 1.46e+27 | <0.001 | W |
| Brown ° | 1.52e-05 | **0** | 1.22e-03 | **0** | 3.47e-01 | **0** | 1.34e+00 | **0** | <0.001 | L |
| ChungReynolds ° | 8.75e-08 | **0** | 2.30e-02 | **0** | 5.38e+02 | **0** | 1.72e+03 | **0** | <0.001 | L |
| Cigar ° | 1.28e+02 | **0** | 2.22e+04 | **0** | 1.46e+06 | **0** | 3.79e+06 | **0** | <0.001 | L |
| CosineMixture | **0** | 4.50e+00 | **0** | 7.58e+00 | **0** | 7.39e+00 | **0** | 1.69e+00 | <0.001 | W |
| Csendes ° | 2.47e-07 | **0** | 1.72e-06 | **0** | 9.41e-06 | **0** | 3.21e-05 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **2.90e-01** | 3.55e-01 | **3.52e-01** | 3.91e-01 | **3.54e-01** | 3.94e-01 | **2.01e-02** | 3.06e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 1.27e+01 | **3.92e+00** | 1.90e+01 | **5.64e+00** | 1.83e+01 | **6.42e+00** | 3.65e+00 | **2.41e+00** | <0.001 | L |
| DixonPrice | 1.72e+01 | **6.67e-01** | 3.81e+01 | **6.67e-01** | 1.15e+02 | **6.67e-01** | 1.67e+02 | **3.46e-06** | <0.001 | L |
| DropWave ° | -2.47e-02 | **-7.86e-01** | -1.96e-02 | **-7.86e-01** | -1.90e-02 | **-7.14e-01** | 3.54e-03 | **8.38e-02** | <0.001 | L |
| EggHolder ‡ | **-4.39e+04** | -3.29e+04 | **-3.60e+04** | -2.54e+04 | **-3.67e+04** | -2.33e+04 | **3.32e+03** | 7.39e+03 | <0.001 | W |
| Exponential ° | 1.19e-07 | **0** | 4.92e-06 | **0** | 9.17e-04 | **0** | 4.51e-03 | **0** | <0.001 | L |
| Griewank ° | 2.72e-02 | **0** | 2.31e-01 | **0** | 3.20e-01 | **1.90e-03** | 2.72e-01 | **5.01e-03** | <0.001 | L |
| Infinity ° | 2.47e-07 | **0** | 1.72e-06 | **0** | 9.41e-06 | **0** | 3.21e-05 | **0** | <0.001 | L |
| Levy03 | **2.92e-06** | 4.46e-01 | **2.95e-03** | 1.39e+00 | **8.06e-01** | 1.43e+00 | **1.63e+00** | 5.31e-01 | <0.001 | W |
| Mishra01 | **0** | 6.87e+02 | **0** | 2.08e+06 | **4.67e-01** | 8.47e+09 | **1.78e+00** | 3.71e+10 | <0.001 | W |
| Mishra02 | **1.89e-07** | 2.07e+02 | **1.89e-07** | 7.95e+05 | **7.00e-01** | 2.75e+08 | **2.14e+00** | 1.05e+09 | <0.001 | W |
| Mishra07 ‡ | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | inf | inf | 1.000 | T |
| Mishra11 ° | 0 | 0 | 2.66e-08 | 5.90e-08 | 7.34e-08 | 3.77e-07 | 1.12e-07 | 8.01e-07 | 0.130 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 1.48e+03 | **0** | 2.79e+03 | **0** | 3.55e+03 | **0** | 1.92e+03 | **0** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 3.15e-12 | **1.87e-32** | 3.53e-09 | **3.52e-32** | 9.42e-06 | **9.15e-32** | 2.91e-05 | <0.001 | W |
| Qing | **8.75e+00** | 1.76e+04 | **1.77e+03** | 4.13e+04 | **4.14e+07** | 4.04e+04 | **2.03e+08** | 8.51e+03 | <0.001 | W |
| Quintic | **1.03e-01** | 5.12e+01 | **9.68e+00** | 8.59e+01 | **2.07e+01** | 8.48e+01 | **4.81e+01** | 1.71e+01 | <0.001 | W |
| Rana ‡ | **-3.66e+04** | -1.94e+04 | **-3.45e+04** | -8.11e+03 | **-3.43e+04** | -1.03e+04 | **1.30e+03** | 4.45e+03 | <0.001 | W |
| Salomon ° | 1.22e+01 | **2.00e-01** | 1.72e+01 | **3.00e-01** | 1.74e+01 | **3.00e-01** | 2.42e+00 | **5.25e-02** | <0.001 | L |
| YaoLiu04 ° | 4.18e+00 | **4.63e-07** | 5.32e+00 | **1.26e-04** | 5.39e+00 | **1.36e-03** | 6.45e-01 | **4.18e-03** | <0.001 | L |
| Zacharov ° | 4.82e+02 | **4.26e-04** | 8.51e+02 | **4.18e-03** | 8.91e+02 | **6.94e-03** | 1.90e+02 | **1.13e-02** | <0.001 | L |
| ZeroSum ° | **0** | 1.12e+00 | **0** | 1.59e+00 | **3.33e-02** | 1.67e+00 | **1.83e-01** | 3.33e-01 | <0.001 | W |

*Tabla A159. Funciones matemáticas sin desplazar, D = 80, perfil 2000 × 25.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | **0** | 1.73e-06 | **0** | 6.48e-05 | **0** | 1.80e-04 | **0** | <0.001 | L |
| Ackley01 ° | 1.60e+01 | **0** | 1.80e+01 | **0** | 1.79e+01 | **0** | 8.53e-01 | **0** | <0.001 | L |
| Alpine01 ° | 1.13e-02 | **0** | 2.03e+00 | **2.81e-05** | 3.20e+00 | **3.07e-04** | 3.13e+00 | **4.94e-04** | <0.001 | L |
| Alpine02 ‡ | **-1.67e+28** | -4.43e+26 | **-1.10e+26** | -1.55e+24 | **-1.39e+27** | -3.75e+25 | **3.77e+27** | 9.21e+25 | <0.001 | W |
| Brown ° | 5.15e-02 | **0** | 4.59e+00 | **0** | 1.06e+01 | **0** | 1.37e+01 | **0** | <0.001 | L |
| ChungReynolds ° | 4.69e-02 | **0** | 2.55e+05 | **0** | 4.84e+06 | **0** | 1.04e+07 | **0** | <0.001 | L |
| Cigar ° | 5.54e+05 | **0** | 3.75e+08 | **0** | 8.92e+08 | **0** | 1.37e+09 | **0** | <0.001 | L |
| CosineMixture | **0** | 6.52e+00 | **0** | 1.05e+01 | **0** | 1.07e+01 | **0** | 2.08e+00 | <0.001 | W |
| Csendes ° | 1.04e-06 | **0** | 4.06e-04 | **0** | 1.15e-02 | **0** | 4.37e-02 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **2.99e-01** | 3.43e-01 | **3.62e-01** | 3.96e-01 | **3.61e-01** | 3.97e-01 | **3.39e-02** | 2.93e-02 | 0.001 | W |
| DeflectedCorrugatedSpring | 1.57e+01 | **2.51e+00** | 2.26e+01 | **1.27e+01** | 2.24e+01 | **1.02e+01** | 3.34e+00 | **3.96e+00** | <0.001 | L |
| DixonPrice | 5.55e+01 | **6.67e-01** | 1.51e+03 | **6.67e-01** | 2.51e+04 | **6.67e-01** | 5.75e+04 | **4.67e-07** | <0.001 | L |
| DropWave ° | -1.96e-02 | **-7.86e-01** | -1.36e-02 | **-7.86e-01** | -1.41e-02 | **-7.69e-01** | 3.16e-03 | **5.07e-02** | <0.001 | L |
| EggHolder ‡ | **-3.93e+04** | -2.99e+04 | **-3.48e+04** | -2.53e+04 | **-3.47e+04** | -2.52e+04 | **3.49e+03** | 3.49e+03 | <0.001 | W |
| Exponential ° | 1.78e-06 | **0** | 2.67e-02 | **0** | 5.61e-02 | **0** | 6.96e-02 | **0** | <0.001 | L |
| Griewank ° | 3.94e-02 | **0** | 9.94e-01 | **0** | 1.18e+00 | **2.69e-03** | 7.98e-01 | **5.59e-03** | <0.001 | L |
| Infinity ° | 1.04e-06 | **0** | 4.06e-04 | **0** | 1.15e-02 | **0** | 4.37e-02 | **0** | <0.001 | L |
| Levy03 | 1.05e-03 | 1.63e+00 | 5.13e+00 | 2.45e+00 | 6.50e+00 | 2.62e+00 | 5.88e+00 | 6.57e-01 | 0.100 | T |
| Mishra01 | **0** | 3.71e+05 | **7.00e+00** | 2.72e+10 | **3.73e+01** | 3.08e+19 | **1.14e+02** | 1.69e+20 | <0.001 | W |
| Mishra02 | **1.89e-07** | 3.77e+04 | **1.89e-07** | 2.07e+10 | **6.70e+00** | 3.83e+13 | **1.57e+01** | 1.39e+14 | <0.001 | W |
| Mishra07 ‡ | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | inf | inf | 1.000 | T |
| Mishra11 ° | **0** | 0 | **0** | 5.73e-08 | **7.64e-08** | 2.71e-02 | **2.83e-07** | 1.39e-01 | <0.001 | W |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 6.89e+02 | **0** | 1.44e+03 | **0** | 1.61e+03 | **0** | 6.71e+02 | **0** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 2.74e-11 | **4.87e-32** | 2.81e-09 | **5.38e-03** | 5.60e-06 | **2.04e-02** | 2.15e-05 | <0.001 | W |
| Qing | 2.21e+05 | **3.65e+04** | 5.55e+07 | **4.96e+04** | 2.10e+09 | **4.92e+04** | 4.32e+09 | **7.48e+03** | <0.001 | L |
| Quintic | 1.30e+01 | **7.41e+01** | 2.89e+02 | **1.11e+02** | 2.18e+03 | **1.14e+02** | 4.33e+03 | **2.37e+01** | 0.012 | L |
| Rana ‡ | **-3.38e+04** | -1.96e+04 | **-3.04e+04** | -7.86e+03 | **-3.06e+04** | -1.02e+04 | **1.93e+03** | 4.36e+03 | <0.001 | W |
| Salomon ° | 1.98e+01 | **2.00e-01** | 2.45e+01 | **3.00e-01** | 2.48e+01 | **2.57e-01** | 2.56e+00 | **5.04e-02** | <0.001 | L |
| YaoLiu04 ° | 5.07e+00 | **0** | 6.38e+00 | **5.83e-07** | 6.46e+00 | **6.60e-06** | 6.67e-01 | **1.88e-05** | <0.001 | L |
| Zacharov ° | 4.18e+02 | **7.23e-07** | 8.31e+02 | **4.59e-05** | 7.93e+02 | **8.22e-05** | 1.88e+02 | **8.97e-05** | <0.001 | L |
| ZeroSum ° | **0** | 1.15e+00 | **0** | 1.47e+00 | **6.67e-02** | 1.47e+00 | **2.54e-01** | 2.36e-01 | <0.001 | W |

*Tabla A160. Funciones matemáticas sin desplazar, D = 80, perfil 5000 × 10.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **3.77e-03** | 4.97e-03 | **6.17e-03** | 9.22e-03 | **6.45e-03** | 8.88e-03 | **1.84e-03** | 2.34e-03 | 0.001 | W |
| Ackley01 ° | 1.60e+01 | **1.43e+01** | 1.71e+01 | **1.52e+01** | 1.72e+01 | **1.52e+01** | 6.85e-01 | **4.33e-01** | <0.001 | L |
| Alpine01 ° | **7.15e+01** | 8.58e+01 | **8.80e+01** | 1.01e+02 | **8.78e+01** | 1.01e+02 | **7.23e+00** | 1.02e+01 | <0.001 | W |
| Alpine02 ‡ | **-5.31e+32** | -3.44e+27 | **-1.30e+30** | -1.04e+22 | **-4.25e+31** | -1.19e+26 | **1.06e+32** | 6.27e+26 | <0.001 | W |
| Brown ° | 3.29e+02 | **1.38e+02** | 7.73e+02 | **2.19e+02** | 7.59e+02 | **2.37e+02** | 2.91e+02 | **8.73e+01** | <0.001 | L |
| ChungReynolds ° | 9.11e+08 | **5.27e+08** | 1.30e+09 | **8.30e+08** | 1.36e+09 | **8.18e+08** | 3.68e+08 | **1.80e+08** | <0.001 | L |
| Cigar ° | 2.89e+10 | **2.12e+10** | 3.62e+10 | **2.71e+10** | 3.69e+10 | **2.75e+10** | 4.34e+09 | **3.18e+09** | <0.001 | L |
| CosineMixture | **1.20e+01** | 4.33e+01 | **1.40e+01** | 5.39e+01 | **1.40e+01** | 5.23e+01 | **1.08e+00** | 3.78e+00 | <0.001 | W |
| Csendes ° | 5.46e-02 | **1.85e-02** | 1.02e-01 | **6.44e-02** | 1.12e-01 | **6.46e-02** | 4.01e-02 | **2.27e-02** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 6.93e-108 | 6.93e-108 | 1.000 | T |
| Deceptive | **6.36e-01** | 7.28e-01 | **7.00e-01** | 7.45e-01 | **7.01e-01** | 7.45e-01 | **3.52e-02** | 7.24e-03 | <0.001 | W |
| DeflectedCorrugatedSpring | 1.00e+01 | **1.00e+01** | 1.27e+01 | **1.14e+01** | 1.42e+01 | **1.21e+01** | 2.22e+00 | **1.95e+00** | 0.042 | L |
| DixonPrice | 3.19e+05 | **2.59e+05** | 8.60e+05 | **4.73e+05** | 8.23e+05 | **4.79e+05** | 2.47e+05 | **1.18e+05** | <0.001 | L |
| DropWave ° | -3.20e-02 | **-3.89e-02** | -2.46e-02 | **-3.20e-02** | -2.42e-02 | **-3.18e-02** | 2.68e-03 | **3.57e-03** | <0.001 | L |
| EggHolder ‡ | -1.56e+04 | -1.44e+04 | -1.33e+04 | -1.25e+04 | -1.34e+04 | -1.26e+04 | 1.16e+03 | 9.68e+02 | 0.193 | T |
| Exponential ° | 7.46e-01 | **6.83e-01** | 8.52e-01 | **7.63e-01** | 8.49e-01 | **7.56e-01** | 3.93e-02 | **3.90e-02** | <0.001 | L |
| Griewank ° | 7.70e+00 | **6.74e+00** | 1.00e+01 | **8.20e+00** | 1.02e+01 | **8.11e+00** | 1.34e+00 | **7.96e-01** | <0.001 | L |
| Infinity ° | 5.46e-02 | **1.85e-02** | 1.02e-01 | **6.44e-02** | 1.12e-01 | **6.46e-02** | 4.01e-02 | **2.27e-02** | <0.001 | L |
| Levy03 | 9.84e+01 | 7.34e+01 | 1.15e+02 | 1.21e+02 | 1.21e+02 | 1.21e+02 | 1.56e+01 | 2.46e+01 | 1.000 | T |
| Mishra01 | **1.31e+15** | 1.01e+29 | **4.16e+19** | 1.72e+33 | **1.63e+25** | 7.66e+36 | **7.53e+25** | 2.91e+37 | <0.001 | W |
| Mishra02 | **4.10e+15** | 7.83e+29 | **1.28e+19** | 4.25e+33 | **1.81e+22** | 2.69e+35 | **6.53e+22** | 8.87e+35 | <0.001 | W |
| Mishra11 ° | 0 | 0 | 2.50e-07 | 1.96e-07 | 4.97e-06 | 4.40e-06 | 1.29e-05 | 1.27e-05 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 7.47e-08 | 2.22e-03 | 3.97e-07 | 1.21e-02 | 1.000 | T |
| NeedleEye ° | 1.20e+04 | 1.21e+04 | 1.21e+04 | 1.22e+04 | 1.21e+04 | 1.22e+04 | 5.27e+01 | 5.15e+01 | 0.213 | T |
| Parsopoulos ‡ | 4.12e-15 | 5.71e-10 | 2.75e-07 | 1.57e-05 | 3.52e-05 | 5.71e-05 | 4.98e-05 | 8.08e-05 | 0.213 | T |
| Qing | 1.37e+10 | **9.12e+09** | 2.08e+10 | **1.35e+10** | 2.29e+10 | **1.35e+10** | 6.39e+09 | **2.92e+09** | <0.001 | L |
| Quintic | 4.93e+03 | **3.06e+03** | 1.47e+04 | **7.20e+03** | 1.47e+04 | **7.40e+03** | 4.94e+03 | **2.29e+03** | <0.001 | L |
| Rana ‡ | **-1.56e+04** | -1.05e+04 | **-1.25e+04** | -8.37e+03 | **-1.25e+04** | -8.32e+03 | **1.14e+03** | 6.81e+02 | <0.001 | W |
| Salomon ° | 1.87e+01 | **1.54e+01** | 2.21e+01 | **1.77e+01** | 2.19e+01 | **1.80e+01** | 1.72e+00 | **1.50e+00** | <0.001 | L |
| YaoLiu04 ° | 4.59e+00 | 4.08e+00 | 5.04e+00 | 5.19e+00 | 5.11e+00 | 5.11e+00 | 3.41e-01 | 5.29e-01 | 1.000 | T |
| Zacharov ° | 8.34e+02 | **5.62e+02** | 9.78e+02 | **6.35e+02** | 1.02e+03 | **6.60e+02** | 1.35e+02 | **7.05e+01** | <0.001 | L |
| ZeroSum ° | 1.14e+00 | 1.28e+00 | 2.26e+00 | 2.26e+00 | 2.23e+00 | 2.25e+00 | 7.17e-01 | 5.83e-01 | 1.000 | T |

*Tabla A161. Funciones matemáticas sin desplazar, D = 120, perfil 10 × 5000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 7.16e-04 | **1.83e-04** | 1.25e-03 | **3.42e-04** | 1.38e-03 | **3.63e-04** | 5.17e-04 | **1.22e-04** | <0.001 | L |
| Ackley01 ° | 1.32e+01 | **7.50e+00** | 1.51e+01 | **8.27e+00** | 1.51e+01 | **8.30e+00** | 8.27e-01 | **4.46e-01** | <0.001 | L |
| Alpine01 ° | 3.61e+01 | 3.14e+01 | 4.75e+01 | 4.80e+01 | 4.74e+01 | 4.98e+01 | 5.38e+00 | 8.80e+00 | 1.000 | T |
| Alpine02 ‡ | **-3.44e+39** | -3.13e+36 | **-1.71e+38** | -2.22e+31 | **-6.44e+38** | -1.07e+35 | **9.56e+38** | 5.71e+35 | <0.001 | W |
| Brown ° | 1.29e+02 | **1.29e+01** | 2.20e+02 | **1.81e+01** | 2.44e+02 | **1.88e+01** | 6.99e+01 | **3.71e+00** | <0.001 | L |
| ChungReynolds ° | 1.22e+08 | **5.77e+06** | 2.48e+08 | **1.35e+07** | 2.49e+08 | **1.35e+07** | 8.18e+07 | **4.63e+06** | <0.001 | L |
| Cigar ° | 8.48e+09 | **2.47e+09** | 1.54e+10 | **3.39e+09** | 1.53e+10 | **3.52e+09** | 2.42e+09 | **6.78e+08** | <0.001 | L |
| CosineMixture | **4.83e+00** | 2.14e+01 | **6.81e+00** | 2.50e+01 | **6.91e+00** | 2.53e+01 | **9.19e-01** | 2.11e+00 | <0.001 | W |
| Csendes ° | 5.45e-03 | **1.95e-04** | 1.71e-02 | **7.32e-04** | 1.77e-02 | **8.33e-04** | 7.84e-03 | **4.01e-04** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 6.93e-108 | 6.93e-108 | 1.000 | T |
| Deceptive | **4.69e-01** | 5.20e-01 | **5.32e-01** | 7.51e-01 | **5.36e-01** | 7.28e-01 | **3.14e-02** | 6.42e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 1.00e+01 | **5.64e+00** | 1.27e+01 | **8.85e+00** | 1.40e+01 | **9.17e+00** | 1.87e+00 | **2.07e+00** | <0.001 | L |
| DixonPrice | 7.95e+04 | **9.61e+03** | 2.01e+05 | **1.57e+04** | 1.98e+05 | **1.74e+04** | 5.70e+04 | **6.04e+03** | <0.001 | L |
| DropWave ° | -4.31e-02 | **-1.27e-01** | -3.44e-02 | **-9.21e-02** | -3.41e-02 | **-8.92e-02** | 5.38e-03 | **1.24e-02** | <0.001 | L |
| EggHolder ‡ | **-4.09e+04** | -2.95e+04 | **-1.57e+04** | -1.26e+04 | **-1.90e+04** | -1.33e+04 | **7.49e+03** | 3.23e+03 | <0.001 | W |
| Exponential ° | 3.82e-01 | **1.13e-01** | 5.71e-01 | **1.68e-01** | 5.72e-01 | **1.65e-01** | 8.25e-02 | **2.59e-02** | <0.001 | L |
| Griewank ° | 3.86e+00 | **1.60e+00** | 5.01e+00 | **1.92e+00** | 5.07e+00 | **1.90e+00** | 7.41e-01 | **1.56e-01** | <0.001 | L |
| Infinity ° | 5.45e-03 | **1.95e-04** | 1.71e-02 | **7.32e-04** | 1.77e-02 | **8.33e-04** | 7.84e-03 | **4.01e-04** | <0.001 | L |
| Levy03 | 4.17e+01 | **1.21e+01** | 7.26e+01 | **2.57e+01** | 7.23e+01 | **2.86e+01** | 1.26e+01 | **1.22e+01** | <0.001 | L |
| Mishra01 | **2.01e+01** | 2.33e+09 | **5.03e+01** | 5.34e+16 | **7.11e+01** | 2.49e+20 | **8.46e+01** | 1.22e+21 | <0.001 | W |
| Mishra02 | **1.44e+01** | 1.56e+12 | **4.68e+01** | 2.81e+16 | **1.33e+02** | 7.71e+19 | **2.66e+02** | 3.59e+20 | <0.001 | W |
| Mishra11 ° | 0 | 0 | 1.41e-07 | 4.78e-08 | 6.07e-07 | 8.75e-07 | 7.98e-07 | 2.31e-06 | 0.339 | T |
| MultiModal ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| NeedleEye ° | 1.18e+04 | 1.18e+04 | 1.20e+04 | 1.20e+04 | 1.20e+04 | 1.20e+04 | 5.71e+01 | 8.12e+01 | 1.000 | T |
| Parsopoulos ‡ | 2.23e-25 | 2.19e-10 | 3.57e-14 | 1.37e-06 | 4.93e-05 | 3.43e-05 | 1.16e-04 | 6.32e-05 | 0.083 | T |
| Qing | 3.13e+09 | **1.33e+08** | 6.19e+09 | **4.32e+08** | 6.24e+09 | **4.49e+08** | 1.88e+09 | **1.54e+08** | <0.001 | L |
| Quintic | 1.16e+03 | **3.23e+02** | 2.99e+03 | **4.12e+02** | 2.95e+03 | **4.08e+02** | 1.09e+03 | **3.24e+01** | <0.001 | L |
| Rana ‡ | **-2.54e+04** | -9.46e+03 | **-2.00e+04** | -8.32e+03 | **-2.00e+04** | -8.37e+03 | **2.04e+03** | 4.63e+02 | <0.001 | W |
| Salomon ° | 1.29e+01 | **6.70e+00** | 1.62e+01 | **7.45e+00** | 1.61e+01 | **7.49e+00** | 1.28e+00 | **4.76e-01** | <0.001 | L |
| YaoLiu04 ° | 3.86e+00 | **3.19e+00** | 4.66e+00 | **3.90e+00** | 4.66e+00 | **4.00e+00** | 3.10e-01 | **4.39e-01** | <0.001 | L |
| Zacharov ° | 6.93e+02 | **3.11e+02** | 1.05e+03 | **4.08e+02** | 1.06e+03 | **4.10e+02** | 1.27e+02 | **5.61e+01** | <0.001 | L |
| ZeroSum ° | 1.17e+00 | 1.08e+00 | 1.78e+00 | 1.85e+00 | 2.08e+00 | 2.03e+00 | 7.92e-01 | 6.44e-01 | 1.000 | T |

*Tabla A162. Funciones matemáticas sin desplazar, D = 120, perfil 25 × 2000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 1.57e-04 | **7.06e-06** | 4.67e-04 | **1.17e-05** | 4.88e-04 | **1.19e-05** | 2.21e-04 | **3.40e-06** | <0.001 | L |
| Ackley01 ° | 1.16e+01 | **3.45e+00** | 1.44e+01 | **3.59e+00** | 1.44e+01 | **3.59e+00** | 1.19e+00 | **8.25e-02** | <0.001 | L |
| Alpine01 ° | 2.21e+01 | **1.05e+01** | 3.28e+01 | **1.48e+01** | 3.27e+01 | **1.60e+01** | 5.25e+00 | **4.44e+00** | <0.001 | L |
| Alpine02 ‡ | **-1.90e+42** | -2.84e+39 | **-4.14e+40** | -4.21e+35 | **-2.07e+41** | -1.05e+38 | **4.66e+41** | 5.17e+38 | <0.001 | W |
| Brown ° | 4.67e+01 | **3.78e-01** | 7.92e+01 | **7.15e-01** | 9.13e+01 | **7.28e-01** | 3.52e+01 | **2.42e-01** | <0.001 | L |
| ChungReynolds ° | 2.39e+07 | **8.55e+03** | 6.13e+07 | **2.20e+04** | 7.60e+07 | **2.25e+04** | 3.73e+07 | **1.00e+04** | <0.001 | L |
| Cigar ° | 4.88e+09 | **8.71e+07** | 8.08e+09 | **1.41e+08** | 8.26e+09 | **1.38e+08** | 1.89e+09 | **2.60e+07** | <0.001 | L |
| CosineMixture | **2.08e+00** | 1.33e+01 | **4.06e+00** | 1.80e+01 | **4.00e+00** | 1.82e+01 | **8.72e-01** | 2.12e+00 | <0.001 | W |
| Csendes ° | 1.48e-03 | **4.80e-07** | 4.10e-03 | **1.83e-06** | 5.50e-03 | **2.16e-06** | 3.58e-03 | **1.60e-06** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 6.93e-108 | 6.93e-108 | 1.000 | T |
| Deceptive | **3.74e-01** | 4.70e-01 | **4.27e-01** | 7.02e-01 | **4.21e-01** | 6.45e-01 | **2.84e-02** | 1.21e-01 | <0.001 | W |
| DeflectedCorrugatedSpring | 1.00e+01 | **5.64e+00** | 1.57e+01 | **1.00e+01** | 1.49e+01 | **9.54e+00** | 2.36e+00 | **2.69e+00** | <0.001 | L |
| DixonPrice | 3.69e+04 | **1.79e+02** | 6.85e+04 | **2.95e+02** | 6.80e+04 | **3.10e+02** | 1.78e+04 | **8.57e+01** | <0.001 | L |
| DropWave ° | -4.31e-02 | **-2.89e-01** | -3.36e-02 | **-1.86e-01** | -3.26e-02 | **-2.05e-01** | 5.00e-03 | **2.95e-02** | <0.001 | L |
| EggHolder ‡ | **-4.43e+04** | -3.32e+04 | **-1.77e+04** | -1.30e+04 | **-2.36e+04** | -1.48e+04 | **1.08e+04** | 5.85e+03 | <0.001 | W |
| Exponential ° | 2.55e-01 | **4.61e-03** | 3.78e-01 | **7.40e-03** | 3.65e-01 | **7.29e-03** | 7.25e-02 | **1.63e-03** | <0.001 | L |
| Griewank ° | 2.25e+00 | **7.34e-01** | 2.96e+00 | **9.16e-01** | 3.09e+00 | **9.10e-01** | 4.80e-01 | **8.14e-02** | <0.001 | L |
| Infinity ° | 1.48e-03 | **4.80e-07** | 4.10e-03 | **1.83e-06** | 5.50e-03 | **2.16e-06** | 3.58e-03 | **1.60e-06** | <0.001 | L |
| Levy03 | 3.20e+01 | **3.37e+00** | 4.82e+01 | **7.54e+00** | 5.09e+01 | **7.68e+00** | 1.03e+01 | **2.67e+00** | <0.001 | L |
| Mishra01 | **1.58e-01** | 1.49e+09 | **3.51e-01** | 2.83e+12 | **4.37e-01** | 4.35e+15 | **2.72e-01** | 1.74e+16 | <0.001 | W |
| Mishra02 | **1.89e-01** | 3.72e+08 | **3.56e-01** | 8.13e+12 | **4.01e-01** | 5.96e+15 | **1.80e-01** | 1.47e+16 | <0.001 | W |
| Mishra11 ° | 0 | 0 | 1.68e-07 | 1.74e-07 | 6.00e-07 | 1.60e-06 | 1.00e-06 | 5.48e-06 | 0.965 | T |
| MultiModal ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| NeedleEye ° | 1.18e+04 | **1.17e+04** | 1.19e+04 | **1.18e+04** | 1.20e+04 | **1.19e+04** | 8.38e+01 | **9.52e+01** | <0.001 | L |
| Parsopoulos ‡ | 3.75e-33 | 8.49e-13 | 6.55e-19 | 4.15e-08 | 3.10e-05 | 2.18e-05 | 7.09e-05 | 5.78e-05 | 0.178 | T |
| Qing | 9.05e+08 | **3.99e+05** | 2.04e+09 | **1.43e+06** | 2.06e+09 | **1.70e+06** | 6.62e+08 | **1.02e+06** | <0.001 | L |
| Quintic | 4.49e+02 | **3.00e+02** | 8.63e+02 | **3.52e+02** | 8.97e+02 | **3.52e+02** | 2.84e+02 | **2.90e+01** | <0.001 | L |
| Rana ‡ | **-3.90e+04** | -1.05e+04 | **-3.26e+04** | -8.71e+03 | **-3.21e+04** | -8.70e+03 | **4.45e+03** | 6.55e+02 | <0.001 | W |
| Salomon ° | 1.03e+01 | **2.10e+00** | 1.33e+01 | **2.40e+00** | 1.34e+01 | **2.35e+00** | 1.30e+00 | **1.85e-01** | <0.001 | L |
| YaoLiu04 ° | 3.98e+00 | **2.80e+00** | 4.68e+00 | **3.19e+00** | 4.72e+00 | **3.41e+00** | 3.47e-01 | **5.71e-01** | <0.001 | L |
| Zacharov ° | 9.15e+02 | **1.87e+02** | 1.11e+03 | **2.76e+02** | 1.11e+03 | **2.79e+02** | 1.29e+02 | **4.69e+01** | <0.001 | L |
| ZeroSum ° | 1.18e+00 | **1.14e+00** | 2.38e+00 | **1.77e+00** | 2.45e+00 | **1.83e+00** | 8.91e-01 | **5.24e-01** | 0.001 | L |

*Tabla A163. Funciones matemáticas sin desplazar, D = 120, perfil 50 × 1000.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 1.51e-05 | **4.53e-07** | 9.22e-05 | **9.04e-07** | 1.17e-04 | **1.00e-06** | 8.50e-05 | **3.83e-07** | <0.001 | L |
| Ackley01 ° | 1.14e+01 | **7.27e-02** | 1.49e+01 | **9.21e-02** | 1.49e+01 | **9.83e-02** | 1.23e+00 | **1.79e-02** | <0.001 | L |
| Alpine01 ° | 1.50e+01 | **8.48e-02** | 2.14e+01 | **4.46e-01** | 2.21e+01 | **1.25e+00** | 5.05e+00 | **1.52e+00** | <0.001 | L |
| Alpine02 ‡ | **-1.11e+43** | -7.59e+38 | **-1.66e+41** | -1.55e+37 | **-1.14e+42** | -1.00e+38 | **2.50e+42** | 2.02e+38 | <0.001 | W |
| Brown ° | 2.29e+01 | **9.82e-04** | 4.32e+01 | **2.27e-03** | 4.69e+01 | **2.30e-03** | 1.87e+01 | **9.11e-04** | <0.001 | L |
| ChungReynolds ° | 3.78e+06 | **4.86e-02** | 2.45e+07 | **1.91e-01** | 2.74e+07 | **1.86e-01** | 1.62e+07 | **1.06e-01** | <0.001 | L |
| Cigar ° | 2.10e+09 | **1.47e+05** | 3.99e+09 | **3.93e+05** | 4.35e+09 | **4.11e+05** | 1.53e+09 | **1.58e+05** | <0.001 | L |
| CosineMixture | **2.98e-04** | 1.32e+01 | **1.96e+00** | 1.63e+01 | **1.97e+00** | 1.63e+01 | **1.20e+00** | 1.57e+00 | <0.001 | W |
| Csendes ° | 1.85e-04 | **0** | 6.98e-04 | **0** | 9.90e-04 | **0** | 6.91e-04 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 6.93e-108 | 6.93e-108 | 1.000 | T |
| Deceptive | **3.44e-01** | 4.39e-01 | **3.54e-01** | 4.92e-01 | **3.54e-01** | 5.64e-01 | **4.59e-03** | 1.34e-01 | <0.001 | W |
| DeflectedCorrugatedSpring | 1.27e+01 | **5.64e+00** | 1.57e+01 | **1.00e+01** | 1.57e+01 | **1.04e+01** | 2.57e+00 | **2.57e+00** | <0.001 | L |
| DixonPrice | 9.89e+03 | **2.05e+00** | 2.35e+04 | **3.27e+00** | 2.40e+04 | **3.31e+00** | 8.73e+03 | **8.68e-01** | <0.001 | L |
| DropWave ° | -3.52e-02 | **-4.78e-01** | -2.58e-02 | **-3.69e-01** | -2.64e-02 | **-3.49e-01** | 4.70e-03 | **4.44e-02** | <0.001 | L |
| EggHolder ‡ | **-5.38e+04** | -4.00e+04 | **-4.43e+04** | -1.42e+04 | **-3.67e+04** | -2.23e+04 | **1.53e+04** | 1.17e+04 | <0.001 | W |
| Exponential ° | 1.04e-01 | **1.10e-05** | 1.86e-01 | **2.19e-05** | 1.99e-01 | **2.09e-05** | 6.56e-02 | **5.58e-06** | <0.001 | L |
| Griewank ° | 1.47e+00 | **3.18e-03** | 1.97e+00 | **5.68e-03** | 2.11e+00 | **1.54e-02** | 3.99e-01 | **2.03e-02** | <0.001 | L |
| Infinity ° | 1.85e-04 | **0** | 6.98e-04 | **0** | 9.90e-04 | **0** | 6.91e-04 | **0** | <0.001 | L |
| Levy03 | 2.09e+01 | **1.93e+00** | 3.51e+01 | **2.51e+00** | 3.69e+01 | **2.65e+00** | 1.14e+01 | **5.48e-01** | <0.001 | L |
| Mishra01 | **5.15e-04** | 1.80e+06 | **3.23e-03** | 7.26e+10 | **2.30e-01** | 3.97e+15 | **1.23e+00** | 2.13e+16 | <0.001 | W |
| Mishra02 | **9.55e-04** | 1.81e+07 | **3.01e-03** | 8.51e+10 | **2.37e-01** | 1.30e+15 | **1.28e+00** | 6.06e+15 | <0.001 | W |
| Mishra11 ° | 0 | 0 | 1.06e-07 | 1.69e-07 | 9.53e-07 | 6.07e-06 | 2.40e-06 | 2.74e-05 | 1.000 | T |
| MultiModal ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| NeedleEye ° | 1.17e+04 | **1.12e+04** | 1.19e+04 | **1.16e+04** | 1.19e+04 | **1.16e+04** | 1.34e+02 | **2.01e+02** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 2.03e-11 | **1.87e-32** | 7.45e-08 | **1.26e-05** | 3.14e-05 | **4.72e-05** | 6.22e-05 | <0.001 | W |
| Qing | 1.19e+08 | **5.46e+04** | 5.87e+08 | **9.26e+04** | 6.31e+08 | **9.83e+04** | 3.75e+08 | **2.27e+04** | <0.001 | L |
| Quintic | 2.35e+02 | **2.44e+02** | 4.61e+02 | **2.94e+02** | 5.68e+02 | **2.91e+02** | 2.84e+02 | **2.91e+01** | <0.001 | L |
| Rana ‡ | **-5.54e+04** | -1.15e+04 | **-5.49e+04** | -9.02e+03 | **-5.42e+04** | -9.00e+03 | **2.07e+03** | 8.06e+02 | <0.001 | W |
| Salomon ° | 9.20e+00 | **7.00e-01** | 1.14e+01 | **9.00e-01** | 1.18e+01 | **8.70e-01** | 1.73e+00 | **8.77e-02** | <0.001 | L |
| YaoLiu04 ° | 3.80e+00 | **1.72e+00** | 4.51e+00 | **2.42e+00** | 4.55e+00 | **2.56e+00** | 4.08e-01 | **5.97e-01** | <0.001 | L |
| Zacharov ° | 8.45e+02 | **1.21e+02** | 1.16e+03 | **1.99e+02** | 1.16e+03 | **1.96e+02** | 1.83e+02 | **3.66e+01** | <0.001 | L |
| ZeroSum ° | 1.29e+00 | **1.10e+00** | 2.37e+00 | **1.73e+00** | 2.50e+00 | **1.83e+00** | 7.91e-01 | **5.13e-01** | 0.003 | L |

*Tabla A164. Funciones matemáticas sin desplazar, D = 120, perfil 100 × 500.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 1.07e-06 | **2.77e-08** | 3.13e-05 | **8.40e-08** | 5.94e-05 | **8.63e-08** | 6.48e-05 | **3.37e-08** | <0.001 | L |
| Ackley01 ° | 1.25e+01 | **2.41e-04** | 1.61e+01 | **3.59e-04** | 1.59e+01 | **3.80e-04** | 1.13e+00 | **8.60e-05** | <0.001 | L |
| Alpine01 ° | 7.04e+00 | **2.03e-02** | 1.44e+01 | **3.17e-02** | 1.57e+01 | **3.01e-02** | 5.08e+00 | **5.98e-03** | <0.001 | L |
| Alpine02 ‡ | **-1.10e+43** | -9.45e+40 | **-1.22e+41** | -1.40e+36 | **-1.05e+42** | -3.30e+39 | **2.70e+42** | 1.72e+40 | <0.001 | W |
| Brown ° | 1.10e+01 | **2.35e-08** | 2.14e+01 | **4.56e-08** | 2.63e+01 | **4.93e-08** | 1.48e+01 | **2.08e-08** | <0.001 | L |
| ChungReynolds ° | 2.35e+05 | **0** | 4.95e+06 | **0** | 5.99e+06 | **0** | 4.94e+06 | **0** | <0.001 | L |
| Cigar ° | 6.53e+08 | **5.70e+00** | 2.79e+09 | **1.41e+01** | 3.05e+09 | **1.30e+01** | 1.70e+09 | **4.63e+00** | <0.001 | L |
| CosineMixture | **0** | 9.97e+00 | **4.19e-01** | 1.43e+01 | **7.76e-01** | 1.48e+01 | **9.04e-01** | 2.19e+00 | <0.001 | W |
| Csendes ° | 1.63e-05 | **0** | 9.63e-05 | **0** | 1.44e-04 | **0** | 2.28e-04 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 6.93e-108 | 6.93e-108 | 1.000 | T |
| Deceptive | **3.41e-01** | 4.18e-01 | **3.53e-01** | 4.59e-01 | **3.54e-01** | 4.97e-01 | **5.86e-03** | 1.07e-01 | <0.001 | W |
| DeflectedCorrugatedSpring | 1.27e+01 | 1.00e+01 | 1.57e+01 | 1.27e+01 | 1.72e+01 | 1.39e+01 | 2.70e+00 | 3.15e+00 | 0.073 | T |
| DixonPrice | 9.46e+02 | **6.67e-01** | 1.06e+04 | **6.68e-01** | 1.29e+04 | **7.23e-01** | 1.16e+04 | **1.26e-01** | <0.001 | L |
| DropWave ° | -3.89e-02 | **-6.19e-01** | -2.28e-02 | **-4.78e-01** | -2.30e-02 | **-4.43e-01** | 4.71e-03 | **6.30e-02** | <0.001 | L |
| EggHolder ‡ | **-5.63e+04** | -4.13e+04 | **-5.10e+04** | -3.23e+04 | **-4.65e+04** | -2.66e+04 | **1.09e+04** | 1.15e+04 | <0.001 | W |
| Exponential ° | 3.97e-02 | **0** | 1.05e-01 | **0** | 1.21e-01 | **0** | 6.97e-02 | **0** | <0.001 | L |
| Griewank ° | 1.09e+00 | **7.61e-08** | 1.50e+00 | **1.40e-07** | 1.60e+00 | **3.18e-03** | 4.14e-01 | **7.35e-03** | <0.001 | L |
| Infinity ° | 1.63e-05 | **0** | 9.63e-05 | **0** | 1.44e-04 | **0** | 2.28e-04 | **0** | <0.001 | L |
| Levy03 | 6.15e+00 | **1.61e+00** | 2.14e+01 | **2.20e+00** | 2.15e+01 | **2.27e+00** | 8.63e+00 | **4.29e-01** | <0.001 | L |
| Mishra01 | **4.24e-08** | 1.76e+05 | **1.74e-07** | 2.06e+11 | **2.48e-07** | 6.11e+15 | **2.65e-07** | 3.30e+16 | <0.001 | W |
| Mishra02 | **0** | 5.22e+07 | **1.51e-07** | 1.55e+11 | **2.50e-07** | 2.86e+17 | **2.71e-07** | 1.57e+18 | <0.001 | W |
| Mishra11 ° | 0 | 0 | 6.81e-08 | 8.68e-08 | 6.45e-07 | 6.21e-07 | 1.93e-06 | 2.11e-06 | 1.000 | T |
| MultiModal ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| NeedleEye ° | 1.15e+04 | **1.05e+04** | 1.17e+04 | **1.11e+04** | 1.18e+04 | **1.11e+04** | 1.32e+02 | **4.08e+02** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 5.13e-12 | **1.87e-32** | 1.69e-08 | **2.92e-06** | 6.43e-06 | **8.74e-06** | 2.42e-05 | <0.001 | W |
| Qing | 2.10e+07 | **9.03e+04** | 1.36e+08 | **1.41e+05** | 2.05e+08 | **1.40e+05** | 2.14e+08 | **2.46e+04** | <0.001 | L |
| Quintic | 1.73e+02 | **1.86e+02** | 3.48e+02 | **2.49e+02** | 4.65e+02 | **2.46e+02** | 3.51e+02 | **2.67e+01** | 0.001 | L |
| Rana ‡ | **-5.54e+04** | -2.41e+04 | **-5.46e+04** | -8.90e+03 | **-5.45e+04** | -9.92e+03 | **8.37e+02** | 3.37e+03 | <0.001 | W |
| Salomon ° | 9.60e+00 | **4.00e-01** | 1.22e+01 | **6.00e-01** | 1.25e+01 | **5.67e-01** | 1.67e+00 | **6.06e-02** | <0.001 | L |
| YaoLiu04 ° | 4.00e+00 | **1.04e+00** | 4.88e+00 | **1.65e+00** | 4.81e+00 | **1.79e+00** | 3.68e-01 | **5.27e-01** | <0.001 | L |
| Zacharov ° | 6.82e+02 | **7.09e+01** | 1.01e+03 | **1.40e+02** | 1.04e+03 | **1.40e+02** | 2.00e+02 | **3.24e+01** | <0.001 | L |
| ZeroSum ° | 1.01e+00 | 1.16e+00 | 1.34e+00 | 1.57e+00 | 1.66e+00 | 1.75e+00 | 8.48e-01 | 4.31e-01 | 0.073 | T |

*Tabla A165. Funciones matemáticas sin desplazar, D = 120, perfil 200 × 250.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 1.62e-06 | **1.84e-08** | 2.78e-05 | **3.55e-08** | 2.98e-05 | **4.62e-08** | 2.23e-05 | **2.59e-08** | <0.001 | L |
| Ackley01 ° | 1.35e+01 | **2.14e-05** | 1.58e+01 | **3.35e-05** | 1.59e+01 | **3.49e-05** | 9.06e-01 | **8.05e-06** | <0.001 | L |
| Alpine01 ° | 8.67e+00 | **1.28e-02** | 1.30e+01 | **2.13e-02** | 1.37e+01 | **2.16e-02** | 3.19e+00 | **4.28e-03** | <0.001 | L |
| Alpine02 ‡ | **-5.39e+42** | -5.03e+39 | **-1.93e+41** | -1.93e+36 | **-6.42e+41** | -2.29e+38 | **1.24e+42** | 9.18e+38 | <0.001 | W |
| Brown ° | 5.32e+00 | **0** | 1.77e+01 | **0** | 1.73e+01 | **0** | 7.66e+00 | **0** | <0.001 | L |
| ChungReynolds ° | 4.20e+04 | **0** | 1.67e+06 | **0** | 3.12e+06 | **0** | 4.15e+06 | **0** | <0.001 | L |
| Cigar ° | 4.29e+08 | **4.05e-02** | 1.93e+09 | **7.82e-02** | 1.95e+09 | **9.18e-02** | 1.26e+09 | **4.52e-02** | <0.001 | L |
| CosineMixture | **0** | 9.94e+00 | **4.60e-02** | 1.46e+01 | **4.35e-01** | 1.48e+01 | **6.74e-01** | 2.47e+00 | <0.001 | W |
| Csendes ° | 4.50e-06 | **0** | 7.85e-05 | **0** | 2.01e-04 | **0** | 3.45e-04 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 6.93e-108 | 6.93e-108 | 1.000 | T |
| Deceptive | **3.44e-01** | 3.90e-01 | **3.52e-01** | 4.45e-01 | **3.54e-01** | 4.63e-01 | **4.94e-03** | 7.98e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 1.27e+01 | 1.00e+01 | 1.90e+01 | 1.57e+01 | 1.82e+01 | 1.50e+01 | 3.33e+00 | 3.12e+00 | 0.151 | T |
| DixonPrice | 1.09e+03 | **6.67e-01** | 5.44e+03 | **6.67e-01** | 8.38e+03 | **6.67e-01** | 8.05e+03 | **1.60e-03** | <0.001 | L |
| DropWave ° | -3.20e-02 | **-6.19e-01** | -2.28e-02 | **-4.78e-01** | -2.19e-02 | **-4.69e-01** | 4.61e-03 | **5.78e-02** | <0.001 | L |
| EggHolder ‡ | **-5.86e+04** | -4.36e+04 | **-5.16e+04** | -3.13e+04 | **-5.09e+04** | -2.62e+04 | **5.26e+03** | 1.22e+04 | <0.001 | W |
| Exponential ° | 1.55e-02 | **0** | 8.67e-02 | **0** | 8.94e-02 | **0** | 5.10e-02 | **0** | <0.001 | L |
| Griewank ° | 1.14e+00 | **0** | 1.43e+00 | **0** | 1.48e+00 | **1.88e-03** | 2.80e-01 | **5.73e-03** | <0.001 | L |
| Infinity ° | 4.50e-06 | **0** | 7.85e-05 | **0** | 2.01e-04 | **0** | 3.45e-04 | **0** | <0.001 | L |
| Levy03 | 5.31e+00 | **1.27e+00** | 1.85e+01 | **2.37e+00** | 1.93e+01 | **2.32e+00** | 9.20e+00 | **6.02e-01** | <0.001 | L |
| Mishra01 | **0** | 1.42e+05 | **0** | 5.62e+12 | **0** | 1.11e+16 | **0** | 5.35e+16 | <0.001 | W |
| Mishra02 | **2.72e-07** | 4.29e+06 | **2.82e-07** | 1.55e+11 | **2.81e-07** | 5.40e+15 | **0** | 2.92e+16 | <0.001 | W |
| Mishra11 ° | 0 | 0 | 7.07e-08 | 6.81e-08 | 2.72e-07 | 1.29e-06 | 6.76e-07 | 4.34e-06 | 1.000 | T |
| MultiModal ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| NeedleEye ° | 1.14e+04 | **1.00e+04** | 1.17e+04 | **1.08e+04** | 1.17e+04 | **1.09e+04** | 2.18e+02 | **5.42e+02** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 2.66e-11 | **1.87e-32** | 1.83e-08 | **2.15e-06** | 1.65e-05 | **9.81e-06** | 5.41e-05 | <0.001 | W |
| Qing | 3.41e+06 | **9.83e+04** | 8.44e+07 | **1.42e+05** | 1.95e+08 | **1.42e+05** | 5.84e+08 | **2.09e+04** | <0.001 | L |
| Quintic | 1.41e+02 | 1.78e+02 | 2.60e+02 | 2.51e+02 | 3.59e+02 | 2.40e+02 | 2.52e+02 | 3.56e+01 | 0.793 | T |
| Rana ‡ | **-5.53e+04** | -2.59e+04 | **-5.47e+04** | -8.93e+03 | **-5.44e+04** | -1.06e+04 | **1.13e+03** | 4.86e+03 | <0.001 | W |
| Salomon ° | 8.10e+00 | **4.00e-01** | 1.19e+01 | **5.00e-01** | 1.19e+01 | **5.30e-01** | 1.91e+00 | **5.96e-02** | <0.001 | L |
| YaoLiu04 ° | 4.21e+00 | **7.77e-01** | 4.81e+00 | **1.58e+00** | 4.80e+00 | **1.58e+00** | 2.99e-01 | **5.03e-01** | <0.001 | L |
| Zacharov ° | 7.84e+02 | **6.79e+01** | 1.13e+03 | **1.17e+02** | 1.16e+03 | **1.20e+02** | 2.49e+02 | **2.70e+01** | <0.001 | L |
| ZeroSum ° | **1.00e+00** | 1.27e+00 | **1.20e+00** | 1.72e+00 | **1.26e+00** | 1.70e+00 | **2.62e-01** | 2.86e-01 | <0.001 | W |

*Tabla A166. Funciones matemáticas sin desplazar, D = 120, perfil 250 × 200.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 3.09e-08 | **0** | 8.06e-06 | **0** | 2.20e-05 | **0** | 4.02e-05 | **0** | <0.001 | L |
| Ackley01 ° | 1.41e+01 | **0** | 1.62e+01 | **0** | 1.63e+01 | **0** | 7.96e-01 | **0** | <0.001 | L |
| Alpine01 ° | 2.39e+00 | **1.94e-04** | 8.44e+00 | **8.65e-03** | 8.88e+00 | **7.76e-03** | 4.14e+00 | **2.76e-03** | <0.001 | L |
| Alpine02 ‡ | **-7.17e+42** | -4.21e+39 | **-5.17e+40** | -4.42e+35 | **-6.00e+41** | -3.53e+38 | **1.42e+42** | 9.91e+38 | <0.001 | W |
| Brown ° | 6.47e-01 | **0** | 1.10e+01 | **0** | 1.13e+01 | **0** | 9.30e+00 | **0** | <0.001 | L |
| ChungReynolds ° | 6.33e+04 | **0** | 1.14e+06 | **0** | 2.41e+06 | **0** | 4.27e+06 | **0** | <0.001 | L |
| Cigar ° | 1.17e+08 | **0** | 9.35e+08 | **0** | 1.54e+09 | **0** | 1.78e+09 | **0** | <0.001 | L |
| CosineMixture | **0** | 9.37e+00 | **0** | 1.49e+01 | **4.01e-02** | 1.49e+01 | **1.18e-01** | 2.00e+00 | <0.001 | W |
| Csendes ° | 2.43e-06 | **0** | 2.52e-05 | **0** | 6.86e-05 | **0** | 1.40e-04 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 6.93e-108 | 6.93e-108 | 1.000 | T |
| Deceptive | **3.44e-01** | 3.86e-01 | **3.53e-01** | 4.24e-01 | **3.56e-01** | 4.33e-01 | **8.59e-03** | 6.84e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 1.27e+01 | **1.00e+01** | 2.08e+01 | **1.57e+01** | 2.04e+01 | **1.56e+01** | 3.51e+00 | **3.49e+00** | 0.005 | L |
| DixonPrice | 3.73e+02 | **6.67e-01** | 4.52e+03 | **6.67e-01** | 7.61e+03 | **6.67e-01** | 1.08e+04 | **2.73e-05** | <0.001 | L |
| DropWave ° | -2.11e-02 | **-6.19e-01** | -1.60e-02 | **-4.78e-01** | -1.66e-02 | **-5.04e-01** | 2.29e-03 | **7.05e-02** | <0.001 | L |
| EggHolder ‡ | **-6.09e+04** | -4.21e+04 | **-5.32e+04** | -3.52e+04 | **-5.41e+04** | -3.08e+04 | **3.48e+03** | 1.04e+04 | <0.001 | W |
| Exponential ° | 3.09e-03 | **0** | 3.71e-02 | **0** | 5.42e-02 | **0** | 5.94e-02 | **0** | <0.001 | L |
| Griewank ° | 3.41e-01 | **0** | 1.26e+00 | **0** | 1.34e+00 | **5.20e-04** | 3.96e-01 | **2.85e-03** | <0.001 | L |
| Infinity ° | 2.43e-06 | **0** | 2.52e-05 | **0** | 6.86e-05 | **0** | 1.40e-04 | **0** | <0.001 | L |
| Levy03 | 1.96e+00 | **2.04e+00** | 1.01e+01 | **2.73e+00** | 9.82e+00 | **2.86e+00** | 4.46e+00 | **6.41e-01** | <0.001 | L |
| Mishra01 | **0** | 4.17e+06 | **0** | 1.55e+13 | **0** | 1.74e+19 | **0** | 8.99e+19 | <0.001 | W |
| Mishra02 | **2.84e-07** | 4.01e+07 | **2.84e-07** | 2.99e+13 | **2.84e-07** | 1.61e+16 | **0** | 4.82e+16 | <0.001 | W |
| Mishra11 ° | 0 | 0 | 7.59e-08 | 1.71e-07 | 3.29e-07 | 6.41e-07 | 5.63e-07 | 1.78e-06 | 1.000 | T |
| MultiModal ° | 0 | **0** | 0 | **0** | 0 | **0** | 0 | **0** | <0.001 | L |
| NeedleEye ° | 1.03e+04 | **0** | 1.14e+04 | **5.81e+03** | 1.13e+04 | **5.81e+03** | 5.33e+02 | **3.84e+03** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 8.80e-11 | **1.87e-32** | 9.28e-09 | **6.31e-06** | 4.06e-05 | **2.48e-05** | 8.50e-05 | <0.001 | W |
| Qing | 2.46e+05 | **9.09e+04** | 2.62e+07 | **1.57e+05** | 2.84e+08 | **1.53e+05** | 6.40e+08 | **2.95e+04** | <0.001 | L |
| Quintic | 7.31e+01 | 1.15e+02 | 2.29e+02 | 2.20e+02 | 4.15e+02 | 2.12e+02 | 4.09e+02 | 4.93e+01 | 1.000 | T |
| Rana ‡ | **-5.52e+04** | -2.53e+04 | **-5.35e+04** | -9.28e+03 | **-5.33e+04** | -1.15e+04 | **1.30e+03** | 5.62e+03 | <0.001 | W |
| Salomon ° | 9.80e+00 | **4.00e-01** | 1.40e+01 | **5.00e-01** | 1.43e+01 | **4.60e-01** | 2.23e+00 | **5.63e-02** | <0.001 | L |
| YaoLiu04 ° | 4.40e+00 | **3.05e-01** | 5.15e+00 | **7.98e-01** | 5.18e+00 | **8.34e-01** | 4.23e-01 | **3.78e-01** | <0.001 | L |
| Zacharov ° | 9.32e+02 | **1.91e+01** | 1.34e+03 | **7.30e+01** | 1.39e+03 | **7.19e+01** | 2.71e+02 | **2.34e+01** | <0.001 | L |
| ZeroSum ° | **0** | 1.17e+00 | **0** | 1.69e+00 | **4.00e-01** | 1.78e+00 | **4.98e-01** | 3.97e-01 | <0.001 | W |

*Tabla A167. Funciones matemáticas sin desplazar, D = 120, perfil 500 × 100.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | **0** | 1.46e-06 | **0** | 1.56e-05 | **0** | 3.23e-05 | **0** | <0.001 | L |
| Ackley01 ° | 1.42e+01 | **0** | 1.67e+01 | **0** | 1.67e+01 | **0** | 6.97e-01 | **0** | <0.001 | L |
| Alpine01 ° | 1.58e+00 | **0** | 6.36e+00 | **1.19e-03** | 6.85e+00 | **1.58e-03** | 3.21e+00 | **2.07e-03** | <0.001 | L |
| Alpine02 ‡ | **-2.15e+43** | -1.07e+39 | **-1.58e+40** | -2.43e+35 | **-1.19e+42** | -8.06e+37 | **4.16e+42** | 2.53e+38 | <0.001 | W |
| Brown ° | 9.89e-02 | **0** | 5.59e+00 | **0** | 8.03e+00 | **0** | 8.08e+00 | **0** | <0.001 | L |
| ChungReynolds ° | 4.99e+02 | **0** | 6.76e+05 | **0** | 2.61e+06 | **0** | 4.83e+06 | **0** | <0.001 | L |
| Cigar ° | 1.15e+07 | **0** | 5.95e+08 | **0** | 8.85e+08 | **0** | 9.43e+08 | **0** | <0.001 | L |
| CosineMixture | **0** | 1.13e+01 | **0** | 1.61e+01 | **1.80e-02** | 1.62e+01 | **7.95e-02** | 2.39e+00 | <0.001 | W |
| Csendes ° | 7.79e-07 | **0** | 5.97e-06 | **0** | 8.59e-05 | **0** | 2.82e-04 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 6.93e-108 | 6.93e-108 | 1.000 | T |
| Deceptive | **3.28e-01** | 3.81e-01 | **3.56e-01** | 4.16e-01 | **3.55e-01** | 4.18e-01 | **1.22e-02** | 2.24e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 1.90e+01 | **7.68e+00** | 2.26e+01 | **1.57e+01** | 2.31e+01 | **1.54e+01** | 2.93e+00 | **3.80e+00** | <0.001 | L |
| DixonPrice | 3.26e+02 | **6.67e-01** | 2.49e+03 | **6.67e-01** | 4.42e+03 | **6.67e-01** | 5.87e+03 | **2.63e-05** | <0.001 | L |
| DropWave ° | -1.96e-02 | **-7.86e-01** | -1.32e-02 | **-6.19e-01** | -1.35e-02 | **-5.83e-01** | 2.52e-03 | **7.60e-02** | <0.001 | L |
| EggHolder ‡ | **-5.80e+04** | -4.23e+04 | **-5.17e+04** | -3.58e+04 | **-5.15e+04** | -2.99e+04 | **3.46e+03** | 1.17e+04 | <0.001 | W |
| Exponential ° | 6.52e-04 | **0** | 4.74e-02 | **0** | 5.46e-02 | **0** | 4.67e-02 | **0** | <0.001 | L |
| Griewank ° | 5.77e-01 | **0** | 1.05e+00 | **0** | 1.07e+00 | **9.10e-04** | 3.00e-01 | **3.47e-03** | <0.001 | L |
| Infinity ° | 7.79e-07 | **0** | 5.97e-06 | **0** | 8.59e-05 | **0** | 2.82e-04 | **0** | <0.001 | L |
| Levy03 | 3.72e-01 | **2.22e+00** | 6.43e+00 | **3.93e+00** | 7.14e+00 | **3.76e+00** | 4.75e+00 | **8.53e-01** | 0.017 | L |
| Mishra01 | **0** | 3.48e+08 | **0** | 3.15e+14 | **2.33e-01** | 1.18e+23 | **1.28e+00** | 4.52e+23 | <0.001 | W |
| Mishra02 | **2.84e-07** | 1.45e+08 | **2.84e-07** | 2.93e+13 | **4.67e-01** | 5.17e+29 | **1.78e+00** | 2.83e+30 | <0.001 | W |
| Mishra11 ° | 0 | 0 | 4.06e-08 | 1.97e-07 | 1.38e-07 | 4.77e-06 | 1.90e-07 | 2.19e-05 | 0.290 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 7.74e+03 | **0** | 1.01e+04 | **0** | 9.93e+03 | **1.42e+03** | 1.30e+03 | **3.75e+03** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 8.60e-12 | **3.37e-32** | 7.73e-09 | **8.51e-07** | 1.85e-05 | **4.29e-06** | 7.15e-05 | <0.001 | W |
| Qing | 1.77e+05 | **1.21e+05** | 1.07e+07 | **1.63e+05** | 2.22e+08 | **1.61e+05** | 5.68e+08 | **2.17e+04** | <0.001 | L |
| Quintic | 4.91e+01 | 1.30e+02 | 3.17e+02 | 1.84e+02 | 6.66e+02 | 1.92e+02 | 9.16e+02 | 3.80e+01 | 0.514 | T |
| Rana ‡ | **-5.52e+04** | -2.54e+04 | **-5.25e+04** | -9.54e+03 | **-5.23e+04** | -1.18e+04 | **1.42e+03** | 5.64e+03 | <0.001 | W |
| Salomon ° | 1.39e+01 | **3.00e-01** | 1.93e+01 | **4.00e-01** | 1.92e+01 | **4.17e-01** | 2.63e+00 | **5.31e-02** | <0.001 | L |
| YaoLiu04 ° | 4.73e+00 | **6.71e-02** | 5.51e+00 | **4.87e-01** | 5.50e+00 | **5.55e-01** | 4.36e-01 | **4.33e-01** | <0.001 | L |
| Zacharov ° | 1.08e+03 | **1.07e+01** | 1.53e+03 | **2.35e+01** | 1.55e+03 | **2.65e+01** | 2.37e+02 | **1.16e+01** | <0.001 | L |
| ZeroSum ° | **0** | 1.28e+00 | **0** | 1.73e+00 | **1.00e-01** | 1.72e+00 | **3.05e-01** | 2.44e-01 | <0.001 | W |

*Tabla A168. Funciones matemáticas sin desplazar, D = 120, perfil 1000 × 50.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | **0** | 3.91e-06 | **0** | 1.96e-05 | **0** | 4.13e-05 | **0** | <0.001 | L |
| Ackley01 ° | 1.58e+01 | **0** | 1.76e+01 | **0** | 1.75e+01 | **0** | 6.01e-01 | **0** | <0.001 | L |
| Alpine01 ° | 4.17e-01 | **0** | 6.10e+00 | **1.04e-04** | 7.04e+00 | **3.46e-04** | 4.56e+00 | **6.62e-04** | <0.001 | L |
| Alpine02 ‡ | **-4.65e+42** | -4.51e+38 | **-2.04e+40** | -1.32e+35 | **-3.42e+41** | -1.89e+37 | **1.01e+42** | 8.27e+37 | <0.001 | W |
| Brown ° | 1.58e-01 | **0** | 8.24e+00 | **0** | 1.12e+01 | **0** | 1.03e+01 | **0** | <0.001 | L |
| ChungReynolds ° | 1.42e+02 | **0** | 4.46e+05 | **0** | 5.98e+06 | **0** | 1.25e+07 | **0** | <0.001 | L |
| Cigar ° | 8.73e+06 | **0** | 4.65e+08 | **0** | 1.11e+09 | **0** | 1.40e+09 | **0** | <0.001 | L |
| CosineMixture | **0** | 1.54e+01 | **0** | 1.82e+01 | **0** | 1.84e+01 | **0** | 2.33e+00 | <0.001 | W |
| Csendes ° | 1.63e-06 | **0** | 1.95e-05 | **0** | 6.64e-04 | **0** | 3.15e-03 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 6.93e-108 | 6.93e-108 | 1.000 | T |
| Deceptive | **3.22e-01** | 3.74e-01 | **3.60e-01** | 4.06e-01 | **3.65e-01** | 4.12e-01 | **2.26e-02** | 3.82e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 1.90e+01 | **1.00e+01** | 2.65e+01 | **1.90e+01** | 2.75e+01 | **1.89e+01** | 3.51e+00 | **4.49e+00** | <0.001 | L |
| DixonPrice | 1.97e+02 | **6.67e-01** | 2.87e+03 | **6.67e-01** | 6.98e+04 | **6.67e-01** | 2.75e+05 | **8.97e-07** | <0.001 | L |
| DropWave ° | -1.60e-02 | **-7.86e-01** | -1.11e-02 | **-6.19e-01** | -1.13e-02 | **-5.92e-01** | 1.67e-03 | **7.08e-02** | <0.001 | L |
| EggHolder ‡ | **-5.67e+04** | -4.32e+04 | **-4.99e+04** | -3.60e+04 | **-5.06e+04** | -3.19e+04 | **2.62e+03** | 1.11e+04 | <0.001 | W |
| Exponential ° | 1.55e-04 | **0** | 3.09e-02 | **0** | 5.20e-02 | **0** | 8.94e-02 | **0** | <0.001 | L |
| Griewank ° | 3.49e-01 | **0** | 1.15e+00 | **0** | 1.33e+00 | **3.36e-03** | 6.23e-01 | **7.12e-03** | <0.001 | L |
| Infinity ° | 1.63e-06 | **0** | 1.95e-05 | **0** | 6.64e-04 | **0** | 3.15e-03 | **0** | <0.001 | L |
| Levy03 | 1.02e+00 | **3.55e+00** | 8.86e+00 | **4.30e+00** | 9.08e+00 | **4.45e+00** | 5.42e+00 | **7.63e-01** | <0.001 | L |
| Mishra01 | **0** | 6.69e+12 | **0** | 7.59e+18 | **9.33e-01** | 3.95e+27 | **2.42e+00** | 2.07e+28 | <0.001 | W |
| Mishra02 | **2.84e-07** | 2.23e+10 | **2.84e-07** | 2.00e+19 | **3.30e+00** | 6.05e+24 | **1.14e+01** | 3.31e+25 | <0.001 | W |
| Mishra11 ° | 0 | 0 | 2.22e-08 | 8.76e-08 | 1.71e-07 | 1.10e-06 | 4.73e-07 | 1.96e-06 | 0.238 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 5.05e+03 | **0** | 8.03e+03 | **0** | 8.26e+03 | **4.02e+02** | 2.02e+03 | **2.20e+03** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 3.76e-13 | **3.37e-32** | 3.73e-09 | **3.80e-06** | 5.41e-06 | **2.08e-05** | 2.23e-05 | <0.001 | W |
| Qing | 2.78e+05 | **1.38e+05** | 1.14e+07 | **1.96e+05** | 4.94e+08 | **1.90e+05** | 1.48e+09 | **2.80e+04** | <0.001 | L |
| Quintic | 2.34e+01 | 1.55e+02 | 3.70e+02 | 1.90e+02 | 7.97e+02 | 2.00e+02 | 1.40e+03 | 3.14e+01 | 0.651 | T |
| Rana ‡ | **-5.32e+04** | -2.41e+04 | **-5.03e+04** | -9.44e+03 | **-4.97e+04** | -1.20e+04 | **2.52e+03** | 5.37e+03 | <0.001 | W |
| Salomon ° | 1.53e+01 | **3.00e-01** | 2.48e+01 | **4.00e-01** | 2.45e+01 | **3.63e-01** | 3.03e+00 | **5.56e-02** | <0.001 | L |
| YaoLiu04 ° | 5.10e+00 | **2.70e-02** | 6.21e+00 | **2.14e-01** | 6.13e+00 | **2.87e-01** | 4.48e-01 | **2.17e-01** | <0.001 | L |
| Zacharov ° | 1.16e+03 | **2.60e+00** | 1.76e+03 | **1.21e+01** | 1.78e+03 | **1.16e+01** | 3.09e+02 | **6.46e+00** | <0.001 | L |
| ZeroSum ° | **0** | 1.09e+00 | **0** | 1.52e+00 | **1.00e-01** | 1.57e+00 | **3.05e-01** | 3.17e-01 | <0.001 | W |

*Tabla A169. Funciones matemáticas sin desplazar, D = 120, perfil 2000 × 25.*

| Problema | Mejor LCGWO | Mejor GWO | Med. LCGWO | Med. GWO | Media LCGWO | Media GWO | DE LCGWO | DE GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 3.14e-06 | **0** | 2.54e-04 | **0** | 3.15e-04 | **0** | 3.15e-04 | **0** | <0.001 | L |
| Ackley01 ° | 1.70e+01 | **0** | 1.82e+01 | **0** | 1.82e+01 | **0** | 6.42e-01 | **0** | <0.001 | L |
| Alpine01 ° | 3.96e+00 | **0** | 1.36e+01 | **8.86e-05** | 1.42e+01 | **5.19e-04** | 5.27e+00 | **1.04e-03** | <0.001 | L |
| Alpine02 ‡ | **-9.65e+40** | -9.59e+37 | **-6.25e+38** | -6.23e+33 | **-5.21e+39** | -1.02e+37 | **1.76e+40** | 2.70e+37 | <0.001 | W |
| Brown ° | 8.01e+00 | **0** | 4.55e+01 | **0** | 4.64e+01 | **0** | 2.47e+01 | **0** | <0.001 | L |
| ChungReynolds ° | 8.89e+05 | **0** | 3.73e+07 | **0** | 5.71e+07 | **0** | 5.77e+07 | **0** | <0.001 | L |
| Cigar ° | 8.81e+08 | **0** | 4.89e+09 | **0** | 5.16e+09 | **0** | 3.09e+09 | **0** | <0.001 | L |
| CosineMixture | **0** | 1.68e+01 | **0** | 2.15e+01 | **0** | 2.19e+01 | **0** | 2.57e+00 | <0.001 | W |
| Csendes ° | 1.05e-04 | **0** | 3.18e-02 | **0** | 8.59e-02 | **0** | 1.28e-01 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 6.93e-108 | 6.93e-108 | 1.000 | T |
| Deceptive | **2.98e-01** | 3.73e-01 | **3.89e-01** | 4.13e-01 | **3.87e-01** | 4.18e-01 | **4.04e-02** | 2.94e-02 | 0.005 | W |
| DeflectedCorrugatedSpring | 2.26e+01 | **1.57e+01** | 3.07e+01 | **2.26e+01** | 3.36e+01 | **2.12e+01** | 6.07e+00 | **3.55e+00** | <0.001 | L |
| DixonPrice | 1.75e+04 | **6.67e-01** | 1.43e+05 | **6.67e-01** | 2.86e+05 | **6.67e-01** | 3.13e+05 | **9.58e-07** | <0.001 | L |
| DropWave ° | -1.25e-02 | **-7.86e-01** | -8.61e-03 | **-6.19e-01** | -9.08e-03 | **-6.87e-01** | 1.64e-03 | **9.16e-02** | <0.001 | L |
| EggHolder ‡ | **-5.84e+04** | -4.29e+04 | **-4.64e+04** | -3.54e+04 | **-4.73e+04** | -3.16e+04 | **4.24e+03** | 9.16e+03 | <0.001 | W |
| Exponential ° | 9.62e-02 | **0** | 2.80e-01 | **0** | 2.76e-01 | **0** | 1.19e-01 | **0** | <0.001 | L |
| Griewank ° | 1.08e+00 | **0** | 2.68e+00 | **0** | 2.77e+00 | **1.53e-03** | 9.98e-01 | **4.78e-03** | <0.001 | L |
| Infinity ° | 1.05e-04 | **0** | 3.18e-02 | **0** | 8.59e-02 | **0** | 1.28e-01 | **0** | <0.001 | L |
| Levy03 | 5.70e+00 | **4.82e+00** | 1.73e+01 | **6.64e+00** | 2.15e+01 | **6.72e+00** | 1.28e+01 | **1.30e+00** | <0.001 | L |
| Mishra01 | **0** | 1.77e+18 | **7.00e+00** | 1.36e+25 | **7.02e+04** | 1.15e+32 | **3.83e+05** | 5.57e+32 | <0.001 | W |
| Mishra02 | **2.84e-07** | 5.67e+16 | **6.20e+01** | 7.32e+25 | **4.33e+03** | 4.39e+33 | **2.14e+04** | 1.31e+34 | <0.001 | W |
| Mishra11 ° | **0** | 0 | **0** | 6.05e-08 | **6.76e-08** | 3.83e-07 | **2.06e-07** | 8.87e-07 | <0.001 | W |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 3.85e+03 | **0** | 5.33e+03 | **0** | 5.94e+03 | **0** | 1.89e+03 | **0** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 9.35e-11 | **1.87e-32** | 4.92e-09 | **4.46e-06** | 6.07e-06 | **2.45e-05** | 2.79e-05 | <0.001 | W |
| Qing | 2.99e+08 | **1.80e+05** | 4.77e+09 | **2.41e+05** | 8.10e+09 | **2.42e+05** | 1.28e+10 | **3.49e+04** | <0.001 | L |
| Quintic | 1.02e+02 | **1.86e+02** | 7.04e+03 | **2.29e+02** | 9.05e+03 | **2.27e+02** | 9.79e+03 | **2.59e+01** | <0.001 | L |
| Rana ‡ | **-4.68e+04** | -2.28e+04 | **-4.24e+04** | -9.10e+03 | **-4.26e+04** | -1.16e+04 | **2.65e+03** | 5.24e+03 | <0.001 | W |
| Salomon ° | 2.80e+01 | **2.00e-01** | 3.24e+01 | **3.00e-01** | 3.32e+01 | **3.10e-01** | 3.04e+00 | **4.81e-02** | <0.001 | L |
| YaoLiu04 ° | 5.58e+00 | **2.25e-03** | 7.04e+00 | **4.19e-02** | 7.02e+00 | **1.10e-01** | 6.33e-01 | **1.45e-01** | <0.001 | L |
| Zacharov ° | 1.34e+03 | **2.72e-01** | 1.98e+03 | **1.39e+00** | 1.95e+03 | **1.97e+00** | 3.24e+02 | **2.33e+00** | <0.001 | L |
| ZeroSum ° | **0** | 1.07e+00 | **0** | 1.44e+00 | **2.47e-01** | 1.54e+00 | **8.45e-01** | 3.22e-01 | <0.001 | W |

*Tabla A170. Funciones matemáticas sin desplazar, D = 120, perfil 5000 × 10.*

### Problemas de ingeniería

30 corridas por algoritmo, 50,000 evaluaciones, las mismas semillas (1000-1029) para ambos algoritmos; los perfiles son épocas × población. LCGWO es el algoritmo estudiado y GWO la base. $p_\mathrm{Holm}$: prueba de suma de rangos de Wilcoxon (Mann-Whitney U), bilateral, sobre el valor final de las 30 corridas de cada algoritmo, ajustada por Holm dentro de suite, dimensión y perfil (en ingeniería, dentro de cada dimensión del problema); resultado W, T, L desde el lado de LCGWO con α = 0.05. La **negrita** marca todas las celdas de un brazo solo cuando ese brazo es significativamente mejor (resultado W: LCGWO; L: GWO); los empates no llevan negrita. Valores que se imprimen iguales pueden diferir más allá de las tres cifras mostradas. Fact.: corridas con violación total CV $\le 10^{-6}$ (%). CV: violación total media sobre las 30 corridas. Media: media del valor final que compara la prueba (objetivo penalizado por violación). Med. fact.: objetivo mediano sobre las corridas factibles ('–' si ninguna es factible).

| Problema | Fact. LCGWO | Fact. GWO | CV LCGWO | CV GWO | Media LCGWO | Media GWO | Med. fact. LCGWO | Med. fact. GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| BPSP | 0 | **0** | 4.53e+01 | **4.09e+01** | 4.53e+09 | **4.09e+09** | – | **–** | 0.017 | L |
| CCSDP | 100 | 100 | 0 | 0 | 1.29e-02 | 1.28e-02 | 1.27e-02 | 1.28e-02 | 0.307 | T |
| HENDC1P | **0** | 0 | **4.18e+02** | 2.62e+04 | **4.18e+10** | 2.62e+12 | **–** | – | <0.001 | W |
| HENDC2P | **0** | 0 | **1.32e+04** | 7.15e+04 | **1.32e+12** | 7.15e+12 | **–** | – | <0.001 | W |
| HPP | 0 | 0 | 5.46e+00 | 7.26e-01 | 5.46e+08 | 7.25e+07 | – | – | 0.402 | T |
| MDCBDP | **100** | 100 | **0** | 0 | **2.35e-01** | 2.35e-01 | **2.35e-01** | 2.35e-01 | <0.001 | W |
| MPBP | 100 | **100** | 0 | **0** | 4.44e+04 | **3.96e+04** | 4.47e+04 | **3.93e+04** | <0.001 | L |
| ODIRSP | **90** | 93 | **9.69e-02** | 6.66e-02 | **9.69e+06** | 6.66e+06 | **3.95e-01** | 3.05e+00 | <0.001 | W |
| OOAUP | 50 | 47 | 1.20e+00 | 1.58e+01 | 1.20e+08 | 1.58e+09 | -3.18e+03 | -3.44e+03 | 0.355 | T |
| PGTDOP | 100 | 100 | 0 | 0 | 5.35e-01 | 5.34e-01 | 5.32e-01 | 5.33e-01 | 0.598 | T |
| PINBNSP | 0 | **0** | 9.65e+01 | **7.77e+01** | 9.65e+09 | **7.77e+09** | – | **–** | <0.001 | L |
| PS01P | **100** | 100 | **0** | 0 | **2.00e+00** | 2.00e+00 | **2.00e+00** | 2.00e+00 | <0.001 | W |
| PS02P | 100 | 100 | 0 | 0 | 3.61e+00 | 3.63e+00 | 3.57e+00 | 3.57e+00 | 0.299 | T |
| PSADP | 3 | 3 | 5.26e-05 | 5.51e-05 | 2.61e+00 | 2.62e+00 | 2.59e+00 | 2.62e+00 | 0.589 | T |
| PVDP | 100 | **100** | 0 | **0** | 6.31e+03 | **6.15e+03** | 6.37e+03 | **6.09e+03** | 0.005 | L |
| RNDP | **0** | 7 | **2.70e-04** | 2.09e-03 | **2.01e+03** | 1.86e+05 | **–** | 0 | <0.001 | W |
| RobotGripperProblem | **0** | 0 | **1.33e-04** | 8.03e-04 | **1.70e+01** | 5.34e+04 | **–** | – | <0.001 | W |
| SCPP | **0** | 0 | **1.33e-04** | 8.03e-04 | **1.70e+01** | 5.34e+04 | **–** | – | <0.001 | W |
| TBTDP | **100** | 100 | **0** | 0 | **2.64e+02** | 2.64e+02 | **2.64e+02** | 2.64e+02 | <0.001 | W |
| WBDP | **100** | 100 | **0** | 0 | **1.68e+00** | 1.69e+00 | **1.68e+00** | 1.69e+00 | <0.001 | W |
| WMSRP | **100** | 100 | **0** | 0 | **3.00e+03** | 3.03e+03 | **3.00e+03** | 3.03e+03 | <0.001 | W |

*Tabla A171. Problemas de ingeniería, dimensión propia, perfil 10 × 5000.*

| Problema | Fact. LCGWO | Fact. GWO | CV LCGWO | CV GWO | Media LCGWO | Media GWO | Med. fact. LCGWO | Med. fact. GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| BPSP | 0 | 0 | 3.58e+01 | 3.63e+01 | 3.58e+09 | 3.63e+09 | – | – | 0.569 | T |
| CCSDP | 100 | **100** | 0 | **0** | 1.30e-02 | **1.28e-02** | 1.29e-02 | **1.27e-02** | 0.039 | L |
| HENDC1P | **0** | 0 | **5.32e+01** | 1.76e+04 | **5.32e+09** | 1.76e+12 | **–** | – | <0.001 | W |
| HENDC2P | **0** | 0 | **2.14e+02** | 4.34e+04 | **2.14e+10** | 4.34e+12 | **–** | – | <0.001 | W |
| HPP | 3 | 0 | 1.25e+00 | 1.38e-01 | 1.25e+08 | 1.38e+07 | 0 | – | 0.791 | T |
| MDCBDP | **100** | 100 | **0** | 0 | **2.35e-01** | 2.35e-01 | **2.35e-01** | 2.35e-01 | <0.001 | W |
| MPBP | 100 | **100** | 2.03e-09 | **0** | 4.26e+04 | **3.90e+04** | 4.32e+04 | **3.89e+04** | <0.001 | L |
| ODIRSP | **93** | 93 | **6.46e-02** | 6.46e-02 | **6.46e+06** | 6.46e+06 | **3.47e-02** | 4.40e-02 | 0.022 | W |
| OOAUP | 87 | 87 | 7.41e-01 | 4.37e-01 | 7.41e+07 | 4.37e+07 | -3.30e+03 | -3.92e+03 | 0.224 | T |
| PGTDOP | 100 | 100 | 0 | 0 | 5.35e-01 | 5.35e-01 | 5.32e-01 | 5.34e-01 | 0.935 | T |
| PINBNSP | 0 | **0** | 6.54e+01 | **5.50e+01** | 6.54e+09 | **5.50e+09** | – | **–** | <0.001 | L |
| PS01P | **100** | 100 | **0** | 0 | **2.00e+00** | 2.00e+00 | **2.00e+00** | 2.00e+00 | <0.001 | W |
| PS02P | 100 | 100 | 0 | 0 | 3.62e+00 | 3.63e+00 | 3.58e+00 | 3.56e+00 | 0.706 | T |
| PSADP | **3** | 0 | **6.36e-05** | 4.49e-05 | **2.56e+00** | 2.63e+00 | **2.63e+00** | – | <0.001 | W |
| PVDP | 100 | **100** | 0 | **0** | 6.29e+03 | **6.09e+03** | 6.09e+03 | **6.07e+03** | 0.002 | L |
| RNDP | **0** | 0 | **2.93e-04** | 8.00e-04 | **-1.98e-01** | 5.42e+04 | **–** | – | <0.001 | W |
| RobotGripperProblem | **0** | 0 | **2.84e-04** | 3.98e-04 | **1.69e+01** | 1.74e+04 | **–** | – | <0.001 | W |
| SCPP | **0** | 0 | **2.84e-04** | 3.98e-04 | **1.69e+01** | 1.74e+04 | **–** | – | <0.001 | W |
| TBTDP | **100** | 100 | **0** | 0 | **2.64e+02** | 2.64e+02 | **2.64e+02** | 2.64e+02 | <0.001 | W |
| WBDP | **100** | 100 | **0** | 0 | **1.67e+00** | 1.68e+00 | **1.67e+00** | 1.68e+00 | <0.001 | W |
| WMSRP | **100** | 100 | **0** | 0 | **2.99e+03** | 3.02e+03 | **2.99e+03** | 3.02e+03 | <0.001 | W |

*Tabla A172. Problemas de ingeniería, dimensión propia, perfil 25 × 2000.*

| Problema | Fact. LCGWO | Fact. GWO | CV LCGWO | CV GWO | Media LCGWO | Media GWO | Med. fact. LCGWO | Med. fact. GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| BPSP | 0 | 0 | 3.15e+01 | 3.35e+01 | 3.15e+09 | 3.35e+09 | – | – | 0.559 | T |
| CCSDP | 100 | **100** | 0 | **0** | 1.29e-02 | **1.27e-02** | 1.28e-02 | **1.27e-02** | 0.006 | L |
| HENDC1P | **0** | 0 | **1.52e+01** | 1.18e+04 | **1.52e+09** | 1.18e+12 | **–** | – | <0.001 | W |
| HENDC2P | **0** | 0 | **2.28e+00** | 2.66e+04 | **2.30e+08** | 2.66e+12 | **–** | – | <0.001 | W |
| HPP | **13** | 0 | **1.24e+00** | 1.08e-01 | **1.24e+08** | 1.08e+07 | **0** | – | 0.006 | W |
| MDCBDP | **100** | 100 | **0** | 0 | **2.35e-01** | 2.35e-01 | **2.35e-01** | 2.35e-01 | <0.001 | W |
| MPBP | 100 | **100** | 0 | **0** | 4.18e+04 | **3.88e+04** | 4.24e+04 | **3.88e+04** | <0.001 | L |
| ODIRSP | 97 | 87 | 3.23e-02 | 1.29e-01 | 3.23e+06 | 1.29e+07 | 3.83e-02 | 3.59e-02 | 0.234 | T |
| OOAUP | 97 | 77 | 1.55e-01 | 9.83e-01 | 1.55e+07 | 9.83e+07 | -3.88e+03 | -4.31e+03 | 0.900 | T |
| PGTDOP | 100 | 100 | 0 | 0 | 5.33e-01 | 5.35e-01 | 5.31e-01 | 5.36e-01 | 0.477 | T |
| PINBNSP | 0 | **0** | 5.74e+01 | **4.93e+01** | 5.74e+09 | **4.93e+09** | – | **–** | 0.011 | L |
| PS01P | **100** | 100 | **0** | 0 | **2.00e+00** | 2.00e+00 | **2.00e+00** | 2.00e+00 | <0.001 | W |
| PS02P | 100 | 100 | 0 | 0 | 3.59e+00 | 3.73e+00 | 3.58e+00 | 3.56e+00 | 0.175 | T |
| PSADP | **0** | 0 | **8.02e-05** | 5.05e-05 | **2.56e+00** | 2.61e+00 | **–** | – | <0.001 | W |
| PVDP | 100 | **100** | 0 | **0** | 6.33e+03 | **6.15e+03** | 6.37e+03 | **6.06e+03** | <0.001 | L |
| RNDP | **0** | 0 | **3.09e-04** | 4.37e-04 | **-3.04e-01** | 1.97e+04 | **–** | – | <0.001 | W |
| RobotGripperProblem | **0** | 0 | **2.91e-04** | 2.30e-04 | **1.69e+01** | 3.97e+03 | **–** | – | <0.001 | W |
| SCPP | **0** | 0 | **2.91e-04** | 2.30e-04 | **1.69e+01** | 3.97e+03 | **–** | – | <0.001 | W |
| TBTDP | **100** | 100 | **0** | 0 | **2.64e+02** | 2.64e+02 | **2.64e+02** | 2.64e+02 | <0.001 | W |
| WBDP | **100** | 100 | **0** | 0 | **1.67e+00** | 1.68e+00 | **1.67e+00** | 1.67e+00 | <0.001 | W |
| WMSRP | **100** | 100 | **0** | 0 | **2.99e+03** | 3.01e+03 | **2.99e+03** | 3.01e+03 | <0.001 | W |

*Tabla A173. Problemas de ingeniería, dimensión propia, perfil 50 × 1000.*

| Problema | Fact. LCGWO | Fact. GWO | CV LCGWO | CV GWO | Media LCGWO | Media GWO | Med. fact. LCGWO | Med. fact. GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| BPSP | **0** | 0 | **2.64e+01** | 3.46e+01 | **2.64e+09** | 3.46e+09 | **–** | – | <0.001 | W |
| CCSDP | 100 | **100** | 0 | **0** | 1.29e-02 | **1.27e-02** | 1.28e-02 | **1.27e-02** | 0.035 | L |
| HENDC1P | **0** | 0 | **2.17e+01** | 9.55e+03 | **2.17e+09** | 9.55e+11 | **–** | – | <0.001 | W |
| HENDC2P | **0** | 0 | **3.33e+03** | 1.72e+04 | **3.33e+11** | 1.72e+12 | **–** | – | <0.001 | W |
| HPP | **10** | 7 | **2.46e-01** | 8.09e-02 | **2.46e+07** | 8.06e+06 | **1.00e+02** | 5.00e+01 | <0.001 | W |
| MDCBDP | **100** | 100 | **0** | 0 | **2.35e-01** | 2.35e-01 | **2.35e-01** | 2.35e-01 | <0.001 | W |
| MPBP | 100 | **100** | 1.60e-11 | **0** | 4.12e+04 | **3.88e+04** | 4.20e+04 | **3.87e+04** | <0.001 | L |
| ODIRSP | 87 | 90 | 1.29e-01 | 9.69e-02 | 1.29e+07 | 9.69e+06 | 3.23e-02 | 3.67e-02 | 0.141 | T |
| OOAUP | 100 | 87 | 0 | 2.35e-01 | -2.04e+03 | 2.35e+07 | -3.72e+03 | -4.32e+03 | 0.196 | T |
| PGTDOP | 100 | 100 | 0 | 0 | 5.33e-01 | 5.33e-01 | 5.31e-01 | 5.30e-01 | 0.917 | T |
| PINBNSP | 0 | 0 | 5.31e+01 | 4.79e+01 | 5.31e+09 | 4.79e+09 | – | – | 0.052 | T |
| PS01P | **100** | 100 | **0** | 0 | **2.00e+00** | 2.00e+00 | **2.00e+00** | 2.00e+00 | <0.001 | W |
| PS02P | **100** | 100 | **0** | 0 | **3.64e+00** | 3.81e+00 | **3.58e+00** | 3.90e+00 | 0.035 | W |
| PSADP | **0** | 3 | **8.51e-05** | 4.89e-05 | **2.56e+00** | 2.61e+00 | **–** | 2.56e+00 | <0.001 | W |
| PVDP | 100 | **100** | 0 | **0** | 6.43e+03 | **6.07e+03** | 6.41e+03 | **6.06e+03** | <0.001 | L |
| RNDP | **0** | 0 | **3.54e-04** | 4.43e-04 | **-3.06e-01** | 2.04e+04 | **–** | – | <0.001 | W |
| RobotGripperProblem | **0** | 0 | **2.94e-04** | 1.75e-04 | **1.69e+01** | 1.41e+03 | **–** | – | <0.001 | W |
| SCPP | **0** | 0 | **2.94e-04** | 1.75e-04 | **1.69e+01** | 1.41e+03 | **–** | – | <0.001 | W |
| TBTDP | **100** | 100 | **0** | 0 | **2.64e+02** | 2.64e+02 | **2.64e+02** | 2.64e+02 | <0.001 | W |
| WBDP | **100** | 100 | **0** | 0 | **1.67e+00** | 1.67e+00 | **1.67e+00** | 1.67e+00 | <0.001 | W |
| WMSRP | **100** | 100 | **0** | 0 | **2.99e+03** | 3.01e+03 | **2.99e+03** | 3.01e+03 | <0.001 | W |

*Tabla A174. Problemas de ingeniería, dimensión propia, perfil 100 × 500.*

| Problema | Fact. LCGWO | Fact. GWO | CV LCGWO | CV GWO | Media LCGWO | Media GWO | Med. fact. LCGWO | Med. fact. GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| BPSP | **0** | 0 | **2.15e+01** | 3.64e+01 | **2.15e+09** | 3.64e+09 | **–** | – | <0.001 | W |
| CCSDP | 100 | **100** | 0 | **0** | 1.33e-02 | **1.27e-02** | 1.28e-02 | **1.27e-02** | 0.030 | L |
| HENDC1P | **0** | 0 | **2.29e+01** | 9.29e+03 | **2.29e+09** | 9.29e+11 | **–** | – | <0.001 | W |
| HENDC2P | **0** | 0 | **4.41e-04** | 1.32e+04 | **6.09e+05** | 1.32e+12 | **–** | – | <0.001 | W |
| HPP | **20** | 7 | **9.17e-01** | 2.33e-02 | **9.16e+07** | 2.31e+06 | **0** | 5.00e+01 | <0.001 | W |
| MDCBDP | **100** | 100 | **0** | 0 | **2.35e-01** | 2.35e-01 | **2.35e-01** | 2.35e-01 | <0.001 | W |
| MPBP | 100 | **100** | 1.18e-16 | **0** | 4.21e+04 | **3.88e+04** | 4.23e+04 | **3.86e+04** | <0.001 | L |
| ODIRSP | 87 | 97 | 1.29e-01 | 3.23e-02 | 1.29e+07 | 3.23e+06 | 3.43e-02 | 4.27e-02 | 0.663 | T |
| OOAUP | 100 | 87 | 0 | 1.79e-01 | -3.23e+03 | 1.79e+07 | -4.42e+03 | -4.40e+03 | 0.965 | T |
| PGTDOP | 100 | 100 | 0 | 0 | 5.38e-01 | 5.36e-01 | 5.38e-01 | 5.36e-01 | 0.173 | T |
| PINBNSP | 0 | 0 | 4.50e+01 | 4.81e+01 | 4.50e+09 | 4.81e+09 | – | – | 0.252 | T |
| PS01P | **100** | 100 | **0** | 0 | **2.00e+00** | 2.00e+00 | **2.00e+00** | 2.00e+00 | <0.001 | W |
| PS02P | 100 | 100 | 0 | 0 | 3.72e+00 | 3.83e+00 | 3.64e+00 | 3.88e+00 | 0.965 | T |
| PSADP | **0** | 3 | **9.56e-05** | 5.36e-05 | **2.56e+00** | 2.59e+00 | **–** | 2.56e+00 | <0.001 | W |
| PVDP | 100 | **100** | 0 | **0** | 6.53e+03 | **6.07e+03** | 6.41e+03 | **6.06e+03** | <0.001 | L |
| RNDP | **0** | 0 | **3.80e-04** | 2.99e-04 | **-3.17e-01** | 6.78e+03 | **–** | – | <0.001 | W |
| RobotGripperProblem | **0** | 0 | **2.95e-04** | 1.55e-04 | **1.68e+01** | 1.65e+02 | **–** | – | <0.001 | W |
| SCPP | **0** | 0 | **2.95e-04** | 1.55e-04 | **1.68e+01** | 1.65e+02 | **–** | – | <0.001 | W |
| TBTDP | **100** | 100 | **0** | 0 | **2.64e+02** | 2.64e+02 | **2.64e+02** | 2.64e+02 | <0.001 | W |
| WBDP | **100** | 100 | **0** | 0 | **1.67e+00** | 1.67e+00 | **1.67e+00** | 1.67e+00 | <0.001 | W |
| WMSRP | **100** | 100 | **0** | 0 | **2.99e+03** | 3.01e+03 | **2.99e+03** | 3.01e+03 | <0.001 | W |

*Tabla A175. Problemas de ingeniería, dimensión propia, perfil 200 × 250.*

| Problema | Fact. LCGWO | Fact. GWO | CV LCGWO | CV GWO | Media LCGWO | Media GWO | Med. fact. LCGWO | Med. fact. GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| BPSP | **0** | 0 | **2.23e+01** | 3.71e+01 | **2.23e+09** | 3.71e+09 | **–** | – | <0.001 | W |
| CCSDP | 100 | **100** | 0 | **0** | 1.32e-02 | **1.27e-02** | 1.31e-02 | **1.27e-02** | <0.001 | L |
| HENDC1P | **0** | 0 | **9.18e+00** | 7.64e+04 | **9.17e+08** | 7.64e+12 | **–** | – | <0.001 | W |
| HENDC2P | **0** | 0 | **4.53e-04** | 9.93e+03 | **6.09e+05** | 9.93e+11 | **–** | – | <0.001 | W |
| HPP | **17** | 10 | **1.58e+00** | 1.96e-01 | **1.58e+08** | 1.96e+07 | **0** | 1.00e+02 | 0.045 | W |
| MDCBDP | **100** | 100 | **0** | 0 | **2.35e-01** | 2.35e-01 | **2.35e-01** | 2.35e-01 | <0.001 | W |
| MPBP | 100 | **100** | 0 | **0** | 4.17e+04 | **3.86e+04** | 4.23e+04 | **3.86e+04** | <0.001 | L |
| ODIRSP | 90 | **90** | 9.69e-02 | **9.69e-02** | 9.69e+06 | **9.69e+06** | 6.51e-02 | **3.94e-02** | <0.001 | L |
| OOAUP | 93 | 80 | 1.83e-01 | 8.18e-01 | 1.83e+07 | 8.18e+07 | -4.42e+03 | -4.35e+03 | 0.504 | T |
| PGTDOP | 100 | 100 | 0 | 0 | 5.36e-01 | 5.35e-01 | 5.34e-01 | 5.37e-01 | 0.738 | T |
| PINBNSP | 0 | 0 | 4.77e+01 | 4.87e+01 | 4.77e+09 | 4.87e+09 | – | – | 0.145 | T |
| PS01P | **100** | 100 | **0** | 0 | **2.00e+00** | 2.00e+00 | **2.00e+00** | 2.00e+00 | <0.001 | W |
| PS02P | 100 | 100 | 0 | 0 | 3.72e+00 | 3.81e+00 | 3.64e+00 | 3.90e+00 | 0.504 | T |
| PSADP | **0** | 0 | **9.90e-05** | 6.17e-05 | **2.56e+00** | 2.58e+00 | **–** | – | <0.001 | W |
| PVDP | 100 | **100** | 0 | **0** | 6.46e+03 | **6.08e+03** | 6.41e+03 | **6.06e+03** | <0.001 | L |
| RNDP | **0** | 7 | **3.64e-04** | 3.23e-04 | **-2.84e-01** | 1.14e+04 | **–** | 0 | <0.001 | W |
| RobotGripperProblem | **0** | 0 | **2.86e-04** | 1.24e-04 | **1.69e+01** | 5.41e+01 | **–** | – | <0.001 | W |
| SCPP | **0** | 0 | **2.86e-04** | 1.24e-04 | **1.69e+01** | 5.41e+01 | **–** | – | <0.001 | W |
| TBTDP | **100** | 100 | **0** | 0 | **2.64e+02** | 2.64e+02 | **2.64e+02** | 2.64e+02 | <0.001 | W |
| WBDP | **100** | 100 | **0** | 0 | **1.67e+00** | 1.67e+00 | **1.67e+00** | 1.67e+00 | <0.001 | W |
| WMSRP | **100** | 100 | **0** | 0 | **2.99e+03** | 3.01e+03 | **2.99e+03** | 3.01e+03 | <0.001 | W |

*Tabla A176. Problemas de ingeniería, dimensión propia, perfil 250 × 200.*

| Problema | Fact. LCGWO | Fact. GWO | CV LCGWO | CV GWO | Media LCGWO | Media GWO | Med. fact. LCGWO | Med. fact. GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| BPSP | **0** | 0 | **2.06e+01** | 3.31e+01 | **2.06e+09** | 3.31e+09 | **–** | – | <0.001 | W |
| CCSDP | 100 | **100** | 0 | **0** | 1.34e-02 | **1.27e-02** | 1.32e-02 | **1.27e-02** | <0.001 | L |
| HENDC1P | **0** | 0 | **6.67e+04** | 7.02e+04 | **6.67e+12** | 7.02e+12 | **–** | – | <0.001 | W |
| HENDC2P | **0** | 0 | **6.03e+03** | 3.40e+04 | **6.03e+11** | 3.40e+12 | **–** | – | <0.001 | W |
| HPP | **13** | 10 | **7.09e-01** | 1.94e-01 | **7.08e+07** | 1.94e+07 | **1.00e+02** | 1.00e+02 | <0.001 | W |
| MDCBDP | **100** | 100 | **0** | 0 | **2.35e-01** | 2.35e-01 | **2.35e-01** | 2.35e-01 | <0.001 | W |
| MPBP | 100 | **100** | 0 | **0** | 4.20e+04 | **3.86e+04** | 4.20e+04 | **3.86e+04** | <0.001 | L |
| ODIRSP | 83 | **97** | 1.61e-01 | **3.23e-02** | 1.61e+07 | **3.23e+06** | 6.17e-02 | **4.52e-02** | 0.017 | L |
| OOAUP | 93 | 73 | 1.86e-01 | 3.05e+00 | 1.86e+07 | 3.05e+08 | -3.72e+03 | -4.47e+03 | 0.150 | T |
| PGTDOP | 100 | **100** | 0 | **0** | 5.43e-01 | **5.33e-01** | 5.42e-01 | **5.34e-01** | <0.001 | L |
| PINBNSP | 0 | 0 | 4.40e+01 | 4.74e+01 | 4.40e+09 | 4.74e+09 | – | – | 0.212 | T |
| PS01P | **100** | 100 | **0** | 0 | **2.00e+00** | 2.00e+00 | **2.00e+00** | 2.00e+00 | <0.001 | W |
| PS02P | 100 | 100 | 0 | 0 | 3.75e+00 | 3.92e+00 | 3.64e+00 | 3.90e+00 | 0.227 | T |
| PSADP | **0** | 3 | **9.50e-05** | 5.31e-05 | **2.56e+00** | 2.62e+00 | **–** | 2.68e+00 | <0.001 | W |
| PVDP | 100 | **100** | 0 | **0** | 6.40e+03 | **6.09e+03** | 6.41e+03 | **6.06e+03** | <0.001 | L |
| RNDP | **0** | 3 | **3.70e-04** | 2.19e-04 | **-2.95e-01** | 2.89e+03 | **–** | 0 | <0.001 | W |
| RobotGripperProblem | **0** | 0 | **2.97e-04** | 1.53e-04 | **1.68e+01** | 1.77e+01 | **–** | – | <0.001 | W |
| SCPP | **0** | 0 | **2.97e-04** | 1.53e-04 | **1.68e+01** | 1.77e+01 | **–** | – | <0.001 | W |
| TBTDP | **100** | 100 | **0** | 0 | **2.64e+02** | 2.64e+02 | **2.64e+02** | 2.64e+02 | <0.001 | W |
| WBDP | 100 | 100 | 0 | 0 | 1.75e+00 | 1.67e+00 | 1.67e+00 | 1.67e+00 | 0.438 | T |
| WMSRP | **100** | 100 | **0** | 0 | **2.99e+03** | 3.01e+03 | **2.99e+03** | 3.01e+03 | <0.001 | W |

*Tabla A177. Problemas de ingeniería, dimensión propia, perfil 500 × 100.*

| Problema | Fact. LCGWO | Fact. GWO | CV LCGWO | CV GWO | Media LCGWO | Media GWO | Med. fact. LCGWO | Med. fact. GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| BPSP | **0** | 0 | **2.07e+01** | 3.49e+01 | **2.07e+09** | 3.49e+09 | **–** | – | <0.001 | W |
| CCSDP | 100 | **100** | 0 | **0** | 1.44e-02 | **1.27e-02** | 1.35e-02 | **1.27e-02** | <0.001 | L |
| HENDC1P | **0** | 0 | **4.46e+00** | 2.72e+05 | **4.46e+08** | 2.72e+13 | **–** | – | <0.001 | W |
| HENDC2P | **0** | 0 | **4.76e-04** | 3.09e+04 | **6.09e+05** | 3.09e+12 | **–** | – | <0.001 | W |
| HPP | 3 | 3 | 1.61e+00 | 3.13e-02 | 1.61e+08 | 3.10e+06 | 1.00e+02 | 1.00e+02 | 0.079 | T |
| MDCBDP | **100** | 100 | **0** | 0 | **2.35e-01** | 2.35e-01 | **2.35e-01** | 2.35e-01 | <0.001 | W |
| MPBP | 100 | **100** | 0 | **0** | 4.20e+04 | **3.86e+04** | 4.20e+04 | **3.86e+04** | <0.001 | L |
| ODIRSP | 90 | **93** | 9.69e-02 | **6.46e-02** | 9.69e+06 | **6.46e+06** | 6.89e-02 | **4.30e-02** | 0.002 | L |
| OOAUP | 90 | **80** | 3.14e-01 | **6.48e-01** | 3.14e+07 | **6.48e+07** | -3.72e+03 | **-4.48e+03** | 0.015 | L |
| PGTDOP | 100 | **100** | 0 | **0** | 5.87e-01 | **5.35e-01** | 5.41e-01 | **5.36e-01** | 0.008 | L |
| PINBNSP | 0 | 0 | 4.44e+01 | 5.00e+01 | 4.44e+09 | 5.00e+09 | – | – | 0.223 | T |
| PS01P | **100** | 100 | **0** | 0 | **2.02e+00** | 2.02e+00 | **2.00e+00** | 2.00e+00 | <0.001 | W |
| PS02P | **100** | 100 | **0** | 0 | **4.19e+00** | 4.79e+00 | **3.90e+00** | 4.41e+00 | 0.004 | W |
| PSADP | **0** | 0 | **9.90e-05** | 5.24e-05 | **2.56e+00** | 2.61e+00 | **–** | – | <0.001 | W |
| PVDP | 100 | **100** | 0 | **0** | 6.53e+03 | **6.08e+03** | 6.41e+03 | **6.06e+03** | <0.001 | L |
| RNDP | **3** | 7 | **3.76e-04** | 2.32e-04 | **-3.14e-01** | 3.68e+03 | **0** | 0 | <0.001 | W |
| RobotGripperProblem | **0** | 0 | **2.97e-04** | 1.35e-04 | **1.69e+01** | 1.77e+01 | **–** | – | <0.001 | W |
| SCPP | **0** | 0 | **2.97e-04** | 1.35e-04 | **1.69e+01** | 1.77e+01 | **–** | – | <0.001 | W |
| TBTDP | 100 | 100 | 0 | 0 | 2.64e+02 | 2.64e+02 | 2.64e+02 | 2.64e+02 | 0.112 | T |
| WBDP | 100 | 100 | 0 | 0 | 1.80e+00 | 1.67e+00 | 1.70e+00 | 1.67e+00 | 0.171 | T |
| WMSRP | **100** | 100 | **0** | 0 | **3.00e+03** | 3.00e+03 | **2.99e+03** | 3.00e+03 | <0.001 | W |

*Tabla A178. Problemas de ingeniería, dimensión propia, perfil 1000 × 50.*

| Problema | Fact. LCGWO | Fact. GWO | CV LCGWO | CV GWO | Media LCGWO | Media GWO | Med. fact. LCGWO | Med. fact. GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| BPSP | **0** | 0 | **2.16e+01** | 3.72e+01 | **2.16e+09** | 3.72e+09 | **–** | – | <0.001 | W |
| CCSDP | 100 | **100** | 0 | **0** | 1.43e-02 | **1.27e-02** | 1.34e-02 | **1.27e-02** | <0.001 | L |
| HENDC1P | **0** | 0 | **6.67e+04** | 2.75e+05 | **6.67e+12** | 2.75e+13 | **–** | – | <0.001 | W |
| HENDC2P | **0** | 0 | **1.98e+04** | 1.63e+05 | **1.98e+12** | 1.63e+13 | **–** | – | <0.001 | W |
| HPP | 17 | 7 | 4.61e-01 | 1.68e-02 | 4.60e+07 | 1.66e+06 | 0 | 5.00e+01 | 0.842 | T |
| MDCBDP | **100** | 100 | **0** | 0 | **2.35e-01** | 2.35e-01 | **2.35e-01** | 2.35e-01 | <0.001 | W |
| MPBP | 100 | **100** | 0 | **0** | 4.24e+04 | **3.86e+04** | 4.19e+04 | **3.86e+04** | <0.001 | L |
| ODIRSP | 67 | **93** | 3.23e-01 | **6.46e-02** | 3.23e+07 | **6.46e+06** | 1.01e-01 | **4.42e-02** | <0.001 | L |
| OOAUP | 67 | 60 | 1.49e+00 | 1.02e+00 | 1.49e+08 | 1.02e+08 | -4.36e+03 | -4.51e+03 | 0.155 | T |
| PGTDOP | 100 | **100** | 0 | **0** | 6.66e-01 | **5.35e-01** | 5.47e-01 | **5.34e-01** | <0.001 | L |
| PINBNSP | **0** | 0 | **3.86e+01** | 5.46e+01 | **3.86e+09** | 5.46e+09 | **–** | – | 0.002 | W |
| PS01P | **100** | 100 | **0** | 0 | **2.08e+00** | 2.02e+00 | **2.00e+00** | 2.00e+00 | 0.007 | W |
| PS02P | 100 | 100 | 0 | 0 | 4.66e+00 | 4.58e+00 | 4.00e+00 | 3.90e+00 | 0.155 | T |
| PSADP | **0** | 0 | **9.78e-05** | 6.28e-05 | **2.56e+00** | 2.59e+00 | **–** | – | <0.001 | W |
| PVDP | 100 | **100** | 0 | **0** | 6.71e+03 | **6.13e+03** | 6.59e+03 | **6.06e+03** | <0.001 | L |
| RNDP | **0** | 3 | **3.94e-04** | 2.13e-04 | **-3.28e-01** | 3.14e+03 | **–** | 0 | <0.001 | W |
| RobotGripperProblem | **0** | 0 | **2.97e-04** | 1.23e-04 | **1.69e+01** | 1.76e+01 | **–** | – | <0.001 | W |
| SCPP | **0** | 0 | **2.97e-04** | 1.23e-04 | **1.69e+01** | 1.76e+01 | **–** | – | <0.001 | W |
| TBTDP | 100 | **100** | 0 | **0** | 2.65e+02 | **2.64e+02** | 2.64e+02 | **2.64e+02** | 0.005 | L |
| WBDP | 100 | **100** | 0 | **0** | 1.94e+00 | **1.67e+00** | 1.81e+00 | **1.67e+00** | 0.013 | L |
| WMSRP | **100** | 100 | **0** | 0 | **3.00e+03** | 3.00e+03 | **2.99e+03** | 3.00e+03 | <0.001 | W |

*Tabla A179. Problemas de ingeniería, dimensión propia, perfil 2000 × 25.*

| Problema | Fact. LCGWO | Fact. GWO | CV LCGWO | CV GWO | Media LCGWO | Media GWO | Med. fact. LCGWO | Med. fact. GWO | p_Holm | Resultado |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| BPSP | **0** | 0 | **2.46e+01** | 4.43e+01 | **2.45e+09** | 4.43e+09 | **–** | – | <0.001 | W |
| CCSDP | 100 | **100** | 0 | **0** | 1.48e-02 | **1.27e-02** | 1.43e-02 | **1.27e-02** | <0.001 | L |
| HENDC1P | 0 | **0** | 5.34e+05 | **2.05e+05** | 5.34e+13 | **2.05e+13** | – | **–** | <0.001 | L |
| HENDC2P | **0** | 0 | **2.75e+04** | 1.32e+05 | **2.75e+12** | 1.32e+13 | **–** | – | <0.001 | W |
| HPP | 7 | **0** | 1.07e+01 | **7.87e-02** | 1.07e+09 | **7.83e+06** | 0 | **–** | <0.001 | L |
| MDCBDP | 100 | 100 | 0 | 0 | 2.40e-01 | 2.35e-01 | 2.35e-01 | 2.35e-01 | 0.083 | T |
| MPBP | 100 | **100** | 0 | **0** | 4.35e+04 | **3.87e+04** | 4.23e+04 | **3.86e+04** | <0.001 | L |
| ODIRSP | 70 | **90** | 2.91e-01 | **9.69e-02** | 2.91e+07 | **9.69e+06** | 1.16e-01 | **4.53e-02** | <0.001 | L |
| OOAUP | 50 | 43 | 3.39e+00 | 7.67e+00 | 3.39e+08 | 7.67e+08 | -2.47e+03 | -4.50e+03 | 0.340 | T |
| PGTDOP | 100 | **100** | 0 | **0** | 9.18e-01 | **5.35e-01** | 7.83e-01 | **5.37e-01** | <0.001 | L |
| PINBNSP | 0 | **0** | 5.60e+01 | **5.01e+01** | 5.60e+09 | **5.01e+09** | – | **–** | 0.012 | L |
| PS01P | 100 | 100 | 0 | 0 | 2.10e+00 | 2.04e+00 | 2.00e+00 | 2.00e+00 | 0.061 | T |
| PS02P | 100 | 100 | 0 | 0 | 5.35e+00 | 4.64e+00 | 4.61e+00 | 4.07e+00 | 0.150 | T |
| PSADP | 0 | **0** | 9.90e-05 | **7.96e-05** | 2.64e+00 | **2.59e+00** | – | **–** | <0.001 | L |
| PVDP | 100 | **100** | 0 | **0** | 8.24e+03 | **6.19e+03** | 6.86e+03 | **6.06e+03** | <0.001 | L |
| RNDP | **0** | 7 | **3.79e-04** | 4.88e-04 | **-3.25e-01** | 3.09e+04 | **–** | 0 | <0.001 | W |
| RobotGripperProblem | **0** | 0 | **1.63e-03** | 1.11e-04 | **1.33e+05** | 1.75e+01 | **–** | – | <0.001 | W |
| SCPP | **0** | 0 | **1.63e-03** | 1.11e-04 | **1.33e+05** | 1.75e+01 | **–** | – | <0.001 | W |
| TBTDP | 100 | **100** | 0 | **0** | 2.64e+02 | **2.65e+02** | 2.64e+02 | **2.64e+02** | <0.001 | L |
| WBDP | 100 | **100** | 0 | **0** | 2.65e+00 | **1.67e+00** | 2.32e+00 | **1.67e+00** | <0.001 | L |
| WMSRP | **100** | 100 | **0** | 0 | **3.00e+03** | 3.00e+03 | **2.99e+03** | 3.00e+03 | <0.001 | W |

*Tabla A180. Problemas de ingeniería, dimensión propia, perfil 5000 × 10.*



