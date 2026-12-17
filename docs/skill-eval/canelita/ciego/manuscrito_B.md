# ILSMGWO: ablación exploratoria de una variante de GWO con planificación de potencia y memoria de éxitos bajo distintas particiones del presupuesto

## Resumen

El Grey Wolf Optimizer (GWO) con selección codiciosa usa una distancia con el coeficiente $C$ dentro del valor absoluto y una planificación lineal del paso. ILSMGWO, variante no publicada de GWO, mueve $C$ fuera del valor absoluto, planifica $a$ con una ley de potencias de exponente $\ln(t+1)$ y añade una memoria de éxitos de un único multiplicador de paso. Es un estudio exploratorio y *post hoc* de los componentes de una variante no publicada: no se reclama novedad algorítmica y no hay algoritmos del estado del arte. Comparamos ILSMGWO, GWO y las 5 variantes de ablación (una de ellas, ILSM-full, reproduce a ILSMGWO) sobre funciones desplazadas, CEC2014, math e ingeniería, con 50,000 evaluaciones en 10 particiones épocas × población y 30 corridas pareadas por la población inicial. ILSM-noMem (sin memoria) gana más pruebas de las que pierde frente a GWO en desplazadas con horizontes cortos e intermedios en todos los D (con D = 10, 30/3/0 y 44/0/0, victorias/empates/derrotas por grupo); con horizontes largos el resultado es mixto con D = 10 (16/5/12) y desfavorable con D = 120 (8/3/22). Con E = 5000 la memoria completa gana 10/1/0 pruebas a la variante sin memoria en desplazadas con D = 50. Las pruebas son Wilcoxon pareado con Holm, α = 0.05; los grupos y las sumas son conteos descriptivos, sin corrección entre celdas ni contrastes. A nivel suite, la diferencia con GWO es significativa en 2 de 50 celdas de CEC2014, en ninguna de las 60 de math y en ninguna de las 60 de desplazadas, donde el diseño no permite significancia. Fuera de CEC2014 no hay afirmación inferencial a nivel suite. ILSM-noMem tiene el mejor rango medio de Friedman en 43 de 60 celdas de desplazadas, ILSMGWO en 14. Los resultados valen para este diseño, suite, D y partición, y no permiten concluir frente al estado del arte.

**Palabras clave:** metaheurísticas, optimización continua, Grey Wolf Optimizer, estudio de ablación, memoria de éxitos, presupuesto fijo de evaluaciones

## 1. Introducción

### 1.1 Contexto y problema

Muchos problemas de ingeniería y de análisis de datos se plantean como la minimización de una función continua, evaluada como caja negra, dentro de una caja de límites y con un número fijo de evaluaciones. El Grey Wolf Optimizer (GWO) [1] es una de las metaheurísticas que se aplican a ese problema, y existen variantes de GWO con parámetros adaptativos [2, 3, 4]. En este artículo describimos a GWO sin su metáfora: mantiene una población, toma las tres mejores soluciones como guías, muestrea un punto alrededor de cada guía con un paso proporcional a la distancia y promedia los tres puntos.

Con un presupuesto fijo de evaluaciones, el mismo total admite muchas particiones entre el número de épocas $E$ y el tamaño de la población $P$. En este estudio el presupuesto es de 50,000 evaluaciones, repartidas en 10 particiones $E \times P$, desde 10×5000 hasta 5000×10. La planificación lineal del factor $a$ de GWO dedica la mitad de las épocas a la fase de paso amplio, sea cual sea $E$, de modo que lo que significa esa mitad cambia con la partición. Además, los bancos de prueba con el óptimo en el centro del dominio favorecen a los algoritmos con sesgo hacia el centro [5], por lo que evaluamos primero en funciones desplazadas.

El problema que motiva este trabajo es de atribución. Una variante de GWO que reúne varios cambios puede ganar o perder frente a GWO, y esa comparación global no dice cuál de los cambios es responsable ni bajo qué partición del presupuesto. La comparación de ILSMGWO con GWO que reportamos más adelante lo ilustra: ILSMGWO gana más pruebas que GWO en varias celdas por prueba y, a nivel suite, la diferencia solo es significativa en 2 de 50 celdas de CEC2014. El GWO que usamos como base no es el canónico: tiene reemplazo codicioso uno a uno y horizonte $T = E - 1$.

### 1.2 La propuesta

ILSMGWO es una variante no publicada de GWO con selección codiciosa que reúne tres cambios (§3): (M1) una distancia $\lvert L - x\rvert$ al guía, con el coeficiente $C$ como factor positivo fuera del valor absoluto; (M2) una planificación de $a$ de la familia de potencias con exponente $\ln(t+1)$, cuya forma depende del horizonte, que mantiene $a > 1$ durante el 67 % de las épocas con $E = 10$ y el 92 % con $E = 5000$, frente a la mitad con la planificación lineal; y (M3) la regla de adaptación por historial de éxitos de SHADE [6] aplicada a un único multiplicador de paso. M2 y M3 actúan sobre el mismo multiplicador, una en lazo abierto y otra en lazo cerrado. No presentamos ILSMGWO como una mejora establecida sobre GWO ni reclamamos novedad algorítmica: lo evaluamos con una ablación de un factor por paso para describir cómo cambia su diferencia con GWO al quitar cada componente.

### 1.3 Debilidades e hipótesis

W1 es una motivación algebraica de M1 y H2 y H3 son hipótesis de diseño; ninguna se declara como debilidad establecida de GWO. El detalle está en la §2.3.

- **W1.** M1 se motiva con un argumento algebraico: ante una traslación $o$ del problema, el término de distancia de GWO, $\lvert C\,L - x\rvert$, cambia en $(C-1)\,o$, y el de ILSMGWO, $\lvert L - x\rvert$, no cambia. Es una motivación de diseño que no se comprobó con trayectorias y que no afirmamos como propiedad demostrada (§3.6). La literatura aporta contexto sobre el sesgo al centro de los bancos de prueba [5] y sobre el desempeño de GWO según la distancia del óptimo al origen [7]. W1 queda como argumento sin atribución causal.
- **H2.** La fase de paso amplio debería depender del horizonte. Es una hipótesis de diseño y no una debilidad declarada, porque las fuentes verificadas no tratan esa dependencia como limitación de GWO.
- **H3.** Los coeficientes de paso podrían adaptarse al historial de éxitos. Es también una hipótesis de diseño.

Los resultados de §5 se leen contra W1, H2 y H3 con su alcance, y los que incluyen a ILSMGWO no se usan como soporte de W1.

### 1.4 Contribuciones

Todas las contribuciones son *post hoc* y valen por suite, D y partición $E \times P$.

1. Una ablación de un factor por paso de ILSMGWO bajo 10 particiones $E \times P$ de un presupuesto de 50,000 evaluaciones, con 30 corridas pareadas por celda, sobre funciones desplazadas, CEC2014, math e ingeniería (§4, §5.4).
2. El hallazgo de que, en funciones desplazadas, la variante sin memoria gana más pruebas de las que pierde frente a GWO con horizontes cortos e intermedios en todos los D, y con horizontes largos el resultado es mixto con D = 10 a 50 y desfavorable con D = 80 y 120 (§5.4.1).
3. La memoria de éxitos de ILSMGWO mejora a la variante sin memoria con horizontes largos y la empeora con horizontes cortos en desplazadas con D ≥ 20 (§5.4.2, §5.4.3). El mecanismo es una lectura sugerida.
4. La planificación de $a$ con exponente $\ln(t+1)$ casi no produce pérdidas y su efecto crece con D (§5.4.4). La lectura por grupo de horizonte (§5.4.4) no muestra un efecto que crezca con $E$, y por eso no sostenemos que la ganancia provenga de prolongar la fase de paso amplio.
5. Una lectura de la comparación con GWO por alcance, con las lecturas por prueba, por celda y a nivel suite reportadas juntas, incluidas las dos lecturas de Friedman y de nivel suite sin elegir la favorable (§5.1, §5.2).
6. La caracterización del cambio de distancia por sí solo, que ayuda con D bajo y perjudica con D alto, y de las funciones math con el óptimo en el origen, donde GWO gana con D alto, consistente con W1 sin atribuirle causa (§5.4.5, §5.1.3).

**Lo que no afirmamos.**

- No hay comparación con el estado del arte ni con variantes cercanas de GWO, y ningún algoritmo se ajustó (§4.7).
- No reclamamos novedad algorítmica de ILSMGWO ni de ninguno de sus tres cambios, y no afirmamos que un componente explique la diferencia con GWO: la ablación de un factor por paso no incluye el brazo con la distancia de GWO más M2 y M3 (§5.9).
- No afirmamos novedad del movimiento con distancia $\lvert L - x\rvert$: el texto completo de Tsai y Shi [8] no se ha leído (§2.2).
- No afirmamos significancia a nivel suite salvo en 2 de 50 celdas de CEC2014. En desplazadas, con 11 problemas, el menor $p$ ajustado alcanzable es 0.0586, y ninguna celda puede ser significativa.
- No afirmamos que ILSMGWO mejore a GWO sin alcance, ni que sea la mejor configuración de su ablación: ILSM-noMem tiene el mejor rango medio de Friedman en 43 de 60 celdas de desplazadas, frente a 14 de ILSMGWO.
- El diseño no fue prerregistrado: todos los análisis de la comparación principal, la ablación y los análisis P1 a P3 son *post hoc* (§4.7).

### 1.5 Organización del artículo

La §2 presenta GWO, sus variantes cercanas y la debilidad W1 y las hipótesis H2 y H3. La §3 describe ILSMGWO. La §4 fija el diseño experimental: suites, presupuesto, algoritmos, métricas y plan estadístico. La §5 reporta los resultados por prueba, a nivel suite, en el tiempo y en la ablación, y discute su alcance y sus amenazas a la validez. La §6 resume las conclusiones y el trabajo futuro. La §7 declara la disponibilidad del código y los datos y el uso de IA generativa.

## 2. Antecedentes y trabajo relacionado

Esta sección sitúa a GWO entre sus variantes y alternativas cercanas. Cada trabajo se cita solo por lo que se verificó en su resumen o en su texto; lo que no se pudo verificar se marca con y no se atribuye a la fuente.

### 2.1 GWO

El Grey Wolf Optimizer (GWO) fue propuesto por Mirjalili, Mirjalili y Lewis como una metaheurística inspirada en los lobos grises [1]. Describimos aquí su idea en terminología estándar de optimización; la descripción es la de la implementación de referencia que usamos (§3.3) y no un resumen del texto original. Para traducir la metáfora, las tres mejores soluciones de la población, que aquí llamamos guías, son las que la literatura de GWO denomina alfa, beta y delta.

GWO mantiene una población de soluciones candidatas. En cada época toma las tres mejores soluciones como guías. Para cada individuo y cada guía calcula un punto desplazado respecto al guía, con un paso proporcional a la distancia entre el individuo y el guía, y promedia los tres puntos para obtener el hijo. El paso depende de dos coeficientes aleatorios, $A$ y $C$. El coeficiente $A$ es simétrico en torno a 0 y su amplitud la fija un factor global $a$ que decrece linealmente de 2 a 0 durante la corrida: mientras $|A| > 1$ el desplazamiento puede rebasar al guía, y cuando $|A| < 1$ queda entre el individuo y el guía. El coeficiente $C$ es un factor aleatorio positivo que escala al guía dentro del término de distancia. Las ecuaciones, con la notación que usa el resto del artículo, están en §3.3 (ecuaciones (1) a (3)) y no se repiten aquí.

Como propiedades de diseño, y sin juicio de desempeño, GWO tiene pocos parámetros propios (la planificación de $a$ es la única forma de control del paso), usa solo comparaciones entre soluciones para elegir a los guías y, con selección codiciosa, también para aceptar al hijo. Esto último hace que la implementación comparada sea insensible a transformaciones de $f$ que conservan el orden. El GWO comparado en este artículo no es el canónico: usa reemplazo codicioso uno a uno y horizonte $T = E - 1$, como se precisa en §3.3.

### 2.2 Variantes cercanas y alternativas

La literatura de variantes de GWO es amplia. Las agrupamos por el enfoque que comparten con los tres cambios de ILSMGWO, no artículo por artículo. La Tabla 1 resume lo que el registro de citas respalda de cada trabajo y lo que no se le atribuye. No hacemos una comparación de desempeño con ninguno de ellos.

**Tabla 1. Trabajos cercanos agrupados por enfoque, lo que respalda el registro de citas y lo que no se les atribuye.**

| Enfoque | Trabajo | Lo que respalda el registro | No se atribuye (pendiente de leer el texto) |
|:--|:--|:--|:--|
| Planificación no lineal de $a$ | Mittal et al. 2016 [9] | Critica que GWO dedique la mitad de las iteraciones a exploración y la otra mitad a explotación | Forma exacta de la planificación de $a$ |
| Planificación no lineal de $a$ | Long et al. 2018 [10] | Ajuste no lineal del parámetro de control y ecuación de posición con la mejor posición personal y la global | Forma de su parámetro no lineal |
| Planificación no lineal de $a$ | Rodríguez et al. 2021 [11] | Esquema síncrono-asíncrono, un conjunto de funciones no lineales y una operación para aumentar la diversidad | Que las funciones no lineales sean para $a$ |
| Adaptación por historial | SHADE, Tanabe y Fukunaga 2013 [6] | Memoria histórica de ajustes de parámetros de control exitosos en DE | Detalles del operador (Cauchy, media de Lehmer, número de ranuras) |
| Adaptación por historial | JADE, Zhang y Sanderson 2009 [12] | Actualización adaptativa de parámetros de control en DE, con archivo externo opcional | Cauchy y media de Lehmer |
| Adaptación por historial | L-SHADE, Tanabe y Fukunaga 2014 [13] | Parte de SHADE, que incorpora la adaptación de parámetros por historial de éxitos; el título anuncia una reducción lineal del tamaño de la población | Procedencia del valor $H = 6$ y cualquier otro detalle del operador |
| Adaptación en GWO | Meidani et al. 2022 [2] | Ajuste adaptativo de los parámetros de exploración y explotación a partir del historial de aptitud de las soluciones | Regla concreta de adaptación |
| Adaptación en GWO | Zamani et al. 2026 [3] | Parámetros de control autoadaptativos y mecanismos de memoria de élite | Qué parámetros adapta y con qué regla |
| Adaptación en GWO | Luo et al. 2026 [4] | Difusión de Lévy ortogonal y adaptación de las contribuciones relativas de los componentes con retroalimentación de búsquedas exitosas | Número de ranuras, escala del muestreo y forma de la media |
| Movimiento corregido o sin sesgo | Niu et al. 2019 [7] | El resumen reporta que el rendimiento de GWO empeora cuanto más lejos de 0 está el óptimo | Causa del defecto en el operador |
| Movimiento corregido o sin sesgo | Akbari et al. 2021 [14] | Modificación que ignora la jerarquía social de GWO para reducir el defecto señalado por Niu et al. | Regla de selección |
| Movimiento corregido o sin sesgo | Tsai y Shi 2024 [8] | Solo metadatos: el título anuncia correcciones a GWO | Todo el contenido de los operadores |
| Otro movimiento | Nadimi-Shahraki et al. 2021 [15] | Estrategia de movimiento por búsqueda basada en aprendizaje por dimensión | Memoria y distancia |
| PSO sin velocidad y QPSO | Kennedy 2003 [16] | PSO modificado al eliminar la fórmula de velocidad | Forma gaussiana y desviación igual a la distancia |
| PSO sin velocidad y QPSO | Sun et al. 2004 [17] | PSO con partículas de comportamiento cuántico, con un modelo de pozo de potencial delta | Ecuación del muestreo |
| Debate sobre metáforas y sesgo | Aranha et al. 2021 [18] | Carta que cuestiona las metaheurísticas basadas en metáforas | Menciones específicas de GWO |
| Debate sobre metáforas y sesgo | Camacho-Villalón et al. 2023 [19] | Su resumen sostiene que la única novedad de seis algoritmos con metáforas animales, entre ellos GWO por el título, son sus terminologías | Qué dicen específicamente de GWO |
| Debate sobre metáforas y sesgo | Kudela 2022 [5] | Algunas funciones de prueba frecuentes tienen su óptimo en el centro del dominio, lo que sesga el análisis | Qué hace GWO en esas funciones |

**Planificaciones no lineales de $a$.** Varias variantes reemplazan la planificación lineal de $a$. Mittal et al. cuestionan el reparto mitad y mitad de la planificación lineal entre exploración y explotación [9]. Long et al. añaden un ajuste no lineal del parámetro de control junto con una ecuación de posición que usa la mejor posición personal y la global [10], y Rodríguez et al. usan un conjunto de funciones no lineales dentro de un esquema síncrono-asíncrono [11]. El registro solo respalda estas descripciones de resumen. Que cada una use una potencia de $t/T$, y qué forma exacta tenga, está pendiente de leer los textos. Nuestra planificación $a(t) = 2\bigl(1 - (t/T)^{\ln(t+1)}\bigr)$ es una ley de potencias con exponente $\ln(t+1)$ dentro de la familia $2\bigl(1 - (t/T)^k\bigr)$ (§3.3).

**Adaptación de parámetros por historial de éxitos.** En evolución diferencial, SHADE mantiene una memoria histórica de ajustes de parámetros de control que tuvieron éxito y la usa para guiar la elección de ajustes futuros [6]. JADE actualiza los parámetros de control de forma adaptativa [12], y L-SHADE parte de SHADE y, según su título, añade una reducción lineal del tamaño de la población [13]. La adaptación del tamaño de paso a partir de los pasos exitosos tiene también antecedentes en las estrategias evolutivas; del lado de CMA-ES, el resumen de Hansen y Ostermeier describe la selección de pasos de mutación previos para favorecerlos en el futuro [20]. En GWO, Meidani et al. adaptan los parámetros de exploración y explotación a partir del historial de aptitud [2] (historial de aptitud, no de éxitos), Zamani et al. usan parámetros de control autoadaptativos con memorias de élite [3], y Luo et al. adaptan las contribuciones relativas del desplazamiento de GWO y de una difusión de Lévy ortogonal con retroalimentación de búsquedas exitosas [4]. Las reglas de adaptación de Zamani et al. y de Luo et al. no se pudieron leer en detalle; por eso no afirmamos aquí en qué difieren de la memoria de §3.3 más allá de lo que esa sección describe.

**Movimientos corregidos o sin sesgo.** Niu et al. reportan que el rendimiento de GWO empeora cuanto más lejos de 0 está el óptimo [7]. Akbari et al. reducen ese defecto al ignorar la jerarquía social de GWO [14]. Tsai y Shi proponen correcciones al GWO [8]; no se leyó su texto completo, así que no describimos sus operadores ni los comparamos con el término de distancia de ILSMGWO. Nadimi-Shahraki et al. introducen una estrategia de movimiento por búsqueda basada en aprendizaje por dimensión [15].

**PSO sin velocidad y QPSO.** Kennedy modifica el PSO eliminando la fórmula de velocidad [16], y Sun et al. proponen un PSO con partículas de comportamiento cuántico y un modelo de pozo de potencial delta [17]. No afirmamos ninguna equivalencia ni parecido entre esos muestreadores y los operadores de GWO o de ILSMGWO: los resúmenes verificados no dan la forma del muestreo, y esa comparación queda pendiente de leer los textos.

**Metáforas y sesgo al centro.** Aranha et al. cuestionan las metaheurísticas basadas en metáforas propuestas, en sus palabras, sin una motivación clara más allá del deseo de publicar [18]. Camacho-Villalón, Dorigo y Stützle incluyen a GWO entre seis algoritmos con metáforas animales y sostienen que la única novedad de esos algoritmos son seis terminologías distintas [19]. Reconocemos esa crítica y por eso describimos a ILSMGWO en terminología estándar; el nombre identifica al algoritmo y no se le atribuye ningún papel explicativo. Lo que dicen específicamente sobre GWO está pendiente de leer el texto completo. Kudela muestra que algunas funciones de prueba de uso frecuente tienen su óptimo en el centro del dominio y que eso es un problema para el análisis de los métodos de cómputo evolutivo [5]; por eso las funciones desplazadas aparecen primero en este estudio.

### 2.3 Debilidades de GWO

Una debilidad solo se declara cuando tiene un soporte independiente de la propuesta. Una comparación con ILSMGWO no cuenta como soporte.

**W1: motivación algebraica de M1.** En GWO la distancia es $|C\,L - x|$. Si todo el espacio se traslada en $o$, $|C(L + o) - (x + o)| = |CL - x + (C - 1)\,o|$, que difiere de $|CL - x|$ en $(C - 1)\,o$ salvo cuando $C = 1$. Es la observación que motiva el cambio de M1. La presentamos como argumento de diseño y no como cifra (§3.3): su comprobación con trayectorias, la prueba unitaria de equivarianza, sigue pendiente, y no afirmamos que ese argumento demuestre un sesgo de GWO. Por otra parte, el resumen de Niu et al. reporta que el rendimiento de GWO empeora cuanto más lejos de 0 está el óptimo [7]; ese resumen no enuncia la causa del defecto. Kudela muestra además que el sesgo al centro es un problema real de los bancos de prueba [5]. Los resultados del artículo con óptimo en el origen no se usan como soporte de W1 (§5.8).

**H2: la fase de paso amplio depende del horizonte.** Con la planificación lineal, $a > 1$ si y solo si $t < T/2$, sea cual sea $T$. Con presupuesto fijo, el número de épocas $E$ varía entre perfiles. Esto describe una propiedad de GWO, no un defecto. Mittal et al. cuestionan el reparto mitad y mitad [9], pero el registro no respalda que esas variantes traten la dependencia del horizonte como una limitación. Lo formulamos como una hipótesis de diseño: la fase de paso amplio debería depender del horizonte. Esta hipótesis se contrasta en la ablación de §5 y no se declara como debilidad.

**H3: los coeficientes de paso podrían adaptarse al historial de éxitos.** Los coeficientes aleatorios $A$ y $C$ de GWO tienen una distribución fija en la implementación de referencia. Hay variantes de GWO con parámetros adaptativos [2, 3, 4]; en evolución diferencial, JADE adapta los parámetros de control [12] y SHADE lo hace con una memoria histórica de ajustes exitosos [6]. Esas citas muestran que la adaptación se ha explorado, pero ninguno de sus resúmenes declara la distribución fija de $A$ y $C$ como una limitación de GWO. La formulamos como hipótesis de diseño H3 y la contrastamos con las variantes de ablación de §4.

No consideramos debilidades de GWO ni la selección no codiciosa, porque el GWO comparado ya es codicioso, ni la metáfora, que es una crítica de presentación (§2.2).

### 2.4 Hueco

Los trabajos cercanos de §2.2, en lo que sus resúmenes permiten ver, proponen una variante de GWO y la evalúan como un todo; sus resúmenes no describen una ablación de un factor por paso bajo distintas particiones $E \times P$ de un presupuesto fijo. No hicimos una búsqueda sistemática de la literatura, así que no afirmamos que ningún trabajo lo haga. No incluimos el brazo de ablación con la distancia de GWO más M2 y M3, que es el que aislaría a M1 dentro del algoritmo completo (§5.9), y no reclamamos novedad algorítmica. Lo que este artículo examina es la contribución de cada componente de ILSMGWO (la distancia con $C$ fuera del valor absoluto, la planificación de $a$ y la memoria de éxitos) frente a GWO con selección codiciosa, bajo 10 particiones $E \times P$ de un presupuesto fijo de 50,000 NFE, y lo presentamos como un estudio exploratorio y sin comparación con el estado del arte.

## 3. Método propuesto: ILSMGWO

Esta sección describe el algoritmo tal como está implementado, en terminología estándar de optimización. Los mecanismos nuevos son tres cambios sobre el GWO con selección codiciosa que se define en §3.3. El nombre ILSMGWO identifica al algoritmo y no se le atribuye ningún papel explicativo. Las tres mejores soluciones de la población son las guías (§2.1). En el código no hay jerarquía entre ellas: las tres pesan igual.

### 3.1 Visión general

ILSMGWO es una variante de GWO. En cada época toma las tres mejores soluciones como guías, muestrea un punto alrededor de cada guía con una dispersión proporcional a la distancia entre el individuo y el guía, promedia los tres puntos, recorta el resultado a la caja y acepta el hijo solo si mejora a su padre. Las tres diferencias con el GWO de referencia son estas:

- **M1, distancia con C fuera del valor absoluto.** M1 apunta a W1 (§2.3), un argumento algebraico sobre cómo el término de distancia de GWO cambia ante una traslación. W1 no se comprobó con trayectorias (§3.6); su contexto en la literatura está en §2.3.
- **M2, planificación de a con exponente ln(t + 1).** M2 apunta a H2 (§2.3), una hipótesis de diseño y no una debilidad declarada: la fase de paso amplio debería depender del horizonte E. Con la planificación lineal esa fase ocupa la mitad de las épocas sea cual sea E.
- **M3, memoria de éxitos para un único multiplicador de paso.** M3 apunta a H3 (§2.3), también una hipótesis de diseño: los coeficientes aleatorios de GWO tienen una distribución fija y podrían adaptarse con el historial de éxitos, como en SHADE [6].

M2 y M3 actúan sobre el mismo multiplicador de paso: a(t) es un controlador en lazo abierto, fijado de antemano, y M_f es un controlador en lazo cerrado, retroalimentado por los éxitos. El diseño experimental de §4 aísla cada mecanismo con variantes de un factor (ILSM-lin-noMem, ILSM-noMem, ILSM-noUpd, ILSM-lin e ILSMGWO completo). El efecto esperado de cada mecanismo es una hipótesis de diseño; lo que muestran los datos está en §5.

### 3.2 Notación y parámetros

Para el individuo $i$, el guía $j \in \{1,2,3\}$ y la coordenada $d \in \{1,\dots,D\}$: $x_i \in \mathbb{R}^D$ es la posición actual, $L_j$ el guía $j$ (las tres mejores posiciones de la población actual, en orden estable), $r_1, r_2 \sim U(0,1)$ números aleatorios independientes por $(i,j,d)$, y $t$ la época de evolución, con $t = 1,\dots,T$. Ningún parámetro se ajustó: ni con irace ni con un análisis de sensibilidad, y los valores son los mismos en todos los problemas.

**Tabla 2. Símbolos, rangos, valores usados y origen de cada parámetro de ILSMGWO.**

| Símbolo | Significado | Rango | Valor usado | Origen |
|:--|:--|:--|:--|:--|
| $P$ | Tamaño de la población | entero ≥ 3 | por perfil; $E \cdot P$ = 50,000 en los 10 perfiles $(E, P)$ | Elección de diseño fija (factor del diseño, no ajustado) |
| $E$ | Épocas, contando la inicialización | entero ≥ 2 | por perfil | Elección de diseño fija |
| $T$ | Horizonte de las planificaciones | $T = \max(E-1, 1)$ | $E - 1$ | Elección de diseño fija, igual en GWO y en ILSMGWO |
| Guías | Número de guías | — | 3 | Heredado de GWO |
| $a(t)$ | Factor global de paso | $[0, 2]$ | ecuación (5) | Elección de diseño fija (M2) |
| $H$ | Ranuras de la memoria $M_f$ | entero ≥ 1 (en el código, 0 equivale a $H = P$) | 6 | Elección de diseño fija; de atribución de origen |
| $M_f[k]$ | Ranura $k$ de la memoria | $[0, 1]$ | valor inicial 0.5 | Elección de diseño fija: con $f_A = f_C = 0.5$ se recuperan las distribuciones de $A$ y $C$ de GWO |
| Escala de Cauchy | Escala del muestreo de $f_A$ y $f_C$ | — | 0.1 | Elección de implementación; de atribución de origen |
| Tope de $f$ | Truncamiento de $f_A$ y $f_C$ | — | $f \le 1$; se remuestrea si $f < 0$ | Elección de diseño fija |
| Constantes de $A$ y $C$ | Escalas de los coeficientes | — | 2 en $A$, 4 en $C$ | Elección de diseño fija (con $f = 0.5$ equivalen a las de GWO) |
| NFE | Presupuesto de evaluaciones | — | 50,000 | Elección de diseño fija, igual para todos los algoritmos |

### 3.3 Mecanismos

**GWO de referencia.** El algoritmo base es el GWO de Mirjalili, Mirjalili y Lewis [1] en la implementación del laboratorio, con dos precisiones que importan para la comparación (§3.7). Este GWO usa selección codiciosa, como la colección de cmenlab, y un horizonte $T = E - 1$, de modo que $a$ llega a 0 en la última actualización. No es el GWO canónico. Por época $t = 1,\dots,T$:

$$a_{\mathrm{GWO}}(t) = 2 - \frac{2t}{T}, \qquad T = E - 1 \tag{1}$$

$$A = a\,(2 r_1 - 1), \qquad C = 2 r_2 \tag{2}$$

$$Y_{j,d} = L_{j,d} - A\,\bigl|\,C\,L_{j,d} - x_{i,d}\,\bigr|, \qquad x_i' = \operatorname{clip}\!\Bigl(\tfrac{1}{3}\textstyle\sum_{j=1}^{3} Y_j,\ lb,\ ub\Bigr) \tag{3}$$

$$x_i \leftarrow x_i' \ \text{ si } f(x_i') < f(x_i); \qquad x_i \ \text{ en otro caso} \tag{4}$$

**M2: planificación de $a$.** ILSMGWO sustituye la ecuación (1) por una potencia de $t/T$ cuyo exponente depende de la época:

$$a(t) = 2\left(1 - \left(\frac{t}{T}\right)^{\ln(t+1)}\right), \qquad t = 1,\dots,T \tag{5}$$

Es una ley de potencias con exponente $\ln(t+1)$. Pertenece a la familia $2\bigl(1 - (t/T)^k\bigr)$; el término $\ln(t+1)$ se usa para que $a > 0$ en $t = 1$. Con la planificación lineal, $a > 1$ si y solo si $t < T/2$, sea cual sea $T$. Con la ecuación (5) la fracción de épocas con $a > 1$ depende de $E$: es 67 % con $E = 10$ y 92 % con $E = 5000$, frente a la mitad con la lineal. La 3 da el valor para los 10 perfiles y la 1 muestra las curvas.

**Tabla 3. Forma de la ecuación (5) según el número de épocas $E$ (cálculo directo de la fórmula, sin corridas; la planificación lineal da la mitad de las épocas con $a > 1$ en todos los casos).**

| $E$ | $T = E - 1$ | Épocas con $a > 1$ (%) | $a(1)$ |
|--:|--:|--:|--:|
| 10 | 9 | 67 | 1.564 |
| 25 | 24 | 79 | 1.779 |
| 50 | 49 | 82 | 1.865 |
| 100 | 99 | 85 | 1.917 |
| 200 | 199 | 87 | 1.949 |
| 250 | 249 | 88 | 1.956 |
| 500 | 499 | 89 | 1.973 |
| 1000 | 999 | 90 | 1.983 |
| 2000 | 1999 | 91 | 1.990 |
| 5000 | 4999 | 92 | 1.995 |

![Factor global de paso a(t) de ILSMGWO para cuatro horizontes y de GWO (lineal), en función de la iteración normalizada t/T](figures/fig_schedule.png)

*Figura 1. Planificación de $a$ de la ecuación (5) con $T = 9, 99, 999$ y $4999$ (azul) y planificación lineal de la ecuación (1) (naranja, discontinua). La línea horizontal marca $a = 1$. Curvas calculadas con la fórmula; no hay pruebas estadísticas ni corridas. Con $T = 9$ la curva empieza en $t/T = 1/9$, porque $t$ parte de 1.*

El efecto esperado de M2 es una hipótesis de diseño (H2): prolongar la fase de paso amplio con horizontes largos.

**M1: distancia con $C$ fuera del valor absoluto.** El movimiento de ILSMGWO es

$$Y_{j,d} = L_{j,d} - A\,C\,\bigl|\,L_{j,d} - x_{i,d}\,\bigr|, \qquad x_i' = \operatorname{clip}\!\Bigl(\tfrac{1}{3}\textstyle\sum_{j=1}^{3} Y_j,\ lb,\ ub\Bigr) \tag{6}$$

con $A$ y $C$ como en el código (ecuación (8)). Frente a la ecuación (3), el término de distancia pasa de $|C L_j - x|$ a $|L_j - x|$, y $C$ queda como factor positivo fuera del valor absoluto: el multiplicador de paso pasa de $A$ a $\kappa = A\,C$. Con $f_A = f_C = 0.5$ las distribuciones de $A$ y $C$ son las de las ecuaciones (2).

La diferencia tiene una consecuencia algebraica que presentamos como argumento de diseño y no como propiedad comprobada. Sea $o$ una traslación. En GWO, $|C(L + o) - (x + o)| = |CL - x + (C - 1)\,o|$, que difiere de $|CL - x|$ en $(C - 1)\,o$ salvo cuando $C = 1$ (ese es el argumento de W1). En ILSMGWO, $|(L + o) - (x + o)| = |L - x|$. Con los mismos números aleatorios, y la inicialización uniforme y el recorte trasladados junto con la caja, el argumento indica que $x_i'$ se traslada en $o$ (equivarianza a traslaciones, en aritmética exacta y con la caja trasladada; §3.6). No hay prueba unitaria de trayectorias, así que no afirmamos que el código cumpla esa propiedad. El movimiento no es invariante a rotaciones, porque los factores son por coordenada, igual que en GWO.

El valor absoluto de la ecuación (6) no cambia la ley de $Y_j$ dado $x$: $A$ es simétrico en torno a 0 e independiente de $C$ y de $x$, así que $-A\,C\,|L_j - x|$ y $A\,C\,(x - L_j)$ tienen la misma distribución (derivación nuestra, sin comprobación numérica). Como $r_1$ y $r_2$ son independientes por $(i,j,d)$, cada $Y_{j,d}$ es un punto aleatorio en una caja alineada con los ejes, centrada en $L_{j,d}$ y con un semiancho proporcional a $|L_{j,d} - x_{i,d}|$, con un factor independiente por coordenada; no está sobre la recta que pasa por el guía y el individuo. El hijo es el promedio de tres puntos así. No afirmamos novedad para este movimiento. Se diferencia del término de GWO únicamente por la posición de $C$. El trabajo cercano que modifica ese término es Tsai y Shi (2024) [8]. Si ese trabajo ya quita $C$ de dentro de la distancia, lo propio de ILSMGWO se reduce a conservar $C$ como factor positivo fuera de ella, con el multiplicador $A \cdot C$. El efecto de este cambio por separado se reporta en §5.4.5.

**M3: memoria de éxitos de un único multiplicador.** ILSMGWO mantiene una memoria $M_f$ de $H$ ranuras. Cada individuo elige una ranura al azar y muestrea de ella dos factores:

$$k_i \sim U\{1,\dots,H\}, \qquad f_{A,i} = \operatorname{RandC}(M_f[k_i]), \quad f_{C,i} = \operatorname{RandC}(M_f[k_i]) \tag{7}$$

donde $\operatorname{RandC}(m) = \min(1, f)$ con $f \sim \mathrm{Cauchy}(m, 0.1)$, remuestreada mientras $f < 0$. Los dos factores usan la misma ranura $k_i$ y muestras independientes. Entran en los coeficientes de la ecuación (6):

$$A = 2 f_{A,i}\, a(t)\,(2 r_1 - 1), \qquad C = 4 f_{C,i}\, r_2, \qquad \kappa = A\,C = 8 f_{A,i} f_{C,i}\, a(t)\,(2 r_1 - 1)\, r_2 \tag{8}$$

Después de la selección, sea $S = \{\, i: f(x_i') < f(x_i) \,\}$ el conjunto de éxitos y $\Delta_i = |f(x_i) - f(x_i')|$ la mejora del éxito $i$, calculada con el valor del padre antes de reemplazarlo. Si $S$ no está vacío, los pesos son $w_i = \Delta_i / \sum_{l \in S} \Delta_l$ (y $w_i = 1/|S|$ si esa suma no es finita o no es positiva). Los $f_{A,i}$ y los $f_{C,i}$ de los éxitos se juntan en un solo vector, cada uno con peso $w_i / 2$, y la memoria se actualiza con su media de Lehmer ponderada:

$$M_f[s] \leftarrow \frac{\sum_{i \in S} \tfrac{w_i}{2}\left(f_{A,i}^2 + f_{C,i}^2\right)}{\sum_{i \in S} \tfrac{w_i}{2}\left(f_{A,i} + f_{C,i}\right)}, \qquad s \leftarrow (s \bmod H) + 1 \tag{9}$$

La actualización se hace solo si hay éxitos y el denominador es mayor que 0. En otro caso la memoria y el puntero $s$ no cambian. La ranura se sobrescribe y no hay valor terminal: $f = 0$ es admisible.

La regla se inspira en la adaptación de parámetros de control por historial de éxitos de SHADE [6]. La memoria de $H$ ranuras, la ranura aleatoria por individuo, el muestreo de Cauchy truncado y la media de Lehmer ponderada por la mejora son elecciones de implementación, y su atribución de origen está de leer los textos (§2.2). La regla se aplica a un único multiplicador de paso, dentro del muestreo guiado por cada guía. ILSMGWO no es L-SHADE: es una variante de GWO y no tiene reducción de población. Luo, Zhou y Hong adaptan en GWO las contribuciones relativas del desplazamiento principal y de una difusión de Lévy ortogonal con retroalimentación de búsquedas exitosas [4]; ILSMGWO no tiene difusión complementaria, y no afirmamos en qué más se distingue de ese trabajo porque su regla de adaptación no se leyó. Que la memoria adapte $A$ y $C$ significa que adapta su producto $\kappa$ por medio de $f_A f_C$. El efecto esperado de M3 es una hipótesis de diseño (H3): ajustar el paso al estado de la búsqueda. La relación entre M2 y M3 es parte de lo que prueba la ablación, no un supuesto.

**Selección codiciosa y recorte.** La selección es la ecuación (4), uno a uno y estricta: el hijo reemplaza al padre solo si lo mejora. Con ella, la población conserva la mejor posición encontrada por cada individuo. Esta regla es la del GWO comparado y no es una contribución de este trabajo. El recorte es $\operatorname{clip}(y, lb, ub) = \min(\max(y, lb), ub)$ por coordenada, también igual en los dos algoritmos.

**Variantes de ablación.** Cada variante apaga un factor de la ecuación (8) o de la ecuación (5): ILSM-noUpd muestrea $f_A, f_C$ de $M_f$ pero nunca actualiza la memoria (queda en 0.5); ILSM-noMem fija $f_A = f_C = 0.5$, sin muestreo ni memoria; ILSM-lin usa la memoria completa con $a(t) = 2 - 2t/T$; ILSM-lin-noMem usa la $a$ lineal con $f_A = f_C = 0.5$, de modo que es el GWO comparado con un solo cambio, la forma de la distancia. ILSMGWO es la variante completa; en el código de ablación y en las figuras de §5.5 se rotula ILSM-full.

### 3.4 Pseudocódigo

```
Algoritmo 1: ILSMGWO
Entrada: f, caja [lb, ub] en R^D, tamaño de población P, épocas E (E·P = NFE), H
Salida: la mejor solución de la población y su valor f

 1 T <- max(E - 1, 1)
 2 X <- InicializaUniforme(P, lb, ub); F <- evalúa(X) // P evaluaciones, cuentan en el NFE
 3 M_f[1..H] <- 0.5; s <- 1
 4 para t = 1,..., T hacer // el único paro es el tope exacto de NFE
 5 a <- Planificación(t, T) // ecuación (5)
 6 ordena X por F con orden estable; L_1, L_2, L_3 <- las tres mejores posiciones
 7 (f_A, f_C) <- MuestreaFactores(M_f) // ecuación (7)
 8 para cada individuo i, guía j y coordenada d hacer
 9 r1, r2 <- U(0, 1) independientes
10 A <- 2 f_A[i] a (2 r1 - 1); C <- 4 f_C[i] r2 // ecuación (8)
11 Y_j[d] <- L_j[d] - A C |L_j[d] - X[i][d]| // ecuación (6)
12 fin para
13 hijo_i <- recorta( (Y_1 + Y_2 + Y_3) / 3, lb, ub) // pesos iguales
14 Fh <- evalúa(hijos) // P evaluaciones
15 éxitos S <- { i: Fh[i] < F[i] }
16 mejoras[i] <- F[i] - Fh[i] para i en S // antes de reemplazar al padre
17 X[i] <- hijo_i; F[i] <- Fh[i] para i en S // selección codiciosa, ecuación (4)
18 ActualizaMemoria(M_f, s, S, f_A, f_C, mejoras) // ecuación (9)
19 fin para
20 devuelve la mejor posición de X y su valor

Subrutina Planificación(t, T)
 1 devuelve 2 (1 - (t / T)^ln(t + 1))

Subrutina MuestreaFactores(M_f)
 1 para cada individuo i: k_i <- entero uniforme en {1,..., H}
 2 para cada i: f_A[i] <- RandC(M_f[k_i]); f_C[i] <- RandC(M_f[k_i]) // misma ranura, muestras independientes
 3 devuelve (f_A, f_C)

Subrutina RandC(m)
 1 f <- m + 0.1 · Cauchy estándar
 2 mientras f < 0: vuelve a muestrear ese f
 3 devuelve min(f, 1)

Subrutina ActualizaMemoria(M_f, s, S, f_A, f_C, mejoras)
 1 si S está vacío: sale
 2 suma <- Σ mejoras[i] para i en S // mejoras[i] = Δ_i, ya calculadas
 3 w_i <- mejoras[i] / suma si suma es finita y > 0; en otro caso w_i <- 1 / |S|
 4 valores <- {f_A[i]} ∪ {f_C[i]} para i en S; pesos <- w_i / 2, repetidos para f_A y f_C
 5 den <- Σ pesos · valores
 6 si den > 0:
 7 M_f[s] <- Σ pesos · valores^2 / den // media de Lehmer ponderada
 8 s <- s mod H + 1
```

La elección de guías y la selección usan solo comparaciones; ni ellas ni el recorte consumen números aleatorios. Si $T = 1$ el bucle corre una vez. GWO es el mismo algoritmo con las líneas 3, 7, 16 y 18 eliminadas, $A \leftarrow a(2 r_1 - 1)$, $C \leftarrow 2 r_2$, la distancia $|C L_j[d] - X[i][d]|$ y la planificación lineal de la ecuación (1).

### 3.5 Diferencias frente a GWO

**Tabla 4. Diferencias entre el GWO de referencia (con selección codiciosa y $T = E - 1$) e ILSMGWO, y debilidad o hipótesis a la que apunta cada una.**

| Componente | GWO | ILSMGWO | W_i |
|:--|:--|:--|:--|
| Guías | Las 3 mejores soluciones, con pesos iguales | Igual | — |
| Horizonte | $T = E - 1$ | Igual | — |
| Selección | Codiciosa, uno a uno, estricta | Igual | — |
| Inicialización y límites | Uniforme en la caja; recorte | Igual | — |
| Término de distancia | $\lvert C\,L_j - x \rvert$, con $C$ dentro | $\lvert L_j - x \rvert$, con $C$ como factor positivo fuera | W1 |
| Multiplicador de paso | $A = a(2r_1 - 1)$; la dispersión de $C$ está dentro de la distancia | $\kappa = A\,C = 8 f_A f_C\, a\,(2r_1 - 1)\, r_2$ | W1 |
| Planificación de $a$ | Lineal, $2 - 2t/T$ | $2(1 - (t/T)^{\ln(t+1)})$ | H2 |
| Coeficientes $A$ y $C$ | Distribución fija | Escalados por $f_A$ y $f_C$, muestreados de $M_f$ | H3 |
| Memoria | Ninguna | $M_f$ con $H$ ranuras, ranura aleatoria por individuo, Cauchy de escala 0.1 y media de Lehmer ponderada | H3 |
| Traslaciones | El término $\lvert C\,L_j - x \rvert$ cambia con la traslación en $(C - 1)\,o$ (argumento algebraico, sin prueba de trayectorias) | El término $\lvert L_j - x \rvert$ no cambia con la traslación (argumento algebraico, sin prueba de trayectorias) | W1 |
| Transformaciones monótonas de $f$ | Solo usa comparaciones | Los pesos de la memoria usan $\lvert \Delta f \rvert$, así que depende de la escala de $f$ | — |
| Interacción de controladores | $a$ lineal, sin retroalimentación | $a(t)$ en lazo abierto y $M_f$ en lazo cerrado sobre el mismo multiplicador | H2 × H3 |

### 3.6 Manejo de límites y sesgo

**Límites.** Los hijos se recortan a la caja con la función $\operatorname{clip}$ de §3.3 y después pasan por la selección codiciosa. La población inicial es uniforme en la caja. GWO, ILSMGWO y las cinco variantes de ablación usan el mismo par recorte y selección. No hay reparación evaluada, búsqueda local ni reinicio, así que todas las evaluaciones cuentan en el NFE.

**Sesgo al origen y al centro: qué se comprobó.**

1. **Por inspección de la fórmula.** El término de distancia de la ecuación (6) no contiene el origen. El de GWO, $|C\,L_j - x|$ con $C \sim U(0, 2)$, sí: $C\,L_j$ escala la posición del guía respecto del origen.
2. **Argumento algebraico, sin comprobación con trayectorias.** La equivarianza a traslaciones de §3.3, que valdría en aritmética exacta, con la inicialización y el recorte trasladados junto con la caja, y sin la salvedad del redondeo de punto flotante.

**Qué no se comprobó.**

- La prueba empírica de la equivarianza no está hecha:: prueba unitaria con la misma semilla, $f(x)$ frente a $f(x - o)$ y caja trasladada, con trayectorias iguales para ILSMGWO y distintas para GWO con $C \neq 1$. Sin ella no se afirma que el código cumple la propiedad.
- La suite desplazada no la comprueba. Se define $f_s(x) = f(x - o)$ con la **misma** caja, y la inicialización y el recorte dependen de la caja. Esa suite mide la sensibilidad a la ubicación del óptimo respecto del origen y del centro de la caja, es decir, el sesgo al origen. Que se mida sesgo al origen no prueba invarianza: la invarianza solo se afirma analíticamente, en aritmética exacta y con la caja desplazada.
- La comprobación empírica del sesgo al centro es la comparación de la misma función sin desplazar y desplazada (análisis *post hoc* E2, §5). Esa comparación mide una diferencia de resultados y no la propiedad del operador.
- Los resultados de math con el óptimo en el origen son consistentes con el sesgo al origen de GWO. No se leen como evidencia de calidad de ninguno de los dos algoritmos y no se suman sin separar por grupo de ubicación del óptimo (§5).
- No se atribuye la ganancia de ILSMGWO en las funciones desplazadas a la invarianza: el cambio de distancia, aislado, no la explica (§5.4.5).

**Alcance de la propiedad.** El argumento algebraico de §3.3 es de traslaciones. Aparte, $|\cdot|$ es homogéneo ante escalas positivas por coordenada alrededor del origen, y eso vale también para GWO, así que el escalamiento alrededor del origen no distingue a ILSMGWO de GWO. El movimiento no es invariante a rotaciones. Por los pesos $|\Delta f|$ de la ecuación (9), ILSMGWO pierde la invarianza a transformaciones monótonas de $f$ que sí tiene el GWO comparado.

### 3.7 Complejidad por iteración e implementación

**Complejidad por época.** Cada época evalúa $P$ hijos. Sin contar el costo de $f$, el movimiento de la ecuación (6) cuesta $O(P \cdot D)$, porque cada individuo recorre 3 guías y $D$ coordenadas. La selección y el recorte cuestan $O(P \cdot D)$. Elegir los guías implica ordenar la población, $O(P \log P)$, igual que en GWO. ILSMGWO añade a eso el muestreo de $f_A$ y $f_C$, $O(P)$ por época, y la actualización de la ecuación (9), $O(|S|) \le O(P)$. La memoria ocupa $O(H)$ de espacio y $O(H)$ de inicialización, con $H = 6$ fijo, sin dependencia de $P$ ni de $D$. En total ILSMGWO cuesta $O(P \cdot D)$ por época más $O(H)$, el mismo orden que GWO. No se midió el costo en tiempo de pared y no se hace ninguna afirmación de costo en este trabajo.

**Declaración del GWO comparado.** El GWO de §3.3 es una reimplementación que hereda el kernel `hunt` de cmenlab. Frente al GWO de la colección (`base/gwo_cmenlab_2145c99.py`), que ya usa selección codiciosa y $a = 2 - 2(e+1)/E$ con $E$ el número de épocas, la única diferencia es el horizonte $T = E - 1$. Frente al GWO de Mirjalili et al. [1] la diferencia es la selección codiciosa del padre y el hijo, heredada de la colección y compartida con ILSMGWO, de modo que la diferencia entre los dos brazos no proviene de la selección. No se validó contra un código de referencia:: decisión de si se valida el GWO contra código de referencia.

**Implementación.** Python, con cmenpy y cmenlab; los núcleos numéricos están precompilados. ILSMGWO y GWO corresponden a las clases `ILSMGWO` y `GWO` del commit 2145c99 (v4), y las variantes de ablación al commit d69111f (v5). Las versiones son Python 3.13.15, cmenpy 2026b2 y cmenlab 2026a0; las demás están en §4.6. El repositorio:: URL del repositorio. Los valores efectivos del diseño, entre ellos las semillas 1000-1029 y la semilla de desplazamiento 2027, se declaran en §4. La docstring de la clase `ILSMGWO` en `proposal/gwo_budget_sweep_2145c99.py` afirma que la búsqueda es «invariant» a traslaciones, que la memoria adaptativa «is L-SHADE's» y, en el comentario de `memory_size`, que «L-SHADE uses 6». Este texto no usa ninguna de las tres afirmaciones: la equivarianza no está comprobada (§3.6) y la atribución de la memoria y de $H$ está (§3.2). En esos puntos prevalece el texto del artículo sobre la docstring, y el código se publica tal como se ejecutó en los commits indicados.

## 4. Diseño experimental

Este estudio es exploratorio. Compara ILSMGWO con GWO y con las 5 variantes de ablación (una de ellas, ILSM-full, reproduce a ILSMGWO), sobre las suites de §4.2 y 10 particiones del mismo presupuesto. Las hipótesis de §4.1 y todos los análisis son *post hoc*, como se declara en §4.5 y §4.7. El estudio no incluye algoritmos del estado del arte ni variantes cercanas de GWO, y ningún algoritmo se ajustó. Las desviaciones de la buena práctica se reúnen en §4.7.

### 4.1 Preguntas de investigación (*post hoc*)

Formulamos una pregunta por contribución, cada una ligada a los contrastes que la contestan. Son *post hoc* (§4.5 y §4.7): orientan la lectura y no son hipótesis confirmatorias. Ninguna presupone la dirección del resultado. La etiqueta P-H distingue estas preguntas de los análisis *post hoc* P1 a P3 de §4.5.

**Tabla 5.** Preguntas *post hoc*, una por contribución, y los contrastes que las contestan. Los contrastes están definidos en la Tabla 8.

| Etiqueta | Contribución | Pregunta | Contrastes y análisis |
|---|---|---|---|
| P-H1 | Movimiento con distancia $\lvert L - x\rvert$ | ¿El cambio de distancia, sin planificación ni memoria, modifica el error final de GWO, y esa diferencia cambia con la ubicación del óptimo respecto del origen? | `invariant` (ILSM-lin-noMem frente a GWO); suite desplazada; math por grupo de ubicación del óptimo; comparación E2 |
| P-H2 | Planificación de $a$ con exponente $\ln(t+1)$ | ¿La planificación modifica el error final respecto de la lineal, con y sin memoria, y respecto de GWO? | `schedule_nomem` (ILSM-noMem frente a ILSM-lin-noMem); `schedule_mem` (ILSM-full frente a ILSM-lin); `schedule_only` (ILSM-noMem frente a GWO) |
| P-H3 | Memoria de éxitos del multiplicador de paso | ¿La memoria completa modifica el error final respecto de la variante sin memoria, y qué parte se debe al muestreo Cauchy y qué parte a la actualización de $M_f$? | `memory_total` (ILSM-full frente a ILSM-noMem); `cauchy` (ILSM-noUpd frente a ILSM-noMem); `adaptation` (ILSM-full frente a ILSM-noUpd) |
| P-H4 | Combinación de los tres cambios, ILSMGWO | ¿ILSMGWO difiere de GWO en el error final por problema, por celda suite × D × perfil y a nivel suite, y ocupa otro lugar que sus variantes en el rango de Friedman? | `main` (ILSMGWO frente a GWO); P2; P3 |
| P-H5 | Ablación por partición del presupuesto | ¿Las diferencias de P-H1 a P-H4 cambian con la partición E × P del presupuesto de 50,000 evaluaciones? | Los mismos contrastes, leídos perfil por perfil. No se contrasta una interacción perfil × componente (queda como pendiente). |

### 4.2 Suites de problemas

Las suites se presentan en el orden en que se reportan: desplazadas, CEC2014, matemáticas sin desplazar e ingeniería. Todas minimizan. En ninguna se calcula una agregación sobre D que sirva como prueba: cada resultado es por suite × D × perfil.

**Tabla 6.** Número de funciones por suite y dimensión, en las celdas de la prueba principal. "No se usa": la suite no se corrió en esa D.

| D | Desplazadas | CEC2014 | Matemáticas sin desplazar |
|---|---|---|---|
| 10 | 11 | 30 | 36 |
| 20 | 11 | 30 | 36 |
| 30 | 11 | 30 | 35 |
| 50 | 11 | 30 | 35 |
| 80 | 11 | no se usa | 33 |
| 100 | no se usa | 30 | no se usa |
| 120 | 11 | no se usa | 32 |
| Total (problemas × D) | 66 | 150 | 207 |

Ingeniería usa 20 problemas de dimensión propia cada uno, sin variar D.

#### 4.2.1 Desplazadas

- **Construcción.** Partimos de 11 funciones base de opfunu [opfunu]: Ackley01, Alpine01, ChungReynolds, Csendes, DixonPrice, Griewank, Rastrigin, Rosenbrock, Salomon, Sphere y Zacharov. Cada una se evalúa en todas las dimensiones de desplazadas de la Tabla 6, lo que da 66 problemas. La función desplazada es $f_s(x) = f(x - o)$, con $o_d \sim U(0.8\,l_d,\; 0.8\,u_d)$ y semilla de desplazamiento 2027. Si $x^* + o$ cae fuera de la caja, las coordenadas afectadas se vuelven a sortear. La caja $[l, u]$ **no** se desplaza: conserva los límites de la función base. Las funciones no se rotan.
- **Qué mide.** Esta suite mide la sensibilidad de cada algoritmo a la ubicación del óptimo respecto del origen y del centro de la caja, es decir, el sesgo al origen o al centro. El tema del sesgo al centro en los benchmarks se discute en [5]. La suite no mide invarianza a traslaciones: como la caja queda fija, la inicialización y el recorte no se trasladan junto con la función, y la propiedad no puede comprobarse con estas corridas. Esa propiedad, para el operador de ILSMGWO, se trata analíticamente en §3.
- **Exclusiones.** Ninguna a priori ni *post hoc*: los 66 problemas entran a todos los análisis. En P1 se usa la función base para fijar $f^*$.

#### 4.2.2 CEC2014

- **Composición.** Las 30 funciones de la suite CEC2014 de un solo objetivo con parámetros reales, en D = 10, 20, 30, 50 y 100, que son las dimensiones que cmenlab provee hasta 100. El reporte técnico lista D = 10, 30, 50 y 100 [21], así que D = 20 queda fuera de las dimensiones del protocolo oficial. Las funciones son desplazadas y rotadas por construcción, y $f^*_k = 100\,k$ para la función $k$ [21].: origen de la implementación de CEC2014 que usa cmenlab (¿opfunu?).
- **Desviación del protocolo oficial.** No seguimos el protocolo oficial. Corremos 30 corridas y 50,000 evaluaciones, iguales en todas las dimensiones, por decisión del proyecto. El reporte técnico oficial fija 51 corridas por problema y MaxFES = 10000·D [21].
- **Exclusiones.** Ninguna.

#### 4.2.3 Matemáticas sin desplazar

- **Composición.** Funciones de opfunu [opfunu] en su forma original, con el óptimo donde lo sitúa la definición. Se dejan sin desplazar a propósito: su ubicación del óptimo es la variable de lectura. Cada función lleva el grupo de ubicación de su óptimo, tomado de la tabla de óptimos del barrido (`2026-12-07-sweep/optima.csv`): `origin`, `off-origin`, `unverified` (sin óptimo verificado) y `noisy` (función ruidosa). Los resultados de math se leen siempre por grupo y no se suman entre grupos.
- **Número de funciones por D.** Varía con D, como muestra la Tabla 6, por las exclusiones a priori de abajo.
- **Exclusiones a priori (en el código de la corrida).** Deb03 en todas las D, OddSquare desde D = 30, Katsuura desde D = 80, Mishra07 en D = 120, por inutilizables numéricamente. LennardJones en D = 80 y 120, porque opfunu no ofrece esas dimensiones. No se decidieron mirando resultados.
- **Exclusiones *post hoc*.** En P1 (§4.5) se omiten las funciones del grupo `unverified`, que son 41 problemas función × D, y la función del grupo `noisy`, cuyo valor evaluado es ruidoso y no define un error. P2 y P3 sí las incluyen. Por eso el conjunto de funciones de math no es idéntico entre análisis.

#### 4.2.4 Ingeniería

- **Composición.** Problemas de enoppy [enoppy], 20 en las pruebas, cada uno con su dimensión.
- **Exclusiones a priori.** Los problemas sin punto factible conocido: PDP_5D, PFSP_3D y TRP_8D. Se fijaron en el código de la corrida.
- **Exclusión *post hoc*.** RobotGripper, porque es copia línea por línea de SCPP. Queda fuera de todas las pruebas.
- **Evaluación.** Ambos brazos optimizan la misma función penalizada de enoppy. La solución final se ordena con factibilidad primero (Deb): las infactibles van después de las factibles, entre ellas por violación de restricciones, y las factibles por valor del objetivo [22]. El criterio de búsqueda y el de evaluación no coinciden, y es el mismo para los dos brazos. Los problemas en que ninguna corrida es factible se comparan solo por violación.
- **Alcance.** Esta suite no entra a P1, P2 ni P3: no hay $f^*$ común y la comparación es de factibilidad primero.

### 4.3 Presupuesto, perfiles y condiciones comunes

- **Presupuesto.** 50,000 evaluaciones de la función objetivo, como tope exacto de `MaxEvaluation`, igual para todos los algoritmos. La población inicial cuesta $P$ evaluaciones dentro del mismo presupuesto.
- **Perfiles E × P.** El presupuesto se parte de 10 maneras con $E \cdot P$ igual a 50,000, donde $E$ es el número de épocas y $P$ el tamaño de la población. Los perfiles son 10×5000, 25×2000, 50×1000, 100×500, 200×250, 250×200, 500×100, 1000×50, 2000×25 y 5000×10 (E × P). Como la inicialización gasta una época de presupuesto, `evolve` corre $T = E - 1$ generaciones, y los programas de $a$ llegan a 0 en la última actualización, en todos los algoritmos.
- **Paro.** Solo por presupuesto. No hay paro por umbral de error, por tiempo ni por estancamiento. Una corrida que alcanza $f^*$ continúa hasta agotar el presupuesto, y el éxito se cuenta después.
- **Límites.** En todos los algoritmos, los hijos se recortan a la caja (`np.clip`) y luego se aplica selección codiciosa: el hijo sustituye al padre solo si lo mejora estrictamente. No hay reinicios, archivo externo, reparación evaluada ni búsqueda local. Un valor NaN se puntúa como $+\infty$ en todos los brazos.
- **Inicialización y pareo.** La población inicial es uniforme en la caja. La semilla de cada corrida es una semilla base más el índice de corrida: las semillas son 1000-1029, las mismas en todos los algoritmos, con 30 corridas por celda. Con la misma semilla, los algoritmos comparados parten de la misma población inicial. El pareo de las pruebas es por población inicial. No suponemos ningún acoplamiento posterior de los flujos aleatorios entre brazos.
- **Corridas atípicas.** No se descartó ninguna corrida. Las exclusiones son de problemas y se listan en §4.2.

### 4.4 Algoritmos comparados

Compartimos entre brazos el presupuesto, el criterio de paro, la inicialización, el recorte a la caja y la selección codiciosa, de modo que las diferencias entre brazos no vienen de ellos.

#### 4.4.1 GWO

GWO es una reimplementación sobre el GWO de cmenlab (`base/gwo_cmenlab_2145c99.py`), con la clase `GWO` de `proposal/gwo_budget_sweep_2145c99.py`. Se aparta del GWO original [1] en la **selección codiciosa** entre padre e hijo, que hereda de la colección. Se aparta del GWO de la colección solo en el horizonte: $a_t = 2 - 2t/T$ con $T = E - 1$. Las tres mejores soluciones de la población actual (los guías $L_1, L_2, L_3$) tiran de cada individuo:

$$x_i' = \frac{1}{3}\sum_{j=1}^{3}\Bigl(L_j - A_{ij}\,\lvert C_{ij}\,L_j - x_i\rvert\Bigr),\quad A_{ij} = a_t(2r_1 - 1),\quad C_{ij} = 2 r_2,$$

con $r_1, r_2 \sim U(0,1)$ por individuo, guía y dimensión. GWO no tiene parámetros fuera de su programa lineal.

#### 4.4.2 ILSMGWO

El algoritmo se define en §3. Aquí solo lo necesario para leer los contrastes. En la época $t$, con los mismos tres guías:

$$Y_j = L_j - A\,C\,\lvert L_j - x_i\rvert,\quad A = 2 f_A\, a_t\,(2r_1 - 1),\quad C = 4 f_C\, r_2,\quad a_t = 2\Bigl(1 - (t/T)^{\ln(t+1)}\Bigr),$$

y $x_i' = \frac{1}{3}\sum_j Y_j$, recortado a la caja. La planificación es una ley de potencias con exponente $\ln(t+1)$. Los multiplicadores $f_A, f_C$ se muestrean de una Cauchy truncada centrada en una ranura de la memoria $M_f$; tras cada época, si algún individuo mejora, la ranura siguiente se sobrescribe con la media de Lehmer ponderada de los multiplicadores exitosos. Con $f_A = f_C = 1/2$ se recuperan el $A$ y el $C$ de GWO.

#### 4.4.3 Ablación

Las variantes viven en `proposal/gwo_v5_ablation_d69111f.py`. Cada una apaga un mecanismo de ILSMGWO. En el código y en las figuras de §5.5, ILSMGWO corrida en v5 se rotula ILSM-full; esa clase repite sus pasos y sus llamadas al generador, y reproduce a ILSMGWO.

**Tabla 7.** Qué apaga cada variante de ablación. Todas usan la misma distancia $\lvert L_j - x_i\rvert$ del movimiento de ILSMGWO; GWO es la única con la distancia $\lvert C L_j - x_i\rvert$.

| Algoritmo | Programa de $a$ | Muestreo Cauchy de $f_A, f_C$ | Actualización de $M_f$ |
|---|---|---|---|
| GWO | lineal | no (A y C de GWO) | no |
| ILSMGWO (= ILSM-full) | potencia, $\ln(t+1)$ | sí | sí |
| ILSM-noUpd | potencia, $\ln(t+1)$ | sí | no ($M_f$ queda en su valor inicial) |
| ILSM-noMem | potencia, $\ln(t+1)$ | no ($f_A = f_C = 1/2$) | no |
| ILSM-lin | lineal | sí | sí |
| ILSM-lin-noMem | lineal | no ($f_A = f_C = 1/2$) | no |

**Tabla 8.** Contrastes pareados. Cada uno es su propia familia de corrección; `full_check` duplica a `main` y es una verificación de reproducibilidad, no un contraste.

| Contraste | Primer brazo | Segundo brazo | Qué aísla | Origen de los datos |
|---|---|---|---|---|
| `main` | ILSMGWO | GWO | La combinación completa | v4 |
| `adaptation` | ILSM-full | ILSM-noUpd | La actualización de $M_f$ | v5 |
| `cauchy` | ILSM-noUpd | ILSM-noMem | El muestreo Cauchy sin aprendizaje | v5 |
| `schedule_mem` | ILSM-full | ILSM-lin | La planificación, con memoria | v5 |
| `schedule_nomem` | ILSM-noMem | ILSM-lin-noMem | La planificación, sin memoria | v5 |
| `memory_total` | ILSM-full | ILSM-noMem | La memoria completa | v5 |
| `invariant` | ILSM-lin-noMem | GWO | Solo el cambio de distancia | v5 y v4 |
| `schedule_only` | ILSM-noMem | GWO | Distancia y planificación, sin memoria | v5 y v4 |
| `full_check` | ILSM-full | GWO | Verificación de que v5 reproduce a v4 | v5 y v4 |

Los contrastes que mezclan v5 con el GWO de v4 (`invariant`, `schedule_only`, `full_check`) usan datos de dos commits, 2145c998fcd0efb26353ae9b485854f5f8696181 (v4) y d69111f8994b60ecef995916fe4848150edcd7dd (v5). Entre ambos, el código de `src/` cambia solo en líneas que registran series por época y que no tocan a los algoritmos, el evaluador, el paro ni los límites. Las poblaciones iniciales de v5 coinciden con las de v4 para las mismas semillas.

#### 4.4.4 Parámetros y su origen

Ningún algoritmo se ajustó, así que no hay presupuesto de ajuste ni instancias de ajuste. Los parámetros son fijos.

Los parámetros de ILSMGWO, sus valores y su origen están en la Tabla 2 de §3.2. $H$ = 6 ranuras y la escala de la Cauchy truncada de 0.1 son elecciones fijas de implementación, y su atribución de origen a SHADE, JADE o L-SHADE está de leer los textos. El tamaño de población $P$ y las épocas $E$ son los de cada perfil (§4.3). La tabla declara de dónde viene cada valor; no se afirma que el valor sea óptimo.

### 4.5 Métricas y plan estadístico

#### 4.5.1 Plan congelado de la comparación principal y la ablación

El plan se fijó en el script de análisis de la comparación principal, publicado con el código, y no se cambió después. Se declara *post hoc*: no se prerregistró y, cuando se fijó el plan, las corridas de ILSMGWO frente a GWO y las de la ablación ya se habían inspeccionado.

- **Variable.** El valor final de cada corrida. Antes de la prueba, los valores a menos de 1e-8 de $f^*$ se igualan a $f^*$.
- **Prueba por función.** Rango con signo de Wilcoxon [23], de dos colas, pareada por semilla, con 30 pares. Las diferencias cero se descartan; si todas lo son, el resultado es empate con $p = 1$. La unidad de pareo es la población inicial: con la misma semilla, los dos brazos parten de la misma población inicial, y cada semilla es un par independiente de los demás. Los flujos aleatorios posteriores no se comparten, así que el pareo es parcial y esa población inicial común es toda su justificación. No corrimos una prueba no pareada como sensibilidad (§5.9).
- **Corrección.** Holm [24] dentro de cada familia contraste × suite × D × perfil. No hay corrección entre contrastes ni entre celdas. Por contraste son 4,430 pruebas.
- **Significancia.** Nivel $\alpha$ sobre el $p$ ajustado. El valor es $\alpha$ = 0.05.
- **W/T/L.** Es W si el $p$ ajustado es menor que $\alpha$ y la suma de rangos con signo favorece al primer brazo; L si favorece al segundo; T en otro caso. Se cuenta desde el lado del primer brazo. Los conteos W/T/L sumados sobre funciones, perfiles, grupos de horizonte o celdas son conteos de pruebas individuales, cada una con su propio Holm; son un resumen descriptivo, no una prueba, y no hay corrección entre celdas ni entre contrastes.
- **Efecto.** A12 de Vargha y Delaney [25], sin parear: $P(\text{primero mejor}) + 0.5\,P(\text{empate})$ sobre todos los pares de valores de las corridas de los dos brazos. Describe las distribuciones marginales, no las diferencias pareadas. Etiquetas descriptivas por $\lvert A_{12} - 0.5\rvert$: despreciable (menor que 0.06), pequeño (menor que 0.14), mediano (menor que 0.21) y grande en otro caso. Un W con efecto despreciable se informa como "significativo, de efecto despreciable" y no se presenta como ventaja práctica. Las etiquetas no cambian el W/T/L. El A12 de cada prueba está en el material suplementario S1 (`results/generated/S1_pruebas_pareadas.csv`, columna A12) y no en el Apéndice A.
- **Ingeniería.** Factibilidad primero (Deb) [22] sobre las corridas de los dos brazos juntas, con rangos promedio en los empates. La prueba se aplica a los rangos pareados. P3 no se aplica en esta suite.

#### 4.5.2 Niveles de afirmación

**Tabla 9.** Niveles de afirmación del plan estadístico.

| Nivel | Prueba y familia | Qué permite | Qué no permite |
|---|---|---|---|
| Por función (función × D × perfil × contraste) | Rango con signo pareada y Holm dentro de contraste × suite × D × perfil; A12 | Una diferencia en esa función, D y perfil | Generalizar a otras funciones; hablar de ventaja práctica con efecto despreciable; leer un empate como equivalencia |
| Por celda (suite × D × perfil) | (a) W/T/L descriptivo; (b) P3; (c) P2 | (a) Conteos por celda; (b) una afirmación inferencial sobre los problemas de la celda; (c) el orden de las variantes en la celda | Tratar el W/T/L como prueba de superioridad; usar P2 entre celdas |
| Por suite | Solo P3, con Holm sobre todas las celdas D × perfil de la suite | En CEC2014 y math, cuántas celdas son significativas | Agregar sobre D; en desplazadas, cualquier afirmación de significancia (§4.5.3) |
| Entre contrastes | Ninguna corrección | Leer cada contraste por separado | Juntar contrastes para atribuir un efecto a un mecanismo sin declarar que no hay corrección |
| En el tiempo (P1) | AUC de la ECDF, sin prueba | Diferencias descriptivas por bloque | Afirmaciones inferenciales; agregar sobre D |

#### 4.5.3 Análisis *post hoc* congelados antes de calcularse

Los datos de v4 y v5 ya se habían inspeccionado. Los criterios de P1, P2 y P3 se escribieron antes de ejecutar cada análisis y no se cambiaron umbrales, objetivos, perfiles de figura ni familias de corrección después. Si uno contradice a un resultado del plan anterior, se reportan los dos.

**P1. Desempeño en el tiempo.** ECDF, AUC, ERT y una vista de presupuesto fijo, calculados con nuestros scripts de análisis, publicados con el código, sobre el error $f - f^*$. El texto reporta y analiza la ECDF y la AUC. El ERT y el presupuesto fijo se calcularon y se publican con los resultados generados (`results/generated/anytime/<suite>/<D>/<perfil>/ert.csv` y `fixed_budget.csv`); no se analizan en el texto.

- **Valor de $f^*$.** En CEC2014, $100\,k$ para la función $k$. En desplazadas y math, el $f_{\text{global}}$ conocido, tomado de la tabla de óptimos del barrido; para desplazadas, el de la función base. Sphere, Rastrigin y Rosenbrock son clases propias de cmenlab con $f_{\text{global}} = 0$ y no aparecen en esa tabla, así que se usa $f^* = 0$. Los errores negativos por redondeo se recortan a 0.
- **Exclusiones.** Ingeniería, las funciones `unverified` y la `noisy`. La regla de `noisy` y el valor de $f^*$ de esas clases propias se añadieron como enmienda antes del cálculo completo, tras una prueba de humo sobre unos pocos bloques en la que no se miraron resultados de comparación.
- **Objetivos.** 51 objetivos de error log-espaciados, de 1e2 a 1e-8, con los valores por defecto del script.
- **Datos y resolución.** ILSMGWO y GWO de v4; ILSM-noUpd, ILSM-noMem, ILSM-lin e ILSM-lin-noMem de v5. ILSM-full no se duplica porque reproduce a ILSMGWO. La resolución es un punto por época más el punto inicial en NFE = $P$, no uno por evaluación. Los perfiles con pocas épocas dan ECDF gruesas.
- **Agregación.** Por bloque suite × D × perfil: 60 en desplazadas, 50 en CEC2014 y 60 en math. Nunca se agrega sobre D. Las ECDF de las figuras son las de los perfiles 10×5000, 200×250 y 5000×10, por suite y D.
- **Lectura.** La AUC es descriptiva y sin prueba. Una diferencia menor que el umbral de empate práctico, 0.02, se lee como empate. El umbral se fijó antes de ver los valores.

**P2. Ablación conjunta.** Friedman [26] con la corrección de Iman y Davenport [27], sobre GWO y las 5 variantes de ablación (con ILSM-full = ILSMGWO), con la mediana por problema como unidad [28]. Por suite × D × perfil en desplazadas, CEC2014 y math: 60 celdas, 50 y 60 respectivamente, sin ingeniería. Como prueba posterior, Holm con ILSMGWO como control contra cada una de las demás, dentro de cada celda. Esa prueba se calcula con nuestros scripts de análisis, publicados con el código. Los conteos W/T/L que producen, que son de rangos con suma no pareada, no se usan como evidencia.

**P3. Nivel suite.** Rango con signo de ILSMGWO frente a GWO sobre las medianas por problema, por celda suite × D × perfil, con Holm sobre todas las celdas D × perfil de cada suite: 50 en CEC2014, 60 en math y 60 en desplazadas. Se reportan $n$, el número de problemas con mediana menor para cada brazo, los empates, $p$ crudo y $p$ ajustado. No se aplica en ingeniería.

- **Suelo de significancia en desplazadas.** Con $n$ = 11 problemas por celda y Holm sobre 60 celdas, el menor $p$ ajustado alcanzable es 0.0586. Es mayor que 0.05, así que ninguna celda de desplazadas puede ser significativa a nivel suite, por construcción del diseño. Un resultado no significativo ahí no indica equivalencia ni ausencia de efecto. En CEC2014 y math, $n$ mínimo por celda es 30 y 32.

**E2. Misma función sin desplazar y desplazada.** Se congeló antes de calcularse. Funciones: las que están en math y en desplazadas (Ackley01, Alpine01, ChungReynolds, Csendes, DixonPrice, Griewank, Salomon y Zacharov), en todas las D y perfiles que tengan ambas. Unidad: la celda función × D × perfil. Datos: los resultados ya calculados del contraste `main`; no se hace ninguna prueba nueva. Estadístico: tabla cruzada de resultados W/T/L de ILSMGWO sin desplazar frente a desplazada, y A12 medio de ILSMGWO en cada versión. Lectura, descriptiva y sin prueba: se cuentan las celdas en que el resultado mejora para ILSMGWO al desplazar, las que no cambian y las que empeoran.

#### 4.5.4 Inconsistencias entre análisis

Declaramos tres, que afectan la comparación entre análisis y no los resultados de cada uno:

1. La prueba por función iguala a $f^*$ los valores a menos de 1e-8 de él. P2 y P3 usan el valor final sin ese ajuste.
2. P1 excluye las funciones `unverified` y `noisy` de math; P2 y P3 las incluyen. El conjunto de funciones de math difiere entre análisis.
3. En la función `noisy`, el valor final es una evaluación ruidosa.

### 4.6 Hardware, software y tiempos

- **Equipo.** Intel Core i5-12600KF, 16 CPU lógicas, 31 GB de RAM; 16 procesos en paralelo (`n_jobs=-1`).
- **Sistema operativo.** Linux, openSUSE Leap 16.0, núcleo de la serie 6.12, arquitectura x86_64.
- **Software.** Python, cmenpy, cmenlab, opfunu-core, enoppy-core, numpy, numba y pandas, con las versiones de `versions_v4.json` y `versions_v5.json`: Python 3.13.15, cmenpy 2026b2, cmenlab 2026a0, opfunu-core 2026.0, enoppy-core 0.1.2.1, numpy 2.5.4, numba 0.68.1 y pandas 3.1.2. Código de v4 en commit 2145c998fcd0efb26353ae9b485854f5f8696181 y de v5 en commit d69111f8994b60ecef995916fe4848150edcd7dd. El código que fija el diseño ejecutado (30 corridas, semillas 1000-1029, semilla de desplazamiento 2027) es `gwo_v4_2145c99.py`, que reutiliza `gwo_v3_2145c99.py`. El script del barrido (`gwo_budget_sweep_2145c99.py`) trae valores por defecto de corridas, semilla y desplazamiento que **no** son los ejecutados.: enlace del repositorio y lugar de publicación de los datos crudos (v5 es grande).
- **Tiempos.** `Runtime_s` se registró por corrida. Se midió con 16 procesos simultáneos y con la compilación JIT de numba incluida. No es una medida limpia de costo: cualquier tiempo se reporta solo como orden de magnitud y con esta salvedad. No se reporta tiempo por evaluación.

### 4.7 Desviaciones respecto de la buena práctica

> **Desviaciones del protocolo y limitaciones del diseño.** Las retomamos en la sección de amenazas a la validez.
>
> - **Sin prerregistro.** El diseño experimental no se prerregistró. Las corridas de ILSMGWO frente a GWO y las de la ablación ya se habían inspeccionado cuando se fijó el plan de análisis. Por eso todas las hipótesis y todas las pruebas son *post hoc*. Los únicos análisis cuyos criterios se congelaron por escrito antes de calcularse son P1, P2 y P3 y la comparación E2, y también son *post hoc*.
> - **Sin estado del arte ni ajuste.** El estudio compara ILSMGWO con GWO y con las 5 variantes de ablación (una de ellas, ILSM-full, reproduce a ILSMGWO). No incluye algoritmos del estado del arte ni variantes cercanas de GWO, así que no permite conclusiones frente a ellos. Ningún algoritmo se ajustó: los parámetros de ILSMGWO son fijos y GWO no tiene parámetros fuera de su programa lineal.
> - **El GWO comparado.** Es una reimplementación con selección codiciosa padre-hijo, la misma que usa ILSMGWO, y con $a$ llevado a cero en la última actualización. Puede comportarse distinto del GWO original. No se validó contra código de referencia.
> - **Condiciones comunes.** Ambos brazos comparten presupuesto de 50,000 evaluaciones (contando la población inicial), criterio de paro (solo el presupuesto), inicialización uniforme y recorte a la caja.
> - **Pareo por semilla.** El pareo significa que las dos corridas parten de la misma población inicial, y esa es la unidad de pareo declarada. No se supone ningún acoplamiento posterior de los flujos aleatorios, y no se corrió una prueba no pareada como sensibilidad.
> - **CEC2014.** No se usó su protocolo oficial: se corrieron 30 corridas y el mismo presupuesto en todas las dimensiones [21].
> - **Suite desplazada.** Se construyó con la semilla de desplazamiento 2027, fijada por el script de ejecución y no por los valores por defecto del script del barrido. Conserva los límites de la función base. Mide la sensibilidad a la ubicación del óptimo (el sesgo al origen o al centro), no la invarianza a traslaciones.
> - **Funciones con óptimo en el origen.** Los resultados de math se leen por grupo de ubicación del óptimo y no se suman entre grupos. No se interpretan como evidencia de calidad de ninguno de los algoritmos sin esa separación.
> - **Ingeniería.** Ambos algoritmos optimizan la función penalizada de enoppy, pero la evaluación ordena la solución final con factibilidad primero.
> - **Exclusiones.** Algunas se fijaron antes de la corrida: los problemas sin punto factible y las funciones numéricamente inutilizables en ciertas dimensiones. Otras son *post hoc*: un problema de ingeniería duplicado y, en el análisis en el tiempo, las funciones sin óptimo verificado o con ruido. Por eso los conjuntos de funciones de math difieren entre análisis. Además, la prueba por función iguala a $f^*$ los valores a menos de 1e-8 de él, y P2 y P3 usan el valor final sin ese ajuste.
> - **Comparaciones múltiples y efecto.** La corrección de Holm se aplica dentro de cada familia contraste × suite × D × perfil. No hay corrección entre celdas ni entre contrastes de ablación, así que los conteos agregados son descriptivos. El A12 se calcula sin parear y describe las distribuciones, no las diferencias pareadas.
> - **Potencia a nivel suite.** En desplazadas, con 11 problemas por celda, la prueba a nivel suite no puede alcanzar significancia tras la corrección: el menor $p$ ajustado posible es 0.0586. Su resultado no se interpreta como equivalencia.
> - **Tiempos de cómputo.** Se midieron con ejecución paralela y compilación JIT. Solo indican un orden de magnitud.

## 5. Resultados y discusión

Reportamos ILSMGWO frente a GWO con selección codiciosa y la ablación de ILSMGWO, con el diseño de §4. Cada cifra es por suite × D × perfil; un perfil es una partición E × P del presupuesto de 50,000 evaluaciones (10×5000 es E = 10 épocas con P = 5000 individuos). Hay 10 perfiles y cada celda reúne 30 corridas pareadas por semilla. Las pruebas por problema son Wilcoxon de rangos con signo pareado, con corrección de Holm por contraste × suite × D × perfil y α = 0.05. Los W/T/L se cuentan desde el primer brazo del contraste: W es una prueba en que el primer brazo tiene menor error. Un recuento de un mismo D sobre los perfiles es un resumen de conteo de ese D. No sumamos sobre D como prueba: los pocos recuentos que suman sobre D (los de AUC por perfil o en total y los de E2 en conjunto) se rotulan como resumen de conteo. Los análisis de §5.2, §5.3 y §5.6 son *post hoc* (§4.5.3). La sección no compara con algoritmos del estado del arte. Convención de conteos, válida para toda la sección: un W/T/L sumado sobre perfiles, grupos de horizonte, funciones o celdas es un conteo de pruebas individuales, cada una con su propio Holm; no es una prueba, y no hay corrección entre celdas ni entre contrastes. Los pies de tabla repiten la prueba, la corrección y α, y no repetimos esta salvedad en cada párrafo.

### 5.1 Comparación principal por prueba

La comparación es prueba por prueba (contraste `main`). Las funciones desplazadas van primero, después CEC2014, math e ingeniería. En cada tabla, las filas son D y las columnas son perfiles. Los resultados completos por prueba de ILSMGWO frente a GWO, una tabla por suite × D × perfil, están en el Apéndice A, que no incluye el A12 por prueba: esa columna está en el material suplementario S1 (`results/generated/S1_pruebas_pareadas.csv`, columna A12). Ninguna celda lleva negrita: la prueba por problema no declara un ganador a nivel de celda, solo cuenta victorias, empates y derrotas.

#### 5.1.1 Funciones desplazadas

**Tabla 10. W/T/L de ILSMGWO frente a GWO en funciones desplazadas (11 problemas por D), por D y perfil. Prueba: Wilcoxon de rangos con signo pareado por semilla (30 corridas); corrección: Holm por contraste × suite × D × perfil; α = 0.05. Efecto: A12 de Vargha-Delaney, con efecto despreciable si |A12 − 0.5| < 0.06; la mediana de A12 por celda se cita en el texto. Cada celda es W/T/L desde ILSMGWO.**

| D | 10×5000 | 25×2000 | 50×1000 | 100×500 | 200×250 | 250×200 | 500×100 | 1000×50 | 2000×25 | 5000×10 |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 10 | 10/1/0 | 10/1/0 | 11/0/0 | 11/0/0 | 11/0/0 | 11/0/0 | 8/3/0 | 6/5/0 | 6/4/1 | 7/0/4 |
| 20 | 4/7/0 | 10/1/0 | 10/1/0 | 11/0/0 | 11/0/0 | 10/1/0 | 11/0/0 | 8/3/0 | 7/2/2 | 7/2/2 |
| 30 | 1/8/2 | 10/0/1 | 9/1/1 | 8/3/0 | 9/2/0 | 9/2/0 | 8/3/0 | 7/3/1 | 7/1/3 | 8/0/3 |
| 50 | 1/2/8 | 6/4/1 | 8/2/1 | 8/1/2 | 8/1/2 | 8/0/3 | 7/1/3 | 7/1/3 | 7/0/4 | 7/0/4 |
| 80 | 2/1/8 | 0/6/5 | 6/3/2 | 7/1/3 | 7/1/3 | 8/1/2 | 7/1/3 | 7/0/4 | 7/0/4 | 7/0/4 |
| 120 | 1/1/9 | 0/2/9 | 0/6/5 | 7/0/4 | 7/1/3 | 7/0/4 | 7/0/4 | 7/0/4 | 7/0/4 | 7/0/4 |

Sumando los perfiles de cada D (conteo por D, no prueba), ILSMGWO gana más pruebas de las que pierde con D = 10 y D = 20, con 91/14/5 y 89/17/4. La ventaja se reduce al aumentar D: 76/23/11 con D = 30, 67/12/31 con D = 50, 58/14/38 con D = 80 y 50/10/50 con D = 120, donde las victorias y las derrotas se igualan. En las celdas con más victorias, ILSMGWO gana las 11 pruebas, por ejemplo con D = 10 y 200×250 (11/0/0, mediana de A12 de la celda 0.987) y con D = 20 y 200×250 (11/0/0). Una de las 11 victorias de D = 20 con 500×100 tiene efecto despreciable (1 victoria con |A12 − 0.5| < 0.06); en las demás celdas de desplazadas no hay victorias con efecto despreciable.

La caída ocurre en dos zonas de la Tabla 10.

- **Pocas épocas con D alto.** Con E = 10, ILSMGWO pierde la mayoría de las pruebas con D = 50, 80 y 120 (1/2/8, 2/1/8 y 1/1/9; mediana de A12 de la celda con D = 120 de 0.168). Con 25×2000 el resultado es 0/6/5 con D = 80 y 0/2/9 con D = 120, y con 50×1000 y D = 120 es 0/6/5. Con E = 10 y D = 20 casi todo empata (4/7/0), y con D = 30 el resultado es 1/8/2.
- **E = 5000, en todos los D.** Con 5000×10, ILSMGWO gana la mayoría de las pruebas pero también pierde algunas, y el resultado es el mismo con D = 10 (7/0/4) y con D = 120 (7/0/4). Las funciones que pierde son las mismas con D = 50 y D = 120: Ackley01, Rastrigin, Salomon y Zacharov; con D = 10 son Ackley01, Csendes, Rastrigin y Salomon. La causa no está identificada.

**Alcance.** Los recuentos valen por celda D × perfil. No sostienen una afirmación a nivel suite (§5.2) y no atribuyen ni la ventaja ni la caída a un componente, porque la comparación incluye a la propuesta con sus tres componentes a la vez; esa atribución es el tema de §5.4.

#### 5.1.2 CEC2014

**Tabla 11. W/T/L de ILSMGWO frente a GWO en CEC2014 (30 funciones por D), por D y perfil. Prueba: Wilcoxon de rangos con signo pareado por semilla; corrección: Holm por contraste × suite × D × perfil; α = 0.05. Efecto: A12 por celda (mediana sobre las funciones de la celda), citado en el texto. Cada celda es W/T/L desde ILSMGWO. No se usó el protocolo oficial de CEC2014 (mismo presupuesto en todos los D).**

| D | 10×5000 | 25×2000 | 50×1000 | 100×500 | 200×250 | 250×200 | 500×100 | 1000×50 | 2000×25 | 5000×10 |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 10 | 10/19/1 | 11/19/0 | 12/16/2 | 14/15/1 | 15/13/2 | 13/14/3 | 11/15/4 | 9/17/4 | 11/13/6 | 8/14/8 |
| 20 | 12/14/4 | 14/14/2 | 15/11/4 | 13/14/3 | 15/10/5 | 14/12/4 | 16/9/5 | 15/10/5 | 15/10/5 | 14/7/9 |
| 30 | 10/17/3 | 11/15/4 | 15/9/6 | 16/7/7 | 16/8/6 | 16/9/5 | 16/9/5 | 15/9/6 | 14/11/5 | 14/8/8 |
| 50 | 7/14/9 | 12/11/7 | 14/10/6 | 14/9/7 | 16/8/6 | 16/8/6 | 15/9/6 | 16/7/7 | 16/8/6 | 15/8/7 |
| 100 | 2/14/14 | 5/14/11 | 11/10/9 | 14/8/8 | 17/4/9 | 18/4/8 | 18/4/8 | 17/4/9 | 17/5/8 | 16/5/9 |

En CEC2014, sumando los perfiles de cada D (conteo por D, no prueba), ILSMGWO gana más pruebas de las que pierde en los cinco D, con 114/155/31 en D = 10, 143/111/46 en D = 20, 143/102/55 en D = 30, 141/92/67 en D = 50 y 135/72/93 en D = 100. Los empates son frecuentes: con D = 10, el resultado 114/155/31 tiene más empates que victorias o derrotas. Un empate de CEC2014 es de no detección y no de paridad en el óptimo. La ventaja se concentra en E intermedio y largo: con D = 100 y E ≥ 200, ILSMGWO gana más pruebas de las que pierde (por ejemplo 17/4/9 con 200×250 y 18/4/8 con 250×200).

Los contraejemplos son dos. Con D = 100 y pocas épocas ILSMGWO pierde: 2/14/14 con 10×5000 (mediana de A12 de la celda 0.327) y 5/14/11 con 25×2000. Con E = 5000 y D bajo la ventaja se reduce: 8/14/8 con D = 10 (mediana de A12 0.408) y 14/7/9 con D = 20. **Alcance.** El resultado es por celda y no se extiende a la suite: a nivel suite la ventaja es significativa en pocas celdas (§5.2).

#### 5.1.3 Math sin desplazar

**Tabla 12. W/T/L de ILSMGWO frente a GWO en funciones math sin desplazar (32 a 36 funciones por D), por D y perfil. Prueba: Wilcoxon de rangos con signo pareado por semilla; corrección: Holm por contraste × suite × D × perfil; α = 0.05. La tabla incluye los grupos de óptimo en el origen, fuera del origen y no verificado; la separación por grupo está en la Tabla 13. Cada celda es W/T/L desde ILSMGWO.**

| D | 10×5000 | 25×2000 | 50×1000 | 100×500 | 200×250 | 250×200 | 500×100 | 1000×50 | 2000×25 | 5000×10 |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 10 | 3/33/0 | 11/22/3 | 11/24/1 | 9/26/1 | 9/25/2 | 10/23/3 | 9/22/5 | 10/19/7 | 9/18/9 | 8/18/10 |
| 20 | 9/20/7 | 10/18/8 | 10/19/7 | 9/18/9 | 10/18/8 | 12/15/9 | 12/15/9 | 12/12/12 | 12/12/12 | 11/12/13 |
| 30 | 10/15/10 | 10/14/11 | 10/13/12 | 10/14/11 | 13/11/11 | 11/13/11 | 12/12/11 | 11/14/10 | 12/13/10 | 11/12/12 |
| 50 | 9/8/18 | 10/8/17 | 9/10/16 | 10/8/17 | 9/10/16 | 10/10/15 | 11/12/12 | 10/12/13 | 10/12/13 | 7/10/18 |
| 80 | 8/8/17 | 8/7/18 | 7/7/19 | 8/5/20 | 8/6/19 | 9/7/17 | 11/6/16 | 11/6/16 | 10/7/16 | 10/3/20 |
| 120 | 9/8/15 | 7/7/18 | 7/4/21 | 8/3/21 | 7/5/20 | 9/4/19 | 8/5/19 | 9/3/20 | 9/3/20 | 10/2/20 |

En math, la pérdida de ILSMGWO empieza con D = 50. Sumando los perfiles de cada D (conteo por D, no prueba), el resultado es 89/230/41 con D = 10, 107/159/94 con D = 20 y 110/131/109 con D = 30; con D = 50, 80 y 120 GWO gana más pruebas: 95/100/155, 90/62/178 y 83/44/193. La tabla mezcla grupos con signo opuesto, y por eso la separamos por la ubicación del óptimo, que no aparece en la tabla generada.

**Tabla 13. W/T/L de ILSMGWO frente a GWO en math por grupo de ubicación del óptimo, sumando los 10 perfiles de cada D (resumen de conteo por D; cada celda de la Tabla 12 se cuenta en un solo grupo). Prueba y corrección: las de la Tabla 12; α = 0.05. Los grupos suman la columna de math completa.**

| D | Math completa | Óptimo en el origen | Óptimo fuera del origen | Óptimo no verificado |
|:--|--:|--:|--:|--:|
| 10 | 89/230/41 | 18/148/24 | 40/44/6 | 31/38/11 |
| 20 | 107/159/94 | 20/105/65 | 64/18/8 | 23/36/21 |
| 30 | 110/131/109 | 18/85/87 | 59/15/16 | 33/31/6 |
| 50 | 95/100/155 | 15/50/125 | 53/10/27 | 27/40/3 |
| 80 | 90/62/178 | 8/29/143 | 48/7/35 | 34/26/0 |
| 120 | 83/44/193 | 8/26/146 | 40/3/47 | 35/15/0 |

Con el óptimo en el origen, GWO obtiene menor error en la mayoría de las pruebas para D ≥ 50: ILSMGWO tiene 15/50/125 con D = 50, 8/29/143 con D = 80 y 8/26/146 con D = 120. Con el óptimo fuera del origen, ILSMGWO gana más pruebas de las que pierde para D ≤ 50 (por ejemplo 64/18/8 en D = 20) y pierde más de las que gana con D = 120 (40/3/47). La columna de óptimo no verificado se muestra por completitud y no se interpreta (: claim para el grupo de óptimo no verificado). Que GWO gane donde el óptimo está en el origen e ILSMGWO gane fuera de él con D bajo es consistente con que el término $\lvert C\cdot L - x\rvert$ de GWO dependa del origen de coordenadas, pero esta comparación incluye a la propuesta y no es soporte independiente de esa lectura. Tampoco muestra que ILSMGWO sea equivariante: la suite no mide equivarianza.

Con D = 10 casi todo empata en el perfil 10×5000 (3/33/0), un contraejemplo más del patrón. Los empates del grupo de óptimo en el origen incluyen casos en que ambos algoritmos llegan al óptimo, así que un empate allí no mide calidad.

#### 5.1.4 Ingeniería

**Tabla 14. W/T/L de ILSMGWO frente a GWO en 20 problemas de ingeniería con D propia de cada problema, por perfil. Prueba: rangos de factibilidad primero sobre las corridas de los dos brazos juntos y Wilcoxon pareado; corrección: Holm por contraste × perfil; α = 0.05. Cada celda es W/T/L desde ILSMGWO.**

| D | 10×5000 | 25×2000 | 50×1000 | 100×500 | 200×250 | 250×200 | 500×100 | 1000×50 | 2000×25 | 5000×10 |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| propia | 9/7/4 | 7/10/3 | 7/8/5 | 8/8/4 | 8/7/5 | 8/6/6 | 7/6/7 | 7/5/8 | 6/5/9 | 3/5/12 |

La comparación ordena la solución final con factibilidad primero: las soluciones factibles van antes que las infactibles, y entre las infactibles se comparan por violación de restricciones. En 5 problemas ninguno de los dos brazos encuentra un punto factible en ningún perfil; en esos solo se compara la violación. El signo del resultado cambia con el perfil: con E = 10 ILSMGWO obtiene 9/7/4 (mediana de A12 0.608) y con E = 5000 obtiene 3/5/12 (mediana de A12 0.161); la suma de los perfiles es 70/67/63. El resultado vale para estos 20 problemas y este criterio de orden. La búsqueda optimiza la función penalizada y la evaluación ordena con factibilidad primero, de modo que los criterios no coinciden; no atribuimos el cambio de signo a ningún componente.

#### 5.1.5 Resumen visual por celda

![Mapas de calor de (W − L)/(W + T + L) de ILSMGWO frente a GWO por D y perfil, en funciones desplazadas, CEC2014, math sin desplazar e ingeniería](figures/fig_wtl_heatmap.png)

*Figura 2. (W − L)/(W + T + L) de ILSMGWO frente a GWO por D y perfil, con los mismos datos de las Tablas 10, 11, 12 y 14. Azul: más victorias de ILSMGWO; naranja: más victorias de GWO; cada celda imprime su W/T/L. Prueba, corrección y α: las de las tablas citadas (Wilcoxon pareado, Holm por contraste × suite × D × perfil, α = 0.05). El color no muestra el tamaño de la familia (11, 30, 32 a 36 y 20 problemas) ni el tamaño de efecto; es un resumen visual, no una prueba. En ingeniería hay una sola fila.*

El color del mapa no distingue el tamaño de la familia de cada suite ni el tamaño de efecto de cada celda, y no marca las victorias con efecto despreciable; para eso están las tablas de §5.1 y las cifras citadas en el texto.

### 5.2 Nivel suite y lectura doble con Friedman

Dos análisis *post hoc*, congelados antes de calcularse (P2 y P3, §4.5.3), se leen juntos. Ninguno es la comparación por prueba de §5.1; cada uno responde con una unidad y una familia de corrección distintas. Reportamos las dos lecturas sin elegir la favorable.

#### 5.2.1 Nivel suite (P3)

La unidad es el problema: para cada celda D × perfil, un Wilcoxon de rangos con signo compara las medianas por problema de ILSMGWO y de GWO. El Holm corrige sobre las celdas D × perfil de cada suite (60 en desplazadas, 50 en CEC2014 y 60 en math). Cada celda de las tablas imprime k/m/e (problemas con mediana menor para ILSMGWO, para GWO e iguales) y, entre paréntesis, el $p$ ajustado.

**Tabla 15. Nivel suite, funciones desplazadas (*post hoc*, P3). Cada celda: problemas con mediana menor para ILSMGWO / para GWO / iguales, y entre paréntesis el $p$ ajustado. Prueba: Wilcoxon de rangos con signo sobre medianas por problema (n = 11 problemas); corrección: Holm sobre las 60 celdas D × perfil; α = 0.05. Ninguna celda es significativa; el menor $p$ ajustado alcanzable es 0.0586.**

| D | 10×5000 | 25×2000 | 50×1000 | 100×500 | 200×250 | 250×200 | 500×100 | 1000×50 | 2000×25 | 5000×10 |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 10 | 11/0/0 (0.059) | 11/0/0 (0.059) | 11/0/0 (0.059) | 11/0/0 (0.059) | 11/0/0 (0.059) | 11/0/0 (0.059) | 11/0/0 (0.059) | 11/0/0 (0.059) | 9/2/0 (1) | 7/4/0 (1) |
| 20 | 9/2/0 (0.8) | 10/1/0 (0.13) | 11/0/0 (0.059) | 11/0/0 (0.059) | 11/0/0 (0.059) | 11/0/0 (0.059) | 10/1/0 (0.8) | 10/1/0 (0.8) | 7/4/0 (1) | 8/3/0 (1) |
| 30 | 4/7/0 (1) | 10/1/0 (0.6) | 10/1/0 (0.8) | 11/0/0 (0.059) | 10/1/0 (0.8) | 9/2/0 (1) | 9/2/0 (1) | 9/2/0 (1) | 8/3/0 (1) | 8/3/0 (1) |
| 50 | 2/9/0 (1) | 8/3/0 (1) | 10/1/0 (0.8) | 9/2/0 (1) | 9/2/0 (1) | 8/3/0 (1) | 8/3/0 (1) | 7/4/0 (1) | 7/4/0 (1) | 7/4/0 (1) |
| 80 | 2/9/0 (1) | 3/8/0 (1) | 8/3/0 (1) | 8/3/0 (1) | 7/4/0 (1) | 8/3/0 (1) | 7/4/0 (1) | 7/4/0 (1) | 7/4/0 (1) | 7/4/0 (1) |
| 120 | 2/9/0 (1) | 1/10/0 (0.13) | 0/11/0 (0.059) | 7/4/0 (1) | 7/4/0 (1) | 7/4/0 (1) | 7/4/0 (1) | 7/4/0 (1) | 7/4/0 (1) | 7/4/0 (1) |

**Tabla 16. Nivel suite, CEC2014 (*post hoc*, P3). Cada celda: problemas con mediana menor para ILSMGWO / para GWO / iguales, y entre paréntesis el $p$ ajustado. Prueba: Wilcoxon de rangos con signo sobre medianas por problema (n = 30 problemas); corrección: Holm sobre las 50 celdas D × perfil; α = 0.05. Efecto: correlación biserial de rangos pareada en el texto.**

| D | 10×5000 | 25×2000 | 50×1000 | 100×500 | 200×250 | 250×200 | 500×100 | 1000×50 | 2000×25 | 5000×10 |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 10 | 24/6/0 (0.00091) | 20/10/0 (0.27) | 24/6/0 (0.4) | 21/9/0 (0.54) | 22/8/0 (0.023) | 21/9/0 (0.54) | 22/8/0 (0.29) | 19/11/0 (0.94) | 18/12/0 (1) | 14/16/0 (1) |
| 20 | 18/12/0 (0.94) | 19/11/0 (0.65) | 19/11/0 (0.84) | 18/12/0 (1) | 20/10/0 (0.28) | 18/12/0 (0.73) | 16/14/0 (1) | 19/11/0 (0.65) | 16/14/0 (1) | 17/13/0 (1) |
| 30 | 17/13/0 (1) | 17/13/0 (1) | 21/9/0 (0.36) | 20/10/0 (0.65) | 21/9/0 (0.7) | 17/13/0 (1) | 20/10/0 (0.73) | 17/13/0 (1) | 16/14/0 (1) | 18/12/0 (1) |
| 50 | 14/16/0 (1) | 18/12/0 (1) | 17/13/0 (1) | 19/11/0 (1) | 20/10/0 (0.65) | 19/11/0 (0.94) | 20/10/0 (0.72) | 19/11/0 (0.73) | 18/12/0 (0.89) | 18/12/0 (0.79) |
| 100 | 7/23/0 (0.17) | 11/19/0 (1) | 17/13/0 (1) | 18/12/0 (0.69) | 21/9/0 (0.18) | 20/10/0 (0.27) | 19/11/0 (0.29) | 19/11/0 (0.26) | 18/12/0 (0.25) | 17/13/0 (0.73) |

**Tabla 17. Nivel suite, math sin desplazar (*post hoc*, P3). Cada celda: problemas con mediana menor para ILSMGWO / para GWO / iguales, y entre paréntesis el $p$ ajustado. Prueba: Wilcoxon de rangos con signo sobre medianas por problema (n = 32 a 36 problemas, todos los grupos de óptimo); corrección: Holm sobre las 60 celdas D × perfil; α = 0.05. Se usa el valor final sin el ajuste a $f^*$ de la prueba por función.**

| D | 10×5000 | 25×2000 | 50×1000 | 100×500 | 200×250 | 250×200 | 500×100 | 1000×50 | 2000×25 | 5000×10 |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 10 | 21/10/5 (0.21) | 24/7/5 (0.064) | 22/9/5 (1) | 18/12/6 (1) | 20/8/8 (1) | 20/8/8 (1) | 15/14/7 (1) | 11/15/10 (1) | 11/16/9 (1) | 12/16/8 (1) |
| 20 | 19/16/1 (1) | 20/15/1 (1) | 15/19/2 (1) | 18/16/2 (1) | 15/19/2 (1) | 16/18/2 (1) | 15/18/3 (1) | 16/16/4 (1) | 15/17/4 (1) | 15/17/4 (1) |
| 30 | 16/18/1 (1) | 15/19/1 (1) | 16/18/1 (1) | 13/20/2 (1) | 16/17/2 (1) | 17/16/2 (1) | 16/17/2 (1) | 16/15/4 (1) | 15/16/4 (1) | 15/17/3 (1) |
| 50 | 14/19/2 (1) | 12/21/2 (1) | 12/21/2 (1) | 13/20/2 (1) | 13/19/3 (1) | 14/18/3 (1) | 15/17/3 (1) | 15/17/3 (1) | 14/18/3 (1) | 14/18/3 (1) |
| 80 | 12/19/2 (1) | 11/20/2 (1) | 10/21/2 (1) | 9/22/2 (1) | 10/21/2 (1) | 11/20/2 (1) | 14/17/2 (1) | 14/16/3 (1) | 14/16/3 (1) | 10/20/3 (1) |
| 120 | 15/16/1 (1) | 11/20/1 (1) | 9/22/1 (1) | 9/22/1 (1) | 10/21/1 (1) | 9/22/1 (1) | 10/21/1 (1) | 10/20/2 (1) | 10/20/2 (1) | 10/20/2 (1) |

A nivel suite, la diferencia entre ILSMGWO y GWO es significativa en 2 de 50 celdas de CEC2014, en 0 de 60 de math y en 0 de 60 de desplazadas. Las dos celdas de CEC2014 favorecen a ILSMGWO. En ellas, ILSMGWO tiene la mediana menor en 24/6/0 problemas con D = 10 y 10×5000 ($p$ ajustado 0.000912, correlación biserial de rangos pareada 0.82) y en 22/8/0 con D = 10 y 200×250 ($p$ ajustado 0.0225, correlación biserial 0.70); esto sugiere una ventaja de ILSMGWO en esas dos celdas y no en la suite. Fuera de ellas, la ventaja por prueba de CEC2014 (§5.1.2) no se sostiene tras corregir sobre las celdas: con D = 100 y 10×5000, GWO tiene la mediana menor en la mayoría de los problemas (7/23/0, $p$ ajustado 0.167, no significativo).

En desplazadas el resultado de 0 de 60 no es un hallazgo sobre el algoritmo. Con n = 11 problemas el menor $p$ exacto de dos colas es $2/2^{n}$; multiplicado por las 60 celdas de la familia queda 0.0586, mayor que α. Ninguna celda puede ser significativa, ni siquiera con todos los problemas a favor: con D = 10 y 200×250 el resultado es 11/0/0 y el $p$ ajustado es 0.0586. El piso es simétrico: con D = 120 y 50×1000 GWO tiene la mediana menor en todos los problemas (0/11/0) y el $p$ ajustado vuelve a ser 0.0586. Un resultado no significativo aquí no indica equivalencia ni ausencia de efecto.

En math tampoco hay celdas significativas. La más cercana es D = 10 con 25×2000, con 24/7/5 y $p$ ajustado 0.0639. La tabla mezcla los grupos de óptimo en el origen y fuera del origen, que tienen efectos de signo opuesto (Tabla 13); no calculamos P3 por grupo. Con D = 120 y 50×1000 el resultado es 9/22/1 (problemas con mediana menor para ILSMGWO / para GWO / iguales). El resultado no autoriza a decir que ILSMGWO y GWO son equivalentes en math.

#### 5.2.2 Friedman y post hoc (P2)

P2 compara seis algoritmos a la vez (GWO y las cinco variantes de ablación, con ILSM-full = ILSMGWO) con la mediana por problema como unidad, por celda D × perfil. Las tablas de Friedman dan el rango medio de cada algoritmo (menor es mejor) y el $p$ de Iman-Davenport; las tablas de post hoc dan el $p$ de Holm de ILSMGWO, como control, frente a cada competidor dentro de la celda. Las tablas muestran los perfiles 10×5000, 200×250 y 5000×10; los recuentos del texto cubren los 10 perfiles.

**Tabla 18. Rangos medios de Friedman en funciones desplazadas (*post hoc*, P2), por perfil y D; menor es mejor. Prueba: Friedman con corrección de Iman-Davenport sobre las medianas por problema (n = 11); α = 0.05. Se muestran los perfiles 10×5000, 200×250 y 5000×10. El omnibus es significativo en 60 de 60 celdas.**

| perfil | D | ILSMGWO | ILSM-noUpd | ILSM-noMem | ILSM-lin | ILSM-lin-noMem | GWO | p (I-D) |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|
| 10×5000 | 10 | 2.45 | 2.82 | 1.73 | 3.82 | 4.27 | 5.91 | 4.3e-10 |
| 10×5000 | 20 | 2.36 | 3.36 | 1.27 | 4.73 | 5.00 | 4.27 | 3.6e-09 |
| 10×5000 | 30 | 2.64 | 3.73 | 1.55 | 5.45 | 5.09 | 2.55 | 2.7e-11 |
| 10×5000 | 50 | 3.18 | 4.36 | 1.73 | 5.36 | 4.18 | 2.18 | 8.2e-08 |
| 10×5000 | 80 | 3.18 | 4.00 | 1.64 | 5.55 | 4.36 | 2.27 | 1.2e-08 |
| 10×5000 | 120 | 3.18 | 4.09 | 1.91 | 5.45 | 4.27 | 2.09 | 1.9e-07 |
| 200×250 | 10 | 2.59 | 3.05 | 1.95 | 3.50 | 3.91 | 6.00 | 1.7e-10 |
| 200×250 | 20 | 2.82 | 3.73 | 1.18 | 3.45 | 3.91 | 5.91 | 2.9e-11 |
| 200×250 | 30 | 2.73 | 4.18 | 1.27 | 3.36 | 3.91 | 5.55 | 7.9e-09 |
| 200×250 | 50 | 2.45 | 4.18 | 1.64 | 3.55 | 4.27 | 4.91 | 2e-05 |
| 200×250 | 80 | 2.73 | 4.45 | 1.36 | 3.82 | 4.82 | 3.82 | 7.6e-06 |
| 200×250 | 120 | 2.64 | 4.45 | 1.36 | 3.73 | 5.09 | 3.73 | 8.5e-07 |
| 5000×10 | 10 | 1.91 | 4.18 | 4.91 | 1.91 | 5.45 | 2.64 | 1.1e-11 |
| 5000×10 | 20 | 1.82 | 4.18 | 5.18 | 1.73 | 5.45 | 2.64 | 7.9e-16 |
| 5000×10 | 30 | 1.45 | 4.45 | 5.00 | 2.09 | 5.55 | 2.45 | 2.2e-18 |
| 5000×10 | 50 | 1.36 | 4.27 | 5.27 | 2.36 | 5.45 | 2.27 | 1.3e-19 |
| 5000×10 | 80 | 1.73 | 4.27 | 4.64 | 2.36 | 5.73 | 2.27 | 3.6e-13 |
| 5000×10 | 120 | 1.55 | 4.27 | 5.18 | 2.27 | 5.45 | 2.27 | 1.4e-16 |

**Tabla 19. Rangos medios de Friedman en CEC2014 (*post hoc*, P2), por perfil y D; menor es mejor. Prueba: Friedman con corrección de Iman-Davenport sobre las medianas por problema (n = 30); α = 0.05. Se muestran los perfiles 10×5000, 200×250 y 5000×10. El omnibus es significativo en 49 de 50 celdas.**

| perfil | D | ILSMGWO | ILSM-noUpd | ILSM-noMem | ILSM-lin | ILSM-lin-noMem | GWO | p (I-D) |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|
| 10×5000 | 10 | 3.07 | 3.00 | 2.53 | 3.63 | 3.90 | 4.87 | 6.4e-06 |
| 10×5000 | 20 | 3.10 | 2.97 | 2.40 | 4.00 | 4.37 | 4.17 | 2.8e-05 |
| 10×5000 | 30 | 2.67 | 3.63 | 2.73 | 3.90 | 4.33 | 3.73 | 0.0014 |
| 10×5000 | 50 | 2.80 | 3.17 | 2.40 | 4.80 | 4.57 | 3.27 | 1e-08 |
| 10×5000 | 100 | 3.23 | 3.80 | 2.07 | 5.30 | 4.37 | 2.23 | 3.5e-17 |
| 200×250 | 10 | 2.82 | 3.40 | 2.80 | 3.52 | 3.77 | 4.70 | 0.00032 |
| 200×250 | 20 | 3.18 | 3.40 | 2.42 | 3.60 | 3.77 | 4.63 | 0.00021 |
| 200×250 | 30 | 2.90 | 3.63 | 2.40 | 3.53 | 4.10 | 4.43 | 0.0001 |
| 200×250 | 50 | 2.70 | 3.63 | 2.73 | 3.37 | 4.23 | 4.33 | 0.00041 |
| 200×250 | 100 | 2.33 | 3.90 | 2.57 | 3.53 | 4.80 | 3.87 | 1.2e-07 |
| 5000×10 | 10 | 2.22 | 4.13 | 4.83 | 2.68 | 4.83 | 2.30 | 6.9e-17 |
| 5000×10 | 20 | 2.07 | 3.87 | 4.90 | 2.23 | 5.43 | 2.50 | 3.5e-27 |
| 5000×10 | 30 | 1.87 | 3.97 | 4.93 | 2.47 | 5.37 | 2.40 | 3.9e-28 |
| 5000×10 | 50 | 2.10 | 4.03 | 4.63 | 2.47 | 5.37 | 2.40 | 2.7e-22 |
| 5000×10 | 100 | 2.17 | 3.87 | 4.87 | 2.43 | 5.23 | 2.43 | 2e-21 |

**Tabla 20. Rangos medios de Friedman en math sin desplazar (*post hoc*, P2), por perfil y D; menor es mejor. Prueba: Friedman con corrección de Iman-Davenport sobre las medianas por problema (n = 32 a 36); α = 0.05. Se muestran los perfiles 10×5000, 200×250 y 5000×10. El omnibus es significativo en 60 de 60 celdas.**

| perfil | D | ILSMGWO | ILSM-noUpd | ILSM-noMem | ILSM-lin | ILSM-lin-noMem | GWO | p (I-D) |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|
| 10×5000 | 10 | 3.25 | 2.83 | 2.72 | 3.47 | 4.81 | 3.92 | 3.1e-07 |
| 10×5000 | 20 | 2.90 | 3.07 | 2.71 | 4.35 | 4.62 | 3.35 | 7.7e-07 |
| 10×5000 | 30 | 2.67 | 3.30 | 2.99 | 4.01 | 5.04 | 2.99 | 1.7e-08 |
| 10×5000 | 50 | 2.74 | 3.14 | 3.26 | 4.17 | 5.00 | 2.69 | 1.9e-09 |
| 10×5000 | 80 | 2.76 | 2.94 | 3.62 | 3.97 | 5.17 | 2.55 | 9.5e-11 |
| 10×5000 | 120 | 2.30 | 2.86 | 4.30 | 3.67 | 5.17 | 2.70 | 2.7e-13 |
| 200×250 | 10 | 3.38 | 3.25 | 2.71 | 3.53 | 4.01 | 4.12 | 0.0019 |
| 200×250 | 20 | 3.38 | 3.88 | 2.46 | 3.83 | 4.06 | 3.40 | 0.0014 |
| 200×250 | 30 | 3.14 | 4.03 | 2.37 | 3.73 | 4.43 | 3.30 | 1e-05 |
| 200×250 | 50 | 3.10 | 3.97 | 2.66 | 3.41 | 4.86 | 3.00 | 2.7e-07 |
| 200×250 | 80 | 3.12 | 3.94 | 2.76 | 3.73 | 4.76 | 2.70 | 1.3e-06 |
| 200×250 | 120 | 2.95 | 3.80 | 2.98 | 3.64 | 5.02 | 2.61 | 1.4e-07 |
| 5000×10 | 10 | 2.50 | 3.71 | 4.67 | 2.94 | 4.67 | 2.51 | 1e-13 |
| 5000×10 | 20 | 2.35 | 3.69 | 4.94 | 2.61 | 4.85 | 2.56 | 4.3e-20 |
| 5000×10 | 30 | 2.09 | 3.76 | 5.14 | 2.41 | 5.14 | 2.46 | 6.4e-32 |
| 5000×10 | 50 | 2.06 | 3.76 | 5.07 | 2.46 | 5.24 | 2.41 | 1.1e-34 |
| 5000×10 | 80 | 2.26 | 3.73 | 4.85 | 2.48 | 5.39 | 2.29 | 1.2e-30 |
| 5000×10 | 120 | 2.34 | 3.58 | 4.94 | 2.61 | 5.31 | 2.22 | 6.7e-26 |

La configuración completa no tiene el mejor rango medio de su propia ablación en la mayoría de las celdas. ILSM-noMem es el primero en 43 de 60 celdas de desplazadas, frente a 14 de ILSMGWO; en CEC2014 lo es en 31 de 50 frente a 19; y en math en 26 de 60 frente a 19 de ILSMGWO y 13 de GWO. GWO no es el primero en ninguna celda de desplazadas (0) ni de CEC2014 (0).

El primer lugar no es el mismo en todas las celdas, y los recuentos anteriores no se leen como una regla por perfil. Hay celdas con otro orden: en desplazadas con D = 20 y 5000×10, ILSM-lin queda por delante de ILSMGWO (1.73 frente a 1.82); en math con D = 120 y 5000×10, GWO queda por delante (2.22 frente a 2.34); en math con D = 120 y 10×5000, ILSM-noMem queda quinto de seis (4.30, por delante solo de ILSM-lin-noMem con 5.17) e ILSMGWO primero (2.30), con un $p$ ajustado del post hoc de 7.61e-05 a favor de ILSMGWO; y con E = 10 y D ≥ 50 en desplazadas GWO obtiene mejor rango que ILSMGWO (2.18 frente a 3.18 con D = 50). El rango es relativo a los seis algoritmos: cambiar el conjunto de variantes cambiaría los rangos.

**Tabla 21. Post hoc de Holm en funciones desplazadas (*post hoc*, P2): $p$ ajustado de cada competidor frente a ILSMGWO como control, dentro de cada celda. "+": ILSMGWO es significativamente mejor ($p$ ajustado < 0.05); "−": significativamente peor (en las celdas mostradas no hay ninguna). Prueba: z de diferencias de rangos medios de Friedman; corrección: Holm dentro de la celda; α = 0.05; sin tamaño de efecto. Se muestran los perfiles 10×5000, 200×250 y 5000×10.**

| perfil, D | GWO | ILSM-noUpd | ILSM-noMem | ILSM-lin | ILSM-lin-noMem |
|:--|--:|--:|--:|--:|--:|
| 10×5000, D = 10 | 7.4e-05 + | 0.72 | 0.72 | 0.26 | 0.091 |
| 10×5000, D = 20 | 0.05 | 0.34 | 0.34 | 0.012 + | 0.0048 + |
| 10×5000, D = 30 | 0.91 | 0.51 | 0.51 | 0.0021 + | 0.0084 + |
| 10×5000, D = 50 | 0.42 | 0.42 | 0.27 | 0.031 + | 0.42 |
| 10×5000, D = 80 | 0.51 | 0.51 | 0.21 | 0.015 + | 0.42 |
| 10×5000, D = 120 | 0.51 | 0.51 | 0.44 | 0.022 + | 0.51 |
| 200×250, D = 10 | 9.6e-05 + | 0.85 | 0.85 | 0.76 | 0.39 |
| 200×250, D = 20 | 0.00053 + | 0.51 | 0.16 | 0.51 | 0.51 |
| 200×250, D = 30 | 0.0021 + | 0.27 | 0.27 | 0.43 | 0.28 |
| 200×250, D = 50 | 0.01 + | 0.091 | 0.34 | 0.34 | 0.091 |
| 200×250, D = 80 | 0.34 | 0.12 | 0.26 | 0.34 | 0.044 + |
| 200×250, D = 120 | 0.34 | 0.091 | 0.33 | 0.34 | 0.01 + |
| 5000×10, D = 10 | 0.72 | 0.013 + | 0.00068 + | 1 | 4.4e-05 + |
| 5000×10, D = 20 | 0.61 | 0.0091 + | 9.9e-05 + | 0.91 | 2.6e-05 + |
| 5000×10, D = 30 | 0.42 | 0.00051 + | 3.5e-05 + | 0.43 | 1.5e-06 + |
| 5000×10, D = 50 | 0.42 | 0.0008 + | 3.8e-06 + | 0.42 | 1.5e-06 + |
| 5000×10, D = 80 | 0.85 | 0.0043 + | 0.0011 + | 0.85 | 2.7e-06 + |
| 5000×10, D = 120 | 0.72 | 0.0019 + | 2.1e-05 + | 0.72 | 4.8e-06 + |

**Tabla 22. Post hoc de Holm en CEC2014 (*post hoc*, P2): $p$ ajustado de cada competidor frente a ILSMGWO como control, dentro de cada celda. "+": ILSMGWO es significativamente mejor ($p$ ajustado < 0.05). Prueba: z de diferencias de rangos medios de Friedman; corrección: Holm dentro de la celda; α = 0.05; sin tamaño de efecto. Se muestran los perfiles 10×5000, 200×250 y 5000×10.**

| perfil, D | GWO | ILSM-noUpd | ILSM-noMem | ILSM-lin | ILSM-lin-noMem |
|:--|--:|--:|--:|--:|--:|
| 10×5000, D = 10 | 0.00097 + | 0.89 | 0.72 | 0.72 | 0.34 |
| 10×5000, D = 20 | 0.11 | 0.78 | 0.29 | 0.19 | 0.044 + |
| 10×5000, D = 30 | 0.082 | 0.091 | 0.89 | 0.043 + | 0.0028 + |
| 10×5000, D = 50 | 1 | 1 | 1 | 0.00017 + | 0.001 + |
| 10×5000, D = 100 | 0.077 | 0.24 | 0.063 | 9.4e-05 + | 0.063 |
| 200×250, D = 10 | 0.00048 + | 0.45 | 0.97 | 0.44 | 0.2 |
| 200×250, D = 20 | 0.013 + | 0.78 | 0.45 | 0.78 | 0.68 |
| 200×250, D = 30 | 0.0075 + | 0.39 | 0.39 | 0.39 | 0.052 |
| 200×250, D = 50 | 0.0036 + | 0.16 | 0.94 | 0.34 | 0.006 + |
| 200×250, D = 100 | 0.0047 + | 0.0047 + | 0.63 | 0.026 + | 1.6e-06 + |
| 5000×10, D = 10 | 0.86 | 0.00022 + | 3e-07 + | 0.67 | 3e-07 + |
| 5000×10, D = 20 | 0.74 | 0.00058 + | 1.8e-08 + | 0.74 | 1.6e-11 + |
| 5000×10, D = 30 | 0.43 | 4.1e-05 + | 8.7e-10 + | 0.43 | 2.2e-12 + |
| 5000×10, D = 50 | 0.9 | 0.00019 + | 6.3e-07 + | 0.9 | 6.8e-11 + |
| 5000×10, D = 100 | 1 | 0.0013 + | 9.1e-08 + | 1 | 1.1e-09 + |

**Tabla 23. Post hoc de Holm en math sin desplazar (*post hoc*, P2): $p$ ajustado de cada competidor frente a ILSMGWO como control, dentro de cada celda. "+": ILSMGWO es significativamente mejor ($p$ ajustado < 0.05). Prueba: z de diferencias de rangos medios de Friedman; corrección: Holm dentro de la celda; α = 0.05; sin tamaño de efecto. Se muestran los perfiles 10×5000, 200×250 y 5000×10.**

| perfil, D | GWO | ILSM-noUpd | ILSM-noMem | ILSM-lin | ILSM-lin-noMem |
|:--|--:|--:|--:|--:|--:|
| 10×5000, D = 10 | 0.52 | 0.69 | 0.69 | 0.69 | 0.0021 + |
| 10×5000, D = 20 | 0.94 | 1 | 1 | 0.0042 + | 0.00047 + |
| 10×5000, D = 30 | 0.96 | 0.48 | 0.96 | 0.011 + | 5.7e-07 + |
| 10×5000, D = 50 | 0.9 | 0.75 | 0.75 | 0.0056 + | 2.2e-06 + |
| 10×5000, D = 80 | 1 | 1 | 0.18 | 0.034 + | 8.4e-07 + |
| 10×5000, D = 120 | 0.46 | 0.46 | 7.6e-05 + | 0.0099 + | 3.9e-09 + |
| 200×250, D = 10 | 0.44 | 1 | 0.52 | 1 | 0.52 |
| 200×250, D = 20 | 0.95 | 0.77 | 0.19 | 0.77 | 0.49 |
| 200×250, D = 30 | 0.73 | 0.19 | 0.25 | 0.38 | 0.02 + |
| 200×250, D = 50 | 0.97 | 0.21 | 0.97 | 0.97 | 0.00043 + |
| 200×250, D = 80 | 0.71 | 0.3 | 0.71 | 0.56 | 0.0019 + |
| 200×250, D = 120 | 0.92 | 0.28 | 0.95 | 0.42 | 5.2e-05 + |
| 5000×10, D = 10 | 0.97 | 0.018 + | 4.5e-06 + | 0.63 | 4.5e-06 + |
| 5000×10, D = 20 | 1 | 0.0067 + | 1.9e-08 + | 1 | 5.7e-08 + |
| 5000×10, D = 30 | 0.81 | 0.00056 + | 4.1e-11 + | 0.81 | 4.1e-11 + |
| 5000×10, D = 50 | 0.74 | 0.00043 + | 6.3e-11 + | 0.74 | 5.3e-12 + |
| 5000×10, D = 80 | 1 | 0.0043 + | 7.4e-08 + | 1 | 4.9e-11 + |
| 5000×10, D = 120 | 1 | 0.025 + | 1.2e-07 + | 1 | 1.1e-09 + |

El recuento del post hoc sugiere que, dentro de la celda, ILSMGWO es significativamente mejor que GWO en 28 de 60 celdas de desplazadas, en 27 de 50 de CEC2014 y en 0 de 60 de math, y que en ninguna celda es significativamente peor (0 en desplazadas, 0 en CEC2014 y 0 en math); no incluye tamaño de efecto. En las tablas mostradas, las celdas con "+" frente a GWO están en 10×5000 y 200×250 con D bajo y no hay ninguna con 5000×10; por ejemplo, el $p$ ajustado es 7.44e-05 con D = 10 y 10×5000, y 0.0501 con D = 20 y 10×5000, ya sin llegar a α.

Frente a ILSM-noMem, ILSMGWO nunca es significativamente peor en ninguna celda de las tres suites (0 en desplazadas, 0 en CEC2014 y 0 en math), y con 5000×10 es significativamente mejor en todas las celdas: 6 de 6 en desplazadas, 5 de 5 en CEC2014 y 6 de 6 en math. "Nunca significativamente peor" no es equivalencia, y su alcance es ILSM-noMem: frente a ILSM-noUpd, en math ILSMGWO es significativamente peor en 1 celda.

#### 5.2.3 Por qué las dos lecturas difieren

**Tabla 24. Las dos lecturas juntas, por suite (*post hoc*, P2 y P3). Post hoc de Friedman: Holm dentro de la celda, ILSMGWO como control frente a GWO. Nivel suite: Wilcoxon sobre medianas por problema con Holm sobre las celdas D × perfil de la suite. α = 0.05. Los recuentos cuentan celdas D × perfil de cada suite y no son una prueba sobre la suite.**

| Suite | Post hoc de Friedman: celdas con ILSMGWO mejor que GWO | Post hoc: celdas con ILSMGWO peor que GWO | Nivel suite: celdas significativas | Piso del $p$ ajustado de nivel suite |
|:--|--:|--:|--:|--:|
| Desplazadas | 28 de 60 | 0 de 60 | 0 de 60 | 0.0586 |
| CEC2014 | 27 de 50 | 0 de 50 | 2 de 50 | 9.31e-08 |
| Math | 0 de 60 | 0 de 60 | 0 de 60 | 2.79e-08 |

Las lecturas no se contradicen, porque responden preguntas distintas.

1. **Tamaño de la familia.** El Holm del post hoc corrige dentro de la celda, con las pocas comparaciones del control frente a los demás algoritmos, y el menor $p$ se multiplica por ese número. El Holm de nivel suite corrige sobre 60 o 50 celdas. Son hipótesis y familias distintas, y no hay corrección entre las celdas del post hoc.
2. **Estadístico.** El post hoc usa diferencias de rangos medios de seis algoritmos a la vez, así que el rango de GWO depende de dónde caen las otras variantes: por ejemplo GWO es el último de los seis, con rango 5.91, en D = 10 y 10×5000. El nivel suite es un Wilcoxon exacto por pares y solo compara ILSMGWO con GWO.
3. **Piso con n = 11.** En desplazadas el piso de $p$ ajustado es 0.0586 porque $2/2^{n}\times m > 0.05$, con n = 11 problemas y m = 60 celdas; el post hoc no tiene ese piso. En CEC2014 y math el piso no limita (9.31e-08 y 2.79e-08), así que ahí la diferencia viene de la familia y del estadístico.

Ninguna de las dos lecturas autoriza a escribir que ILSMGWO es mejor que GWO en la suite, ni que no hay diferencia: a nivel suite la diferencia es significativa en 2 de 50 celdas de CEC2014, y en desplazadas el piso es de potencia.

### 5.3 Desempeño en el tiempo (ECDF/AUC, *post hoc*)

Esta subsección es descriptiva y no incluye pruebas (P1, §4.5.3). La ECDF da la fracción de combinaciones (problema, corrida, objetivo) resueltas en función de las evaluaciones, con 51 objetivos log-espaciados de 1e2 a 1e-8 sobre el error $f - f^*$; la AUC es el área bajo esa curva. Una diferencia de AUC menor que 0.02 se lee como empate práctico. Los perfiles de figura son 10×5000, 200×250 y 5000×10, por bloque suite × D × perfil: 60 bloques en desplazadas, 50 en CEC2014 y 60 en math. Se grafica un punto por época más el punto inicial, de modo que los perfiles con pocas épocas dan curvas gruesas. Math excluye las funciones de óptimo no verificado y la función ruidosa; ingeniería no entra.

#### 5.3.1 Funciones desplazadas

![ECDF de seis algoritmos en funciones desplazadas, por D (filas) y perfil 10×5000, 200×250 y 5000×10 (columnas)](figures/fig_ecdf_shifted.png)

*Figura 3. ECDF (fracción resuelta frente a evaluaciones, escala logarítmica) de ILSMGWO, GWO, ILSM-noUpd, ILSM-noMem, ILSM-lin e ILSM-lin-noMem en funciones desplazadas, con 51 objetivos de 1e2 a 1e-8 sobre $f - f^*$. Un panel por D y perfil. Análisis *post hoc* descriptivo: sin prueba, sin corrección y sin α; el efecto se mide con la diferencia de AUC (Tabla 25). Las curvas se resumen con la AUC de la tabla siguiente.*

**Tabla 25. AUC de la ECDF en funciones desplazadas, por D y perfil, para ILSMGWO, ILSM-noMem y GWO (*post hoc*, P1). Descriptiva: sin prueba, sin corrección y sin α. Una diferencia menor que 0.02 es un empate práctico. Se muestran los perfiles 10×5000, 200×250 y 5000×10.**

| D | 10×5000 ILSMGWO | 10×5000 ILSM-noMem | 10×5000 GWO | 200×250 ILSMGWO | 200×250 ILSM-noMem | 200×250 GWO | 5000×10 ILSMGWO | 5000×10 ILSM-noMem | 5000×10 GWO |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 10 | 0.166 | 0.165 | 0.140 | 0.324 | 0.328 | 0.141 | 0.276 | 0.115 | 0.123 |
| 20 | 0.088 | 0.093 | 0.087 | 0.215 | 0.241 | 0.092 | 0.179 | 0.066 | 0.078 |
| 30 | 0.065 | 0.068 | 0.067 | 0.155 | 0.184 | 0.077 | 0.124 | 0.050 | 0.063 |
| 50 | 0.045 | 0.047 | 0.046 | 0.086 | 0.110 | 0.058 | 0.067 | 0.036 | 0.047 |
| 80 | 0.032 | 0.033 | 0.032 | 0.052 | 0.062 | 0.044 | 0.038 | 0.024 | 0.034 |
| 120 | 0.024 | 0.024 | 0.024 | 0.037 | 0.042 | 0.034 | 0.027 | 0.017 | 0.028 |

En los perfiles 200×250 y 5000×10 con D ≤ 50, ILSMGWO resuelve más combinaciones por unidad de presupuesto que GWO: con 200×250 y D = 10 la AUC es 0.324 frente a 0.141 (diferencia 0.183), y con 5000×10 y D = 10 la diferencia es 0.153. ILSMGWO supera a GWO en más de 0.02 en 10 de los 10 bloques de D = 10, en 9 de D = 20, en 8 de D = 30 y en 6 de D = 50, y GWO no la supera en ningún bloque con esos D; en total son 33 de 60 bloques, con 0 a favor de GWO (resumen de conteo sobre D, no prueba). Con D = 80 y D = 120 todos los bloques empatan (10 y 10 de 10): la mayor diferencia es 0.016 con D = 80 y 0.007 con D = 120, con 1000×50.

Hay contrapartes. Con 10×5000, ILSMGWO y GWO empatan en 5 bloques (uno por D) y ILSMGWO supera a GWO en 1 (resumen de conteo por perfil sobre D, no prueba). La Tabla 25 incluye la AUC de ILSM-noMem, y ahí hay otra caída. Con 200×250, la AUC de ILSM-noMem supera a la de ILSMGWO en más de 0.02 con D = 20 (0.241 frente a 0.215, diferencia 0.026), con D = 30 (0.184 frente a 0.155, 0.029) y con D = 50 (0.110 frente a 0.086, 0.024). Estas diferencias son AUC de la variante menos AUC de ILSMGWO, de signo contrario al de las diferencias con GWO. También con 500×100 y D = 20 la diferencia es de 0.035, y con 5000×10 el signo se invierte (-0.161 con D = 10). Con 200×250 y esos D, ILSMGWO queda por debajo de ILSM-noMem en AUC; es una lectura descriptiva, sin prueba, y no la interpretamos más.

#### 5.3.2 CEC2014

![ECDF de seis algoritmos en CEC2014, por D (filas) y perfil 10×5000, 200×250 y 5000×10 (columnas)](figures/fig_ecdf_cec.png)

*Figura 4. ECDF de los seis algoritmos en CEC2014 (misma construcción que la Figura 3), con $f^* = 100k$ para la función $F_k$. Análisis *post hoc* descriptivo: sin prueba, sin corrección y sin α; el efecto se mide con la diferencia de AUC (Tabla 26). Todas las curvas se superponen y quedan en una fracción baja: por una limitación del análisis (objetivos congelados), esta figura no distingue a los algoritmos.*

**Tabla 26. AUC de la ECDF en CEC2014, por D y perfil, para ILSMGWO, ILSM-noMem y GWO (*post hoc*, P1). Descriptiva: sin prueba, sin corrección y sin α. Se muestran los perfiles 10×5000, 200×250 y 5000×10. El empate de los 50 bloques refleja la elección de objetivos, no paridad entre los algoritmos.**

| D | 10×5000 ILSMGWO | 10×5000 ILSM-noMem | 10×5000 GWO | 200×250 ILSMGWO | 200×250 ILSM-noMem | 200×250 GWO | 5000×10 ILSMGWO | 5000×10 ILSM-noMem | 5000×10 GWO |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 10 | 0.047 | 0.046 | 0.044 | 0.053 | 0.055 | 0.044 | 0.047 | 0.040 | 0.039 |
| 20 | 0.029 | 0.029 | 0.028 | 0.045 | 0.046 | 0.030 | 0.039 | 0.025 | 0.027 |
| 30 | 0.021 | 0.022 | 0.021 | 0.030 | 0.032 | 0.023 | 0.025 | 0.017 | 0.020 |
| 50 | 0.016 | 0.016 | 0.016 | 0.022 | 0.024 | 0.018 | 0.019 | 0.015 | 0.016 |
| 100 | 0.012 | 0.012 | 0.012 | 0.015 | 0.017 | 0.013 | 0.013 | 0.012 | 0.012 |

En CEC2014, los 10 bloques de cada D empatan (10 con D = 10, 10 con D = 20, 10 con D = 30, 10 con D = 50 y 10 con D = 100), de modo que las 50 diferencias de AUC entre ILSMGWO y GWO quedan dentro del umbral de empate (resumen de conteo sobre D: 50 empates, 0 a favor de ILSMGWO y 0 a favor de GWO); la mayor diferencia es 0.019. Este resultado es una limitación del análisis y no un resultado sobre los algoritmos. Con los objetivos congelados de 1e2 a 1e-8, entre 0.13 y 0.49 de las corridas de ILSMGWO por bloque terminan con un error de 1e2 o menor, y entre 0.13 y 0.45 en GWO, pero casi ninguna cruza los objetivos más bajos; por eso la fracción resuelta final no pasa de 0.102 y las AUC de la tabla quedan entre 0.012 y 0.055. El empate de AUC en CEC2014 no contradice las victorias por prueba de §5.1.2 ni el nivel suite de §5.2, y no es evidencia de paridad.

#### 5.3.3 Math sin desplazar

![ECDF de seis algoritmos en math sin desplazar, por D (filas) y perfil 10×5000, 200×250 y 5000×10 (columnas)](figures/fig_ecdf_math.png)

*Figura 5. ECDF de los seis algoritmos en math sin desplazar (misma construcción que la Figura 3); excluye las funciones de óptimo no verificado y la función ruidosa. Análisis *post hoc* descriptivo: sin prueba, sin corrección y sin α; el efecto se mide con la diferencia de AUC (Tabla 27). La figura no separa los grupos de ubicación del óptimo.*

**Tabla 27. AUC de la ECDF en math sin desplazar, por D y perfil, para ILSMGWO, ILSM-noMem y GWO (*post hoc*, P1). Descriptiva: sin prueba, sin corrección y sin α. Se muestran los perfiles 10×5000, 200×250 y 5000×10.**

| D | 10×5000 ILSMGWO | 10×5000 ILSM-noMem | 10×5000 GWO | 200×250 ILSMGWO | 200×250 ILSM-noMem | 200×250 GWO | 5000×10 ILSMGWO | 5000×10 ILSM-noMem | 5000×10 GWO |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 10 | 0.316 | 0.293 | 0.303 | 0.465 | 0.460 | 0.439 | 0.441 | 0.222 | 0.448 |
| 20 | 0.191 | 0.181 | 0.178 | 0.359 | 0.355 | 0.315 | 0.339 | 0.155 | 0.349 |
| 30 | 0.151 | 0.142 | 0.142 | 0.292 | 0.291 | 0.264 | 0.279 | 0.130 | 0.316 |
| 50 | 0.120 | 0.109 | 0.111 | 0.216 | 0.205 | 0.213 | 0.205 | 0.111 | 0.280 |
| 80 | 0.101 | 0.091 | 0.094 | 0.160 | 0.143 | 0.180 | 0.169 | 0.103 | 0.243 |
| 120 | 0.086 | 0.076 | 0.080 | 0.133 | 0.108 | 0.155 | 0.143 | 0.092 | 0.221 |

La AUC de math es consistente con que la ventaja en el tiempo de ILSMGWO se concentre en E intermedio y D bajo: con 200×250 y D = 20 la AUC es 0.359 frente a 0.315 (0.044). Los recuentos por D sugieren lo mismo: ILSMGWO supera a GWO en más de 0.02 en 6 de los 10 bloques de D = 10, en 8 de D = 20 y en 6 de D = 30, y con D ≥ 50 no lo supera en ningún bloque (0 con D = 50, 0 con D = 80 y 0 con D = 120). GWO supera a ILSMGWO en 2 bloques con D = 50, en 5 con D = 80 y en 6 con D = 120; con 5000×10 la diferencia es de -0.075 con D = 50 y de -0.078 con D = 120, mientras que con D = 10 es -0.007, un empate práctico. Este patrón es consistente con el de §5.1.3: en math, GWO resuelve más combinaciones con D alto. La AUC no está separada por ubicación del óptimo.

### 5.4 Ablación por partición del presupuesto

Cada contraste de ablación quita o cambia un componente por vez (Tabla 8) y se lee por D y por grupo de horizonte. Los grupos son: cortos (E = 10, 25 y 50), intermedios (E = 100, 200, 250 y 500) y largos (E = 1000, 2000 y 5000). Cada celda de la Tabla 28 suma W/T/L de los perfiles del grupo en ese D (11 problemas por perfil en desplazadas). Es un resumen de conteo por D y grupo; la prueba es la de cada celda D × perfil, que está en el Apéndice B. Cada contraste es su propia familia de corrección: no hay corrección entre contrastes, así que no comparamos significancia entre ellos. Las sumas sobre D no se usan. Los W/T/L por D que se citan abajo suman los perfiles de ese D y son conteos de pruebas individuales, no pruebas.

**Tabla 28. W/T/L de cada contraste de ablación en funciones desplazadas, por D y grupo de horizonte (cortos: E = 10 a 50; intermedios: E = 100 a 500; largos: E = 1000 a 5000). Contraste = primer brazo − segundo; W es una prueba en que gana el primer brazo. Prueba: Wilcoxon de rangos con signo pareado por semilla; corrección: Holm por contraste × suite × D × perfil; α = 0.05. Cada celda suma los perfiles del grupo en ese D; es un resumen de conteo, no una prueba.**

| contraste | D | cortos (10–50) | intermedios (100–500) | largos (1000–5000) |
|:--|--:|--:|--:|--:|
| noMem − GWO | 10 | 30/3/0 | 44/0/0 | 16/5/12 |
| noMem − GWO | 20 | 31/2/0 | 43/1/0 | 15/6/12 |
| noMem − GWO | 30 | 24/9/0 | 43/1/0 | 15/6/12 |
| noMem − GWO | 50 | 21/10/2 | 40/2/2 | 12/8/13 |
| noMem − GWO | 80 | 16/15/2 | 39/1/4 | 8/7/18 |
| noMem − GWO | 120 | 12/19/2 | 39/0/5 | 8/3/22 |
| full − noMem | 10 | 0/27/6 | 0/43/1 | 12/21/0 |
| full − noMem | 20 | 0/22/11 | 0/28/16 | 16/14/3 |
| full − noMem | 30 | 3/7/23 | 4/21/19 | 18/8/7 |
| full − noMem | 50 | 1/4/28 | 6/15/23 | 23/2/8 |
| full − noMem | 80 | 3/1/29 | 2/17/25 | 24/3/6 |
| full − noMem | 120 | 1/4/28 | 0/12/32 | 25/3/5 |
| full − noUpd | 10 | 0/31/2 | 0/44/0 | 14/19/0 |
| full − noUpd | 20 | 6/25/2 | 11/32/1 | 23/10/0 |
| full − noUpd | 30 | 16/15/2 | 22/21/1 | 23/10/0 |
| full − noUpd | 50 | 19/12/2 | 33/9/2 | 27/5/1 |
| full − noUpd | 80 | 20/11/2 | 39/1/4 | 29/2/2 |
| full − noUpd | 120 | 18/13/2 | 40/0/4 | 31/0/2 |
| noUpd − noMem | 10 | 1/31/1 | 0/36/8 | 10/16/7 |
| noUpd − noMem | 20 | 0/14/19 | 0/25/19 | 11/12/10 |
| noUpd − noMem | 30 | 1/4/28 | 1/14/29 | 14/10/9 |
| noUpd − noMem | 50 | 0/4/29 | 0/7/37 | 14/10/9 |
| noUpd − noMem | 80 | 2/2/29 | 1/3/40 | 16/9/8 |
| noUpd − noMem | 120 | 3/1/29 | 4/0/40 | 17/7/9 |
| full − lin | 10 | 1/31/1 | 1/43/0 | 0/33/0 |
| full − lin | 20 | 16/15/2 | 7/37/0 | 2/31/0 |
| full − lin | 30 | 25/6/2 | 13/31/0 | 3/30/0 |
| full − lin | 50 | 30/1/2 | 25/18/1 | 9/24/0 |
| full − lin | 80 | 29/2/2 | 32/12/0 | 13/20/0 |
| full − lin | 120 | 29/2/2 | 30/14/0 | 11/22/0 |
| noMem − lin-noMem | 10 | 15/18/0 | 7/36/1 | 5/28/0 |
| noMem − lin-noMem | 20 | 26/7/0 | 24/20/0 | 12/21/0 |
| noMem − lin-noMem | 30 | 28/4/1 | 35/9/0 | 17/16/0 |
| noMem − lin-noMem | 50 | 29/3/1 | 40/3/1 | 21/12/0 |
| noMem − lin-noMem | 80 | 31/2/0 | 40/4/0 | 22/11/0 |
| noMem − lin-noMem | 120 | 30/3/0 | 41/1/2 | 24/9/0 |
| lin-noMem − GWO | 10 | 27/6/0 | 40/4/0 | 11/10/12 |
| lin-noMem − GWO | 20 | 20/13/0 | 43/1/0 | 10/10/13 |
| lin-noMem − GWO | 30 | 11/12/10 | 40/4/0 | 7/10/16 |
| lin-noMem − GWO | 50 | 0/11/22 | 19/22/3 | 3/7/23 |
| lin-noMem − GWO | 80 | 0/0/33 | 0/21/23 | 0/6/27 |
| lin-noMem − GWO | 120 | 0/1/32 | 0/1/43 | 0/0/33 |

Las tablas equivalentes de CEC2014, math e ingeniería están en el Apéndice C. Abajo, las cifras de esas suites se citan por D.

#### 5.4.1 `schedule_only`: ILSM-noMem frente a GWO

Este contraste mide el efecto conjunto de la distancia $\lvert L - x\rvert$ y la planificación, sin memoria. Por D y grupo de horizonte (Tabla 28), ILSM-noMem gana a GWO en desplazadas con horizontes cortos e intermedios en todos los D: con D = 10 el resultado es 30/3/0 en cortos y 44/0/0 en intermedios. Con horizontes largos el resultado es mixto con D = 10 (16/5/12) y desfavorable con D = 120 (8/3/22). Los grupos son resúmenes de conteo, no pruebas. Con E = 5000, la variante sin memoria pierde todas las pruebas de desplazadas en cada D (primera columna de la Tabla 29; por ejemplo 0/0/11 con D = 10 y 0/0/11 con D = 120), lo que es consistente con que la planificación sin memoria no baste con horizontes largos. Con E = 2000 pierde en D alto en desplazadas (0/6/5 con D = 80 y 0/2/9 con D = 120) y en CEC2014 con D = 100 (0/15/15).

Fuera de desplazadas, `schedule_only` también pierde. En CEC2014 con D = 100 y horizontes largos el resultado es 14/28/48, con más derrotas que victorias; con D = 50 es 15/33/42, con más derrotas que victorias pero sin llegar a la mitad de las pruebas. En math, cuya tabla mezcla los grupos de ubicación del óptimo (§4.2.3), con D = 50 el resultado es 21/34/50 en cortos, 44/29/67 en intermedios y 18/20/67 en largos, y con D = 120 es 14/21/61, 29/24/75 y 20/9/67, con más derrotas que la mitad de las pruebas en los tres grupos. La ventaja de ILSM-noMem sobre GWO es, por tanto, un resultado de desplazadas y no se extiende a CEC2014 ni a math.

#### 5.4.2 `memory_total`: ILSMGWO frente a ILSM-noMem

**Tabla 29. Tabla 2 × 2 de planificación y memoria en funciones desplazadas, por D, con E = 5000 (5000×10) y E = 2000 (2000×25). `schedule_only` = ILSM-noMem − GWO; `memory_total` = ILSMGWO − ILSM-noMem; "ILSMGWO frente a GWO" = `main`. Cada celda es W/T/L desde el primer brazo (11 problemas). Prueba: Wilcoxon de rangos con signo pareado por semilla; corrección: Holm por contraste × suite × D × perfil; α = 0.05. No hay prueba formal de interacción entre los dos componentes.**

| D | `schedule_only` 5000×10 | ILSMGWO frente a GWO 5000×10 | `memory_total` 5000×10 | `schedule_only` 2000×25 | ILSMGWO frente a GWO 2000×25 | `memory_total` 2000×25 |
|:--|--:|--:|--:|--:|--:|--:|
| 10 | 0/0/11 | 7/0/4 | 9/2/0 | 7/3/1 | 6/4/1 | 3/8/0 |
| 20 | 0/0/11 | 7/2/2 | 10/1/0 | 7/3/1 | 7/2/2 | 5/5/1 |
| 30 | 0/0/11 | 8/0/3 | 8/3/0 | 6/4/1 | 7/1/3 | 7/1/3 |
| 50 | 0/0/11 | 7/0/4 | 10/1/0 | 3/7/1 | 7/0/4 | 7/0/4 |
| 80 | 0/0/11 | 7/0/4 | 10/1/0 | 0/6/5 | 7/0/4 | 7/2/2 |
| 120 | 0/0/11 | 7/0/4 | 10/1/0 | 0/2/9 | 7/0/4 | 8/1/2 |

En desplazadas, la memoria completa gana con horizontes largos y, con D ≥ 20, pierde con cortos; en math con D alto ocurre lo contrario con cortos. Con E = 5000 gana más pruebas de las que pierde en cada D de las tres suites (columna `memory_total` 5000×10 de la Tabla 29): en desplazadas va de 8/3/0 con D = 30 a 10/1/0 con D = 20; en CEC2014, de 16/14/0 con D = 10 a 24/5/1 con D = 20; y en math, de 23/13/0 con D = 10 a 29/6/0 con D = 30. Con E = 2000 gana la mayoría de las pruebas en D alto, con 8/1/2 en desplazadas con D = 120 y 22/6/2 en CEC2014 con D = 100, donde la planificación sola pierde frente a GWO (0/2/9 y 0/15/15). Con D bajo y E = 2000 el efecto es mixto: 3/8/0 en desplazadas con D = 10.

Con horizontes cortos la memoria pierde en desplazadas con D ≥ 20: con 50×1000 el resultado es 0/1/10 con D = 50 y 0/1/10 con D = 120. Por grupo de horizonte, con D = 120 el resultado en cortos es 1/4/28, y con D = 10 casi todo empata en cortos (0/27/6). En math, cuya tabla mezcla los grupos de ubicación del óptimo, la memoria gana también con horizontes cortos con D alto: 31/47/21 con D = 80 y 45/35/16 con D = 120. Por eso el patrón "la memoria pierde con horizontes cortos" se limita a desplazadas con D ≥ 20. El resultado por grupo en intermedios y largos está en la Tabla 28; el de CEC2014, math e ingeniería, en el Apéndice C; y el W/T/L por perfil de cada contraste, en el Apéndice B. No lo interpretamos por grupo más allá de lo dicho.

#### 5.4.3 `adaptation` y `cauchy`: aprendizaje y ruido

`adaptation` (ILSMGWO frente a ILSM-noUpd) aísla el aprendizaje de $M_f$. Gana más pruebas de las que pierde en todos los D de desplazadas, y la ventaja crece con D: 14/94/2 con D = 10, 79/26/5 con D = 50 y 89/13/8 con D = 120; en CEC2014 con D = 100 es 157/129/14.

`cauchy` (ILSM-noUpd frente a ILSM-noMem) aísla el ruido Cauchy de los factores sin aprendizaje. En desplazadas con D ≥ 30 pierde la mayoría de las pruebas: 14/21/75 con D = 50 y 24/8/78 con D = 120. Leídos juntos, el efecto neto de la memoria es consistente con un balance entre el costo del ruido y el beneficio del aprendizaje, que en desplazadas solo resulta favorable con horizontes largos; esa lectura no se prueba con estos contrastes.

#### 5.4.4 `schedule_mem` y `schedule_nomem`: planificación con y sin memoria

`schedule_nomem` (ILSM-noMem frente a ILSM-lin-noMem) añade la planificación a la variante sin memoria. Casi no produce pérdidas (el D con más derrotas es math con D = 10, 54/287/19) y gana la mayoría de las pruebas en desplazadas con D ≥ 20, en CEC2014 con D ≥ 50 y en math con D ≥ 30: 62/48/0 en desplazadas con D = 20 y 95/13/2 con D = 120; 220/74/6 en CEC2014 con D = 100; y 215/121/14 en math con D = 50. Con D = 10 predominan los empates, en desplazadas (27/82/1) y casi por completo en CEC2014 (39/261/0).

`schedule_mem` (ILSMGWO frente a ILSM-lin) añade la planificación a la variante con memoria. Gana más pruebas de las que pierde en todos los D de desplazadas, CEC2014 y math, salvo en math con D = 10, y las pérdidas son pocas (el D con más derrotas es math con D = 50, 123/218/9): 74/34/2 en desplazadas con D = 80 y 141/154/5 en CEC2014 con D = 100; en math con D = 10 el resultado es 5/350/5, casi todo empate. Una de las victorias de CEC2014 con D = 50 y 2000×25 tiene efecto despreciable (1 victoria con |A12 − 0.5| < 0.06).

**Lectura por grupo de horizonte.** Los dos contrastes están medidos por D y también por grupo de horizonte (Tabla 28 y Apéndice C). En desplazadas con D = 120, `schedule_mem` da 29/2/2 en cortos, 30/14/0 en intermedios y 11/22/0 en largos, y `schedule_nomem` da 30/3/0, 41/1/2 y 24/9/0; con D = 20, `schedule_mem` da 16/15/2, 7/37/0 y 2/31/0. En CEC2014 con D = 100, `schedule_mem` da 56/32/2, 54/64/2 y 31/58/1, y `schedule_nomem`, 71/17/2, 98/18/4 y 51/39/0; en math con D = 120, `schedule_mem` da 62/30/4, 64/59/5 y 16/80/0. Con horizontes largos predominan los empates y las derrotas casi no aparecen; con D = 10 casi todo empata en los tres grupos (por ejemplo `schedule_mem` con 1/31/1, 1/43/0 y 0/33/0). Los grupos tienen distinto número de perfiles, y por eso se comparan las ternas completas y no los W crudos. El efecto de la planificación no crece con el horizonte: es menor con horizontes largos que con cortos e intermedios, y no se invierte, aunque la fracción de épocas con $a > 1$ frente a la lineal sí crece con $E$ (67 % con $E = 10$ y 92 % con $E = 5000$, frente a la mitad). Los grupos son resúmenes de conteo por D, no pruebas.

#### 5.4.5 `invariant`: solo la distancia

`invariant` (ILSM-lin-noMem frente a GWO) cambia solo la distancia, sin planificación ni memoria. En desplazadas gana la mayoría de las pruebas con D = 10 (78/20/12) y pierde casi todas con D = 80 y D = 120 (0/27/83 y 0/2/108). En CEC2014 pierde más de las que gana desde D = 30 (47/178/75) hasta D = 100 (5/108/187). Por sí sola, la distancia ayuda con D bajo y perjudica con D alto; no sostiene la ventaja de ILSMGWO con D alto.

#### 5.4.6 Interacción entre planificación y memoria

La Tabla 29 contiene los dos contrastes de la tabla 2 × 2. Con E = 5000, la planificación sin memoria pierde todas las pruebas frente a GWO en desplazadas (primera columna) y con la memoria ILSMGWO gana la mayoría de las pruebas en cada D (segunda columna; por ejemplo 7/0/4 con D = 10 y 8/0/3 con D = 30), lo que es consistente con que la planificación y la memoria interactúen en este horizonte; no hay prueba formal de interacción, y la lectura se limita a desplazadas con 5000×10 (E = 5000). Con 2000×25 la planificación sin memoria no pierde todas las pruebas (por ejemplo 7/3/1 con D = 10), así que la lectura no se extiende a esa partición.

#### 5.4.7 Resumen visual

![Fracción de pruebas con victoria y con derrota por contraste de ablación y suite, sumando todos los D y todos los perfiles](figures/fig_ablation.png)

*Figura 6. Fracción de pruebas con W (azul) y con L (naranja) por contraste de ablación y suite. **Suma sobre todos los D y todos los perfiles**; es un resumen visual de conteo, no una prueba, y no sustituye a la Tabla 28 ni a las lecturas por D de esta subsección. Prueba: Wilcoxon de rangos con signo pareado por semilla; corrección: Holm por contraste × suite × D × perfil; α = 0.05. T no se dibuja. La suma mezcla horizontes de signo opuesto: por ejemplo, `memory_total` pierde con horizontes cortos y gana con largos, y la barra promedia ambos.*

La figura sirve para ver, por suite, qué contrastes tienen más victorias que derrotas y cuáles no, pero no autoriza ninguna lectura por D ni por horizonte.

### 5.5 Dinámica interna

Se usan la planificación (determinista) y las trazas de la ablación. La forma de la planificación, con la fracción de épocas con $a > 1$, está en la Figura 1 de §3 y no se repite aquí. Con E = 5000, $a$ vale 1.18 al 90 % de la corrida, y en el último 20 % de las épocas su media es 1.030 con E = 5000 frente a 0.228 con E = 10; con la planificación lineal y E = 5000 es 0.192. Como $a$ no depende del problema ni de D, promediar esta traza sobre suites y D no cambia el valor. La forma no es un resultado de desempeño; con E = 5000 la planificación sola pierde todas las pruebas frente a GWO en desplazadas (Tabla 29), así que su forma no basta por sí sola.

![Factor de memoria medio por porción de la corrida, por perfil, para ILSMGWO e ILSM-lin](figures/fig_memory.png)

*Figura 7. Factor de memoria medio $M_f$ por porción de la corrida (cinco fases de 20 %), por perfil (10 líneas), para ILSMGWO (rotulado ILSM-full en la figura, izquierda) e ILSM-lin (derecha). Traza descriptiva: promedia sobre problemas, corridas, épocas, suites y todos los D; no hay prueba, corrección ni α. Con ILSM-noUpd, $M_f$ se queda en 0.5, el valor inicial.*

![Tasa de éxito de los movimientos de prueba por porción de la corrida, por perfil, para ILSMGWO, ILSM-lin e ILSM-noUpd](figures/fig_success_phase.png)

*Figura 8. Tasa de éxito de los movimientos de prueba (fracción de hijos que mejoran a su padre) por porción de la corrida y perfil, para ILSMGWO (rotulado ILSM-full en la figura), ILSM-lin e ILSM-noUpd. Traza descriptiva: promedia sobre suites y todos los D; no hay prueba, corrección ni α.*

En las trazas agregadas, $M_f$ de ILSMGWO se aleja de 0.5 y crece hacia el final de la corrida en los perfiles 10×5000 y 5000×10, y en ILSM-lin llega más alto. Con E = 5000, la tasa de éxito de la última fase es mayor en ILSMGWO que en ILSM-noUpd y en ILSM-lin, y con la planificación lineal casi se anula. Con 200×250 el orden se invierte: en la última fase ILSMGWO queda por debajo de ILSM-lin y de ILSM-noUpd. Es una observación visual de trazas promediadas sobre suites y sobre todos los D, que contradice la regla de no agregar sobre D; no la usamos para sostener ningún mecanismo, y la lectura del balance entre ruido y aprendizaje se apoya solo en los contrastes de §5.4.3. Con ILSMGWO y E ≥ 500, $M_f$ baja en las fases intermedias antes de recuperarse; la causa no está medida. No reproducimos las cifras de estas trazas porque promedian sobre suites y D y no cumplen la regla de no agregar sobre D.: valores citables de las trazas por suite × D × perfil × fase.

El éxito del movimiento de prueba no equivale a una mejora del mejor global, y la tasa de éxito no mide diversidad.

### 5.6 Misma función sin desplazar y desplazada (E2, *post hoc*)

E2 compara el resultado de ILSMGWO frente a GWO en la misma función sin desplazar (math) y desplazada, para las 8 funciones que están en las dos suites: Ackley01, Alpine01, ChungReynolds, Csendes, DixonPrice, Griewank, Salomon y Zacharov. La unidad es la celda función × D × perfil; no hay prueba nueva, solo se cruzan los resultados del contraste `main`. Hay 480 celdas, 80 por D, y no son independientes: las mismas funciones se repiten en todos los D y perfiles.

**Tabla 30. Resultado de ILSMGWO frente a GWO en las mismas funciones sin desplazar y desplazadas (E2, *post hoc*), por D. Cada D tiene 80 celdas función × perfil. "Mejora", "igual" y "empeora" cuentan celdas cuyo resultado cambia (L→T, L→W, T→W), no cambia o empeora al desplazar. Descriptiva: usa W/T/L ya calculados por la prueba pareada con Holm (α = 0.05); no hay prueba nueva. Efecto: A12 medio de ILSMGWO en cada versión.**

| D | celdas | W/T/L sin desplazar | W/T/L desplazada | mejora | igual | empeora | A12 medio sin desplazar | A12 medio desplazada |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|
| 10 | 80 | 20/43/17 | 65/11/4 | 50 | 28 | 2 | 0.526 | 0.856 |
| 20 | 80 | 16/26/38 | 63/13/4 | 57 | 21 | 2 | 0.385 | 0.838 |
| 30 | 80 | 11/20/49 | 56/16/8 | 59 | 20 | 1 | 0.279 | 0.772 |
| 50 | 80 | 3/7/70 | 48/10/22 | 54 | 26 | 0 | 0.097 | 0.677 |
| 80 | 80 | 2/0/78 | 41/10/29 | 49 | 30 | 1 | 0.023 | 0.575 |
| 120 | 80 | 1/1/78 | 36/7/37 | 41 | 39 | 0 | 0.023 | 0.503 |

Por D (Tabla 30), el A12 medio sin desplazar cae de 0.526 con D = 10 a 0.023 con D = 120, y el A12 medio desplazado baja de 0.856 a 0.503; la diferencia entre las dos versiones crece de 0.856 frente a 0.526 con D = 10 a 0.503 frente a 0.023 con D = 120, lo que sugiere que el desplazamiento favorece más a ILSMGWO cuanto mayor es D. Las celdas que mejoran para ILSMGWO al desplazar son 50 de 80 con D = 10, 59 con D = 30 y 41 con D = 120, y las que empeoran no pasan de 2 en ningún D. El número de celdas que mejoran no crece de forma monótona con D: el máximo está en D = 30 (59).

Como resumen de conteo sobre D (no prueba), sin desplazar ILSMGWO obtiene 53/97/330 en las 480 celdas (A12 medio 0.222) y desplazada obtiene 309/67/104 (A12 medio 0.704); al desplazar, 310 celdas mejoran, 164 no cambian y 6 empeoran, y 178 pasan de derrota a victoria. Este resumen sugiere el mismo cambio de signo.

Los recuentos son consistentes con que, en estas funciones, el signo del resultado dependa de la ubicación del óptimo: al alejarlo del origen, ILSMGWO pasa de perder a ganar. Es la comparación que más se acerca a controlar la función, pero incluye a la propuesta y no es soporte independiente de esa lectura. El desplazamiento mueve el óptimo respecto del origen y del centro de la caja a la vez, así que no separa el sesgo al origen del sesgo al centro, y la suite no mide equivarianza.

Hay contrapartes (recuento sobre D, no prueba): 104 celdas son derrota en ambas versiones, 48 pasan de derrota a empate, 84 de empate a victoria, 13 son empate en ambas, 6 pasan de victoria a empate y 47 son victoria en ambas. Ninguna celda pasa de victoria o empate a derrota (0 y 0).: valores citables de los W/T/L por D de la Tabla 30.

### 5.7 Curvas de convergencia ilustrativas

![Error mediano frente a evaluaciones para ILSMGWO y GWO con D = 30, en ocho paneles](figures/fig_convergence_ilsm.png)

*Figura 9. Error mediano $f - f^*$ (escala logarítmica) frente a evaluaciones para ILSMGWO (azul, continua) y GWO (naranja, discontinua), con D = 30. Cuatro funciones (Ackley01 desplazada, Rastrigin desplazada, CEC2014 F1 y CEC2014 F10) y dos perfiles (100×500 arriba, 1000×50 abajo). **Figura ilustrativa: sin banda intercuartílica (solo la mediana de las corridas), sin prueba, sin corrección y sin α.** La elección de las cuatro funciones no sigue un criterio declarado.*

La figura ilustra la forma de las curvas con D = 30; no se lee como muestra representativa. Las cuatro funciones se escogieron sin un criterio que podamos declarar, y las curvas no llevan banda de dispersión: la ausencia de la banda intercuartílica y del criterio de selección es una limitación de esta figura ilustrativa, que no se usa como evidencia, y no hay forma de ver en ella la variación entre corridas. Lo que muestra es consistente con una comparación mixta, con victorias, derrotas y empates según el panel. Las cifras que siguen son los errores finales medianos de las funciones desplazadas y el resultado de la prueba por problema en la misma celda. Con 100×500, ILSMGWO termina con error mediano de 2.013 en Ackley01 frente a 2.035 de GWO, y de 59.7 en Rastrigin frente a 63.0; en ambas la prueba por problema da empate. Con 1000×50, a simple vista ILSMGWO baja más rápido al principio y se estanca, y GWO desciende al final y termina por debajo: en Ackley01 el error final mediano es 5.75 frente a 4.51, con empate en la prueba, y en Rastrigin 97.0 frente a 69.6, con derrota de ILSMGWO. En CEC2014 F1, ILSMGWO termina con menor error mediano y gana la prueba en los dos perfiles; en F10, pierde con 100×500 y empata con 1000×50.: valores citables del recuento de paneles ganados, perdidos y empatados, y de los errores finales de F1 y F10 de CEC2014.

El estancamiento de ILSMGWO con 1000×50 es una observación visual. No tenemos una traza de diversidad que lo explique y no afirmamos su causa.

### 5.8 Discusión

Leemos la evidencia de §5.1 a §5.7 contra la debilidad W1 y las hipótesis de diseño H2 y H3 (§2.3). Cada lectura lleva su alcance, que es una suite, un D y una partición E × P. Ninguna se extiende a otras suites ni a otros algoritmos, y todas son *post hoc* (§4.7).

**Lo que muestra la ablación.** El efecto de cada componente de ILSMGWO depende del horizonte y de D. La planificación de $a$ casi no produce pérdidas y su efecto crece con D. La memoria mejora a la variante sin memoria con horizontes largos y la empeora con horizontes cortos en desplazadas con D ≥ 20. El cambio de distancia, por sí solo, ayuda con D bajo y perjudica con D alto. La comparación completa con GWO hereda esa dependencia: a nivel suite, la diferencia solo es significativa en 2 de 50 celdas de CEC2014.

**W1: el término de distancia depende del origen.** W1 es una motivación algebraica de M1 (§3.3), sin comprobación con trayectorias. Su contexto en la literatura es la advertencia de que los benchmarks con el óptimo en el centro favorecen a los algoritmos con sesgo hacia el centro [5], junto con el defecto que reportan Niu et al. [7]. Nuestros datos son consistentes con esa lectura y no la demuestran. Con el óptimo en el origen y D ≥ 50, GWO gana la mayoría de las pruebas (8/26/146 con D = 120), y con el óptimo fuera del origen ILSMGWO gana más pruebas de las que pierde con D ≤ 50 (64/18/8 en D = 20). Al desplazar las 8 funciones comunes, 310 de 480 celdas mejoran para ILSMGWO y 6 empeoran (resumen de conteo sobre D, no prueba), lo que sugiere que el signo del resultado depende de la ubicación del óptimo. Estas comparaciones incluyen a la propuesta, así que no son soporte independiente de W1. Hay además dos límites. El primero: con la planificación y la memoria fuera, la distancia sola gana la mayoría de las pruebas en desplazadas con D = 10 y las pierde casi todas con D = 80 y D = 120; la distancia no explica por sí sola la ventaja de ILSMGWO con D alto. El segundo: el desplazamiento mueve el óptimo respecto del origen y del centro de la caja a la vez, de modo que no separa ambos sesgos. W1 queda como argumento algebraico sin comprobación empírica y sin atribución causal; no atribuimos a la equivarianza ninguna parte del desempeño.

**H2: la fase de paso amplio debería depender del horizonte.** La planificación con exponente $\ln(t+1)$ mantiene $a > 1$ durante el 67 % de las épocas con E = 10 y el 92 % con E = 5000, frente a la mitad con la planificación lineal. Añadirla a la variante sin memoria casi no produce pérdidas y gana la mayoría de las pruebas en desplazadas con D ≥ 20, en CEC2014 con D ≥ 50 y en math con D ≥ 30. Con memoria el patrón se repite. Con D = 10 predominan los empates (27/82/1 en desplazadas). Por grupo de horizonte (§5.4.4), el efecto de la planificación es menor con horizontes largos, donde predominan los empates, que con cortos e intermedios, y no se invierte. Esa gradación no es la que esperaríamos si la ganancia viniera de mantener la fase de paso amplio durante más épocas, porque la diferencia con la lineal en la fracción de épocas con $a > 1$ crece con $E$; por eso no sostenemos esa lectura, y no hay traza de diversidad que la pruebe. Lo que la evidencia tampoco muestra es que la planificación baste sola: con E = 5000 la variante sin memoria pierde todas las pruebas de desplazadas frente a GWO (0/0/11 con D = 10). H2 no recibe apoyo de la lectura por grupo de horizonte.

**H3: los coeficientes de paso podrían adaptarse al historial de éxitos.** Los datos son consistentes con H3 con horizontes largos y no con cortos en desplazadas con D ≥ 20; en math con D alto la memoria gana también con cortos (§5.4.2). Con E = 5000 la memoria completa gana más pruebas de las que pierde en cada D de las tres suites, y con E = 2000 la gana con D alto (8/1/2 en desplazadas con D = 120 y 22/6/2 en CEC2014 con D = 100), donde la planificación sola pierde frente a GWO. Con horizontes cortos la memoria pierde en desplazadas con D ≥ 20 (0/1/10 con D = 50 y 50×1000). Dentro de la memoria, el aprendizaje de $M_f$ gana frente a ILSM-noUpd en todos los D y el muestreo Cauchy sin aprendizaje pierde frente a la variante sin memoria en desplazadas con D ≥ 30. El efecto neto es consistente con un balance entre el ruido y el aprendizaje, que en desplazadas solo resulta favorable con horizontes largos. Los datos son consistentes con H3 con ese alcance y no más; no es una validación de H3.

**Interacción entre planificación y memoria.** La lectura de §5.4.6 es consistente con que los dos controladores del mismo multiplicador se necesiten mutuamente con E = 5000. No hay prueba formal de interacción, y la lectura se limita a desplazadas con 5000×10 (§5.4.6).

**Dónde la evidencia favorece o no a cada componente.** La Tabla 31 resume en qué celdas de D y de la partición E × P la evidencia favorece o no a cada componente, con su suite. Es una lectura *post hoc* dentro del alcance de este estudio, no una recomendación de uso ni una regla general.

**Tabla 31. Dónde la evidencia favorece o no a cada componente, según D y la partición E × P. Resume las lecturas de §5.1 a §5.4 por D y por perfil; no es una prueba y no corrige entre contrastes. Cada fila declara su suite (desplazadas, CEC2014, math o ingeniería); los análisis de Friedman y de nivel suite solo se citan donde la fila lo dice.**

| Componente (contraste) | La evidencia favorece | La evidencia no favorece |
|---|---|---|
| Distancia $\lvert L - x\rvert$ sola (`invariant`) | Desplazadas con D = 10 | Desplazadas con D ≥ 80; CEC2014 con D ≥ 30 |
| Planificación de $a$ (`schedule_nomem`, `schedule_mem`) | Con o sin memoria: desplazadas con D ≥ 20, CEC2014 con D ≥ 50, math con D ≥ 30 | Con D = 10 no aporta: predominan los empates. Sola, con E = 5000, pierde frente a GWO en desplazadas; con E = 2000 también, en D alto |
| Memoria $M_f$ (`memory_total`) | E = 5000 en todos los D de las tres suites; E = 2000 con D alto (desplazadas con D = 120, CEC2014 con D = 100); en math, horizontes cortos con D ≥ 80 (31/47/21 con D = 80) | Horizontes cortos en desplazadas con D ≥ 20; E = 2000 con D bajo, donde el efecto es mixto |
| ILSMGWO frente a GWO (`main`) | Por prueba, en la suma por D: desplazadas con D = 10 y 20; CEC2014 en los cinco D, salvo las celdas de CEC2014 donde no gana más de las que pierde: con D = 100 y 10×5000 (2/14/14) y 25×2000 (5/14/11), con D = 50 y 10×5000 (7/14/9) y con D = 10 y 5000×10 (8/14/8); math fuera del origen con D ≤ 50 | Math con el óptimo en el origen y D ≥ 50; ingeniería con E = 5000; a nivel suite, salvo 2 celdas de CEC2014 |
| ILSM-noMem frente a ILSMGWO | Horizontes cortos en desplazadas con D ≥ 20, donde la memoria pierde (`memory_total`, Wilcoxon por prueba) | E = 5000: en el post hoc de Friedman, ILSMGWO es significativamente mejor en todas las celdas con 5000×10 de las tres suites |

La última fila no resume la ventaja de ILSM-noMem sobre GWO por grupo de horizonte, que está en §5.4.1. Tampoco dice que ILSM-noMem sea preferible a ILSMGWO fuera de las celdas indicadas.

**Qué significa que ILSM-noMem quede primero en Friedman.** ILSM-noMem tiene el mejor rango medio en más celdas que ILSMGWO en las tres suites (43 de 60 frente a 14 en desplazadas). La lectura tiene cuatro partes.

1. La configuración completa no es la mejor de su propia ablación por rango medio. ILSMGWO no queda primero por rango medio en la mayoría de las celdas de las tres suites.
2. No lo derivamos de las pruebas pareadas. En desplazadas con D ≥ 20 la memoria pierde con horizontes cortos y gana con largos, pero en math con D alto gana también con cortos (§5.4.2). No enunciamos el recuento de primer lugar por perfil como regla, y hay celdas que no la cumplen (§5.2.2).
3. No es equivalencia ni dominio. Frente a ILSM-noMem, ILSMGWO nunca es significativamente peor en ninguna celda (0 en desplazadas), y con 5000×10 es significativamente mejor en todas las celdas: 6 de 6 en desplazadas.
4. No autoriza a sustituir la propuesta. Elegir ILSM-noMem después de ver estos resultados sería seleccionar tras observar los datos, y esa variante pierde frente a GWO con E = 5000 en desplazadas. Lo que el rango sí indica es que la memoria de ILSMGWO es un componente condicionado al horizonte.

**Lo que la evidencia no sostiene.** La ventaja por prueba sobre GWO no se sostiene a nivel suite, salvo en 2 de 50 celdas de CEC2014. En desplazadas, con n = 11 problemas, el menor $p$ ajustado alcanzable es 0.0586 y ninguna celda puede ser significativa; un resultado no significativo ahí no indica equivalencia. El post hoc de Friedman da otra lectura, con ILSMGWO significativamente mejor que GWO en 28 de 60 celdas de desplazadas y 27 de 50 de CEC2014 y en 0 de 60 de math; sugiere una ventaja que depende de la familia de corrección y del estadístico. En math con D ≥ 50 GWO gana más pruebas, `schedule_only` pierde en math y en CEC2014 con horizontes largos y D alto (§5.4.1), y en ingeniería el signo cambia con el perfil: ILSMGWO obtiene 9/7/4 con E = 10 y 3/5/12 con E = 5000. En desplazadas con E = 5000 GWO gana en funciones concretas (Ackley01, Rastrigin y Salomon, entre otras). Con E = 5000 y D bajo la ventaja de ILSMGWO en CEC2014 también se reduce (8/14/8 con D = 10). Y en CEC2014 el empate de AUC no se lee como paridad, porque proviene de los objetivos congelados.

### 5.9 Amenazas a la validez y limitaciones

Aquí se reúne lo que limita la lectura de §5.1 a §5.8. Las desviaciones del diseño están en §4.7; aquí decimos qué le hacen a las conclusiones.

- **Sin prerregistro.** El diseño no se prerregistró: las corridas de la comparación principal y de la ablación ya se habían inspeccionado cuando se fijó el plan de análisis. Todas las pruebas y las preguntas P-H son *post hoc*, incluidos P1, P2, P3 y E2, aunque sus criterios se congelaron por escrito antes de calcularse (§4.5.3). Los valores $p$ no tienen la lectura confirmatoria de un diseño prerregistrado.
- **Sin comparador del estado del arte ni GWO canónico.** Solo comparamos ILSMGWO con GWO y con las 5 variantes de ablación (una de ellas, ILSM-full, reproduce a ILSMGWO). No hay algoritmos de la familia SHADE [13], ni variantes cercanas de GWO con retroalimentación de búsquedas exitosas [4], ni CMA-ES [20], ni el GWO canónico sin selección codiciosa como brazo. Es una decisión del reencuadre exploratorio del estudio, y nada de lo reportado permite concluir algo frente a ellos.
- **La ablación no es factorial y le falta un brazo.** Cada variante cambia un factor por paso a partir de ILSMGWO o de GWO. No hay un brazo con la distancia de GWO más la planificación M2 y la memoria M3 (ni GWO + M2 ni GWO + M3), que sería el que diría si M1 aporta dentro del algoritmo completo. Por eso no atribuimos a un componente la diferencia con GWO y no reclamamos novedad algorítmica.
- **Sin ajuste de parámetros.** Ningún algoritmo se ajustó. Los valores de ILSMGWO son fijos, entre ellos $H$ = 6 ranuras y la escala de Cauchy de 0.1. Que la memoria pierda con horizontes cortos puede deberse en parte a esos valores, y este diseño no lo separa. La atribución de esos detalles a SHADE o a L-SHADE no está verificada en el texto (: pasajes de [6] y [13]).
- **El GWO comparado es una reimplementación.** Usa selección codiciosa padre-hijo, la misma que ILSMGWO, y $a$ llevado a cero en la última actualización. No es el GWO canónico [1] y no se validó contra código de referencia. Una parte de la diferencia con GWO puede venir de la reimplementación, y no incluimos el GWO canónico como brazo ni como validación en una celda.
- **La suite desplazada mide sesgo, no invarianza.** Conserva los límites de la función base y se construyó con una sola semilla de desplazamiento, 2027, de modo que el resultado de las desplazadas depende de un único vector de desplazamiento y no muestrea la variabilidad entre instancias. Mide la sensibilidad a la ubicación del óptimo, y el desplazamiento no separa el sesgo al origen del sesgo al centro. La equivarianza del operador es una propiedad analítica de §3.3 que esta suite no comprueba (: prueba unitaria de trayectorias idénticas con la caja trasladada).
- **Potencia en desplazadas.** Con n = 11 problemas por D y Holm sobre 60 celdas, el suelo de significancia es 0.0586. El nivel suite no puede dar un resultado significativo en esa suite, y su ausencia no es evidencia de equivalencia.
- **En CEC2014 la AUC empata por los objetivos.** Las 50 diferencias de AUC caen dentro del umbral de empate. Con los objetivos congelados, entre 0.13 y 0.49 de las corridas de ILSMGWO por bloque terminan con error de 1e2 o menor y pocas cruzan los objetivos más bajos, así que la ECDF final queda baja. El empate es una limitación del análisis y no paridad.
- **No se siguió el protocolo oficial de CEC2014.** El reporte técnico fija 51 corridas por problema y un presupuesto de 10000·D evaluaciones [21]. Nosotros corrimos 30 corridas y 50,000 evaluaciones en todos los D. Los resultados en CEC2014 no son comparables con los publicados con el protocolo oficial.
- **Pareo parcial.** El pareo por semilla comparte la población inicial entre brazos y esa es la unidad de pareo declarada; los números aleatorios posteriores no se comparten. No suponemos ningún acoplamiento posterior entre brazos, y no corrimos una prueba no pareada como sensibilidad.
- **Corrección de comparaciones múltiples.** Holm corrige dentro de cada familia contraste × suite × D × perfil. No hay corrección entre celdas ni entre contrastes de ablación, y por eso los conteos agregados son descriptivos. El A12 se calcula sin parear, y el post hoc de Friedman no lleva tamaño de efecto.
- **Las trazas de §5.5 y las curvas de §5.7.** Las trazas promedian sobre suites y D, y las curvas de convergencia no llevan banda de dispersión ni criterio de selección de funciones; ambas son ilustrativas y no sostienen ningún claim por sí solas.
- **ERT y presupuesto fijo.** Se calcularon y se publican con los resultados generados, pero no se analizan en el texto (§4.5.3).
- **E2 es descriptiva.** Cruza resultados ya calculados de 8 funciones. Sus 480 celdas repiten las mismas funciones en todos los D y perfiles, de modo que no son independientes, y no hay prueba nueva.
- **Ingeniería y math.** En ingeniería la búsqueda optimiza la función penalizada y la evaluación ordena con factibilidad primero, y en 5 problemas ningún brazo encuentra un punto factible. En math, los conjuntos de funciones difieren ligeramente entre análisis por las exclusiones.
- **Los tiempos no se reportan.** `Runtime_s` se midió con 16 procesos en paralelo y con compilación JIT incluida, de modo que no sirve como medida de costo. No afirmamos nada sobre el costo computacional de ILSMGWO frente a GWO.
- **Citas pendientes.** Tsai y Shi 2024 [8] solo se conoce por sus metadatos: no leímos sus ecuaciones, así que no afirmamos novedad ni ausencia de novedad en sacar $C$ del término de distancia. También quedan pendientes [22] y [26].

## 6. Conclusiones y trabajo futuro

Un estudio exploratorio y *post hoc* de ILSMGWO frente a GWO con selección codiciosa, con ablación de un factor por paso bajo 10 particiones E × P de un presupuesto de 50,000 evaluaciones, describe cómo el efecto de cada componente cambia con la partición y con D en estas suites. La ventaja de ILSMGWO sobre GWO es más estrecha de lo que sugiere la comparación por prueba, porque a nivel suite solo 2 celdas de CEC2014 son significativas. En desplazadas con D ≥ 20, la memoria, que distingue a la propuesta de su variante más simple, gana a la variante sin memoria con horizontes largos y pierde con cortos; en math con D alto la memoria gana también con cortos (§5.4.2).

### 6.1 Estado de cada debilidad e hipótesis

**Tabla 32. Estado de la debilidad W1 y de las hipótesis H2 y H3 tras la ablación. Alcance: suites desplazada, CEC2014 y math, por D y partición E × P; análisis *post hoc*.**

| Debilidad o hipótesis | Estado |
|---|---|
| W1: el término de distancia depende del origen | Argumento algebraico con apoyo consistente; sin atribución causal y sin prueba de trayectorias |
| H2: la fase de paso amplio depende del horizonte | Efecto de la planificación demostrado por D (casi sin pérdidas, crece con D); por grupo de horizonte es menor con horizontes largos, lo que no apoya el mecanismo de prolongar $a > 1$ |
| H3: los coeficientes de paso se adaptan al historial de éxitos | Consistente con horizontes largos y no con cortos en desplazadas con D ≥ 20; en math con D alto la memoria gana también con cortos; mecanismo sugerido |
| Interacción entre planificación y memoria | Sugerida, sin prueba formal |
| Comparación global ILSMGWO frente a GWO | Descrita por prueba y por celda, con celdas de ventaja y de pérdida; a nivel suite, solo 2 celdas de CEC2014 |

**W1.** M1 se motivó con un argumento algebraico sobre cómo el término de distancia de GWO cambia ante una traslación (§3.3), sin comprobación con trayectorias, y los benchmarks con el óptimo cerca del centro favorecen al sesgo hacia él [5]. Nuestros datos son consistentes con W1: GWO gana donde el óptimo está en el origen con D alto, ILSMGWO gana fuera del origen con D bajo, y al desplazar las mismas funciones el resultado de ILSMGWO mejora. No es soporte independiente, porque esas comparaciones incluyen a la propuesta, y el cambio de distancia por sí solo perjudica con D alto.

**H2.** La planificación con exponente $\ln(t+1)$ casi no produce pérdidas y su efecto crece con D. Por grupo de horizonte, su efecto es menor con horizontes largos y no se invierte (§5.4.4), así que no sostenemos que la ganancia provenga de mantener $a > 1$ durante más épocas. No basta sola: con E = 5000 pierde frente a GWO en desplazadas.

**H3.** La memoria mejora a la variante sin memoria con horizontes largos y la empeora con horizontes cortos en desplazadas con D ≥ 20; en math con D alto la mejora también con cortos (§5.4.2). El aprendizaje de $M_f$ aporta frente al muestreo sin aprendizaje, y el ruido del muestreo Cauchy sin aprendizaje perjudica. El balance entre ambos es consistente con el efecto neto observado.

**Comparación global.** ILSMGWO gana más pruebas que GWO en desplazadas con D bajo y en CEC2014, pierde en math con el óptimo en el origen y D alto y cambia de signo con el perfil en ingeniería. A nivel suite, la diferencia es significativa en 2 de 50 celdas de CEC2014. ILSM-noMem tiene el mejor rango medio de Friedman en más celdas que ILSMGWO en las tres suites, y ILSMGWO nunca es significativamente peor que ILSM-noMem.

### 6.2 Contribuciones (*post hoc*)

La primera contribución es la ablación por partición del presupuesto: un estudio de un factor por paso sobre las suites desplazada, CEC2014, math e ingeniería que muestra cómo cambia la diferencia con GWO al quitar cada componente de ILSMGWO y en qué horizonte. La segunda es la lectura por alcance de la comparación con GWO: por prueba, por celda y a nivel suite, con las dos lecturas del post hoc de Friedman y del nivel suite reportadas juntas, sin elegir la favorable. La tercera es el hallazgo de que, en desplazadas con D ≥ 20, la memoria de éxitos de ILSMGWO gana a la variante sin memoria con horizontes largos y pierde con cortos; en math con D alto no ocurre así con cortos (§5.4.2). ILSMGWO es una variante no publicada que reúne el movimiento con distancia $\lvert L - x\rvert$, la planificación de $a$ con exponente $\ln(t+1)$ y una memoria de éxitos de un solo multiplicador de paso; ninguna de las tres piezas se presenta como propuesta nueva sin su alcance (§3).

### 6.3 Limitaciones principales

Las conclusiones valen para este diseño y no más allá. No hubo prerregistro: todas las pruebas son *post hoc*. No hay comparador del estado del arte, no se ajustó ningún algoritmo, el GWO comparado es una reimplementación con selección codiciosa que no se validó contra el GWO canónico, y la ablación no tiene el brazo con la distancia de GWO más M2 y M3, así que no reclamamos novedad algorítmica ni atribuimos a un componente la diferencia con GWO. La suite desplazada mide sesgo y no invarianza, depende de una sola semilla de desplazamiento, y con n = 11 problemas su suelo de significancia a nivel suite es 0.0586. En CEC2014 no seguimos el protocolo oficial y la AUC empata por los objetivos congelados, no por paridad. La población inicial es compartida y los números aleatorios no. E2 es descriptiva y sus celdas no son independientes. No reportamos tiempos. El texto completo de Tsai y Shi 2024 [8] sigue sin leerse, así que no afirmamos novedad en el término de distancia. El detalle está en §5.9.

### 6.4 Trabajo futuro derivado de las limitaciones

- **Sin estado del arte.** Comparar ILSMGWO con un algoritmo de la familia SHADE, por ejemplo L-SHADE [13], y con variantes de GWO con retroalimentación de búsquedas exitosas [4], bajo el protocolo oficial de CEC2014 [21] y con el presupuesto por dimensión que ese protocolo fija.
- **Sin ajuste y memoria condicionada al horizonte.** Estudiar la sensibilidad de la memoria a $H$ (6 en este estudio) y a la escala de Cauchy, y comprobar si un $H$ distinto cambia el resultado con horizontes cortos.
- **Potencia en desplazadas.** Añadir más funciones desplazadas por D hasta que el suelo $2/2^{n}$ multiplicado por el número de celdas quede por debajo de α; el $n$ mínimo sale de resolver esa desigualdad.
- **Sesgo sin invarianza.** Escribir la prueba unitaria de trayectorias idénticas con la caja trasladada y añadir una suite rotada además de desplazada, para medir invarianza y no solo sesgo [29]. Separar el sesgo al origen del sesgo al centro con desplazamientos que muevan el óptimo respecto de uno y no del otro.
- **Pareo parcial.** Repetir la comparación con números aleatorios comunes entre brazos, con más de una semilla de desplazamiento y con un análisis de sensibilidad con una prueba no pareada (suma de rangos) incluido en el plan.
- **Sin prerregistro e interacción.** Prerregistrar una réplica confirmatoria de H2 y H3 con el alcance observado aquí, con una prueba formal de interacción planificación × memoria y con las celdas de ablación que faltan: el brazo con la distancia de GWO más la planificación y la memoria (y GWO más cada una por separado), y el GWO canónico sin selección codiciosa.
- **Mecanismos sugeridos.** Registrar trazas de diversidad y de distancia al óptimo por fase para probar o descartar que la ganancia de la planificación venga de prolongar la fase de paso amplio, cuya gradación por horizonte no apoya esa lectura (§5.4.4), y reportar el primer lugar de Friedman por perfil con cifras por celda.
- **AUC en CEC2014.** Recalcular la ECDF con objetivos adaptados al rango de error que alcanzan las corridas, para que las curvas se separen y el empate deje de depender de la elección de objetivos.
- **Tiempos.** Medir el costo por evaluación con un solo proceso y sin compilación JIT en la medida, para poder reportar el costo de la memoria.
- **Citas pendientes.** Leer las ecuaciones de [8] para fijar si sacar $C$ del término de distancia ya está publicado, y verificar el origen de los detalles de la memoria en [6].

## Disponibilidad de código y datos

**Código.** El GWO comparado y ILSMGWO se ejecutaron en dos commits: 2145c99 (v4, comparación principal; hash completo 2145c998fcd0efb26353ae9b485854f5f8696181) y d69111f (v5, variantes de ablación; hash completo d69111f8994b60ecef995916fe4848150edcd7dd). Los contrastes `invariant`, `schedule_only` y `full_check` mezclan datos de ambos commits (§4.4.3). El código está en `proposal/` (`gwo_v4_2145c99.py`, que reutiliza `gwo_v3_2145c99.py`, y `gwo_v5_ablation_d69111f.py`) y el GWO de la colección cmenlab (codicioso, no el GWO canónico) en `base/gwo_cmenlab_2145c99.py`. Las versiones de software son Python 3.13.15, cmenpy 2026b2, cmenlab 2026a0, opfunu-core 2026.0, enoppy-core 0.1.2.1, numpy 2.5.4, numba 0.68.1 y pandas 3.1.2, en openSUSE Leap 16.0. Equipo: Intel Core i5-12600KF, 16 CPU lógicas, 31 GB de RAM; 16 procesos en paralelo (`n_jobs=-1`).

**Regeneración.** El comando `make_all.sh` regenera, desde los datos crudos y en modo de solo lectura, las tablas, las figuras, los apéndices y el registro de valores citados en el texto, y ejecuta el verificador un verificador automático, que comprueba que cada número del texto coincide con ese registro.

**Datos y semillas.** Los datos crudos de v4 y v5 (resultados por corrida, por suite × D × perfil) no están copiados en el repositorio del manuscrito, y los de v5 son grandes. Cada celda usa 30 corridas con las semillas 1000-1029, las mismas en todos los algoritmos, y la semilla de desplazamiento de las funciones desplazadas es 2027. El presupuesto es de 50,000 evaluaciones en 10 particiones $E \times P$. Las versiones, el diseño y los commits de cada lote están en `results/raw/versions_v4.json` y `versions_v5.json`.

**Enlaces y licencia.**

-
-
-

## Agradecimientos y declaración de uso de IA generativa

Los autores usaron un asistente de IA, Claude (modelos Opus y Sonnet) de Anthropic, mediante Claude Code, para orquestar subagentes que redactaron el texto y el análisis del manuscrito, verificaron citas en la web y revisaron el texto. Las secciones afectadas son todas: título, resumen, introducción, antecedentes, método, diseño experimental, resultados, conclusiones y esta declaración. Los modelos Opus se usaron para los asesores y el revisor, y los modelos Sonnet para la redacción, el análisis y las citas. El asistente de IA no figura como autor. Todo el contenido, los datos y las referencias fueron verificados por los autores (: esta frase solo puede quedar cuando sea cierta).
