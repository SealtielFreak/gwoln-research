## 2. Antecedentes y trabajo relacionado

Esta sección sitúa a GWO entre sus variantes y alternativas cercanas. Cada trabajo se cita solo por lo que se verificó en su resumen o en su texto; lo que no se pudo verificar se marca con PENDIENTE y no se atribuye a la fuente.

### 2.1 GWO

El Grey Wolf Optimizer (GWO) fue propuesto por Mirjalili, Mirjalili y Lewis como una metaheurística inspirada en los lobos grises [mirjalili2014gwo] <!-- C:C-01 -->. Describimos aquí su idea en terminología estándar de optimización; la descripción es la de la implementación de referencia que usamos (§3.3) y no un resumen del texto original. Para traducir la metáfora, las tres mejores soluciones de la población, que aquí llamamos guías, son las que la literatura de GWO denomina alfa, beta y delta.

GWO mantiene una población de soluciones candidatas. En cada época toma las tres mejores soluciones como guías. Para cada individuo y cada guía calcula un punto desplazado respecto al guía, con un paso proporcional a la distancia entre el individuo y el guía, y promedia los tres puntos para obtener el hijo. El paso depende de dos coeficientes aleatorios, $A$ y $C$. El coeficiente $A$ es simétrico en torno a 0 y su amplitud la fija un factor global $a$ que decrece linealmente de 2 a 0 durante la corrida: mientras $|A| > 1$ el desplazamiento puede rebasar al guía, y cuando $|A| < 1$ queda entre el individuo y el guía. El coeficiente $C$ es un factor aleatorio positivo que escala al guía dentro del término de distancia. Las ecuaciones, con la notación que usa el resto del artículo, están en §3.3 (ecuaciones (1) a (3)) y no se repiten aquí.

Como propiedades de diseño, y sin juicio de desempeño, GWO tiene pocos parámetros propios (la planificación de $a$ es la única forma de control del paso), usa solo comparaciones entre soluciones para elegir a los guías y, con selección codiciosa, también para aceptar al hijo. Esto último hace que la implementación comparada sea insensible a transformaciones de $f$ que conservan el orden. El GWO comparado en este artículo no es el canónico: usa reemplazo codicioso uno a uno y horizonte $T = E - 1$ <!-- C:C-42 -->, como se precisa en §3.3.

### 2.2 Variantes cercanas y alternativas

La literatura de variantes de GWO es amplia. Las agrupamos por el enfoque que comparten con los tres cambios de ILSMGWO, no artículo por artículo. La {TAB:antecedentes_variantes} resume lo que el registro de citas respalda de cada trabajo y lo que no se le atribuye. No hacemos una comparación de desempeño con ninguno de ellos.

**Tabla {TAB:antecedentes_variantes}. Trabajos cercanos agrupados por enfoque, lo que respalda el registro de citas y lo que no se les atribuye.**

| Enfoque | Trabajo | Lo que respalda el registro | No se atribuye (pendiente de leer el texto) |
|:--|:--|:--|:--|
| Planificación no lineal de $a$ | Mittal et al. 2016 [mittal2016modified] | Critica que GWO dedique la mitad de las iteraciones a exploración y la otra mitad a explotación | Forma exacta de la planificación de $a$ |
| Planificación no lineal de $a$ | Long et al. 2018 [long2018inspired] | Ajuste no lineal del parámetro de control y ecuación de posición con la mejor posición personal y la global | Forma de su parámetro no lineal |
| Planificación no lineal de $a$ | Rodríguez et al. 2021 [rodriguez2021group] | Esquema síncrono-asíncrono, un conjunto de funciones no lineales y una operación para aumentar la diversidad | Que las funciones no lineales sean para $a$ |
| Adaptación por historial | SHADE, Tanabe y Fukunaga 2013 [tanabe2013shade] | Memoria histórica de ajustes de parámetros de control exitosos en DE | Detalles del operador (Cauchy, media de Lehmer, número de ranuras) |
| Adaptación por historial | JADE, Zhang y Sanderson 2009 [zhang2009jade] | Actualización adaptativa de parámetros de control en DE, con archivo externo opcional | Cauchy y media de Lehmer |
| Adaptación por historial | L-SHADE, Tanabe y Fukunaga 2014 [tanabe2014lshade] | Extiende SHADE con reducción lineal del tamaño de la población | Procedencia del valor $H = 6$ |
| Adaptación en GWO | Meidani et al. 2022 [meidani2022adaptive] | Ajuste adaptativo de los parámetros de exploración y explotación a partir del historial de aptitud de las soluciones | Regla concreta de adaptación |
| Adaptación en GWO | Zamani et al. 2026 [zamani2026egwo] | Parámetros de control autoadaptativos y mecanismos de memoria de élite | Qué parámetros adapta y con qué regla |
| Adaptación en GWO | Luo et al. 2026 [luo2026searchstate] | Difusión de Lévy ortogonal y adaptación de las contribuciones relativas de los componentes con retroalimentación de búsquedas exitosas | Número de ranuras, escala del muestreo y forma de la media |
| Movimiento corregido o sin sesgo | Niu et al. 2019 [niu2019defect, PENDIENTE] | El resumen reporta que el rendimiento de GWO empeora cuanto más lejos de 0 está el óptimo | Causa del defecto en el operador |
| Movimiento corregido o sin sesgo | Akbari et al. 2021 [akbari2021greedy] | Modificación que ignora la jerarquía social de GWO para reducir el defecto señalado por Niu et al. | Regla de selección |
| Movimiento corregido o sin sesgo | Tsai y Shi 2024 [tsai2024corrections, PENDIENTE] | Solo metadatos: el título anuncia correcciones a GWO | Todo el contenido de los operadores |
| Otro movimiento | Nadimi-Shahraki et al. 2021 [nadimishahraki2021igwo] | Estrategia de movimiento por búsqueda basada en aprendizaje por dimensión | Memoria y distancia |
| Equivalencias con PSO | Kennedy 2003 [kennedy2003bare] | PSO modificado al eliminar la fórmula de velocidad | Forma gaussiana y desviación igual a la distancia |
| Equivalencias con PSO | Sun et al. 2004 [sun2004qpso] | PSO con partículas de comportamiento cuántico, con un modelo de pozo de potencial delta | Ecuación del muestreo |
| Debate sobre metáforas y sesgo | Aranha et al. 2021 [aranha2022metaphor] | Carta que cuestiona las metaheurísticas basadas en metáforas | Menciones específicas de GWO |
| Debate sobre metáforas y sesgo | Camacho-Villalón et al. 2023 [camacho2023exposing] | Su resumen sostiene que la única novedad de seis algoritmos con metáforas animales, entre ellos GWO por el título, son sus terminologías | Qué dicen específicamente de GWO |
| Debate sobre metáforas y sesgo | Kudela 2022 [kudela2022bias] | Algunas funciones de prueba frecuentes tienen su óptimo en el centro del dominio, lo que sesga el análisis | Qué hace GWO en esas funciones |

**Planificaciones no lineales de $a$.** Varias variantes reemplazan la planificación lineal de $a$. Mittal et al. cuestionan el reparto mitad y mitad de la planificación lineal entre exploración y explotación [mittal2016modified]. Long et al. añaden un ajuste no lineal del parámetro de control junto con una ecuación de posición que usa la mejor posición personal y la global [long2018inspired], y Rodríguez et al. usan un conjunto de funciones no lineales dentro de un esquema síncrono-asíncrono [rodriguez2021group]. El registro solo respalda estas descripciones de resumen. Que cada una use una potencia de $t/T$, y qué forma exacta tenga, está pendiente de leer los textos. Nuestra planificación $a(t) = 2\bigl(1 - (t/T)^{\ln(t+1)}\bigr)$ es una ley de potencias con exponente $\ln(t+1)$ dentro de la familia $2\bigl(1 - (t/T)^k\bigr)$ (§3.3).

**Adaptación de parámetros por historial de éxitos.** En evolución diferencial, SHADE mantiene una memoria histórica de ajustes de parámetros de control que tuvieron éxito y la usa para guiar la elección de ajustes futuros [tanabe2013shade]. JADE actualiza los parámetros de control de forma adaptativa [zhang2009jade], y L-SHADE añade a SHADE una reducción lineal del tamaño de la población [tanabe2014lshade]. La adaptación del tamaño de paso a partir de los pasos exitosos tiene también antecedentes en las estrategias evolutivas; del lado de CMA-ES, el resumen de Hansen y Ostermeier describe la selección de pasos de mutación previos para favorecerlos en el futuro [hansen2001cma]. En GWO, Meidani et al. adaptan los parámetros de exploración y explotación a partir del historial de aptitud [meidani2022adaptive] (historial de aptitud, no de éxitos), Zamani et al. usan parámetros de control autoadaptativos con memorias de élite [zamani2026egwo], y Luo et al. adaptan las contribuciones relativas del desplazamiento de GWO y de una difusión de Lévy ortogonal con retroalimentación de búsquedas exitosas [luo2026searchstate]. Las reglas de adaptación de Zamani et al. y de Luo et al. no se pudieron leer en detalle; por eso no afirmamos aquí en qué difieren de la memoria de §3.3 más allá de lo que esa sección describe.

**Movimientos corregidos o sin sesgo.** Niu et al. reportan que el rendimiento de GWO empeora cuanto más lejos de 0 está el óptimo [niu2019defect, PENDIENTE]. Akbari et al. reducen ese defecto al ignorar la jerarquía social de GWO [akbari2021greedy]. Tsai y Shi proponen correcciones al GWO [tsai2024corrections, PENDIENTE]; no se leyó su texto completo, así que no describimos sus operadores ni los comparamos con el término de distancia de ILSMGWO. Nadimi-Shahraki et al. introducen una estrategia de movimiento por búsqueda basada en aprendizaje por dimensión [nadimishahraki2021igwo].

**Equivalencias con PSO bare-bones y QPSO.** El movimiento de GWO, y el de ILSMGWO, se puede leer como una perturbación en torno al centroide de las tres guías con escala proporcional a una distancia (§3.3, C-46 pendiente). Esa estructura recuerda a los muestreadores de PSO sin fórmula de velocidad [kennedy2003bare] y a QPSO, que modela partículas en un pozo de potencial delta [sun2004qpso]. La equivalencia en distribución es un argumento nuestro (§3.3) y no se atribuye a esas fuentes: los resúmenes verificados no dan la forma del muestreo, y su comparación detallada con los operadores de GWO queda pendiente de leer los textos.

**Metáforas y sesgo al centro.** Aranha et al. cuestionan las metaheurísticas basadas en metáforas propuestas, en sus palabras, sin una motivación clara más allá del deseo de publicar [aranha2022metaphor]. Camacho-Villalón, Dorigo y Stützle incluyen a GWO entre seis algoritmos con metáforas animales y sostienen que la única novedad de esos algoritmos son seis terminologías distintas [camacho2023exposing]. Reconocemos esa crítica y por eso describimos a ILSMGWO en terminología estándar; el nombre identifica al algoritmo y no se le atribuye ningún papel explicativo. Lo que dicen específicamente sobre GWO está pendiente de leer el texto completo. Kudela muestra que algunas funciones de prueba de uso frecuente tienen su óptimo en el centro del dominio y que eso es un problema para el análisis de los métodos de cómputo evolutivo [kudela2022bias]; por eso las funciones desplazadas aparecen primero en este estudio.

### 2.3 Debilidades de GWO

Una debilidad solo se declara cuando tiene un soporte independiente de la propuesta. Una comparación con ILSMGWO no cuenta como soporte.

**W1: el término de distancia depende del origen.** En GWO la distancia es $|C\,L - x|$. Si todo el espacio se traslada en $o$, $|C(L + o) - (x + o)| = |CL - x + (C - 1)\,o|$, que depende de $o$ salvo cuando $C = 1$. El movimiento no es equivariante a traslaciones y puede favorecer a los óptimos cercanos al origen. El soporte de W1 es, por una parte, este argumento algebraico de una línea, que presentamos como derivación y no como cifra (§3.3); su comprobación con trayectorias, la prueba unitaria de equivarianza, sigue pendiente. Por otra parte, hay soporte en la literatura: el resumen de Niu et al. reporta que el rendimiento de GWO empeora cuanto más lejos de 0 está el óptimo [niu2019defect, PENDIENTE]. Aunque ese resumen no enuncia la causa del defecto, la dependencia respecto del origen es la que sugiere el argumento algebraico. Kudela muestra además que el sesgo al centro es un problema real de los bancos de prueba [kudela2022bias]. Los resultados del artículo en funciones con óptimo en el origen son consistentes con W1, pero no se usan como su soporte.

**W2: hipótesis de diseño H2, la fase de paso amplio depende del horizonte.** Con la planificación lineal, $a > 1$ si y solo si $t < T/2$, sea cual sea $T$. Con presupuesto fijo, el número de épocas $E$ varía entre perfiles. Esto describe una propiedad de GWO, no un defecto. Mittal et al. cuestionan el reparto mitad y mitad [mittal2016modified], pero el registro no respalda que esas variantes traten la dependencia del horizonte como una limitación. Por eso lo formulamos como una hipótesis de diseño: la fase de paso amplio debería depender del horizonte. Esta hipótesis se contrasta en la ablación de §5 y no se declara como debilidad.

**W3: hipótesis de diseño H3, los coeficientes de paso podrían adaptarse al historial de éxitos.** Los coeficientes aleatorios $A$ y $C$ de GWO tienen una distribución fija en la implementación de referencia. Hay variantes de GWO con parámetros adaptativos [meidani2022adaptive; zamani2026egwo; luo2026searchstate] y en evolución diferencial la adaptación por historial de éxitos está descrita en SHADE y en JADE [tanabe2013shade; zhang2009jade]. Esas citas muestran que la adaptación se ha explorado, pero ninguno de sus resúmenes declara la distribución fija de $A$ y $C$ como una limitación de GWO. Por eso la formulamos como hipótesis de diseño H3 y la contrastamos con las variantes de ablación de §4.

No consideramos debilidades de GWO ni la selección no codiciosa, porque el GWO comparado ya es codicioso, ni la metáfora, que es una crítica de presentación (§2.2).

### 2.4 Hueco

Los trabajos cercanos de §2.2, en lo que sus resúmenes permiten ver, proponen una variante de GWO y la evalúan como un todo; sus resúmenes no describen una ablación de un factor por paso bajo distintas particiones $E \times P$ de un presupuesto fijo. No hicimos una búsqueda sistemática de la literatura, así que no afirmamos que ningún trabajo lo haga. Lo que este artículo examina es la contribución de cada componente de ILSMGWO (la distancia con $C$ fuera del valor absoluto, la planificación de $a$ y la memoria de éxitos) frente a GWO con selección codiciosa, bajo 10 <!-- L:design:profiles --> particiones $E \times P$ de un presupuesto fijo de 50,000 <!-- L:design:nfe --> NFE, y lo presentamos como un estudio exploratorio y sin comparación con el estado del arte, en línea con el reencuadre de la tesis.

<!--
CLAIMS USADOS: C-01 (mirjalili2014gwo, demonstrated); C-42 (pending en el registro; se enuncia como característica del GWO comparado, §3.3, sin cifras).
CITAS CON ESTADO DISTINTO DE verified (marcadas PENDIENTE en el texto): niu2019defect (mismatch de nombre corregido a Niu et al.; causa del defecto sin leer), tsai2024corrections (pending, solo metadatos).
PENDIENTES CREADOS:
- PENDIENTE: texto completo de tsai2024corrections (GWO-C1 y GWO-C2) | curador.
- PENDIENTE: causa del defecto en niu2019defect (¿|C·L - x|?) | curador.
- PENDIENTE: forma exacta de a en mittal2016modified, long2018inspired y rodriguez2021group (decide W2 como debilidad o H2) | curador.
- PENDIENTE: qué dicen camacho2023exposing y aranha2022metaphor sobre GWO en específico | curador.
- PENDIENTE: forma del muestreo de kennedy2003bare y sun2004qpso (respaldo de C-46) | curador.
- PENDIENTE: prueba unitaria de equivarianza (C-07, C-08) | orquestador.
- PENDIENTE: reglas de adaptación de zamani2026egwo y luo2026searchstate para distinguirlas de M3 (C-39) | curador.
- Nota para el orquestador: el registro de claims marca kudela2022bias como pending (C-04), pero el log lo da como verified; se citó como verified. Aranha: año 2021 en el texto con clave aranha2022metaphor.
PROPUESTAS DE NUEVOS CLAIMS (no afirmados en el texto):
- Propuesta: "Los resúmenes leídos de las variantes cercanas de GWO no describen una ablación por partición E x P" (background, nivel 2, requiere búsqueda sistemática para respaldarse).
- Propuesta: "Con selección codiciosa, el GWO comparado es insensible a transformaciones monótonas de f" (mechanism, nivel 2; gate0 §2 advertencia 2).
-->
