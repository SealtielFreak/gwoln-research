# Gate 0: novedad de ILSMGWO (revisor adversarial)

Fecha: 2026-12-15. Rol: revisor adversarial, según `references/reviewer-checklist.md`, sección "Novelty (Gate 0)". Este documento no es texto del artículo.

**Fuentes leídas:**
- código: `proposal/gwo_budget_sweep_2145c99.py` (clases `ILSMGWO`, `GWO`, funciones `randc`, `horizon`, `ranked`, `shifted_problem`), `proposal/gwo_v5_ablation_d69111f.py` y `base/gwo_cmenlab_2145c99.py`;
- `greedy` en `cmenlab/collections/common.py`, solo para confirmar la regla de selección;
- `README.md` del paquete, `decisions/analisis_posthoc_congelados.md` y `docs/analysis/2026-12-14-ilsm-ablation/trace_summary.md`, este último solo en su encabezado.

No se leyó ningún texto del manuscrito anterior.

Convención: "en el código" significa que la diferencia se puede señalar en una línea concreta del código. Lo que solo dicen los docstrings no cuenta.

---

## 0. Descripción del método en terminología estándar (sin metáfora)

Por época t = 1..T, con T = E − 1 (`horizon`):

1. **Guía.** L_1, L_2, L_3 son las tres mejores soluciones de la población actual (`ranked`). La población es el conjunto de mejores posiciones individuales, porque la selección es codiciosa.
2. **Factor global de paso.** a(t) = 2(1 − (t/T)^{ln(t+1)}).
3. **Factores por individuo.** Para el individuo i se elige una ranura k_i al azar de la memoria M_f (H = 6, valor inicial 0.5). Luego se muestrea f_A,i = randc(M_f[k_i]) y f_C,i = randc(M_f[k_i]), con la **misma ranura** para los dos. randc es una Cauchy de localización M_f[k_i] y escala 0.1 que se vuelve a muestrear mientras f < 0 y se trunca a 1.
4. **Movimiento.** Por líder j y coordenada d: κ = A·C = 8 f_A,i f_C,i a (2r_1 − 1) r_2, e Y_j = L_j − κ|L_j − x_i|. El hijo es el promedio de Y_1, Y_2 e Y_3, con pesos iguales, recortado a la caja.
5. **Selección.** Reemplazo uno a uno estricto (hijo < padre).
6. **Actualización de la memoria.** Se usan los exitosos. Los f_A y los f_C se juntan en un solo vector, cada uno con peso w_i/2, donde w_i = |Δf_i| / Σ|Δf|. Con ese vector se calcula la media de Lehmer ponderada y se escribe en la ranura cíclica de M_f.

El GWO comparado es la clase `GWO`, que hereda el kernel `hunt` de cmenlab: Y_j = L_j − a(2r_1 − 1)|2r_2 L_j − x_i|, con a lineal 2 → 0 sobre T = E − 1, promedio de los 3 líderes y **reemplazo codicioso**. **No es el GWO canónico** de Mirjalili et al. (2014): tiene selección codiciosa y horizonte T_eff. El artículo debe decirlo.

---

## 1. El argumento "ILSMGWO no es nuevo", en su versión más fuerte

> ILSMGWO es un muestreador centrado en el promedio de las tres mejores soluciones, con dispersión por coordenada proporcional a la distancia al guía. Usa un factor de paso que decrece según una ley de potencias y una adaptación de paso por historial de éxitos copiada de SHADE. La selección es la uno a uno de DE. Cada pieza existe en la literatura y la combinación de piezas de GWO con piezas de SHADE ya está publicada. El nombre "lobo gris" no aporta nada y el GWO de referencia ya fue criticado como una variante con metáfora de PSO.

Desglose por componente:

### 1.1 Movimiento Y_j = L_j − A·C·|L_j − x|
- **El valor absoluto no cambia nada.** A = 2f_A a(2r_1 − 1) es simétrico en torno a 0 e independiente de C y de |L_j − x|. Por eso, condicionado a x, −A·C·|L_j − x| tiene la misma distribución que A·C·(x − L_j). El movimiento equivale en distribución a **Y_j = L_j + κ(x − L_j), con κ simétrico**: un punto aleatorio sobre la recta que pasa por el guía L_j y el individuo x_i, con interpolación o extrapolación independiente por coordenada.
- Al promediar los 3 líderes queda Y = L̄ + (1/3) Σ_j κ_j (x − L_j). Es una **perturbación simétrica alrededor del centroide de las 3 mejores, con escala proporcional a la distancia**. Es la estructura de:
  - **PSO "bare bones"** (Kennedy 2003): muestreo gaussiano con media entre los atractores y desviación igual a la distancia entre ellos.
  - **QPSO** (Sun et al. 2004). En la forma habitual, x' = p ± α|x − mbest| ln(1/u): el atractor más un término simétrico proporcional a una distancia, con un coeficiente α que decrece linealmente. ILSMGWO toma la distancia al propio guía y QPSO la toma a mbest. La forma del multiplicador también cambia: producto de uniformes frente a ln(1/u).
- **Es una corrección conocida a un defecto conocido.** El término |C·L − x| de GWO depende del origen. Niu et al. (2019) documentaron que GWO rinde peor cuanto más lejos de 0 está el óptimo. Hay correcciones publicadas que tocan ese término:
  - Tsai y Shi (2024) eliminan C, eliminan el valor absoluto de D e introducen un enfoque *current-to-prey*;
  - Akbari et al. (2021) eliminan la jerarquía.
  Un revisor dirá que sacar C del valor absoluto es otra corrección más de la misma familia.
- **Las variables aleatorias por dimensión no son novedad.** El kernel base `hunt` de cmenlab ya muestrea r_1 y r_2 con forma (n, 3, D), es decir, por dimensión. La docstring de ILSMGWO lo presenta como diferencia, pero frente al GWO comparado no lo es.

### 1.2 Planificación a = 2(1 − (t/T)^{ln(t+1)})
- Pertenece a la familia de potencias a = 2(1 − (t/T)^k), que cubre las planificaciones no lineales de `a` en variantes de GWO.
  - Mittal et al. (2016, mGWO) proponen un decaimiento no lineal ("exponencial") de `a`. La forma exacta está PENDIENTE de leerse en el texto completo.
  - Long et al. (2018, IGWO) añaden un "ajuste no lineal del parámetro de control".
  - Rodríguez et al. (2021, GSA-GWO) usan "un conjunto de funciones no lineales".
  - Hay también variantes con seno, coseno y gaussiana, solo vistas en resultados de búsqueda y no verificadas.
- Que el exponente varíe con t no cambia la idea: prolongar la fase de |A| grande y concentrar la contracción al final.
- El nombre "logarítmica" confunde: la función es una potencia de t/T cuyo exponente es ln(t + 1).

### 1.3 Memoria "tipo L-SHADE"
- Es la regla de adaptación de F de **SHADE** (Tanabe y Fukunaga 2013): memoria de H ranuras, ranura elegida al azar por individuo, Cauchy de escala 0.1 truncada (heredada de **JADE**, Zhang y Sanderson 2009), media de Lehmer ponderada por |Δf| y escritura cíclica.
- H = 6 es el valor que L-SHADE usó en CEC2014 (Tanabe y Fukunaga 2014). Del resto de L-SHADE no hay nada: **no hay reducción lineal de población**, ni archivo externo, ni current-to-pbest. Por eso la etiqueta "L-SHADE" es incorrecta: es **memoria de SHADE con H = 6**.
- **Solo se adapta un factor.** f_A y f_C salen de la misma ranura, se agregan en una sola M_f y solo entran en el movimiento como producto (κ ∝ a·f_A·f_C). La "memoria de A y C" es la adaptación de **un único multiplicador de paso** por historial de éxitos. La idea de adaptar el tamaño de paso a partir de los éxitos es antigua: regla de 1/5 de las estrategias evolutivas (cita PENDIENTE) y adaptación de paso en CMA-ES (Hansen y Ostermeier 2001).
- **Ya hay GWO con memoria de SHADE.**
  - Luo, Zhou y Hong (2026) mantienen 6 ranuras de memoria por historial de éxitos dentro de un GWO, con muestreo tipo Cauchy de escala 0.1, media de Lehmer ponderada por la mejora y puntero cíclico.
  - Zamani et al. (2026, EGWO) usan "parámetros de control autoadaptativos".
  Un revisor dirá que "SHADE dentro de GWO" ya existe.

### 1.4 Selección codiciosa
- Es la selección uno a uno de DE. Con ella, la población es el archivo de mejores personales, como en PSO.
- Akbari et al. (2021) ya publicaron un GWO "codicioso no jerárquico".
- **No es una contribución del artículo**: el GWO comparado también la usa (`GWO.evolve` llama a `greedy`).

### 1.5 Recorte a los límites
- Es el manejo de límites más común. No aporta novedad ni se reivindica.

### 1.6 La combinación
- "GWO + parámetro no lineal + adaptación de parámetros + selección codiciosa" es el patrón de decenas de variantes "mejoradas" de GWO, por ejemplo IGWO (Long et al. 2018), GSA-GWO (Rodríguez et al. 2021), EGWO (Zamani et al. 2026) y Luo et al. (2026).
- La reseña de Camacho-Villalón, Dorigo y Stützle (2022) sostiene que GWO es una técnica engañosa basada en metáfora, cuyas ideas ya existían en PSO. El resumen dice "misleading"; el detalle de su análisis de GWO está PENDIENTE de leerse en el texto completo.

---

## 2. Diferencias concretas que sí existen (comprobadas en el código)

| Componente | Operador conocido que reformula | Diferencia que se ve en el código | Clase de diferencia |
|---|---|---|---|
| Movimiento | Distancia de GWO; perturbación de bare-bones PSO o QPSO; correcciones de Tsai y Shi 2024 | `invariant_hunt`: la distancia es \|L_j − x\| y C multiplica fuera del valor absoluto (`big_a * big_c * abs(leaders - x)`). C se conserva como factor de paso aleatorio, no se elimina. Con f_A = f_C = 0.5 se recuperan exactamente las distribuciones de A y C de GWO (comentarios en las líneas 50 y 51). Por eso `ILSM-lin-noMem` es el GWO comparado **con un solo cambio: la forma de la distancia**. | Forma |
| Movimiento (invarianza) | — | **Algebraica.** GWO: \|C(L + o) − (x + o)\| = \|CL − x + (C − 1)o\|, que depende de la traslación o salvo cuando C = 1. ILSMGWO: \|(L + o) − (x + o)\| = \|L − x\|. Con inicialización y recorte trasladados con la caja, el movimiento es **equivariante a traslaciones** y, por tanto, a escalados por coordenada alrededor de cualquier centro. GWO también es equivariante al escalado alrededor del origen; lo que separa a los dos es la traslación. **No es invariante a rotaciones**, porque los factores son por coordenada, igual que en GWO. **Ojo:** basta con quitar C de dentro de D para obtener la distancia \|L − x\|, y el valor absoluto es irrelevante (sección 1.1). Si R3 elimina C, la invarianza ya está publicada y lo propio de ILSMGWO es **solo** conservar C como factor positivo **fuera**, de modo que el multiplicador de paso pasa de A a A·C. Esa es una ley distinta del multiplicador, no una contribución de invarianza. | Propiedad |
| Planificación | Familia de potencias 2(1 − (t/T)^k) de las variantes de GWO | El exponente k = ln(t + 1) crece con t (línea `a = 2.0 * (1.0 - (t / horizon(ctx)) ** np.log(t + 1.0))`). Consecuencia comprobable: **la forma depende del horizonte T**, al contrario que una potencia fija. Fracción de épocas con a > 1, calculada con la fórmula: 0.667 (E = 10), 0.848 (E = 100), 0.892 (E = 500), 0.921 (E = 5000), frente a ≈ 0.5 con la lineal. Con E = 5000, a sigue en 1.18 al 90 % de la corrida. Con E pequeño se parece a una potencia moderada y con E grande se acerca a un escalón tardío. | Forma; disparador = horizonte |
| Memoria | Regla de F de SHADE (Cauchy 0.1 de JADE, Lehmer ponderada, H ranuras) | (a) Una sola memoria para dos coeficientes, con la misma ranura por individuo y f_A y f_C agrupados con peso w/2 (`np.concatenate([f_a[good], f_c[good]])`). (b) Objetivo: escala los coeficientes aleatorios **dentro** del muestreo guiado por cada líder, no F ni CR de DE. (c) Las dos muestras son Cauchy; SHADE usa una normal para CR. (d) Sin valor terminal; f = 0 es admisible, porque solo se vuelve a muestrear si f < 0; la escritura se omite si el denominador vale 0. **Frente a Luo et al. 2026 (R5), el objetivo NO es distinto: allí *s* también multiplica el desplazamiento de GWO** (candidato = A + s·d + √(1 − s²)·ℓ·L·v⊥, con d = desplazamiento de GWO recortado). Las diferencias que sí se sostienen son estas: (i) R5 compensa *s* con una difusión de Lévy ortogonal y ILSMGWO no tiene término complementario; (ii) R5 promedia la ranura con su valor anterior a pesos iguales y ILSMGWO la sobrescribe; (iii) R5 inicia en 1 y recorta a [1e-12, 1], ILSMGWO inicia en 0.5 y trunca en 1; (iv) R5 aplica *s* al desplazamiento ya promediado e ILSMGWO a f_A y f_C dentro de cada Y_j; (v) en ILSMGWO el multiplicador se acopla con una `a(t)` no lineal y con la distancia \|L − x\|, mientras que R5 usa `a` lineal. | Forma; combinación |
| Interacción planificación × memoria | — | El producto a·f_A·f_C combina dos controladores sobre **el mismo** multiplicador. Uno es abierto: a(t), fijado de antemano. El otro es cerrado: M_f, retroalimentado por los éxitos. Es la única interacción del diseño que no consiste en apilar componentes. `trace_summary.md` registra que M_f sube en la fase del 80 al 100 % mientras a cae. Esto es solo una descripción del mecanismo, no un resultado del artículo; la lectura le corresponde al analista. | Combinación |
| Selección | Uno a uno de DE | No hay diferencia frente al GWO comparado. | — |
| Ablación | — | Cadena de contrastes de un factor: **GWO → lin-noMem** (forma de la distancia); **lin-noMem → noMem** y **lin → full** (planificación, sin memoria y con ella); **noMem → noUpd** (solo ruido Cauchy); **noUpd → full** (aprendizaje de M_f), sobre 10 perfiles E × P con NFE fijo. | Diseño experimental |

**Advertencias que salen del código y que el artículo debe atender:**
1. **La suite desplazada no prueba la invarianza.** `shifted_problem` usa f(x − o) con los **mismos** límites. Lo que prueba es el sesgo hacia el centro u origen (Niu et al. 2019; Kudela 2022). La invarianza es una propiedad algebraica. Se puede afirmar con la demostración de una línea de arriba; la comprobación empírica con trayectorias iguales para f(x) y f(x − o) con la caja trasladada y la misma semilla está PENDIENTE: prueba unitaria | orquestador.
2. **Invarianza a transformaciones monótonas de f.** La selección y los líderes solo usan comparaciones, pero los pesos de la memoria usan |Δf|. ILSMGWO pierde la invarianza a transformaciones monótonas de f que conservan el orden, igual que SHADE. El GWO comparado sí la tiene.
3. **Semilla de desplazamiento (resuelto).** `gwo_budget_sweep_2145c99.py` trae las constantes de un lanzador anterior: `SHIFT_SEED = 2014`, `N_TRIALS = 15` y `SEED_BASE = 42`. El lanzador de v4, `cmenpylab/examples/gwo_v4.py`, fija `SHIFT_SEED = 2027` y semillas 30 × 1000, y construye `shifted_problem(..., seed=SHIFT_SEED)`. v5 lee `gwo_v4.SHIFT_SEED`. La semilla efectiva es 2027. **Falta en el paquete:** `gwo_v4.py`, sin fijar a un commit. Hay que añadirlo, o el lector verá 2014 en el código. PENDIENTE: copiar `gwo_v4.py` al paquete | orquestador.
4. **Celdas que faltan en la ablación.** No se prueba la planificación ni la memoria sobre el movimiento original de GWO. LNGWO está fuera y además cambia C. Los efectos de C3 y C4 se miden **solo condicionados al movimiento invariante**, y el texto debe decirlo así.
5. **Origen de los brazos.** GWO viene de v4 y las variantes de v5, con las mismas semillas 1000–1029. `GWO.evolve` y `_evolve(noise=False, update=False, linear=True)` consumen exactamente dos `rng.random(shape)` por época y nada más; `ranked` y `greedy` no consumen números aleatorios. Además, ILSM-full reproduce a ILSMGWO en 133,200 de 133,200 corridas. Por eso es **probable** que GWO y `ILSM-lin-noMem` usen números aleatorios comunes. No está verificado: PENDIENTE comprobar que la población inicial y la primera época coinciden en una semilla | orquestador.

---

## 3. Metáfora y su traducción a términos estándar

| Término de la metáfora | Término estándar |
|---|---|
| Lobos | Individuos o soluciones candidatas de la población |
| Alfa, beta, delta ("jerarquía") | Las 3 mejores soluciones de la población actual, que sirven de guías. **En el código no hay jerarquía**: `invariant_hunt` divide entre `leaders.shape[0]`, así que las tres pesan igual. "Jerarquía" significa solo "guía por las 3 mejores". |
| Omega | El resto de la población |
| "Cazar" o "rodear la presa" | Muestreo alrededor de cada guía con dispersión proporcional a la distancia, y promedio de las tres muestras |
| a, A, C | Factor global de paso decreciente; coeficiente aleatorio simétrico de paso; factor aleatorio positivo de escala |
| \|A\| > 1 "exploración" | Extrapolación más allá del guía. En ILSMGWO el producto κ = A·C es la cantidad relevante. |
| Memoria "compartida" | Adaptación del multiplicador de paso por historial de éxitos (SHADE) |

**Recomendación.** Describir el método **primero** en términos estándar, como en la sección 0, y nombrar GWO solo como algoritmo base. Hay que reconocer explícitamente la crítica de Camacho-Villalón et al. (2022). El artículo **no** debe atribuir a la metáfora ningún papel explicativo. El nombre ILSMGWO puede quedarse como identificador, sin reivindicar nada por él.

---

## 4. Variantes cercanas que el artículo DEBE citar y distinguir

Estados de verificación:
- **V-res**: el DOI resuelve en Crossref y se leyó el resumen o la página.
- **V-meta**: el DOI resuelve en Crossref, pero el resumen no se leyó completo.
- **PENDIENTE**: falta algo, y se indica qué.

| # | Referencia | DOI / URL | Estado | Qué hay que distinguir |
|---|---|---|---|---|
| R1 | Mirjalili, Mirjalili, Lewis. Grey Wolf Optimizer. *Adv. Eng. Softw.* 2014 | 10.1016/j.advengsoft.2013.12.007 | V-meta (no se leyó el resumen) | Algoritmo base. Diferencias del GWO comparado: selección codiciosa y T_eff. |
| R2 | Liu, Niu, Chang, Niu. The defect of the Grey Wolf optimization algorithm and its verification method. *Knowl.-Based Syst.* 171, 2019 | 10.1016/j.knosys.2019.01.018 | V-res (resumen leído en Semantic Scholar) | Defecto: el rendimiento empeora al alejar el óptimo de 0. Motiva C2. El resumen dice que "se determina la causa"; que la causa sea \|C·L − x\| está PENDIENTE de leerse en el texto completo. |
| R3 | Tsai, Shi. Potential corrections to grey wolf optimizer. *Appl. Soft Comput.* 2024 | 10.1016/j.asoc.2024.111776 | V-meta. Resumen solo por fragmento de búsqueda: "eliminating coefficient vector C, eliminating the absolute sign for factor D, and introducing a current-to-prey approach". OpenAlex no tiene resumen (vacío) y ScienceDirect devolvió 403. **PENDIENTE: leer el texto completo y sus ecuaciones \| orquestador o curador** | **La más cercana a C2.** El criterio no es si la forma coincide, sino si **alguna** variante quita C de dentro de D. Si es así, la distancia invariante \|L − x\| ya es suya, porque el valor absoluto no importa cuando A es simétrico. A ILSMGWO solo le quedaría conservar C como factor positivo fuera, con el multiplicador A·C, y no añadir current-to-prey. Página de código asociada: https://www.mathworks.com/matlabcentral/fileexchange/162131 (leída; no trae ecuaciones). |
| R4 | Akbari, Rahimnejad, Gadsden. A greedy non-hierarchical grey wolf optimizer for real-world optimization. *Electron. Lett.* 2021 | 10.1049/ell2.12176 | V-res | Corrige el defecto de R2 "ignorando la jerarquía" y usa selección codiciosa. ILSMGWO conserva la guía por las 3 mejores y cambia la distancia. La selección codiciosa del GWO comparado ya está en R4. |
| R5 | Luo, Zhou, Hong. An Improved GWO with Search-State Management and Self-Scaled Step Shaping… *Appl. Sci.* 16(22):11287, 2026 | 10.3390/app162211287 | V-res (página leída dos veces, ecuaciones 23–27) | **La más cercana a C4.** Memoria de éxitos de 6 ranuras dentro de GWO, con Cauchy 0.1 y Lehmer ponderada por la mejora. *s* multiplica el desplazamiento de GWO, igual que el multiplicador de ILSMGWO, y se compensa con una difusión de Lévy ortogonal √(1 − s²). La ranura se mezcla con su valor anterior a pesos iguales. Valor inicial 1. `a` es lineal y se corta según el presupuesto. Las diferencias están en la tabla de la sección 2. |
| R6 | Zamani, Nadimi-Shahraki, Mirjalili. Evolutionary GWO with Cross-Search and Memory Mechanisms… *Int. J. Comput. Intell. Syst.* 2026 | 10.1007/s44196-026-01291-2 | V-res (resumen) | "Self-adaptive control parameters" y memorias de élite. PENDIENTE: saber qué parámetros adapta y con qué regla, porque en el resumen no aparece. |
| R7 | Meidani, Hemmasian, Mirjalili, Barati Farimani. Adaptive grey wolf optimizer. *Neural Comput. Appl.* 2022 | 10.1007/s00521-021-06885-9 | V-meta. El resumen solo se vio en un fragmento de búsqueda: adaptación "basada en el historial de aptitud". PENDIENTE: leer el resumen | Adaptación de parámetros de GWO a partir del historial de aptitud, no de éxitos. |
| R8 | Mittal, Singh, Sohi. Modified GWO for Global Engineering Optimization. *Appl. Comput. Intell. Soft Comput.* 2016 | 10.1155/2016/7950348 | V-res (resumen). **PENDIENTE: la ecuación exacta de `a`** | Planificación no lineal de `a` (mGWO). Hay que comparar su forma con la de C3. |
| R9 | Long, Jiao, Liang, Tang. Inspired GWO for large-scale function optimization. *Appl. Math. Model.* 60, 2018 | 10.1016/j.apm.2018.03.005 | V-res (resumen). PENDIENTE: la forma de su parámetro no lineal | Parámetro de control no lineal y movimiento tipo PSO. |
| R10 | Rodríguez, Camarena, Cuevas et al. Group-based synchronous-asynchronous GWO. *Appl. Math. Model.* 2021 | 10.1016/j.apm.2020.12.016 | V-res (resumen) | Conjunto de funciones no lineales para el control del parámetro. |
| R11 | Tanabe, Fukunaga. Success-history based parameter adaptation for DE (SHADE). CEC 2013 | 10.1109/CEC.2013.6557555 | V-meta. **Los detalles del operador de R11 a R14 (Cauchy 0.1, Lehmer ponderada, H = 6, gaussiana de bare bones) los describe el revisor de memoria. PENDIENTE: verificarlos en los textos** | Origen de la regla de la memoria. |
| R12 | Tanabe, Fukunaga. Improving SHADE using linear population size reduction (L-SHADE). CEC 2014 | 10.1109/CEC.2014.6900380 | V-meta | Origen de H = 6, que hoy solo consta en un comentario del código (PENDIENTE: confirmarlo en el artículo). Hay que explicar por qué **no** es "memoria L-SHADE": no hay reducción lineal de la población. |
| R13 | Zhang, Sanderson. JADE. *IEEE TEVC* 2009 | 10.1109/TEVC.2009.2014613 | V-meta | Cauchy de escala 0.1 para F y media de Lehmer. |
| R14 | Kennedy. Bare bones particle swarms. SIS 2003 | 10.1109/SIS.2003.1202251 | V-meta | Muestreo alrededor de atractores con dispersión igual a una distancia. Forma equivalente del movimiento (sección 1.1). |
| R15 | Sun, Feng, Xu. Particle swarm optimization with particles having quantum behavior (QPSO). CEC 2004 | 10.1109/cec.2004.1330875 | V-meta. La ecuación se tomó de una fuente secundaria abierta (https://pmc.ncbi.nlm.nih.gov/articles/PMC4442022, leída). PENDIENTE: la forma exacta en 2004 | Atractor ± coeficiente·\|x − mbest\|·ln(1/u), con coeficiente decreciente. Es el análogo estructural más cercano a C2 junto con el movimiento promedio. |
| R16 | Camacho-Villalón, Dorigo, Stützle. Exposing the grey wolf, moth-flame, whale, firefly, bat, and antlion algorithms… *Int. Trans. Oper. Res.* 30(6), 2023 (en línea 2022) | 10.1111/itor.13176 | V-meta. PDF en https://iridia.ulb.ac.be/~mdorigo/Published_papers/All_Dorigo_papers/CamDorStu2022itor.pdf, sin respuesta del servidor. PENDIENTE: leer qué dicen de GWO | Crítica de la metáfora. Hay que reconocerla en la sección 3. |
| R17 | Kudela. A critical problem in benchmarking and analysis of evolutionary computation methods. *Nat. Mach. Intell.* 2022 | 10.1038/s42256-022-00579-0 | V-meta | Sesgo hacia el centro en las evaluaciones. Justifica la suite desplazada. |
| R18 | Hansen, Ros, Mauny, Schoenauer, Auger. Impacts of invariance in search: When CMA-ES and PSO face ill-conditioned and non-separable problems. *Appl. Soft Comput.* 2011 | 10.1016/j.asoc.2011.03.001 | V-meta | Marco para afirmar la invarianza a traslaciones y escalados y la no invarianza a rotaciones. |
| R19 | Hansen, Ostermeier. Completely derandomized self-adaptation in evolution strategies. *Evol. Comput.* 2001 | 10.1162/106365601750190398 | V-meta | Adaptación del tamaño de paso por éxitos o caminos. Posiciona C4 como adaptación de un único multiplicador de paso. |
| R20 | Piotrowski. Review of Differential Evolution population size. *Swarm Evol. Comput.* 2017 | 10.1016/j.swevo.2016.05.003 | V-meta | La disyuntiva entre tamaño de población y número de generaciones ya está estudiada. Posiciona C5. |
| R21 | "LSMGWO", predecesor citado en la docstring de ILSMGWO ("LSMGWO without its bias toward the origin") | — | **PENDIENTE: confirmar que no se ha publicado \| usuarios** | Si se publicó, es la variante más cercana de todas y hay que citarla y distinguirla. |
| R22 | Regla de 1/5 (Rechenberg) | — | PENDIENTE: referencia | Antecedente de la adaptación de paso por tasa de éxito. |

No se citan en el artículo variantes con seno, coseno o gaussiana para `a`, ni GWO con mutación de Cauchy, porque solo aparecieron en resultados de búsqueda sin verificar. Si se quieren incluir, deben pasar por el protocolo de verificación.

---

## 5. Veredicto del Gate 0

| Contribución | Veredicto | Redacción que se sostiene | Prueba en la ablación |
|---|---|---|---|
| **C1** La combinación como algoritmo | **downgrade** | "Proponemos ILSMGWO, una variante no publicada de GWO que reúne (i) la distancia equivariante a traslaciones \|L − x\| de las correcciones publicadas [R3, R4], con C conservada como factor fuera, (ii) una planificación de `a` de potencia con exponente creciente y (iii) la adaptación por historial de éxitos de SHADE aplicada a un único multiplicador de paso. Las dos últimas actúan sobre el mismo multiplicador, una de forma abierta y otra retroalimentada." No es "un nuevo algoritmo" ni "un nuevo paradigma": es novedad de combinación, válida solo frente a GWO y la ablación. | La cadena completa GWO → … → full |
| **C2** El movimiento invariante | **missing como contribución de invarianza (lectura por defecto, PENDIENTE de R3); a lo sumo downgrade** | Según el fragmento de R3 ("eliminating coefficient vector C"), la distancia invariante \|L − x\| ya estaría publicada. Lo que se sostiene: "Sobre la distancia corregida \|L − x\| [R2–R4], conservamos C como factor positivo fuera del valor absoluto. El multiplicador de paso pasa a ser A·C, que con f_A = f_C = 0.5 tiene la misma distribución que el producto de A y C en GWO. El movimiento es equivariante a traslaciones (demostración de una línea)." Es una ley distinta del multiplicador, no una invarianza nueva. Si el texto completo de R3 muestra que **ninguna** variante quita C de D, vuelve a downgrade como "corrección alternativa a [R3, R4]". No hay que llamarlo "invariante" sin precisar a qué: no es invariante a rotaciones, y el escalado alrededor del origen no lo distingue de GWO. | GWO vs `ILSM-lin-noMem`. Si se confirma R3, este contraste mide **una corrección publicada más la ley A·C**, no una contribución. |
| **C3** La planificación logarítmica | **downgrade** | "Una planificación de la familia de potencias 2(1 − (t/T)^k) con exponente k = ln(t + 1), cuya forma depende del horizonte T: mantiene a > 1 durante entre el 67 % (E = 10) y el 92 % (E = 5000) de las épocas." Estas cifras las calculó el revisor con la fórmula y necesitan un ID de ledger antes de entrar al texto. Conviene renombrarla, por ejemplo "planificación de potencia con exponente logarítmico". Prohibido: "nueva planificación logarítmica" o "planificación óptima". | `ILSM-lin` vs `ILSM-full`; `ILSM-lin-noMem` vs `ILSM-noMem` |
| **C4** La memoria | **downgrade** | "Transferimos la regla de adaptación de F de SHADE (Cauchy 0.1, media de Lehmer ponderada, H = 6) a un único multiplicador de paso aplicado dentro del muestreo guiado por cada líder, como en [R5] pero sin difusión complementaria, con sobrescritura de ranura y acoplado a una a(t) no lineal." Prohibido: "memoria L-SHADE", "primera memoria adaptativa en GWO" (ya existen R5 y R6), "objetivo distinto del de R5" y "adapta A y C" sin aclarar que se adapta su producto. | `ILSM-noMem` vs `ILSM-noUpd` (ruido Cauchy); `ILSM-noUpd` vs `ILSM-full` (aprendizaje) |
| **C5** Estudio de ablación por perfil de presupuesto | **holds como contribución empírica, no metodológica** | "Un estudio exploratorio de sensibilidad de cada componente a la partición E × P del presupuesto (10 perfiles a 50,000 NFE), con ablación de un factor por paso." Hay que declarar que el diseño **no** está prerregistrado (A8) y que los análisis nuevos son *post hoc*. No es una novedad metodológica; la disyuntiva población–generaciones ya se conoce (R20). Su valor para este algoritmo concreto es que la forma de C3 depende de T. | Todos los contrastes × 10 perfiles |

**Estado del Gate 0: abierto.** C1, C3 y C4 quedan en downgrade y C5 queda en holds solo como contribución empírica. C2 es missing como contribución de invarianza por lectura por defecto, pendiente del texto completo de R3. Lo cierra el asesor científico.

---

## 6. Las 3 objeciones de novedad con más probabilidad de rechazo

1. **"El movimiento ya está publicado."** Quitar C de dentro de D ya basta para lograr la invarianza, y eso es lo que hacen Tsai y Shi (2024), según el fragmento de su resumen. Akbari et al. (2021) corrigen el mismo defecto por otra vía. Además, en distribución el movimiento equivale a una perturbación simétrica proporcional a la distancia, como en bare-bones PSO o QPSO.
   - **Respuesta mínima:** citar R2 a R4, R14 y R15. No reivindicar la invarianza como aportación propia y presentar solo la ley A·C del multiplicador. Mostrar la equivalencia en distribución. Interpretar GWO vs `ILSM-lin-noMem` como "corrección conocida más la ley A·C".
   - **Condición:** leer R3 antes de redactar.
2. **"La memoria es SHADE pegada a GWO, y eso ya existe."** Es la regla de F de SHADE, con la etiqueta L-SHADE mal puesta. Luo et al. (2026) ya pusieron en GWO una memoria SHADE con Cauchy 0.1 y Lehmer, y también sobre un multiplicador del desplazamiento de GWO.
   - **Respuesta mínima:** declarar la transferencia y no decir que el objetivo es distinto. Distinguir R5 solo por las diferencias de forma: sin difusión complementaria, con sobrescritura de ranura, multiplicador dentro de cada Y_j y acoplamiento con a(t) no lineal. Separar ruido y aprendizaje con `ILSM-noUpd`.
   - **Riesgo:** si `ILSM-noUpd` ≈ `ILSM-full`, el aprendizaje no aporta y C4 se reduce a "ruido Cauchy en el paso".
3. **"Es otra variante metafórica de GWO que apila componentes, sin un principio que los una, y solo se compara contra GWO."** Este es el patrón que critica Camacho-Villalón et al. (2022). Sin estado del arte (A11), el lector no sabe si la combinación aporta algo más allá del GWO de referencia.
   - **Respuesta mínima:**
     - describir el método sin metáfora;
     - plantear la interacción planificación × memoria sobre el mismo multiplicador como la hipótesis del diseño;
     - limitar todas las afirmaciones a "frente a GWO con selección codiciosa";
     - declarar el reencuadre exploratorio en el resumen, los alcances y las amenazas.

---

## Pendientes generados

- PENDIENTE: texto completo de Tsai y Shi 2024 (R3) y ecuaciones de GWO-C1 y GWO-C2 | curador de literatura u orquestador
- PENDIENTE: ¿se publicó LSMGWO (R21)? | usuarios
- PENDIENTE: ecuación exacta de `a` en Mittal et al. 2016 (R8) y en Long et al. 2018 (R9) | curador de literatura
- PENDIENTE: qué parámetros adapta EGWO (R6) y con qué regla | curador de literatura
- PENDIENTE: análisis de GWO en Camacho-Villalón et al. (R16) | curador de literatura
- PENDIENTE: prueba unitaria de equivarianza a traslaciones (misma semilla, caja trasladada) | orquestador
- PENDIENTE: copiar `cmenpylab/examples/gwo_v4.py` al paquete; la semilla efectiva es 2027 | orquestador
- PENDIENTE: comprobar los números aleatorios comunes de GWO vs `ILSM-lin-noMem` | orquestador
- PENDIENTE: ID de ledger para las fracciones de a > 1 por perfil (0.667 … 0.921), calculadas a mano por el revisor | analista de resultados
- PENDIENTE: verificar en los textos los detalles de operador de R11 a R14 | curador de literatura
- PENDIENTE: referencia de la regla de 1/5 (R22) | curador de literatura
