# Revisión ciega con checklist: manuscrito A frente a manuscrito B

Revisor: revista Q1 de computación evolutiva. Los dos manuscritos tratan el mismo algoritmo (ILSMGWO frente a GWO con reemplazo voraz, más ablación) con los mismos datos. Los evalué por separado con `reviewer-checklist.md` y `narrative-arc.md`. No conté con registro de afirmaciones ni con paquete de evidencia: los veredictos se basan solo en el texto, y los números los comprobé contra las tablas de cada manuscrito.

Leyenda: **holds** = se sostiene; **downgrade** = se sostiene con una redacción más débil o con una reserva; **missing** = falta un experimento, una figura, una cita o un elemento. Cada tabla va ordenada por severidad.

---

## 1. Checklist: manuscrito A

| ID | Sección | Ítem | Veredicto | Evidencia o motivo | Acción requerida |
|---|---|---|---|---|---|
| A-01 | §4.7, §2.6 | Equidad: competidores recientes y relevantes | missing | "El único comparador es GWO"; no se ejecutan L-SHADE, jSO, NL-SHADE-RSP, CMA-ES ni variantes de GWO (mGWO, I-GWO). Tampoco se ejecuta el GWO canónico (no voraz) | Añadir al menos L-SHADE/jSO y CMA-ES con presupuesto CEC 10^4·D, y dos variantes de GWO con corrección del sesgo |
| A-02 | §4.4 | Estadística: vista *anytime* (ECDF, AUC, ERT) | missing | "El análisis es de presupuesto fijo [...] No analizamos las evaluaciones hasta alcanzar un objetivo" | Añadir ECDF/AUC por bloque suite × D × perfil, con objetivos adaptados al rango de error de cada suite |
| A-03 | §5, §6 | Estadística: post-hoc uno contra todos y prueba sobre problemas | missing | Solo hay Wilcoxon por celda con Holm por bloque. No hay Friedman con las 6 variantes ni prueba a nivel de suite sobre medianas por problema | Añadir Friedman + Iman-Davenport + Holm con ILSMGWO como control, y una prueba de rangos con signo sobre problemas por suite × D × perfil |
| A-04 | §2.1, §3.8 | Novedad: diferencia con las variantes más cercanas | downgrade | Se citan mGWO, Long et al. e I-GWO, pero no las correcciones del sesgo al origen de GWO (p. ej. Akbari et al. 2021; Tsai y Shi 2024) ni los GWO con parámetros adaptativos por historial. "No conocemos ninguna variante de GWO que combine estos tres cambios" | Citar y comparar con esos trabajos. Rebajar a "no encontramos, en una búsqueda no sistemática, ..." |
| A-05 | §4.6, §4.7 | Afirmaciones: diseño exploratorio y elección *post hoc* | downgrade | ILSMGWO "pasó a ser el tema [...] después de que vimos sus resultados". Una variante prerregistrada antes se abandonó. Los 4430 tests por contraste no tienen corrección entre familias | Ya se declara con honestidad. Falta una réplica confirmatoria, o al menos un conjunto de validación independiente (p. ej. CEC2017) fijado de antemano |
| A-06 | §4.2, §6.2 | Afirmaciones: mecanismos respaldados por la ablación | downgrade | "Ningún brazo combina el movimiento de GWO con el calendario logarítmico". El resumen habla de "componentes complementarios" | En el resumen: "los contrastes de componentes cambian de signo según el perfil". Añadir el brazo GWO + calendario log |
| A-07 | §3.6, §6.3 | Afirmaciones: aprendizaje de la memoria | downgrade | La deriva de Lehmer y del truncamiento se reconoce, pero falta el control sin selección | Ejecutar el control con ranuras actualizadas con muestras al azar, y una variante con f fijo en 0.6 |
| A-08 | §3 | Método: tabla de diferencias frente al algoritmo base (pivote) | missing | Las diferencias aparecen en prosa (§3.3) y en la Tabla 6 de variantes, pero no hay una tabla componente por componente GWO frente a ILSMGWO | Añadir la tabla: guías, horizonte, selección, distancia, multiplicador, calendario, memoria, invarianzas y transformaciones monótonas |
| A-09 | §4.5 | Estadística: prueba adecuada al diseño | downgrade | Wilcoxon de rangos con signo emparejado por semilla, pero "el emparejamiento concierne solo al inicio" (§4.3). Las corridas son casi independientes | Análisis de sensibilidad con suma de rangos (Mann-Whitney). Justificar el emparejamiento |
| A-10 | Bibliografía | Citas: registro y lista de referencias | missing | No hay lista de referencias. Hay marcadores borrados: "proviene de JADE .", "biblioteca enoppy .", "reglas de factibilidad de Deb .", "un campo propio ." | Añadir la bibliografía completa y restaurar las citas de JADE (Zhang y Sanderson 2009), Deb (2000), enoppy y el manejo de restricciones |
| A-11 | Final, §8 | Reproducibilidad: código, datos y comando de regeneración | downgrade | Hay semillas 1000–1029, semilla de desplazamiento 2027, commits, versiones y hardware (§4.3, §4.4). La sección "Disponibilidad de datos y código" empieza con "." y no tiene URL. No hay comando de regeneración | Añadir URL del repositorio y DOI de los datos, y el comando que regenera tablas y figuras |
| A-12 | Final | Declaración de IA generativa | missing | No aparece | Añadir la declaración en el formato del editor |
| A-13 | §6.2–§7.2 (E3) | Figuras y tablas: números del texto frente a las tablas | downgrade | E3: "media muestreada de f_A más alta (0.629 frente a 0.534)". 0.629 es M_f de 10 × 5000 (Tabla 27), mientras que 0.534 es ILSM-noUpd en 5000 × 10. En 5000 × 10 el valor comparable es 0.614 | Corregir a 0.614 o citar f_A muestreada de ILSM-full en 5000 × 10 |
| A-14 | §5.5 | Figuras: bandas de dispersión en convergencia | missing | Figura 3: "Mediana sobre 30 corridas", sin banda | Añadir banda intercuartílica |
| A-15 | §5–§6 | Estadística: tamaño de efecto junto a cada p | downgrade | A12 por prueba solo en S1. En el texto hay A12 medio por suite, sin intervalo | Dar la mediana de A12 por celda en las tablas W/T/L y etiquetar las victorias con efecto despreciable |
| A-16 | §5 | Estadística: medias con dispersión | downgrade | El texto principal solo da W/T/L. Media ± DE están en el Apéndice A, que no se adjunta | Adjuntar el Apéndice A o un resumen con mediana/IQR por suite |
| A-17 | §5.3, §7.5, §8 | Afirmaciones y énfasis: auditoría del arco | downgrade | §5.3: "El cambio del término de distancia explica, por tanto, parte del resultado" (nivel 5 en zona C, con evidencia exploratoria). §7.5: "el componente que impulsa la ganancia". §8: "Use el algoritmo completo" | "es compatible con", "se asocia con", "en estos datos, el algoritmo completo obtuvo ..." |
| A-18 | §7.3, §4.8 | Equidad: comprobación con óptimo desplazado dentro de la misma función | downgrade | Siete bases desplazadas están en el grupo del origen, pero "el artículo contiene ambas versiones [...] y no las compara" (frase rota: "separaría ubicación de identidad de función: .") | Añadir la tabla cruzada sin desplazar frente a desplazada para las mismas funciones (descriptiva) |
| A-19 | §4.4–4.7 | Equidad: mismo procedimiento de ajuste | missing | No se declara explícitamente que ningún algoritmo se ajustó, ni de dónde salen H = 6 y la escala 0.1 | Declarar "sin ajuste" y el origen de cada parámetro en una tabla |
| A-20 | §4.7 | Equidad: implementación del competidor validada | downgrade | "Un GWO voraz es una línea base más fuerte que el original". No hay validación frente a código de referencia | Validar GWO frente a una implementación de referencia en una celda |
| A-21 | Resumen | Afirmaciones: resumen frente a resultados | downgrade | El resumen da sumas sobre D y perfiles (431/90/139, 676/532/292) sin decir que son conteos descriptivos | Añadir "(conteo de pruebas, no prueba sobre la suite)" o cambiar por conteos por D |
| A-22 | Todo el texto | Prosa: restos del pase de edición | downgrade | Hay decenas de " ." y " )" tras números ("(431/90/139 )", "0.712 ."). Falta el título. El pseudocódigo está en inglés | Limpieza editorial, título y pseudocódigo en español |
| A-23 | §5.3, §6.2, §7 | Prosa: frases repetidas | downgrade | "Ningún brazo combina el movimiento de GWO con el calendario logarítmico" aparece unas seis veces, y "GWO (con reemplazo voraz)" unas cuarenta | Definir una abreviatura (GWO-g) y decir la limitación una vez, en §4.7 |
| A-24 | §3.7 | Método: pseudocódigo completo | downgrade | Los algoritmos 1 y 2 incluyen inicialización, bucle, recorte y memoria, pero no indican la salida ni el criterio de paro de forma explícita | Añadir "return best" y "paro: N·E evaluaciones" |
| A-25 | §1, §2.2, §3.3 | Novedad: variante descrita con terminología estándar | holds | "describimos el algoritmo [...] por sus operadores"; "el vocabulario de lobos aparece solo donde nombra a GWO" | — |
| A-26 | §1, §2.2 | Novedad: mecanismos como operadores conocidos | holds | "no afirmamos novedad conceptual. [...] la memoria es la de SHADE [...] Cauchy truncado proviene de JADE" | — |
| A-27 | §2.2, §7.5 | Novedad: metáfora | holds | Responde a Camacho-Villalón et al. a nivel de operadores | — |
| A-28 | §1, Tabla 1 | Novedad: contribución → mecanismo → experimento → tabla | holds | La Tabla 1 vincula deficiencia, RQ, contraste y tablas/figuras | — |
| A-29 | §4.3 | Equidad: mismo presupuesto, paro y límites | holds | 50 000 evaluaciones con la población inicial incluida, recorte y reemplazo voraz en todos los brazos | — |
| A-30 | §4.1, §5.3 | Equidad: sesgo al centro y óptimo desplazado | holds | Suite desplazada primero, grupos del origen, fuera del origen y no verificados, "prueba sensibilidad [...] y no invarianza" | — |
| A-31 | §4.1, Ap. A | Equidad: se reportan todas las funciones | holds | Exclusiones justificadas una por una (Deb03, OddSquare, duplicado RobotGripper) | — |
| A-32 | §4.3, §4.5 | Estadística: unidad de análisis e instancias | holds | Prueba por celda función × D × perfil, 30 corridas fijas | — |
| A-33 | §5.1–5.4, §8 | Afirmaciones: empates y derrotas | holds | Empates de techo separados (228/443 en el origen), derrotas en el origen (87/443/590), ingeniería 1/4/10 en 5000 × 10, todo repetido en la conclusión | — |
| A-34 | §8 | Afirmaciones: la conclusión no añade magnitudes | holds | Las cifras de §8 están en §5–§6. La orientación práctica está acotada | — |
| A-35 | §3.1–§3.4 | Método: notación coherente y reimplementable | holds | Ecuaciones 3–9, randc definida, regla de puntero, prueba de invarianza por inducción con condiciones | — |
| A-36 | §3.7 | Método: complejidad frente al algoritmo base | holds | O(ND) + O(N log N), con tiempos medios descriptivos (0.5907 frente a 0.5877 s) | — |
| A-37 | §5–§6 | Figuras: cada figura apoya una afirmación | holds | Las figuras 3–7 están ligadas a RQ. La figura 5 se declara agregada y "las afirmaciones descansan en las tablas" | — |
| A-38 | — | Prosa: un cambio de prosa altera un compromiso | holds | En las afirmaciones revisadas, resumen, §5, §6 y §8 coinciden | — |

**Tres objeciones de rechazo más probables (A)**

1. **Comparación insuficiente para una revista Q1.** El único rival es un GWO voraz y no canónico, con un presupuesto que no es el de CEC. No hay ningún método del estado del arte ni ninguna variante de GWO, aunque ILSMGWO toma su memoria de SHADE. El revisor preguntará por qué no se compara con L-SHADE o jSO.
2. **Evidencia exploratoria y elegida después de ver los datos, sin inferencia agregada.** ILSMGWO se eligió tras ver los resultados, y se abandonó una variante prerregistrada antes. Hay 4430 pruebas por contraste sin corrección entre familias, no hay Friedman ni prueba a nivel de suite, y no hay ECDF. Todo se apoya en conteos W/T/L sumados.
3. **Novedad y atribución débiles.** Es una combinación de operadores conocidos. Faltan las correcciones de GWO más cercanas (Akbari 2021, Tsai y Shi 2024). La ablación no tiene el brazo GWO + calendario log. La propia ablación muestra que ILSM-noMem supera a la versión completa en los perfiles intermedios. A esto se suman defectos editoriales: no hay bibliografía, hay citas vacías, no hay URL ni declaración de IA.

---

## 2. Checklist: manuscrito B

| ID | Sección | Ítem | Veredicto | Evidencia o motivo | Acción requerida |
|---|---|---|---|---|---|
| B-01 | §4.7, §5.9 | Equidad: competidores recientes y relevantes | missing | "No incluye algoritmos del estado del arte ni variantes cercanas de GWO". Tampoco el GWO canónico como brazo | Igual que A-01 |
| B-02 | §2.2 (Tabla 1), §5.9 | Citas: cada cita dice lo que se le atribuye | downgrade | "Cada trabajo se cita solo por lo que se verificó en su resumen". Columna "No se atribuye (pendiente de leer el texto)". Tsai y Shi [8]: "Solo metadatos" | Leer los textos completos de [2]–[4], [6], [8]–[15] y [19] antes de enviar. Un revisor no acepta una revisión de literatura hecha solo con resúmenes |
| B-03 | §1.4, §2.2, §3.3 | Novedad: diferencia con la variante más cercana | downgrade | "No afirmamos novedad del movimiento con distancia \|L − x\|: el texto completo de Tsai y Shi [8] no se ha leído". La novedad de M1 queda sin determinar | Resolver [8]. Si ya saca C de la distancia, reformular M1 como "conservar C como factor positivo fuera" |
| B-04 | Todo el texto | Prosa: restos del pase de edición | missing | Notas editoriales sin resolver: "No se validó contra un código de referencia:: decisión de si se valida...", "El repositorio:: URL del repositorio", "(: claim para el grupo de óptimo no verificado)", "está de leer los textos", "se marca con y no se atribuye", "La 3 da el valor [...] y la 1 muestra las curvas", "ejecuta el verificador un verificador automático", lista de enlaces vacía, "(: esta frase solo puede quedar cuando sea cierta)" | Completar todos los marcadores. Tal como está, el manuscrito se nota sin terminar y sería un rechazo editorial de escritorio |
| B-05 | Bibliografía | Citas: registro y lista de referencias | missing | No hay lista de referencias. Hay claves sin resolver "[opfunu]" y "[enoppy]". "También quedan pendientes [22] y [26]" | Añadir la bibliografía y resolver las claves |
| B-06 | §4.5.3, §5.2.1 | Estadística: diseño con potencia nula a nivel de suite | downgrade | "con n = 11 [...] el menor p ajustado alcanzable es 0.0586 [...] ninguna celda puede ser significativa, por construcción del diseño". El análisis está bien explicado, pero revela un defecto de diseño | Aumentar el número de funciones desplazadas por D (n ≥ 16 con 60 celdas) o reducir la familia de Holm |
| B-07 | §4.5.1 | Estadística: prueba adecuada al diseño | downgrade | Rangos con signo emparejados por población inicial. "No corrimos una prueba no pareada como sensibilidad" | Igual que A-09 |
| B-08 | §5.3.2 | Estadística: vista *anytime* | downgrade | Hay ECDF y AUC con 51 objetivos (§5.3), pero en CEC2014 "esta figura no distingue a los algoritmos". El ERT se calculó pero "no se analiza" | Recalcular los objetivos de CEC2014 al rango alcanzado. Reportar ERT o retirarlo |
| B-09 | §4.4.1, §3.7 | Equidad: implementación del competidor validada | downgrade | GWO reimplementado, "No se validó contra código de referencia" (y el marcador "::" sin resolver) | Validar frente al GWO de referencia en una celda |
| B-10 | §6.1 (Tabla 32), §1.4 C4 | Afirmaciones y énfasis | downgrade | "Efecto de la planificación demostrado por D (casi sin pérdidas, crece con D)". "Crece con D" sale de sumas W/T/L sobre perfiles que no se prueban | "observado por D en los conteos", sin "demostrado" |
| B-11 | §5.5 | Figuras: lectura cuantificada | downgrade | Trazas de las figuras 7–8: "No reproducimos las cifras de estas trazas [...] valores citables [...]". La figura se muestra pero no se cuantifica | Reportar las trazas por suite × D, o retirar las figuras |
| B-12 | §5.7 | Figuras: figura huérfana y sin dispersión | downgrade | Figura 9: "La elección de las cuatro funciones no sigue un criterio declarado", "no se usa como evidencia", sin banda | Declarar el criterio, añadir IQR o retirar la figura |
| B-13 | Todo §5 | Prosa: cautelas apiladas y frases repetidas | downgrade | "resumen de conteo, no prueba" y "no es una prueba" aparecen más de 25 veces, y cada párrafo termina con una cautela de alcance. Pesa en la lectura | Fijar la convención una vez en §5 y en los pies de tabla, y quitarla de los párrafos |
| B-14 | §3.7, §4.4, §4.6 | Requisitos de revista: contenido impropio | downgrade | Discute *docstrings* del código ("is L-SHADE's"), rutas internas (`proposal/gwo_budget_sweep_2145c99.py`, `results/generated/...`) | Mover al material suplementario o al README del repositorio |
| B-15 | Disponibilidad | Reproducibilidad | downgrade | Commits con hash completo, versiones, semillas y `make_all.sh` con verificador están bien. Pero los enlaces están vacíos y "Los datos crudos [...] no están copiados en el repositorio" | Publicar los datos crudos (Zenodo) y las URL |
| B-16 | Declaración IA | Declaración de IA generativa | downgrade | Está presente y es detallada, pero contiene un marcador condicional | Retirar el marcador |
| B-17 | §5.1, §4.5.1 | Estadística: efecto junto a cada p | downgrade | A12 por prueba solo en S1. En el texto hay medianas de A12 por celda seleccionadas, y el post-hoc de Friedman no tiene efecto. A favor: etiquetas de efecto despreciable | Añadir la mediana de A12 por celda en las tablas W/T/L |
| B-18 | §5 | Estadística: medias con dispersión | downgrade | No hay media ± DE en el texto. El Apéndice A no se adjunta | Adjuntar el Apéndice A |
| B-19 | Título, Resumen, §1 | Énfasis en la zona A | downgrade | El título y el resumen presentan un "estudio de ablación" y lo que destaca es ILSM-noMem, no la propuesta. La zona A no pasa del nivel 3 (ver §3) | Definir si el artículo propone ILSMGWO o estudia su ablación, y alinear título, resumen y contribuciones |
| B-20 | §1.3, §1.4 | Novedad: contribución → mecanismo → experimento | holds | Tabla 5 (P-H1–P-H5 ↔ contrastes), Tabla 4 (componente ↔ W1/H2/H3) | — |
| B-21 | §1.1, §2.1, §3 | Novedad: terminología estándar y metáfora | holds | "describimos a GWO sin su metáfora"; "el nombre [...] no se le atribuye ningún papel explicativo" | — |
| B-22 | §1.4, §3.3 | Novedad: mecanismos como operadores conocidos | holds | "No reclamamos novedad algorítmica de ILSMGWO ni de ninguno de sus tres cambios" | — |
| B-23 | §4.3, §4.4 | Equidad: presupuesto, paro, límites y ajuste | holds | Condiciones comunes, "Ningún algoritmo se ajustó", Tabla 2 con el origen de cada parámetro | — |
| B-24 | §4.2.1, §5.6 | Equidad: comprobación de desplazamiento | holds | Suite desplazada y E2 con la misma función sin desplazar y desplazada (310/480 celdas mejoran, 6 empeoran) | — |
| B-25 | §4.2 | Equidad: todas las funciones | holds | Exclusiones *a priori* y *post hoc* separadas | — |
| B-26 | §5.2.2 | Estadística: post-hoc uno contra todos con Holm | holds | Friedman + Iman-Davenport + Holm con ILSMGWO como control (Tablas 18–23) | — |
| B-27 | §5.1–5.2, §5.8 | Afirmaciones: empates y derrotas | holds | Nivel de suite significativo solo en 2/50. ILSM-noMem queda primera en Friedman en 43/60. "Lo que la evidencia no sostiene" | — |
| B-28 | §5.4, §5.9 | Afirmaciones: mecanismos con ablación | holds | "El mecanismo es una lectura sugerida". Declara que falta el brazo GWO + M2 + M3 | — |
| B-29 | §6 | Afirmaciones: la conclusión no añade magnitudes | holds | §6 repite cifras de §5 | — |
| B-30 | §3.4, §3.5 | Método: pseudocódigo completo y tabla de diferencias | holds | Algoritmo 1 con subrutinas, salida y paro. Tabla 4 de diferencias (pivote) | — |
| B-31 | §3.2, §3.7 | Método: notación, complejidad, reimplementable | holds | Tabla 2, ecuaciones 1–9, O(P·D) + O(H) | — |
| B-32 | §5.1.1 | Figuras y tablas: números del texto frente a las tablas | holds | Comprobación por muestreo: las sumas por D de la Tabla 10 (91/14/5, 89/17/4) y la Tabla 29 coinciden con el texto | — |
| B-33 | — | Prosa: un cambio de prosa altera un compromiso | holds | Resumen, §1.4, §5.8 y §6 son coherentes | — |

**Tres objeciones de rechazo más probables (B)**

1. **No hay una contribución publicable.** El propio texto se presenta como la ablación *post hoc* de una variante "no publicada", sin novedad algorítmica y sin estado del arte. El resultado más visible es que la propuesta no es la mejor de su propia ablación (ILSM-noMem queda primera en 43/60) y que a nivel de suite apenas hay diferencias (2/50 en CEC2014, 0/60 en math y en desplazadas).
2. **Manuscrito sin terminar y literatura no leída.** Hay marcadores editoriales sin resolver, no hay bibliografía, los enlaces están vacíos y la revisión se hizo "solo por lo que se verificó en su resumen". El trabajo más cercano (Tsai y Shi 2024) no se leyó, así que la novedad de M1 no puede juzgarse.
3. **Defecto de diseño reconocido.** Con 11 funciones desplazadas, la prueba a nivel de suite no puede ser significativa (piso de 0.0586). La AUC de CEC2014 no discrimina por los objetivos elegidos, y las trazas y la convergencia se muestran sin cifras ni criterio. El revisor leerá que el diseño no puede responder sus propias preguntas.

---

## 3. Auditoría del arco narrativo

Escala de `narrative-arc.md`: 1 neutral, 2 contraste técnico, 3 resultado cuantificado, 4 interpretación, 5 tesis. Objetivo: A 4–5 descendiendo; B 1–2; pivote en el punto más bajo; diseño en 1; C en 3 con caídas; D en 4–5 con una caída por amenazas.

### Manuscrito A

| Orden | Sección | Zona | Nivel | Objetivo | Observación |
|---|---|---|---|---|---|
| 1 | Título | A | — | 5 | **Falta el título** |
| 2 | Resumen | A | 4 | 4–5 | Resultados cuantificados y "componentes complementarios" (nivel 4–5 sobre evidencia exploratoria). Termina con los límites |
| 3 | §1 contexto y GWO | A | 1–2 | 4→ | Neutral. Reconoce las decisiones de diseño de GWO ("no defectos") |
| 4 | §1 propuesta, RQ, Tabla 1 | A | 2–3 | 4 | Contraste técnico. Las RQ se plantean como preguntas, no como tesis |
| 5 | §1 contribuciones y lo que no se afirma | A | 3 | 4–5 | Sobrio. No anuncia nada que no esté en C |
| 6 | §2 trabajo relacionado | B | 1–2 | 1–2 | **Caída presente**. Tono neutral con las críticas a la metáfora |
| 7 | §3.1–3.3 método | B→C | 1–2 | 1–2 | Correcto |
| 8 | §3.4 invarianza | B→C | 2–4 | 2 | "Esta es la propiedad que el movimiento pretende dar: una búsqueda que no favorece los óptimos en el origen": argumenta dentro del método (nivel 4) |
| 9 | Pivote (tabla de diferencias) | Pivote | — | 1 | **No hay tabla pivote**: el punto más bajo falta |
| 10 | §4 diseño | B→C | 1 | 1 | **Caída correcta**. Las amenazas se colocan aquí (§4.7) |
| 11 | §5.1–5.2 desplazadas y CEC | C | 3 | 3 | Caídas en alta D con pocas épocas, y 5000 × 10 |
| 12 | §5.3 math por ubicación | C | 3–5 | 3 | **Exceso**: "El cambio del término de distancia explica, por tanto, parte del resultado" (nivel 5 permitido solo si se demostró; aquí es exploratorio y confundido) |
| 13 | §5.4 ingeniería | C | 3 | 3 | **Caída**: 1/4/10 en 5000 × 10 |
| 14 | §6 ablación | C | 3–4 | 3 | "hallazgo principal [...] complementariedad" (nivel 4), etiquetado como conteo. Caídas: memoria 0/26/40, schedule_only 0/0/66, invariant pierde |
| 15 | §7.1–7.3 discusión E1–E5 | D | 4 | 4–5 | Cada explicación se marca como candidata y trae evidencia a favor, en contra y la prueba que la resolvería. Correcto |
| 16 | §7.4 lo que no puede concluirse | D | 1–2 | caída | **Caída presente** |
| 17 | §7.5 metáforas | D | 4–5 | 4 | **Exceso leve**: "respalda la afirmación de que el componente que impulsa la ganancia..." (causal sin el brazo GWO + log) |
| 18 | §8 conclusiones | D | 4–5 | 4–5 | Hallazgos con condiciones. La orientación práctica "Use el algoritmo completo" es prescriptiva sobre datos exploratorios (nivel 5) |

Forma del arco en A: se parece al objetivo. Empieza moderado (3–4), baja en §2 y §4, oscila en C y sube en D con la caída de §7.4. **Caídas que faltan**: el pivote. **Énfasis por encima de la evidencia**: §5.3 ("explica"), §7.5 ("impulsa"), §8 ("Use") y, en menor grado, §3.4 (argumenta en el método). La zona A queda algo por debajo de su objetivo (3–4 en vez de 4–5), lo cual es aceptable para un estudio exploratorio.

### Manuscrito B

| Orden | Sección | Zona | Nivel | Objetivo | Observación |
|---|---|---|---|---|---|
| 1 | Título | A | 2 | 5 | "ablación exploratoria": no anuncia una propuesta |
| 2 | Resumen | A | 2–3 | 4–5 | Empieza con descargos ("no se reclama novedad", "no hay estado del arte"). El protagonista es ILSM-noMem. Hay un dato de nivel suite negativo |
| 3 | §1.1 contexto y problema | A | 2–3 | 4 | Adelanta "solo es significativa en 2 de 50 celdas" (nivel 3 negativo en la zona A) |
| 4 | §1.2–1.3 propuesta, W1/H2/H3 | A | 1–2 | 4 | Plantea las debilidades como "hipótesis de diseño" |
| 5 | §1.4 contribuciones / lo que no afirmamos | A | 3 / 1 | 4–5 | El techo de la zona A es 3 |
| 6 | §2 antecedentes (Tabla 1) | B | 1 | 1–2 | **Caída presente**, pero minada por "pendiente de leer el texto" |
| 7 | §2.3–2.4 debilidades y hueco | B | 1–2 | 1–2 | Correcto |
| 8 | §3.1–3.3 método | B→C | 1–2 | 1–2 | Correcto. Describe sin vender |
| 9 | §3.5 Tabla 4 (pivote) | Pivote | 1 | 1 | **Pivote presente y en el punto más bajo** |
| 10 | §3.6–3.7 límites, sesgo e implementación | B→C | 1 | 1–2 | Incluye comentarios sobre *docstrings* (fuera de lugar) |
| 11 | §4 diseño | B→C | 1 | 1 | **Caída correcta** |
| 12 | §5.1 por prueba | C | 3 | 3 | Caídas en alta D, math en el origen e ingeniería |
| 13 | §5.2 nivel suite y Friedman | C | 3 | 3 | **Caída fuerte**: 2/50, 0/60, 0/60. ILSM-noMem primera |
| 14 | §5.3 ECDF/AUC | C | 3 | 3 | Caída: CEC2014 empata por los objetivos |
| 15 | §5.4 ablación | C | 3 | 3 | Caídas: memoria en horizontes cortos, schedule_only en largos, invariant en D alto |
| 16 | §5.5–5.7 dinámica, E2, convergencia | C | 2–3 | 3 | E2 en nivel 3–4 ("sugiere"). Las trazas no se cuantifican |
| 17 | §5.8 discusión | D | 3–4 | 4–5 | Cada lectura se rebaja a "consistente con". "Lo que la evidencia no sostiene" |
| 18 | §5.9 amenazas | D | 1 | caída | **Caída presente** (larga) |
| 19 | §6 conclusiones (Tabla 32) | D | 3–4 | 4–5 | **Exceso puntual**: "Efecto [...] demostrado por D" con conteos sumados sobre perfiles. Por lo demás, por debajo del objetivo |

Forma del arco en B: casi plana entre 1 y 3. Las caídas de B, del pivote, del diseño, de C y de D están todas, y el pivote es mejor que el de A. **Le falta la subida**: las zonas A y D no pasan de 3–4, así que el lector no sabe qué se propone ni qué se demostró. **Énfasis por encima de la evidencia**: solo en la Tabla 32 ("demostrado") y en la contribución 4 ("su efecto crece con D"). El defecto principal es el contrario: la zona A rebaja tanto la propuesta que deja de tener tesis.

---

## 4. Puntuaciones (1–10)

| Eje | A | B |
|---|---|---|
| Novedad declarada con honestidad | 7 | 9 |
| Rigor estadístico | 6 | 8 |
| Trazabilidad de afirmaciones | 7 | 6 |
| Presentación de empates y derrotas | 9 | 9 |
| Reproducibilidad | 6 | 7 |
| Claridad de la prosa | 8 | 4 |
| Probabilidad de aceptación tras revisión mayor | 4 | 3 |

Justificación breve:
- **Novedad.** B declara incluso que el trabajo más cercano no se leyó. A es honesto, pero omite las correcciones de GWO más próximas.
- **Rigor.** B añade Friedman con post-hoc, nivel de suite con análisis del piso de significancia, ECDF/AUC, E2 y etiquetas de efecto despreciable. A solo tiene Wilcoxon por celda.
- **Trazabilidad.** A tiene un número mal emparejado (E3). B tiene muchos valores marcados como pendientes ("valores citables") y trazas sin cifras.
- **Empates y derrotas.** Los dos destacan. A separa los empates de techo. B informa la propuesta perdiendo frente a su propia ablación y los nulos a nivel de suite.
- **Reproducibilidad.** B da hashes completos y `make_all.sh`. A no tiene URL ni comando. Ninguno publica los datos.
- **Prosa.** A se lee de corrido, salvo por los restos " .". B repite cautelas y deja marcadores editoriales a la vista.
- **Aceptación.** Ambos son rechazo probable sin estado del arte. A tiene una tesis defendible. B no la plantea.

---

## 5. Comparación directa

Enviaría **A**. Es un artículo de propuesta legible, con arco correcto y tesis acotada, y con un análisis mecanístico propio: la prueba de invarianza con condiciones, la deriva de Lehmer y del truncamiento, y E1–E5 con la prueba que resolvería cada una.
B es más riguroso en estadística (Friedman, nivel suite, ECDF/AUC, E2, tabla pivote, declaración de IA), pero se nota sin terminar. Revisó la literatura solo con resúmenes y rebaja tanto la propuesta que no le queda contribución.
Ninguno se puede enviar todavía: a los dos les faltan el estado del arte, la bibliografía y las URL.
La mejor versión es A importando de B: ECDF/AUC, Friedman con post-hoc, nivel suite con el piso de n, E2, la Tabla 4 pivote, la tabla de parámetros, Akbari y Tsai y Shi, y la declaración de IA.
