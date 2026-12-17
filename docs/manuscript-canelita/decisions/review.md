# Gate 6: revisión adversarial (canelita)

- **Fecha:** 2026-12-15.
- **Rol:** revisor exigente de IEEE TEVC.
- **Entradas leídas:**
  - Las secciones 00 a 07 completas y el Apéndice A por muestreo: tablas A1 y A2, Apéndice B (cabecera y B1, B2, B125 y B126) y el índice.
  - `claims-register.csv`, los dos ledgers (consultados con python), `citations/citation-log.csv`, `README.md`, `results/generated/` (tablas y CSV), `figures/fig_memory.png` y `figures/fig_ecdf_shifted.png`, `proposal/gwo_budget_sweep_2145c99.py` y `decisions/usuarios.md`.
- **No leídos:** el resto de `decisions/`, `docs/manuscript/sections/`, BRIEF, es_artifact, snapshots, Word y PDF.
- **Notas de los redactores:** los bloques `<!-- CLAIMS USADOS / PENDIENTES ... -->` al final de cada sección **no** se usaron como evidencia. Todo hallazgo se reproduce desde el cuerpo, el registro, el ledger o el log de citas.

**Veredicto global:** rechazo en la forma actual para TEVC.

- **Lo que está bien:** la fidelidad numérica es excelente. Los 673 números con id del texto coinciden con el ledger, las tablas de §5 son copias literales de `results/generated/tablas/`, y v5 reproduce a v4 en 4430 de 4430 pruebas (`check:full-vs-main`). El reencuadre exploratorio es honesto.
- **Lo que lleva al rechazo:**
  - Faltan comparadores. Es decisión de los usuarios, pero un riesgo de rechazo.
  - La novedad es débil.
  - No hay casi nada confirmatorio.
  - Varias frases de las zonas A y D dicen más que §5, o lo contradicen.

## 1. Tabla del checklist (ordenada por gravedad)

Gravedad: **C** = crítica (probable rechazo), **A** = alta (un revisor la exigiría), **M** = media y **B** = baja. Los ítems que se sostienen están al final.

| ID | Sección | Ítem | Veredicto | Evidencia o razón | Acción requerida |
| --- | --- | --- | --- | --- | --- |
| R-01 (C) | §4.4, §4.7, §5.9 | Equidad: competidores recientes y relevantes | missing | Solo GWO y la ablación. No hay L-SHADE ni otro algoritmo de la familia SHADE, CMA-ES, ni variantes cercanas de GWO (mGWO, la variante de Tsai y Shi 2024, la SDB de Luo et al. 2026). El propio texto (§4.7) dice que "no permite conclusiones frente a ellos". | Lo cerraría añadir al menos L-SHADE o CMA-ES y dos variantes cercanas de GWO con el mismo presupuesto. **Contradice `usuarios.md`** (reencuadre sin estado del arte): queda como riesgo de rechazo declarado, no como acción obligatoria. Alternativa: otra revista que acepte estudios exploratorios de ablación. |
| R-02 (C) | §1.2, §2.2, §2.4, §3.3 | Novedad (Gate 0) | downgrade | Ver §2 de este informe. **M1:** la paráfrasis del log de Tsai y Shi 2024 dice "quitar el vector C, quitar el signo absoluto". **M2** pertenece a la familia $2(1-(t/T)^k)$, de la que mGWO sería el caso k = 2 (forma pendiente de leer). **M3** es la memoria de SHADE trasladada, y Luo 2026 ya adapta en GWO un multiplicador con retroalimentación de éxitos. El hueco de §2.4 se basa solo en resúmenes ("No hicimos una búsqueda sistemática"). La ablación de un factor por paso no tiene el brazo distancia de GWO + M2 + M3, que es el único que diría si M1 aporta dentro del algoritmo completo (§6.4 lo admite). | **Redacción que la evidencia sostiene:** "estudio exploratorio de los componentes de una variante no publicada; no se reclama novedad algorítmica". **Lo cerraría:** leer Tsai y Shi (pendiente por `usuarios.md`), hacer una búsqueda sistemática del hueco y añadir el brazo GWO-dist + M2 + M3 (y GWO + M2, GWO + M3). |
| R-03 (C) | §4.5, §5.2, §5.9 | Estadística: confirmatorio frente a exploratorio y diseño de la prueba | downgrade | **Todo es *post hoc*.** A nivel suite: 2 de 50 celdas en CEC2014, 0 de 60 en math y 0 de 60 en desplazadas (con el suelo 0.0586 por construcción, C-29). Los W/T/L se suman sobre perfiles sin corrección entre celdas ni entre contrastes. **Pareo:** solo comparte la población inicial (§4.3), así que el Wilcoxon de rangos con signo pareado no tiene justificación de diseño; el checklist pide rank-sum para corridas independientes. | Declarar en el resumen que ninguna afirmación es inferencial a nivel suite fuera de CEC2014. **Lo cerraría:** un análisis de sensibilidad con rank-sum (Mann-Whitney) por prueba en el plan congelado (no vale `unpaired_wtl_all.csv`: el README lo excluye como evidencia); más funciones desplazadas por D (n ≥ 12 con 60 celdas); y la réplica prerregistrada que §6.4 ya propone. |
| R-04 (A) | §5.8 H2, §6.1 (tabla y H2), §1.4 n.º 4, C-16 | Afirmaciones: el mecanismo de H2 frente a los datos por horizonte | downgrade | **Lo que dice el texto:** §5.8 afirma que "los contrastes de planificación están medidos por D y no por grupo de horizonte, así que la parte de H2 que habla del horizonte queda sin contrastar". Es falso: {TAB:ablacion_shifted} (y `T_ablacion_cec` y `T_ablacion_math`) dan `full − lin` y `noMem − lin-noMem` por grupo.<br>**Lo que dicen los datos:** el efecto de la planificación **decrece** con el horizonte, justo donde la forma difiere más de la lineal (67 % → 92 % de épocas con a > 1). `full − lin`, por grupo corto / intermedio / largo:<br>- desplazadas con D = 120: 29/2/2, 30/14/0 y 11/22/0;<br>- CEC2014 con D = 100: 56/32/2, 54/64/2 y 31/58/1;<br>- math con D = 120: 62/30/4, 64/59/5 y 16/80/0.<br>`noMem − lin-noMem` en desplazadas con D = 120: 30/3/0, 41/1/2 y 24/9/0.<br>La tabla de §6.1 dice "dependencia del horizonte, sugerida". | Reportar la lectura por grupo de horizonte en §5.4.4. **Redacción que la evidencia sostiene:** "el efecto de la planificación es mayor con horizontes cortos e intermedios y menor con largos, lo que no apoya que provenga de prolongar la fase a > 1". Rebajar C-16 a "no sostenido por la gradación por horizonte" o retirarlo, y corregir la fila H2 de {TAB:estado}. Crear un claim para la lectura por grupo (`wtl-grp:schedule_*`). |
| R-05 (A) | §6 (párrafo inicial), §6.2 n.º 3, §5.8 punto 2 | Afirmaciones: la conclusión generaliza el alcance de la memoria | downgrade | **Lo que dice el texto:** "la memoria [...] solo se justifica con horizontes largos" y "con horizontes cortos la variante sin memoria es la que gana". C-18 solo cubre desplazadas con D ≥ 20.<br>**Lo que dicen los datos:**<br>- En math con horizontes cortos, `full − noMem` da 31/47/21 con D = 80 y 45/35/16 con D = 120 (`T_ablacion_math`): la memoria gana.<br>- En Friedman de math con 10×5000 y D = 120, ILSM-noMem tiene rango 4.30, peor que ILSMGWO (2.30), y el post hoc de ILSMGWO frente a ILSM-noMem da 7.6e-05 "+".<br>- Con desplazadas y D = 10, los cortos empatan (0/27/6). | Rebajar a "en desplazadas con D ≥ 20, con horizontes cortos la variante sin memoria gana a la completa (C-18); en math con D ≥ 80 ocurre lo contrario". Quitar "solo se justifica". |
| R-06 (A) | §5.4, §5.4.2 | Figuras y tablas: el Apéndice C no existe | missing | §5.4 y §5.4.2 remiten al "Apéndice C" para CEC2014, math e ingeniería. `A_apendices.md` solo tiene los Apéndices A y B. | Generar el Apéndice C desde `T_ablacion_{cec,math,eng}.md` (ya existen) e incluirlo. |
| R-07 (A) | Resumen (frase 1), §1.3 W1, §2.3, §3.3, §3.5, §6.1 W1, §5.8 punto 2 | Afirmaciones: claims pending enunciados como hechos | downgrade | **Equivarianza (C-02 y C-07, pending, max_emphasis 0):** el texto dice "el movimiento de GWO depende del origen y el de ILSMGWO no" (§6.1, nivel 5). La tabla de diferencias dice "Equivariante a traslaciones (algebraico)".<br>**Equivalencia en distribución (C-46, pending):** §3.3 la enuncia.<br>**Memoria (C-38 y C-39, pending):** §3.3 atribuye a SHADE la estructura de la memoria (ranura aleatoria, Cauchy, Lehmer) y a Luo 2026 las "6 ranuras" y un "multiplicador del desplazamiento".<br>**C-31 (pending):** sostiene el punto 2 de §5.8. | El registro y el texto discrepan; no elijo yo. **Opción a:** pasar C-02 y C-07 a demonstrated, con la derivación de §3.3 como evidencia (la álgebra es correcta). **Opción b:** rebajar a "argumento algebraico, sin comprobación empírica". Para C-38, C-39 y C-46, quitar la atribución o etiquetarla como PENDIENTE. Para C-31, borrar la frase o crear el claim con ids. |
| R-08 (A) | §1.4 n.º 4, §6.1 H2 | Afirmaciones: superlativo entre contrastes | downgrade | **El superlativo:** "la planificación [...] es el componente con el efecto más consistente de la ablación". Ordena contrastes entre sí, algo que §5.4 prohíbe ("no comparamos significancia entre ellos"), y ningún claim lo sostiene.<br>**Otro contraste con el mismo perfil:** `adaptation` (C-20), con 89/13/8 y 157/129/14. | Quitar el superlativo. Redacción: "la planificación casi no produce pérdidas y su efecto crece con D (C-11, C-12)". |
| R-09 (A) | §3.2, §3.3, §4.4.4, §2.2 | Citas: la fuente no dice lo que se le atribuye | downgrade | Ver §4 de este informe.<br>- `zhang2009jade` se cita para la Cauchy; el log dice "no citarla para esa afirmación".<br>- `tanabe2013shade` se cita para el número de ranuras, la ranura aleatoria y la media de Lehmer; el log dice que respalda solo "historial de éxitos".<br>- `luo2026searchstate` se cita para "6 ranuras" (§3.3); el log dice que el resumen no lo menciona, y la tabla de §2.2 dice "no se atribuye".<br>- `tanabe2014lshade` se cita para la reducción de población, el archivo y current-to-pbest; el pasaje no lo menciona.<br>- El origen de H se contradice: "Heredado de SHADE" (§3.2), "Elección de diseño fija" (§4.4.4) y "no verificado" (§5.9). | Reescribir las cuatro frases dentro de lo que dice el pasaje y unificar el origen de H como "elección de diseño fija; PENDIENTE de atribución". O leer los textos completos y registrar el pasaje. |
| R-10 (A) | §3.4 | Pseudocódigo: actualización de la memoria | downgrade | **El orden de las líneas falla:** la línea 15 reemplaza `X[i] <- hijo_i` antes de llamar a `ActualizaMemoria`, cuya línea 2 calcula `Δ_i = |f(X[i]) − f(hijo_i)|`. Leído literalmente, Δ = 0 y el peso cae siempre en 1/\|S\|.<br>**Falta un paso:** `F` no se actualiza con la aptitud del hijo.<br>El código (`gain` devuelto por `greedy`) no tiene este problema. | Guardar las mejoras antes del reemplazo y actualizar F[i]. |
| R-11 (A) | §5.8 ({TAB:recomendacion}) | Afirmaciones y tablas: la tabla de recomendación | downgrade | **Fila `main`:** "CEC2014 en los cinco D salvo con D = 100 y E = 10". Omite tres celdas que §5.1.2 reporta: 5/14/11 (D = 100, 25×2000), 7/14/9 (D = 50, 10×5000) y 8/14/8 (D = 10, 5000×10).<br>**Fila "ILSM-noMem frente a ILSMGWO (post hoc de Friedman)":** se apoya en C-18, que es Wilcoxon, no Friedman.<br>**Nivel de la tabla:** "Se recomienda" es prescriptivo (nivel 5) y sale de análisis *post hoc* sin comparador. | Renombrar la tabla a "Dónde la evidencia favorece o no a cada componente", corregir la fila `main` y rotular bien la fuente de la última fila. |
| R-12 (A) | §5.4.2, §5.1.2, §5.8 H3, §6.2 n.º 1 | Afirmaciones: verbos más fuertes que los datos | downgrade | - **§5.4.2** dice "gana la gran mayoría [...] en cada D de las tres suites", pero CEC2014 con D = 10 da 16/14/0 (53 %).<br>- **§5.1.2** dice "la ventaja desaparece [...] 14/7/9 con D = 20", y 14 > 9.<br>- **§5.8** dice "H3 se cumple" y "es válida": nivel 5 en un estudio *post hoc* que además usa C-21, que es suggested.<br>- **§6.2 n.º 1** dice "muestra qué componente explica su diferencia con GWO": es atribución causal sin el factorial completo (R-02).<br>- **§5.2.2** dice que, en math con D = 120 y 10×5000, "ILSM-noMem queda último (4.30)", pero ILSM-lin-noMem tiene 5.17: ILSM-noMem es quinto. | Cambios de redacción:<br>- "gana la mayoría (de 16/14/0 a 29/6/0)";<br>- "la ventaja se reduce";<br>- "los datos son consistentes con H3 con horizontes largos";<br>- "muestra cómo cambia la diferencia al quitar cada componente";<br>- "queda quinto de seis". |
| R-13 (A) | §5.3.1, §5.4.1 | Zona C: caídas ocultas | downgrade | **AUC con 200×250 en desplazadas:** ILSM-noMem supera a ILSMGWO por más de 0.02 con D = 20, 30 y 50 (0.241 frente a 0.215, 0.184 frente a 0.155 y 0.110 frente a 0.086), y el texto se niega a interpretarlo (PENDIENTE).<br>**§5.4.1, `schedule_only` (noMem frente a GWO):** solo se reporta en desplazadas. En math, con D ≥ 50, pierde la mayoría en los tres grupos de horizonte; por ejemplo, con D = 120 da 14/21/61, 29/24/75 y 20/9/67. En CEC2014, con horizontes largos y D = 100, da 14/28/48. | Crear el claim de AUC noMem frente a ILSMGWO y reportarlo. Añadir a §5.4.1 una frase con las pérdidas en math y CEC2014. El resumen ya acota a desplazadas, y eso se sostiene. |
| R-14 (A) | §4.5.3 P1, §5.3 | Estadística: vista en el tiempo incompleta | missing | §4.5.3 promete "ECDF, AUC y ERT [...] y una vista de presupuesto fijo"; §5.3 solo da ECDF y AUC. En CEC2014 la ECDF no distingue a los algoritmos por la elección de objetivos (C-35). | Reportar el ERT y la vista de presupuesto fijo, o declarar su omisión. Recalcular la ECDF de CEC2014 con objetivos adaptados al rango de error, como desviación *post hoc* declarada. |
| R-15 (A) | Apéndice A, §5.1, §5.2.2 | Estadística: tamaño de efecto junto a cada p | missing | Las tablas del Apéndice A dan p_Holm y W/T/L sin A12 por problema. §5.1 cita la mediana de A12 solo en unas pocas celdas. Los post hoc van "sin tamaño de efecto". | Añadir una columna A12 al Apéndice A y la mediana de A12 por celda a las tablas W/T/L. Añadir una medida de efecto al post hoc, por ejemplo la diferencia de rangos medios. |
| R-16 (A) | §3.7, §4.4.1, §4.7 | Equidad: algoritmo base sin modificar | missing | El GWO comparado no es el canónico: tiene selección codiciosa y T = E − 1 (C-42), y "no se validó contra código de referencia". Un revisor no sabrá si "GWO" es GWO. | Añadir el GWO canónico (no codicioso) como brazo o como validación en una celda, o validarlo contra el código de Mirjalili. |
| R-17 (A) | §5.7 | Figuras: curvas de convergencia | missing | Sin banda de dispersión ("solo la mediana") y con funciones elegidas "sin un criterio que podamos declarar". | Añadir la banda intercuartílica y un criterio de selección declarado (por ejemplo, la mediana de A12 de la celda), o retirar la figura. |
| R-18 (M) | §5.5 | Figuras: agregación de las trazas | downgrade | `fig_memory` y `fig_success_phase` promedian sobre suites y todos los D, contra la regla del propio artículo, y sostienen C-21. No hay lectura cuantificada (PENDIENTE). | Trazas por suite × D (al menos desplazadas con D = 10 y 120) con ids citables, o rebajar C-21 a observación visual. |
| R-19 (M) | §4.2.1, §5.9 | Equidad: verificación con óptimo desplazado | downgrade | La comprobación con desplazamiento está hecha, pero con **una sola** semilla de desplazamiento (2027) y la caja sin desplazar. No se muestrea la variabilidad entre instancias. | Declarar en §5.9 que el resultado de las desplazadas depende de un único vector o. Lo cerrarían más semillas de desplazamiento (§6.4 ya lo propone). |
| R-20 (M) | §3.3 | Método: equivalencia en distribución | downgrade | "Un punto aleatorio sobre la recta que pasa por el guía y el individuo, con interpolación o extrapolación independiente por coordenada": si los factores son independientes por coordenada, el punto no está sobre la recta, sino en la caja que alinean el guía y el individuo. | Escribir "un punto en la caja alineada con los ejes que definen el guía y el individuo, con un factor independiente por coordenada". |
| R-21 (M) | §3.6 | Método: alcance de la propiedad | downgrade | "Equivariante a traslaciones y, **por tanto**, a escalamientos por coordenada": no se sigue de la traslación. Vale para escalas positivas por la homogeneidad de \|·\|, y GWO también es equivariante a escalamientos alrededor del origen. | Separar las dos propiedades y decir que el escalamiento alrededor del origen no distingue a ILSMGWO de GWO. |
| R-22 (M) | §3.2 y §4.4.4 | Método: notación y tablas duplicadas | downgrade | **Tabla duplicada:** la etiqueta {TAB:parametros} aparece dos veces, con orígenes de H y de la Cauchy contradictorios (R-09).<br>**Población:** §3 usa N y §4 usa P. | Una sola tabla de parámetros y un único símbolo de población. |
| R-23 (M) | Resumen, §4 | Método: número de algoritmos | downgrade | "ILSMGWO, GWO y 5 variantes de ablación" se leen como 7 algoritmos, pero ILSM-full = ILSMGWO y Friedman compara 6. | "ILSMGWO, GWO y 4 variantes de ablación (ILSM-full reproduce a ILSMGWO)". |
| R-24 (M) | §4.2.2 | Equidad: protocolo de CEC2014 | downgrade | La desviación ya está declarada (30 corridas y 50,000 evaluaciones). Falta que **D = 20 no es dimensión oficial**: el log da D = 10, 30, 50 y 100. El PENDIENTE de §4.2.2 se puede cerrar con el log. | Cerrar el PENDIENTE y declarar D = 20 como dimensión fuera del protocolo. |
| R-25 (M) | `proposal/gwo_budget_sweep_2145c99.py` | Reproducibilidad: el código contradice al artículo | downgrade | La docstring de `ILSMGWO` dice "Invariant", "the search is invariant to translating the problem" y "The adaptive memory is L-SHADE's", y el comentario de `memory_size` dice "L-SHADE uses 6". El artículo dice lo contrario (§3.3, §3.6, C-44 retractado). Un revisor que abra el código lo verá. | Corregir la docstring en el código publicado, o declarar la discrepancia en §3.7 (ya se hace a medias con la docstring de traslación). |
| R-26 (M) | §7 | Reproducibilidad: código, datos y semillas | missing | Faltan la URL del repositorio, el DOI de los datos crudos y la licencia (PENDIENTE). Los datos crudos están en rutas locales (README). Hay semillas, versiones, commits y `make_all.sh`. | Publicar el repositorio y los datos con DOI antes del envío. |
| R-27 (M) | §7 | Coherencia interna sobre el GWO base | downgrade | §7 llama a `base/gwo_cmenlab_2145c99.py` "la referencia del GWO canónico". §3.7 y §4.4.1 dicen que ese GWO ya es codicioso, así que no es el canónico. La línea de hardware está en inglés ("16 logical CPUs, [...] parallel workers"). | Escribir "GWO de la colección cmenlab (codicioso)" y traducir la línea. |
| R-28 (M) | §7 | Declaraciones: IA generativa | downgrade | **Ubicación:** la declaración está como sección propia, y la política de IEEE (venues-and-policies.md) la pide en los agradecimientos.<br>**Contenido:** "Los autores deben verificar..." es una instrucción, no una declaración.<br>**Pendiente:** la verificación de los autores (PENDIENTE). | Moverla a los agradecimientos con la fórmula "All content, data, and references were verified by the authors", una vez que sea cierto. |
| R-29 (M) | Todo | Venue: longitud, idioma y estructura | missing | **Tamaño:** unas 17,600 palabras de cuerpo, unas 40 tablas, 9 figuras y un apéndice de unas 7,000 líneas.<br>**Idioma:** el texto está en español; TEVC publica en inglés.<br>**Pendientes:** 30 marcadores PENDIENTE en el cuerpo, fuera de los comentarios.<br>La longitud máxima de TEVC no está verificada en venues-and-policies.md. | Comprobar la guía de autores vigente. Mover las tablas de P2, P3 y AUC y la ablación por D a material suplementario. Cerrar o retirar cada PENDIENTE. Traducir. |
| R-30 (M) | Registro de claims | Coherencia entre el registro y el texto | downgrade | - C-03 dice "Liu et al. (2019)"; el texto y el log dicen Niu et al. C-03 sigue pending aunque `niu2019defect` está verified.<br>- El alcance de C-18 llega hasta "200x250", y el texto define los cortos como E = 10 a 50.<br>- Las "2 celdas" de {TAB:estado} y {TAB:recomendacion} no tienen id. | Actualizar C-03 (nombre y estado), alinear el alcance de C-18 y etiquetar las dos cifras. |
| R-31 (M) | §5.1.1 | Arco: nivel por encima del claim | downgrade | "Esto apunta a un patrón por función y no a ruido de las corridas" es interpretación (nivel 4) sobre C-49, que tiene max_emphasis 3. | Quitar la frase o crear un claim suggested. |
| R-32 (B) | §3.3 (párrafo de M1) | Arco: resultados en la sección del método | downgrade | "Por separado, este cambio no basta: [...] pierde frente a GWO" adelanta un resultado (C-10) en la zona del pivote. | Mover la frase a §5.4.5 y dejar en §3 solo la remisión. |
| R-33 (B) | §5, prosa | Prosa: avisos repetidos | downgrade | "Resumen de conteo, no prueba" y fórmulas parecidas aparecen 12 veces en §5. Los pies de tabla repiten prueba, corrección y α en cada tabla. Los comentarios HTML con notas de redacción siguen en los archivos del manuscrito. Con las entradas permitidas no puedo verificar si se pasó la pasada de prosa (sus registros están en `decisions/`). | Declarar la convención una vez en §5 (o en §4.5.2) y quitarla de los párrafos. Quitar los comentarios de notas en el build. |
| R-34 (B) | Citas | Citas con reservas | downgrade | - `mirjalili2014gwo`: el pasaje viene de un fragmento de buscador.<br>- `camacho2023exposing`: GWO solo por el título.<br>- `aranha2022metaphor`: falta decidir el año (2021 frente a 2022).<br>- `deb2000constraint`, `friedman1937` y `tsai2024corrections`: pending, marcadas en el texto. | Abrir la página del editor de Mirjalili y fijar el año de Aranha. Las demás, según `usuarios.md` (Tsai y Shi) o leyéndolas. |
| R-35 (B) | §5.4 | Arco: autodefinición del énfasis | downgrade | "Esta subsección es la contribución central" se dice a sí misma el énfasis dentro de la zona C. | Quitar la frase. |
| H-01 | §4.3 | Equidad: presupuesto, paro y límites iguales | holds | 50,000 NFE con la inicialización incluida, paro solo por presupuesto, recorte y selección codiciosa en todos los brazos. | — |
| H-02 | §4.4.4 | Equidad: el mismo ajuste para todos | holds | Ningún algoritmo se ajustó, ni la propuesta ni la base. Se declara como limitación. | — |
| H-03 | §4.4.3, §7 | Equidad: implementaciones versionadas | holds | Commits 2145c99 y d69111f. `check:full-vs-main` = 4430 de 4430. | — |
| H-04 | §5.1, Apéndice A | Equidad: todas las funciones reportadas | holds | El Apéndice A tiene una tabla por suite × D × perfil (muestra A1 y A2), con mejor, mediana, media y DE, y el p_Holm. | Ver R-15 (A12). |
| H-05 | §4.5 | Estadística: unidad e instancias | holds | La unidad es la instancia, con 30 corridas fijadas por el protocolo y semillas 1000-1029. | — |
| H-06 | §4.5.3 P2, §5.2.2 | Estadística: Friedman + Iman-Davenport + Holm frente a un control | holds | Uno contra todos con ILSMGWO como control. | Ver R-15. |
| H-07 | Apéndice A | Estadística: media con dispersión | holds | Columnas de media y DE por algoritmo. | — |
| H-08 | §5.1 a §5.4 | Afirmaciones: empates y derrotas reportados | holds para `main` | Contraejemplos en §5.1.1 a §5.1.4. El post hoc y el nivel suite se reportan juntos. | Ver R-13 para la ablación. |
| H-09 | §3.4 | Método: completitud del pseudocódigo | holds (estructura) | Tiene inicialización, bucle, paro, recorte, salida y las cuatro subrutinas. Corresponde al código (`ILSMGWO.evolve`). | Ver R-10. |
| H-10 | §3.5 | Método: tabla de diferencias | holds | Completa, componente por componente, con la debilidad o hipótesis de cada fila. | Ver R-07 (fila "Traslaciones"). |
| H-11 | §3.7 | Método: complejidad comparada con la base | holds | O(N·D) + O(H) por época, el mismo orden que GWO. No se afirma nada sobre el costo en tiempo. | — |
| H-12 | §3 | Método: reimplementable | holds | Con las ecuaciones (5) a (9) y la Tabla de parámetros basta, tras corregir R-10. | — |
| H-13 | §5 | Tablas: los números coinciden con los datos | holds | 673 de 673 números con id `L:` coinciden con su id del ledger (los 8 falsos negativos del script eran "67 %", "6$" y la cadena de hardware, y coinciden). Las 18 tablas de §5 son copias literales de `results/generated/tablas/`. | — |
| H-14 | §2.1, §3 | Novedad: tratamiento de la metáfora | holds | Se describe en terminología estándar y se reconoce la crítica de Camacho-Villalón et al. y Aranha et al. | — |
| H-15 | §5.9, §6.3 | Arco: caída por las amenazas a la validez | holds | Amenazas y limitaciones completas, con una caída antes de §6. | — |
| H-16 | §4.2.1 | Equidad: verificación con el óptimo desplazado | holds (con R-19) | La suite desplazada va primero y E2 compara la misma función sin desplazar y desplazada. | — |

## 2. Novedad: el argumento más fuerte en contra

"ILSMGWO es GWO con tres operadores conocidos":

- **M1, la distancia.** Según la paráfrasis del log, Tsai y Shi (2024) quitan C del término de distancia y el valor absoluto. En distribución, el movimiento resultante es una perturbación por coordenada alrededor de la guía, como en el PSO bare-bones o en QPSO.
- **M2, la planificación.** $2(1-(t/T)^{\ln(t+1)})$ pertenece a la familia de potencias de $t/T$ que ya usan las variantes no lineales de GWO. mGWO de Mittal et al. sería el caso k = 2 (forma pendiente de leer). Lo único propio es que el exponente varía con t.
- **M3, la memoria.** Es la adaptación de F de SHADE (memoria de H ranuras, Cauchy y media de Lehmer) aplicada a un multiplicador. Luo et al. (2026) ya usan en GWO la retroalimentación de búsquedas exitosas sobre las contribuciones del desplazamiento.
- **La combinación.** No está publicada, pero el propio artículo muestra que ILSMGWO no es la mejor configuración de su ablación (ILSM-noMem es primera en 43 de 60 celdas de desplazadas).

**¿Lo refuta el artículo?** Solo en parte, y lo hace con honestidad: no afirma novedad de M1, declara la familia de M2 y no se presenta como L-SHADE. Queda en pie lo siguiente:

1. El valor de una ablación sobre un algoritmo no publicado y sin comparador depende de que sus lecciones generalicen. El texto se niega con razón a generalizar, así que la contribución queda en "lo que hacen tres componentes de un algoritmo nuestro, en este diseño".
2. El hueco de §2.4 se apoya en resúmenes, sin búsqueda sistemática.
3. Falta el brazo que aislaría M1 dentro del algoritmo completo.

Cada contribución de §1.4 se corresponde con un mecanismo, un contraste y una tabla, salvo la n.º 4 ("la más consistente", que no tiene tabla ni claim) y la n.º 6 en su parte de causa, que el texto no reclama.

## 3. Auditoría del arco narrativo

**Topes de nivel:** A = 4 a 5; B = 1 a 2; pivote = 1; diseño = 1; C = 3 con caídas; D = 4 a 5 con una caída. Los claims pending no se enuncian; los suggested permiten como mucho nivel 4.

### 3.1 Párrafos de §1, §5.8 y §6, más una muestra de §2 a §5

| Párrafo | Zona | Nivel | Claims usados (estado) | Tope | Marca |
| --- | --- | --- | --- | --- | --- |
| Resumen | A | 3–4 | C-17, C-27, C-30 y C-51 (demonstrated); la frase 1 usa C-02 (pending) | 4 | **R-07** (la frase 1 enuncia un claim pending) |
| §1.1 a (contexto, GWO sin metáfora) | A | 1 | C-01 (demonstrated) | 5 | — |
| §1.1 b (particiones, mitad de épocas, sesgo al centro) | A | 2 | C-13 y C-04 (demonstrated) | 5 | — |
| §1.1 c (problema de atribución, 2 de 50) | A | 3 | C-27 y C-42 (demonstrated) | 5 | — |
| §1.2 (la propuesta) | A | 2–3 | C-13 (demonstrated) | 5 | — |
| §1.3 (W1, H2 y H3) | A | 2 | W1 usa C-02 (pending) | pending: no enunciar | **R-07** |
| §1.4 n.º 1 | A | 2 | C-11, C-17, C-18 y C-47 | 5 | — |
| §1.4 n.º 2 | A | 5 | C-51 (demonstrated) | 5 | Con D = 120 y cortos, el resultado es 12/19/2: "gana" → "gana más pruebas de las que pierde" |
| §1.4 n.º 3 | A | 5 | C-17, C-18, C-47, C-19 y C-20 (demonstrated); C-21 (suggested, etiquetado) | 5 | — |
| §1.4 n.º 4 | A | 5 | C-11 y C-12; el superlativo no tiene claim | 5, pero sin claim | **R-08** |
| §1.4 n.º 5 | A | 2 | C-23 a C-33 | 5 | — |
| §1.4 n.º 6 | A | 4 | C-10 y C-05 | 5 | — |
| §1.4 "Lo que no afirmamos" | A | 1 | C-27, C-29 y C-30 | — | caída en A (aceptable) |
| §1.5 | A | 1 | — | — | — |
| §2.1 | B | 1 | C-01 y C-42 | 2 | — |
| §2.2 (tabla y párrafos) | B | 1 | citas | 2 | R-09 (afecta a §3, no a §2) |
| §2.3 W1 | B | 2 | C-02 y C-03 (pending; C-03 con el nombre "Liu") | pending | **R-07, R-30** |
| §2.4 Hueco | B | 2 | — | 2 | R-02 (sin búsqueda sistemática) |
| §3.3 M1, 3.er párrafo | B→C (pivote) | 3 | C-10 (resultado) y C-46 (pending) | 2 | **R-32, R-07, R-20** |
| §3.3 M3, último párrafo | B→C | 2 | C-38 y C-39 (pending) | pending | **R-07, R-09** |
| §3.5 Tabla de diferencias | pivote | 1 | C-07 en la fila "Traslaciones" (pending) | 1 | R-07 (menor) |
| §4.1 a §4.7 | diseño | 1 | C-29 | 1 | — |
| §5.1.1 párrafo 1 | C | 3 | C-23 | 3 | — |
| §5.1.1 viñeta "E = 5000" | C | 4 | C-49 (max 3) | 3 | **R-31** |
| §5.1.2 | C | 3 (con caída) | C-24 | 3 | R-12 ("desaparece") |
| §5.1.3 | C | 3–4 (con caída) | C-05, C-06 y C-25 | 4 | — |
| §5.1.4 | C | 3 (con caída) | C-26 | 3 | — |
| §5.2.1 | C | 3 (con caída: 0 de 60) | C-27, C-28 y C-29 | 3–4 | — |
| §5.2.2 "La configuración completa no tiene el mejor rango" | C | 3 (caída) | C-30 | 3 | — |
| §5.2.2 post hoc | C | 4 | C-32 (suggested), C-33 | 4 | — |
| §5.3.1 contrapartes | C | 2 | AUC de noMem frente a ILSMGWO sin interpretar | — | **R-13** (caída oculta) |
| §5.4 introducción | C | 4 | — | 3 | R-35 |
| §5.4.1 | C | 3–4 | C-51, C-22 y C-47 | 4 | R-13 (solo desplazadas) |
| §5.4.2 | C | 3 (con caída) | C-17, C-18 y C-47 | 3 | **R-12** ("gran mayoría") |
| §5.4.4 | C | 3 | C-11 y C-12 | 3 | **R-04** (omite la lectura por horizonte) |
| §5.4.5 | C | 3 (caída) | C-10 | 3 | — |
| §5.5 | C | 4 | C-14, C-15 y C-21 (suggested) | 4 | R-18 |
| §5.6 | C | 4 | C-48 (suggested) | 4 | — |
| §5.7 | C | 3 (caída) | C-50 (suggested) | 3 | R-17 |
| §5.8 apertura | D | 1 | — | 5 | — |
| §5.8 "Lo que muestra la ablación" | D | 5 | C-10, C-11, C-12, C-17, C-18, C-27 y C-47 | 5 | — |
| §5.8 W1 | D | 4 | C-04, C-05, C-06, C-10 y C-48; C-02 (pending) en la primera frase | 4 | **R-07** |
| §5.8 H2 | D | 4–5 | C-11, C-12, C-13 y C-22; C-16 (suggested) | 4 | **R-04** (afirma que no hay datos por horizonte) |
| §5.8 H3 | D | 5 ("se cumple", "es válida") | C-17, C-18, C-19, C-20 y C-47; C-21 (suggested) | 4 | **R-12** |
| §5.8 Interacción | D | 4 | C-22 (suggested) | 4 | — |
| §5.8 "Cuándo se recomienda" y tabla | D | 5 (prescriptivo) | C-10 a C-33; filas con errores | 4–5 | **R-11** |
| §5.8 ILSM-noMem primero, punto 1 | D | 4 | C-30 | 5 | — |
| §5.8 punto 2 | D | 4 | C-17 y C-18; razonamiento de C-31 (pending) | pending | **R-07, R-05** |
| §5.8 puntos 3 y 4 | D | 3–4 | C-33 y C-22 | 4 | — |
| §5.8 "Lo que la evidencia no sostiene" | D | 3 (caída) | C-24 a C-35 | — | caída correcta |
| §5.9 | D | 1 (caída) | C-29, C-35, C-42 y C-48 | — | caída correcta |
| §6 apertura | D | 5 | C-17 y C-18; "solo se justifica" no tiene claim | 5, con alcance de C-18 | **R-05** |
| §6.1 Tabla {TAB:estado} | D | 4–5 | La fila H2 usa C-16 | 4 | **R-04** |
| §6.1 W1 | D | 5 | C-02 y C-07 (pending), C-04, C-05, C-06, C-10 y C-48 | pending | **R-07** |
| §6.1 H2 | D | 5 | C-11 y C-12; el superlativo no tiene claim | 5, pero sin claim | **R-08** |
| §6.1 H3 | D | 4–5 | C-17, C-18, C-19, C-20 y C-47; C-21 (etiquetado) | 5 | — |
| §6.1 Comparación global | D | 3 (con caída) | C-05, C-23, C-24, C-26, C-27, C-30 y C-33 | 5 | — |
| §6.2 | D | 5 | C-11, C-17, C-18, C-27, C-32 y C-47; "explica" y "con cortos gana la sin memoria" no tienen claim | 5, con alcance | **R-05, R-12** |
| §6.3 | D | 1 (caída) | C-29, C-35 y C-42 | — | caída correcta |
| §6.4 | D | 1 | C-16 y C-35 | — | — |

### 3.2 Secuencia en orden de lectura

```
Resumen 3-4 | §1: 1 2 3 2 2 | 2 5 5 5 2 4 | 1 1
§2: 1 1 2 2 | §3: 2 2 3* 2 | pivote 1 | §4: 1
§5.1: 3 4* 3↓ 3↓ 3↓ | §5.2: 3↓ 3↓ 4 | §5.3: 3 2(caída oculta) 3↓ 3 | §5.4: 4 3 3↓ 3 3* 3↓ 4
§5.5: 4 | §5.6: 4 | §5.7: 3↓
§5.8: 1 5 4 4-5* 5* 4 5* 4 4* 3-4 3↓ | §5.9: 1↓
§6: 5* 4-5* 5* 5* 4-5 3 5* 1↓ 1
```

`↓` marca una caída presente; `*`, un párrafo marcado.

**Lectura de la secuencia:**

- La zona A sube hasta 5 en las contribuciones y baja a 1 en "Lo que no afirmamos". La forma es aceptable: un estudio exploratorio no necesita llegar a 5 en el resumen.
- La zona B y el pivote están en 1 y 2, que es lo correcto. Los saltos (§2.3 y §3.3) vienen de claims pending enunciados y de un resultado adelantado, no de venta.
- El diseño se mantiene en 1. Correcto.
- **Caídas que faltan en C:** la comparación principal oscila bien. La ablación esconde tres caídas:
  1. el efecto de la planificación decrece con el horizonte (R-04);
  2. `schedule_only` pierde en math y en CEC2014 (R-13);
  3. la AUC de ILSM-noMem supera a la de ILSMGWO con 200×250 (R-13).
  Falta además el Apéndice C, donde estarían (R-06).
- **Zona D:** tiene sus caídas (§5.8 "no sostiene", §5.9 y §6.3). El problema es el techo: §6 tiene cinco párrafos por encima de lo que permiten sus claims (R-04, R-05, R-07, R-08 y R-12). El punto más alto de la curva coincide con generalizaciones que §5 no muestra.

## 4. Verificación por muestreo

### 4.1 Veinticinco números al azar contra el ledger

**Muestreo:** ids de resultado con semilla 1215, excluidos los ids de diseño y de conteo. Para cada uno compruebo el valor y que el id corresponda a la misma suite, D, perfil y contraste que dice la frase.

| # | Sección y línea | Texto | Id | Valor del ledger | ¿Lo que dice el id coincide con la frase? |
| --- | --- | --- | --- | --- | --- |
| 1 | §5.3.2 | 0.45 (máximo de GWO, corridas ≤ 1e2) | cec-below-1e2:max:GWO | 0.45 | Sí |
| 2 | §5.6 | 164 celdas no cambian | e2:igual | 164 | Sí |
| 3 | §5.4 {TAB:interaccion} | 0/0/11 (schedule_only, D = 30, 5000×10) | wtl:schedule_only:shifted:30D:5000x10 | 0/0/11 | Sí |
| 4 | §5.3.1 | 8 bloques con D = 30 | auc-count:shifted:30D:ilsm | 8 | Sí |
| 5 | §5.1.1 | 0/2/9 (D = 120, 25×2000) | wtl:main:shifted:120D:25x2000 | 0/2/9 | Sí. Coincide con `schedule_only` 120D:2000x25 (0/2/9), pero los A12 difieren (0.118 frente a 0.127): no hay cruce de etiquetas. |
| 6 | §5.2.2 | 3.18 (rango de ILSMGWO, D = 50, 10×5000) | fr-rank:shifted:50D:10x5000:ILSMGWO | 3.18 | Sí |
| 7 | §5.9 | 50 empates de AUC en CEC2014 | auc-count:cec:all:tie | 50 | Sí |
| 8 | §5.7 | 59.7 (Rastrigin desplazada, D = 30, 100×500, ILSMGWO) | err:ILSMGWO:Shifted_Opfunu_Rastrigin_30D:100x500 | 59.69781 | Sí (redondeo) |
| 9 | §3.3 | 67 % con E = 10 | sched-a-gt1-pct:10 | 67 | Sí. Recalculado a mano: 6 de 9 épocas. |
| 10 | §5.4.2 | 0/0/11 (D = 120, 5000×10) | wtl:schedule_only:shifted:120D:5000x10 | 0/0/11 | Sí |
| 11 | §5.3.1 | 0.153 (diferencia de AUC, D = 10, 5000×10) | auc-diff:shifted:10D:5000x10 | 0.153 | Sí (la tabla da 0.276 − 0.123) |
| 12 | §5.3.2 | 10 empates con D = 100 | auc-count:cec:100D:tie | 10 | Sí |
| 13 | §5.4.2 | 29/6/0 (memory_total, math, D = 30, 5000×10) | wtl:memory_total:math-all:30D:5000x10 | 29/6/0 | Sí |
| 14 | {TAB:interaccion} | 7/0/4 (main, D = 120, 2000×25) | wtl:main:shifted:120D:2000x25 | 7/0/4 | Sí |
| 15 | §5.3.3 | 0.359 (AUC de ILSMGWO, math, D = 20, 200×250) | auc:math:20D:200x250:ILSMGWO | 0.359 | Sí |
| 16 | §5.5 | 0.192 (a lineal, último 20 %, E = 5000) | trace:ILSM-lin:5000x10:4:a | 0.192 | Sí. La fase 4 es el último quintil. |
| 17 | {TAB:interaccion} | 7/0/4 (main, D = 10, 5000×10) | wtl:main:shifted:10D:5000x10 | 7/0/4 | Sí |
| 18 | {TAB:math_grupos} | 64/18/8 (fuera del origen, D = 20) | wtl-d:main:off-origin:20D | 64/18/8 | Sí |
| 19 | §5.2.1 | 0.0225 (p ajustado, CEC2014, D = 10, 200×250) | sl-p:cec:10D:200x250 | 0.0225 | Sí |
| 20 | §5.6 | 0.023 (A12 sin desplazar, D = 120) | e2:a12:math:120D | 0.023 | Sí |
| 21 | {TAB:math_grupos} | 33/31/6 (no verificado, D = 30) | wtl-d:main:unverified:30D | 33/31/6 | Sí |
| 22 | §5.3.1 | 33 de 60 bloques | auc-count:shifted:all:ilsm | 33 | Sí. Es una suma sobre D, rotulada como resumen de conteo. |
| 23 | §1.2 | 92 % con E = 5000 | sched-a-gt1-pct:5000 | 92 | Sí |
| 24 | {TAB:fraccion_a} | 67 (E = 10) | sched-a-gt1-pct:10 | 67 | Sí |
| 25 | §5.8 H2 | 0/0/11 (schedule_only, D = 10, 5000×10) | wtl:schedule_only:shifted:10D:5000x10 | 0/0/11 | Sí |

**Resultado:** 25 de 25 correctos, con la misma suite, D, perfil y contraste. La comprobación automática de los 673 números con id también da 673 de 673.

**Errores de lectura, no de valor:**

- §5.1.2 dice "desaparece" ante 14/7/9 (R-12).
- §5.4.2 dice "gran mayoría" ante 16/14/0 (R-12).
- La fila `main` de {TAB:recomendacion} omite celdas (R-11).
- "2 celdas" no tiene id (R-30).

### 4.2 Diez citas contra el registro de citas

| # | Cita y frase | Estado en el log | ¿El pasaje sostiene la frase? |
| --- | --- | --- | --- |
| 1 | `mittal2016modified`, §2.2: "cuestionan el reparto mitad y mitad" | verified | **Sí.** El pasaje dice "half of the iterations are devoted to exploration and the other half [...] to exploitation". |
| 2 | `kudela2022bias`, §1.1 y §2.2: los bancos con óptimo en el centro favorecen a los algoritmos con sesgo al centro | verified | **Sí.** El pasaje dice "optima in the centre [...] poses a critical problem"; la nota del log confirma que el resumen analiza métodos con sesgo al centro. |
| 3 | `niu2019defect`, §2.3: el rendimiento empeora cuanto más lejos de 0 está el óptimo | verified | **Sí, literal.** La causa no se atribuye, y está bien así. |
| 4 | `hansen2001cma`, §2.2: "selección de pasos de mutación previos para favorecerlos" | verified | **Sí.** El pasaje dice "favor previously selected mutation steps in the future". |
| 5 | `zhang2009jade`, §3.2 y §3.3: "muestreo de Cauchy truncado [zhang2009jade]" y "Cauchy de JADE" | verified (solo la adaptación) | **No.** El log dice que el resumen no menciona la Cauchy y que no se cite para eso (R-09). |
| 6 | `tanabe2013shade`, §3.3: "memoria de H ranuras, ranura aleatoria por solución, [...] media de Lehmer ponderada" | verified (solo el historial de éxitos) | **No para los detalles.** El pasaje solo dice "historical memory of successful control parameter settings" (R-09). |
| 7 | `luo2026searchstate`, §3.3: "memoria de éxitos de 6 ranuras" y "multiplicador del desplazamiento" | verified (solo el resumen) | **No.** El log dice que el resumen no menciona 6 ranuras, Cauchy ni Lehmer, y la tabla de §2.2 dice "no se atribuye" (R-09). |
| 8 | `tanabe2014lshade`, §2.2 y §3.3: reducción lineal de la población, archivo y current-to-pbest | verified (solo la existencia) | **No.** El pasaje solo dice "SHADE is an adaptive DE [...]" (R-09). |
| 9 | `camacho2023exposing`, §2.2: incluye a GWO entre seis algoritmos y "la única novedad son seis terminologías" | verified | **Sí, con reserva.** El texto ya aclara que GWO aparece "por el título". |
| 10 | `akbari2021greedy`, §2.2: reducen el defecto de Niu al ignorar la jerarquía | verified | **Sí.** El pasaje dice "neglecting its social hierarchy, [...] largely eliminate this defect". |

**Resultado:** 6 citas sostienen su frase (una con reserva) y 4 no (R-09).

- Todas las claves citadas en el texto están en el log.
- Tres siguen pending y están marcadas PENDIENTE en el texto: `deb2000constraint`, `friedman1937` y `tsai2024corrections`.

## 5. Coherencia: resumen, §1.4 y §6 frente a §5

| Afirmación | Dónde | ¿Está en §5? | Veredicto |
| --- | --- | --- | --- |
| "GWO [...] tiene un término de distancia que depende del origen" | Resumen, frase 1 | Es una derivación de §3.3 y no un resultado de §5. C-02 está pending. | **No** (R-07) |
| ILSM-noMem gana a GWO en desplazadas con horizontes cortos e intermedios en todos los D; los largos son mixtos con D = 10 y desfavorables con D = 120 | Resumen y §1.4 n.º 2 | {TAB:ablacion_shifted} y §5.4.1 | **Sí**, aunque "gana" en cortos con D = 120 es 12/19/2. Redacción: "gana más pruebas de las que pierde". |
| La memoria gana 10/1/0 con E = 5000 y D = 50 | Resumen | {TAB:interaccion} | Sí |
| 2 de 50 celdas en CEC2014 y 0 de 60 en desplazadas | Resumen, §1.4 y §6 | §5.2.1 | Sí |
| ILSM-noMem primero en 43 de 60 celdas y ILSMGWO en 14 | Resumen, §1.4 y §6 | §5.2.2 | Sí |
| La memoria mejora con horizontes largos y empeora con cortos en desplazadas con D ≥ 20 | §1.4 n.º 3 | §5.4.2 | Sí |
| La planificación es "el componente con el efecto más consistente" | §1.4 n.º 4 y §6.1 | §5.4 se niega a comparar contrastes | **No** (R-08) |
| Que la planificación funcione por prolongar a > 1 es una lectura sugerida | §1.4 n.º 4 y §6.1 | §5 no da la lectura por horizonte, y los datos generados la contradicen | **No** (R-04) |
| La distancia sola ayuda con D bajo y perjudica con D alto; GWO gana en math con el óptimo en el origen y D alto | §1.4 n.º 6 | §5.4.5 y §5.1.3 | Sí |
| "La memoria [...] solo se justifica con horizontes largos" y "con cortos gana la variante sin memoria" | §6 y §6.2 | §5.4.2 solo lo muestra en desplazadas con D ≥ 20; math con D ≥ 80 dice lo contrario | **No** (R-05) |
| "El movimiento de GWO depende del origen y el de ILSMGWO no" | §6.1 W1 | §5 dice que la suite no mide equivarianza | **No** (R-07) |
| "Muestra qué componente explica su diferencia con GWO" | §6.2 | Falta el factorial (R-02); §5.4.5 dice que la distancia no explica | **No** (R-12) |
| Las limitaciones de §6.3 | §6.3 | §5.9 | Sí |

## 6. Las tres objeciones con más probabilidad de llevar al rechazo

1. **No hay comparador ni base canónica (R-01, R-16).** El artículo solo compara una variante no publicada con un GWO reimplementado y codicioso, sin validar contra el original, y con sus propias variantes de ablación. No hay ningún algoritmo del estado del arte ni ninguna variante cercana de GWO. Un revisor de TEVC preguntará qué aprende la comunidad de los componentes de un algoritmo que no se compara con nada fuera de su familia, sobre un GWO que quizá no es GWO. Lo cerraría un experimento: L-SHADE o CMA-ES, dos variantes cercanas de GWO y el GWO canónico. Contradice el reencuadre de `usuarios.md`, así que queda como riesgo aceptado o pide cambiar de revista.

2. **La novedad es débil y la ablación no aísla lo que promete (R-02).** Los tres mecanismos tienen precedente:
   - M1, según la paráfrasis de Tsai y Shi 2024, que no se leyó;
   - M2, en la familia de potencias de $t/T$;
   - M3, en SHADE y Luo 2026.

   El hueco se afirmó solo a partir de resúmenes. La ablación de un factor por paso no incluye la distancia de GWO con M2 y M3, así que no puede decir si M1 aporta dentro del algoritmo completo. El propio texto admite que ILSMGWO no es la mejor configuración de su ablación.

3. **Casi nada es confirmatorio, y la discusión dice más que los datos (R-03, R-04, R-05).**
   - Todo es *post hoc*, sin prerregistro.
   - A nivel suite, la diferencia con GWO es significativa en 2 de 50 celdas de CEC2014, en ninguna de math y en ninguna de desplazadas, donde lo impide el diseño.
   - Los W/T/L se suman sin corrección, y el pareo por semilla no justifica la prueba pareada.

   Sobre esa base, §6 generaliza el alcance de la memoria y conserva un mecanismo de H2 que los datos por horizonte ya generados contradicen, y que §5.8 da por "no contrastado". Un revisor que abra el Apéndice C (que hoy no existe) o la Tabla {TAB:ablacion_shifted} lo verá enseguida.
