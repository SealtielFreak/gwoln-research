# Registro de cambios de la integración (2026-12-15)

Respaldo de las versiones previas: `decisions/integracion_before/`. Cada entrada: archivo, antes, después.

## 1. Resolución de PENDIENTE con id

- **03_metodo.md**
  - Antes: Tsai y Shi (2024): PENDIENTE: clave Tsai y Shi 2024 \| curador.
  - Después: Tsai y Shi (2024) [tsai2024corrections, PENDIENTE].
- **03_metodo.md**
  - Antes: (Luo, Zhou y Hong 2026: PENDIENTE: clave Luo, Zhou y Hong 2026 \| curador)
  - Después: (Luo, Zhou y Hong 2026 [luo2026searchstate])
- **03_metodo.md**
  - Antes: Las versiones de cmenpy, cmenlab y Python están en los manifiestos de las corridas: PENDIENTE: ids de ledger para las versiones de software \| orquestador. El repositorio: PENDIENTE: URL del repositorio \| orquestador.
  - Después: Las versiones son Python 3.13.15 <!-- L:design:python -->, cmenpy 2026b2 <!-- L:design:pkg:cmenpy --> y cmenlab 2026a0 <!-- L:design:pkg:cmenlab -->; las demás están en §4.6. El repositorio: PENDIENTE: URL del repositorio.
- **04_diseno.md**
  - Antes:  PENDIENTE: id de ledger para el valor de $\alpha$ | orquestador.
  - Después:  El valor es $\alpha$ = 0.05 <!-- L:design:alpha -->.
- **04_diseno.md**
  - Antes: Etiquetas descriptivas por $\lvert A_{12} - 0.5\rvert$: despreciable, pequeño, mediano y grande. PENDIENTE: id de ledger para los tres umbrales de las etiquetas | orquestador.
  - Después: Etiquetas descriptivas por $\lvert A_{12} - 0.5\rvert$: despreciable (menor que 0.06 <!-- L:design:a12-negligible -->), pequeño (menor que 0.14 <!-- L:design:a12-small -->), mediano (menor que 0.21 <!-- L:design:a12-medium -->) y grande en otro caso.
- **04_diseno.md**
  - Antes: Objetivos de error log-espaciados, con los valores por defecto del script. PENDIENTE: id de ledger para el número de objetivos y su intervalo | orquestador.
  - Después: 51 <!-- L:design:p1-targets --> objetivos de error log-espaciados, de 1e2 <!-- L:design:p1-target-high --> a 1e-8 <!-- L:design:p1-target-low -->, con los valores por defecto del script.
- **04_diseno.md**
  - Antes: Una diferencia menor que el umbral de empate práctico se lee como empate. El umbral se fijó antes de ver los valores. PENDIENTE: id de ledger para el umbral de empate de AUC | orquestador.
  - Después: Una diferencia menor que el umbral de empate práctico, 0.02 <!-- L:design:auc-tie -->, se lee como empate. El umbral se fijó antes de ver los valores.
- **04_diseno.md**
  - Antes: Linux, openSUSE Leap 16.0, núcleo de la serie 6.12, arquitectura x86_64. PENDIENTE: id de ledger para el sistema operativo y su versión (P-R3) | orquestador.
  - Después: Linux, openSUSE Leap 16.0 <!-- L:design:os -->, núcleo de la serie 6.12, arquitectura x86_64.
- **04_diseno.md**
  - Antes: con las versiones de `versions_v4.json` y `versions_v5.json`. PENDIENTE: ids de ledger para las versiones de Python y de cada paquete | orquestador.
  - Después: con las versiones de `versions_v4.json` y `versions_v5.json`: Python 3.13.15 <!-- L:design:python -->, cmenpy 2026b2 <!-- L:design:pkg:cmenpy -->, cmenlab 2026a0 <!-- L:design:pkg:cmenlab -->, opfunu-core 2026.0 <!-- L:design:pkg:opfunu-core -->, enoppy-core 0.1.2.1 <!-- L:design:pkg:enoppy-core -->, numpy 2.5.4 <!-- L:design:pkg:numpy -->, numba 0.68.1 <!-- L:design:pkg:numba --> y pandas 3.1.2 <!-- L:design:pkg:pandas -->.
- **04_diseno.md**
  - Antes: por decisión del proyecto. `[liang2013cec2014]`. PENDIENTE: valores oficiales de presupuesto, corridas y dimensiones del reporte técnico de CEC2014, para declarar la desviación con cifras | curador de literatura.
  - Después: por decisión del proyecto. El reporte técnico oficial fija 51 <!-- L:lit:cec2014-runs --> corridas por problema y MaxFES = 10000·D <!-- L:lit:cec2014-maxfes --> [liang2013cec2014]. PENDIENTE: dimensiones del reporte técnico de CEC2014, para declarar la desviación completa con cifras.
- **05_resultados.md**
  - Antes: El reporte técnico fija 51 corridas por problema y un presupuesto de $10000 \cdot D$ evaluaciones [liang2013cec2014].
  - Después: El reporte técnico fija 51 <!-- L:lit:cec2014-runs --> corridas por problema y un presupuesto de 10000·D <!-- L:lit:cec2014-maxfes --> evaluaciones [liang2013cec2014].
- **05_resultados.md**
  - Antes: También quedan pendientes [niu2019defect], [deb2000constraint, PENDIENTE] y [friedman1937, PENDIENTE].
  - Después: También quedan pendientes [deb2000constraint, PENDIENTE] y [friedman1937, PENDIENTE].
- **01 a 06 (varios)**
  - Antes: `[niu2019defect, PENDIENTE]` (6 apariciones), `[iman1980friedman, PENDIENTE]` y otras claves cuyo estado en citation-log.csv es verified (`kudela2022bias`, `liang2013cec2014`, `wilcoxon1945`, `vargha2000a12`, `tanabe2013shade`, `zhang2009jade`; 20 apariciones en total)
  - Después: `[clave]` sin marca. Conservan la marca: `tsai2024corrections`, `deb2000constraint`, `friedman1937` (pending). Nota: el log dice que `tanabe2013shade` solo respalda la adaptación por historial de éxitos y no H, Cauchy 0.1 ni Lehmer; esos pasajes siguen con su PENDIENTE de §4.4.4 y §5.9.

## 2. Andamiaje del proceso

- **01_introduccion.md**
  - Antes: §1.4: "(§4, §5.4; C-11, C-17, C-18, C-47)" y el resto de contribuciones con ids C-xx visibles
  - Después: "(§4, §5.4) <!-- C:C-11, C-17, C-18, C-47 -->" (igual en las seis contribuciones; "lectura sugerida (C-21)" pasa a "lectura sugerida <!-- C:C-21 -->")
- **03_metodo.md**
  - Antes: W1 se sostiene en este trabajo por un argumento algebraico (§3.3); sus citas están PENDIENTES (§2.3).
  - Después: W1 se sostiene en este trabajo por un argumento algebraico (§3.3); su apoyo en la literatura está en §2.3.
- **04_diseno.md**
  - Antes: El plan se fijó en `docs/analysis/2026-12-15-ilsmgwo/analyze.py` y no se cambió después. Se declara *post hoc*, por lo dicho al inicio de la sección.
  - Después: El plan se fijó en el script de análisis de la comparación principal, publicado con el código, y no se cambió después. Se declara *post hoc*: no se prerregistró y, cuando se fijó el plan, las corridas de ILSMGWO frente a GWO y las de la ablación ya se habían inspeccionado.
- **04_diseno.md**
  - Antes: (`decisions/analisis_posthoc_congelados.md`)
  - Después: (en un registro escrito antes de cada cálculo)
- **04_diseno.md**
  - Antes: con `anytime_ecdf.py` de la skill canelita, sin modificar, sobre el error
  - Después: con nuestros scripts de análisis, publicados con el código, sobre el error
- **04_diseno.md**
  - Antes: Se usa `compare_final.py` de la skill, sin modificar, solo para esta prueba. Sus conteos W/T/L, que son de rangos con suma no pareada, no se usan como evidencia.
  - Después: Esa prueba se calcula con nuestros scripts de análisis, publicados con el código. Los conteos W/T/L que producen, que son de rangos con suma no pareada, no se usan como evidencia.
- **04_diseno.md**
  - Antes: **Tiempos (P-T1).**
  - Después: **Tiempos.**
- **04_diseno.md**
  - Antes: Tabla de preguntas: "Movimiento con distancia ... (C2)" (y C1, C3, C4, C5)
  - Después: sin el código "(Cn)" de la columna Contribución
- **05_resultados.md**
  - Antes: la mediana de A12 por celda se cita en el texto con su id. Cada celda
  - Después: la mediana de A12 por celda se cita en el texto. Cada celda
- **05_resultados.md**
  - Antes: para eso están las tablas de §5.1 y los ids citados en el texto.
  - Después: para eso están las tablas de §5.1 y las cifras citadas en el texto.
- **05_resultados.md**
  - Antes: Las curvas no llevan id de ledger; sus AUC sí.*
  - Después: Las curvas se resumen con la AUC de la tabla siguiente.*
- **05_resultados.md**
  - Antes: (C-13), está en la Figura
  - Después: <!-- C:C-13 -->, está en la Figura
- **05_resultados.md**
  - Antes:  No reproducimos las cifras de estas trazas porque promedian sobre suites y D y no cumplen la regla de no agregar sobre D. PENDIENTE: ids de ledger de las trazas por suite × D × perfil × fase (M-12) | orquestador.
  - Después:  No reproducimos las cifras de estas trazas porque promedian sobre suites y D y no cumplen la regla de no agregar sobre D. PENDIENTE: valores citables de las trazas por suite × D × perfil × fase.
- **05_resultados.md**
  - Antes: PENDIENTE: ids de ledger de los W/T/L por D de la Tabla {TAB:e2} | orquestador.
  - Después: PENDIENTE: valores citables de los W/T/L por D de la Tabla {TAB:e2}.
- **05_resultados.md**
  - Antes: El criterio de elección de las cuatro funciones no está declarado.*
  - Después: La elección de las cuatro funciones no sigue un criterio declarado.*
- **05_resultados.md**
  - Antes: (PENDIENTE: criterio de selección de las funciones de la figura | orquestador)
  - Después: (PENDIENTE: criterio de selección de las funciones de la figura)
- **05_resultados.md**
  - Antes: PENDIENTE: id de ledger del recuento de paneles ganados, perdidos y empatados, y de los errores finales de F1 y F10 de CEC2014 (los ids de CEC2014 contienen espacios y no se pueden citar) | orquestador.
  - Después: PENDIENTE: valores citables del recuento de paneles ganados, perdidos y empatados, y de los errores finales de F1 y F10 de CEC2014.
- **05_resultados.md**
  - Antes: (PENDIENTE: claim para el grupo de óptimo no verificado | orquestador)
  - Después: (PENDIENTE: claim para el grupo de óptimo no verificado)
- **05_resultados.md**
  - Antes: (PENDIENTE: claim para la comparación de AUC entre ILSMGWO e ILSM-noMem | orquestador)
  - Después: (PENDIENTE: claim para la comparación de AUC entre ILSMGWO e ILSM-noMem)
- **05_resultados.md**
  - Antes: El recuento de primer lugar por perfil no tiene aún id de ledger, así que no lo enunciamos como regla por perfil,
  - Después: No enunciamos el recuento de primer lugar por perfil como regla,
- **05_resultados.md**
  - Antes: (PENDIENTE: pasajes de [tanabe2013shade] y [tanabe2014lshade] | curador de literatura)
  - Después: (PENDIENTE: pasajes de [tanabe2013shade] y [tanabe2014lshade])
- **05_resultados.md**
  - Antes: (PENDIENTE: prueba unitaria de trayectorias idénticas con la caja trasladada, P-03 | orquestador)
  - Después: (PENDIENTE: prueba unitaria de trayectorias idénticas con la caja trasladada)
- **06_conclusiones.md**
  - Antes: Añadir más funciones desplazadas por D hasta que el suelo $2/2^{n}$ multiplicado por el número de celdas quede por debajo de α. El n mínimo lo fija el asesor metodológico.
  - Después: Añadir más funciones desplazadas por D hasta que el suelo $2/2^{n}$ multiplicado por el número de celdas quede por debajo de α; el $n$ mínimo sale de resolver esa desigualdad.
- **06_conclusiones.md**
  - Antes: y dar ids de ledger al primer lugar de Friedman por perfil.
  - Después: y reportar el primer lugar de Friedman por perfil con cifras por celda.
- **06_conclusiones.md**
  - Antes: **Tabla {TAB:estado}. Estado de la debilidad W1 y de las hipótesis H2 y H3 tras la ablación, con los claims del registro que lo sostienen. Alcance
  - Después: **Tabla {TAB:estado}. Estado de la debilidad W1 y de las hipótesis H2 y H3 tras la ablación. Alcance
- **05_resultados.md**
  - Antes: **Tabla {TAB:recomendacion}. Recomendación de uso de cada componente según D y la partición E × P, con los claims que la sostienen. Resume
  - Después: **Tabla {TAB:recomendacion}. Recomendación de uso de cada componente según D y la partición E × P. Resume
- **06_conclusiones.md**
  - Antes: Tabla con columna "Claims" (5 filas)
  - Después: columna eliminada; los C-xx pasan a <!-- C:... --> al final de cada fila
- **05_resultados.md**
  - Antes: Tabla con columna "Claims" (5 filas)
  - Después: columna eliminada; los C-xx pasan a <!-- C:... --> al final de cada fila
- **07_disponibilidad_declaracion.md**
  - Antes: las tablas, las figuras, los apéndices y los ledgers de IDs citables, y ejecuta el verificador `check_ledger.py`, que comprueba que cada número del texto coincide con el ledger.
  - Después: las tablas, las figuras, los apéndices y el registro de valores citados en el texto, y ejecuta el verificador `check_ledger.py`, que comprueba que cada número del texto coincide con ese registro.
- **07_disponibilidad_declaracion.md**
  - Antes: con el código, el manuscrito y los ledgers | autores
  - Después: con el código, el manuscrito y el registro de valores | autores
- **04, 05, 07 (varios)**
  - Antes: `[clave]` entre backticks, y marcas de responsable en PENDIENTE abiertos ("... \| orquestador", "\| curador", "\| usuarios")
  - Después: `[clave]` sin backticks (el ensamblador la numeraba dentro de código); la marca de responsable pasa a `<!-- resp: ... -->` (5 casos en 03 y 04) o se elimina (05). Los PENDIENTE siguen abiertos.

## 3. Remisiones a apéndices

- **05_resultados.md**
  - Antes: Las tablas equivalentes de CEC2014, math y ingeniería (`T_ablacion_cec`, `T_ablacion_math` y `T_ablacion_eng`) se remiten al Apéndice B, donde se reproducen los contrastes por perfil. Abajo, las cifras de esas suites se citan por D con sus ids (`wtl-grp:*` y `wtl-d:*`).
  - Después: Las tablas equivalentes de CEC2014, math e ingeniería están en el Apéndice C. Abajo, las cifras de esas suites se citan por D.
- **05_resultados.md**
  - Antes: El resultado por grupo en intermedios y largos, y el de CEC2014 y math, está en la Tabla {TAB:ablacion_shifted} y en el Apéndice B, sin interpretación por grupo aquí.
  - Después: El resultado por grupo en intermedios y largos está en la Tabla {TAB:ablacion_shifted}; el de CEC2014, math e ingeniería, en el Apéndice C; y el W/T/L por perfil de cada contraste, en el Apéndice B. No lo interpretamos por grupo aquí.
- **05_resultados.md**
  - Antes: En cada tabla, las filas son D y las columnas son perfiles.
  - Después: En cada tabla, las filas son D y las columnas son perfiles. Los resultados completos por prueba de ILSMGWO frente a GWO, una tabla por suite × D × perfil, están en el Apéndice A.

## 4. C-51 en §5.4.1

- **05_resultados.md**
  - Antes: La Tabla {TAB:ablacion_shifted} da su resultado por D y grupo de horizonte; no lo interpretamos por grupo porque no hay un claim registrado para esa lectura (PENDIENTE: claim para `schedule_only` por D y grupo de horizonte | orquestador). Con E = 5000,
  - Después: Por D y grupo de horizonte (Tabla {TAB:ablacion_shifted}), ILSM-noMem gana a GWO en desplazadas con horizontes cortos e intermedios en todos los D: con D = 10 el resultado es 30/3/0 <!-- L:wtl-grp:schedule_only:shifted:10D:corto --> en cortos y 44/0/0 <!-- L:wtl-grp:schedule_only:shifted:10D:interm --> en intermedios. Con horizontes largos el resultado es mixto con D = 10 (16/5/12 <!-- L:wtl-grp:schedule_only:shifted:10D:largo -->) y desfavorable con D = 120 (8/3/22 <!-- L:wtl-grp:schedule_only:shifted:120D:largo -->) <!-- C:C-51 -->. Los grupos son resúmenes de conteo, no pruebas. Con E = 5000,
- **05_resultados.md**
  - Antes: La última fila no afirma que ILSM-noMem conserve la ventaja sobre GWO por grupo de horizonte: ese recuento está en la Tabla {TAB:ablacion_shifted} y todavía no tiene claim. Tampoco dice
  - Después: La última fila no resume la ventaja de ILSM-noMem sobre GWO por grupo de horizonte, que está en §5.4.1 <!-- C:C-51 -->. Tampoco dice

## 5. Alcance de la interacción planificación-memoria

- **05_resultados.md**
  - Antes: no hay prueba formal de interacción, y la lectura se limita a desplazadas con 5000×10.
  - Después: no hay prueba formal de interacción, y la lectura se limita a desplazadas con 5000×10 (E = 5000). Con 2000×25 la planificación sin memoria no pierde todas las pruebas (por ejemplo 7/3/1 <!-- L:wtl:schedule_only:shifted:10D:2000x25 --> con D = 10), así que la lectura no se extiende a esa partición <!-- C:C-22 --><!-- ids: wtl:schedule_only:shifted:<D>:5000x10 y wtl:main:shifted:<D>:5000x10 -->.
- **05_resultados.md**
  - Antes: No hay prueba formal de interacción, y la lectura se limita a desplazadas con E = 5000 y E = 2000.
  - Después: No hay prueba formal de interacción, y la lectura se limita a desplazadas con 5000×10 (§5.4.6).

## 6. Correcciones de la pasada de prosa

- **00_titulo_resumen.md**
  - Antes: depende del origen de coordenadas y con una planificación lineal del paso
  - Después: depende del origen de coordenadas y una planificación lineal del paso
- **03_metodo.md**
  - Antes: Los resultados de math con el óptimo en el origen reflejan el sesgo al origen de GWO.
  - Después: Los resultados de math con el óptimo en el origen son consistentes con el sesgo al origen de GWO.
- **03_metodo.md**
  - Antes: No se midió el costo en tiempo de pared; la constante por época es mayor por el muestreo de Cauchy y la actualización de la memoria, y no se hace ninguna afirmación de costo en este trabajo.
  - Después: No se midió el costo en tiempo de pared y no se hace ninguna afirmación de costo en este trabajo.
- **04_diseno.md**
  - Antes: No se prerregistró: cuando se fijó el plan de análisis, las corridas de ILSMGWO frente a GWO y las de la ablación ya se habían inspeccionado. Por eso todas las hipótesis de §4.1 y todos los análisis se declaran *post hoc*.
  - Después: Las hipótesis de §4.1 y todos los análisis son *post hoc*, como se declara en §4.5 y §4.7.
- **04_diseno.md**
  - Antes: Las escribimos después de inspeccionar los datos de la comparación principal y de la ablación, de modo que orientan la lectura y no son hipótesis confirmatorias.
  - Después: Son *post hoc* (§4.5 y §4.7): orientan la lectura y no son hipótesis confirmatorias.
- **04_diseno.md**
  - Antes: (escrito antes de cada cálculo) redundante
  - Después: se escribieron antes de ejecutar cada análisis y no se cambiaron

## 7. Coherencia

- **00_titulo_resumen.md**
  - Antes:  pruebas a la variante sin memoria con D = 50 <!-- C:C-17 -->
  - Después:  pruebas a la variante sin memoria en desplazadas con D = 50 <!-- C:C-17 -->
- **02_antecedentes.md**
  - Antes: La {TAB:antecedentes_variantes} resume
  - Después: La Tabla {TAB:antecedentes_variantes} resume
- **02_antecedentes.md**
  - Antes: **W2: hipótesis de diseño H2, la fase de paso amplio depende del horizonte.**
  - Después: **H2: la fase de paso amplio depende del horizonte.**
- **02_antecedentes.md**
  - Antes: **W3: hipótesis de diseño H3, los coeficientes de paso podrían adaptarse al historial de éxitos.**
  - Después: **H3: los coeficientes de paso podrían adaptarse al historial de éxitos.**
- **03_metodo.md**
  - Antes: Para traducir la metáfora, las tres mejores soluciones de la población, que aquí llamamos guías, son las que la literatura de GWO denomina alfa, beta y delta. En el código no hay jerarquía
  - Después: Las tres mejores soluciones de la población son las guías (§2.1). En el código no hay jerarquía
- **03_metodo.md**
  - Antes: ILSM-full es ILSMGWO.
  - Después: ILSMGWO es la variante completa; en el código de ablación y en las figuras de §5.5 se rotula ILSM-full.
- **04_diseno.md**
  - Antes: Cada una apaga un mecanismo de ILSMGWO. ILSM-full repite sus pasos
  - Después: Cada una apaga un mecanismo de ILSMGWO. En el código y en las figuras de §5.5, ILSMGWO corrida en v5 se rotula ILSM-full; esa clase repite sus pasos
- **05_resultados.md**
  - Antes: para ILSM-full e ILSM-lin](figures/fig_memory.png)
  - Después: para ILSMGWO e ILSM-lin](figures/fig_memory.png)
- **05_resultados.md**
  - Antes: para ILSM-full (izquierda) e ILSM-lin (derecha).
  - Después: para ILSMGWO (rotulado ILSM-full en la figura, izquierda) e ILSM-lin (derecha).
- **05_resultados.md**
  - Antes: para ILSM-full, ILSM-lin e ILSM-noUpd](figures/fig_success_phase.png)
  - Después: para ILSMGWO, ILSM-lin e ILSM-noUpd](figures/fig_success_phase.png)
- **05_resultados.md**
  - Antes: y perfil, para ILSM-full, ILSM-lin e ILSM-noUpd. Traza
  - Después: y perfil, para ILSMGWO (rotulado ILSM-full en la figura), ILSM-lin e ILSM-noUpd. Traza
- **05_resultados.md**
  - Antes: En ILSM-full, $M_f$ se aleja
  - Después: En ILSMGWO, $M_f$ se aleja
- **05_resultados.md**
  - Antes: es mayor en ILSM-full que en ILSM-noUpd
  - Después: es mayor en ILSMGWO que en ILSM-noUpd
- **05_resultados.md**
  - Antes: en la última fase ILSM-full queda por debajo
  - Después: en la última fase ILSMGWO queda por debajo
- **05_resultados.md**
  - Antes: Con ILSM-full y E ≥ 500
  - Después: Con ILSMGWO y E ≥ 500
- **06_conclusiones.md**
  - Antes: el cambio de distancia por sí solo perjudica a GWO con D alto
  - Después: el cambio de distancia por sí solo perjudica con D alto

## Decisiones y señalamientos

- Alcance de la interacción planificación-memoria (punto 5): los datos sostienen 5000×10 (E = 5000). schedule_only pierde 0/0/11 en cada D con 5000×10, pero con 2000×25 no (7/3/1 con D = 10, 3/7/1 con D = 50). Se dejó "desplazadas con 5000×10" en §5.4.6 y §5.8, con ids `wtl:schedule_only:shifted:<D>:5000x10` y `wtl:main:shifted:<D>:5000x10` (C-22). Las columnas 2000×25 de la tabla de interacción se conservan porque respaldan C-47.
- Nombres: "ILSM-full" es el rótulo de ILSMGWO en el código de v5, en las figuras y en el Apéndice B (generado, no editable aquí). Se define una vez (§3.3 y §4.4.3). En la prosa de §5.5 y en los pies se usa ILSMGWO. En las tablas de contrastes (§4.4.3) y en P2 se conserva ILSM-full porque identifica los datos de v5.
- W2/W3 en §2.3 se renombraron H2/H3 para coincidir con §1.3, §3 y §5.
- Resumen: se añadió "en desplazadas" a "con D = 50" (el id wtl:memory_total:shifted:50D:5000x10 es de esa suite).
- §6.1 W1: "perjudica a GWO con D alto" pasó a "perjudica con D alto" (C-10: la distancia sola pierde frente a GWO; la frase anterior atribuía la pérdida a GWO).
- Pendiente para el orquestador: C-51 dice "desfavorable con D >= 50", pero con D = 50 el grupo largo es 12/8/13 (casi parejo). §5.4.1 y el resumen usan solo los ejemplos D = 10 y D = 120; la contribución 2 de §1.4 repite "D >= 50" del claim.
- Declaración de no prerregistro y post hoc: en §4 queda en §4.5.1 y §4.7 (más el recordatorio de §4.5.3); la apertura y §4.1 remiten a §4.5 y §4.7. Las menciones de §1, §5.9 y §6.3 no se tocaron (fuera de §4).
- Apéndices: A = resultados completos por prueba; B = W/T/L por perfil de cada contraste (sus encabezados dicen "ILSM-full"); C = ablación por D y grupo (CEC2014, math, ingeniería). Remisiones corregidas en §5.1, §5.4 y §5.4.2.
- PENDIENTE abiertos sin id: prueba unitaria de equivarianza, texto de Tsai y Shi, pasajes de SHADE/L-SHADE sobre H, Cauchy y Lehmer, origen de la implementación de CEC2014 y sus dimensiones oficiales, criterio de selección de las funciones de la figura de convergencia, valores citables de las trazas, del W/T/L por D de la Tabla E2 y de los paneles de §5.7, claims para el grupo de óptimo no verificado y para la AUC ILSMGWO vs ILSM-noMem, validación del GWO contra código de referencia, URL, DOI, licencia y confirmación de autores.
