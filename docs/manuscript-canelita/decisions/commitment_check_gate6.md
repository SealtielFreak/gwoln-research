# Control de compromisos: ronda del Gate 6 y limpieza posterior

- **Fecha:** 2026-12-15.
- **Rol:** verificador independiente (no hizo las ediciones).
- **Regla aplicada:** tabla "Commitment check after every edit" de `.claude/skills/canelita/references/prose-pass.md` (calificación, negación, posibilidad/necesidad, cuantificadores, precisión, alcance, causalidad, nivel de énfasis).
- **Método:** `difflib.SequenceMatcher` sobre frases (párrafos divididos en frases; filas de tabla y encabezados como unidad) entre `decisions/review_before/0*.md` y `secciones/0*.md`.
- **Fuentes de decisión:** `review.md` (R-xx), `respuestas_review.md`, `posteval.md`, `claims-register.csv` (C-16 retracted; C-56 a C-59 nuevos).

## Resultado

- 140 bloques de cambio (237 frases o líneas antes, 291 después). Se revisaron todos.
- Bloques que tocan compromiso (número, calificación, alcance, causalidad, etiqueta C/L): unos 75. El resto es renombre de código a cursiva, N a P, notas de cierre y rutas.
- **(a) Justificados:** todos salvo dos frases.
- **(b) Violaciones:** 2 (alcance), revertidas.
- **Dudas:** 4 (abajo).
- Ningún claim pending o retracted queda con etiqueta `<!-- C: -->` ni citado por id en el texto. Los 16 ids pending, retracted o rechazados (C-02, 03, 07, 08, 09, 16, 31, 37, 38, 39, 40, 41, 43, 44, 45, 46) no aparecen como etiqueta. Las afirmaciones de C-02, C-07 y C-46 quedan reescritas como "motivación algebraica" o "argumento de diseño"; C-38, C-39 y C-09 no se afirman (H y la Cauchy quedan "PENDIENTE de atribución"; Luo solo por su resumen).

## Cambios justificados (resumen por R-xx o registro)

| Zona | Cambio | Justificación |
| --- | --- | --- |
| Resumen | Frase 1 pasa a describir el diseño (sin "depende del origen"); "no se reclama novedad"; "gana" a "gana más pruebas de las que pierde"; ILSM-full = ILSMGWO; "ninguna de las 60 de math ni de desplazadas"; se quita C-30 | R-02, R-03, R-07, R-12, R-23; C-27 ya cubre math 0/60 |
| Resumen | Se añaden 431/90/139 (C-23) y 676/532/292 (C-24), rotulados "conteo, no una prueba" | posteval §4; ver duda D-2 |
| §1.2, §1.3, §1.4, §2.3, §3.1, §3.3, §3.5, §3.6, §6.1 | W1 y equivarianza: de "propiedad" a "motivación algebraica, sin comprobación"; "valdría" en lugar de "vale"; "el argumento indica" | R-07 (C-02, C-07 pending) |
| §2.2, §2.3, §3.2, §3.3, §4.4.4 | L-SHADE solo por título; JADE sin historial de éxitos; H y Cauchy "PENDIENTE de atribución"; Luo solo por su resumen; se quita la equivalencia con PSO | R-09, R-07 (C-46, C-38, C-39) |
| §3.3 | "sobre la recta" a "caja alineada con los ejes"; se quita "Por separado, este cambio no basta" (pasa a §5.4.5) | R-20, R-32 |
| §3.4 | Pseudocódigo: `mejoras` antes de reemplazar al padre; N a P | R-10, R-22 |
| §3.6 | "equivariante y por tanto escalamiento" a dos propiedades separadas | R-21 |
| §4 | Brazo de ablación 5 con ILSM-full = ILSMGWO; D = 20 fuera del protocolo; pareo parcial declarado; conteos W/T/L sin corrección; ERT y presupuesto fijo no analizados; A12 en S1 | R-14, R-15, R-23, R-24, objeción 3 |
| §5 intro, §5.1 a §5.4 | Convención de conteos; "(conteo por D, no prueba)"; "desaparece" a "se reduce"; "gran mayoría" a "más pruebas de las que pierde"; "queda último" a "quinto de seis" con p post hoc 7.61e-05; se borra "patrón por función y no ruido"; se borra "contribución central" | R-05, R-12, R-31, R-33, R-35 |
| §5.3.1 | AUC: ILSM-noMem supera a ILSMGWO en 200×250 con D = 20, 30 y 50; signo se invierte con 5000×10 | R-13 y C-58 |
| §5.4.1 | `schedule_only` pierde con largos y D alto en CEC2014 y math (ids `wtl-grp`) | R-13 y C-57 (con la corrección V-1) |
| §5.4.2 | Memoria gana también con cortos en math con D = 80 y 120 | R-05 y C-59 |
| §5.4.4 | Lectura por grupo de horizonte; la planificación pesa menos con largos y no se invierte | R-04 y C-56; C-16 retracted |
| §5.5, §5.7 | Trazas "observación visual", sin mecanismo; C-21 sin sustento de trazas | R-17, R-18 |
| §5.8 | H2 sin apoyo en la lectura por grupo; H3 "consistente con", no "válida"; tabla renombrada "La evidencia favorece o no"; excepciones de `main` con ids; fila de Friedman separada de Wilcoxon (C-18 y C-33, con alcance "5000×10, tres suites" igual al del registro: 6/6, 5/5, 6/6) | R-04, R-11, R-12, R-30 |
| §5.8 | "La memoria no se paga en promedio" a "ILSMGWO no queda primero por rango medio en la mayoría de las celdas de las tres suites" (C-30: 19/50, 14/60 y 19/60, todas por debajo de la mitad) | R-11; el nuevo texto es exacto frente a C-30 |
| §5.9 | Sin GWO canónico ni comparador; ablación no factorial y sin el brazo GWO + M2 + M3; una sola semilla de desplazamiento; sin A12 del post hoc; ERT no analizado | R-01, R-02, R-16, R-19, objeciones 1 a 3 |
| §6 | Apertura, §6.1, §6.2 y §6.3 con alcance ("desplazadas con D ≥ 20"; "solo se justifica" y "explica" fuera; "demostrada" a "descrita" en la comparación global); §6.4 propone sensibilidad no pareada | R-02, R-05, R-07, R-08, R-12, R-30 |
| §7 | GWO cmenlab "codicioso, no canónico"; hardware con etiqueta S (conteo de entorno); "los autores deben verificar" a declaración PENDIENTE | R-26 a R-28 |

Verificaciones de coherencia con el registro: las cifras nuevas de C-56 a C-59 coinciden con los `wtl-grp` citados; el alcance de C-33 coincide con el texto; C-18 coincide con "desplazadas con D ≥ 20".

## Violaciones (b) y reversiones aplicadas

### V-1. §5.4.1, sobregeneralización de alcance de C-57 (revertida)

- **Antes de la corrección (versión del Gate 6):** "La ventaja de ILSM-noMem sobre GWO es, por tanto, un resultado de desplazadas y no se extiende a CEC2014 ni a math <!-- C:C-57 -->" y, al abrir el párrafo, "Fuera de desplazadas, *schedule_only* también pierde."
- **Problema (alcance y cuantificador):** las cifras que el texto cita son de horizontes largos (CEC2014 con D = 50 y 100) y de math con D = 50 y 120. Los mismos ids `wtl-grp:schedule_only` muestran que en CEC2014 gana con cortos e intermedios en todos los D (por ejemplo 44/45/1 y 52/62/6 con D = 10; 76/27/17 con D = 100 en intermedios) y en math con D = 10 a 30 (por ejemplo 29/78/1). Decir que la ventaja "no se extiende a CEC2014 ni a math" contradice esas cifras. Ningún R-xx pide esa generalización; la cláusula final de C-57 ("la ventaja ... es de desplazadas") excede sus propios `evidence_locator`.
- **Aplicado:**
  - "Fuera de desplazadas, *schedule_only* también pierde, pero solo con D alto."
  - "Con horizontes largos, la ventaja de ILSM-noMem sobre GWO es, por tanto, un resultado de desplazadas: no se observa en CEC2014 con D = 50 y 100 ni en math con D = 50 y 120 <!-- C:C-57 -->."
- **Pendiente para el orquestador:** reescribir la cláusula final de C-57 en el registro con ese alcance. Esta tarea no modifica el registro.

## Dudas (propuestas, sin aplicar)

- **D-1. §6.1, palabras de estado de `posteval.md` §2 ausentes.** `posteval.md` registra tres cambios (H2: "Se observa un efecto de la planificación por D"; H3: "el mecanismo es consistente con los datos, no contrastado"; interacción: "Es consistente con los datos, sin prueba formal"). El archivo actual conserva "Efecto de la planificación demostrado por D", "mecanismo sugerido" y "Sugerida, sin prueba formal"; `posteval_before/06` es idéntico al actual. Las palabras actuales son compatibles con el registro (C-11, C-12 demonstrated; C-21 y C-22 suggested), así que no es una violación. Propuesta: aplicar los tres cambios de `posteval.md` o corregir su log, para que el log y el texto coincidan.
- **D-2. Resumen: sumas globales 431/90/139 y 676/532/292.**
  - Están rotuladas "conteo, no una prueba", llevan ids L y el registro marca C-23 con alcance "por D sumando perfiles". La suma sobre todos los D es una agregación nueva fuera de ese alcance.
  - Solo se reportan las dos suites donde ILSMGWO gana; la suma de math (donde GWO gana con D ≥ 50) no aparece, y eso sesga la lectura. Propuesta: añadir la suma de math con id L, o quitar las dos sumas del resumen y dejar la frase de 2/50 celdas; y ampliar el alcance de C-23 y C-24 a "todos los D".
  - Nota técnica: `check_ledger.py` da PASS con los ids `wtl-sum:main:*:all`; no pude localizarlos como entrada propia en `claims_ledger_canelita.json` (solo `unp-wtl-sum:*`), así que conviene confirmar su fuente.
- **D-3. §6.1: "La ventaja de ILSMGWO sobre GWO es más estrecha ... porque a nivel suite solo 2 celdas ...".** Se añadió un "porque" que no estaba. Es una justificación descriptiva respaldada por C-27, no causal de mecanismo, y no se revirtió. Si se prefiere la regla estricta de causalidad, cambiar "porque" por "pues" no cambia nada; mejor: "y a nivel suite solo 2 ...".
- **D-4. §5.4.4 y §5.8: "Esa gradación no es la que esperaríamos si ...".** Es una inferencia de expectativa para sostener la retracción de C-16, respaldada por C-56 y por los ids `sched-a-gt1-pct`. Aceptada por R-04, pero depende de una expectativa no contrastada; el texto ya declara que "no hay traza de diversidad".

## QA

- `.venv/bin/python docs/manuscript-canelita/qa/check_ledger.py`: PASS (257 etiquetas de claim, 742 citas de ledger) después de las dos reversiones de V-1.
- Copia de seguridad: no se creó; el cambio es de dos frases en `secciones/05_resultados.md` (§5.4.1).
