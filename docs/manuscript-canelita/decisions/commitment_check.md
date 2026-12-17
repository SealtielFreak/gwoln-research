# Commitment check: pasada de prosa (sepia) e integración

Verificador independiente. Método: diff frase por frase (difflib) de `decisions/prose_before/0[2-6]_*.md` frente a `decisions/integracion_before/0[2-6]_*.md` (sepia), y de `decisions/integracion_before/*.md` frente a `secciones/*.md` (integración). Se comparó la calificación, la negación, posibilidad frente a necesidad, cuantificadores, precisión, alcance, causalidad y énfasis. Las excepciones del orquestador no se cuentan como violaciones.

Bloques de cambio revisados: sepia 31 (02: 4, 03: 3, 04: 2, 05: 22, 06: 2); integración 102 (00: 3, 01: 8, 02: 7, 03: 15, 04: 26, 05: 35, 06: 6, 07: 2). Frases cambiadas examinadas: unas 150.

## Violaciones y acciones

| # | Archivo | Antes | Después | Tipo | Acción |
|---|---|---|---|---|---|
| 1 | 05_resultados §5.2 (sepia) | "El color del mapa no distingue el tamaño de la familia de cada suite ni el tamaño de efecto de cada celda, y no marca las victorias con efecto despreciable" | "El mapa tampoco marca las victorias con efecto despreciable" | Alcance y calificación perdidos (limitación de la figura) | REVERTIDO en `secciones/` |
| 2 | 05_resultados §5.2.3 math (sepia) | "El resultado no autoriza a decir que ILSMGWO y GWO son equivalentes en math." | frase borrada | Negación perdida (no significativo no es equivalencia) | REVERTIDO |
| 3 | 05_resultados §5.7 E2 (sepia) | "la diferencia ... crece de 0.856 frente a 0.526 con D = 10 a 0.503 frente a 0.023 con D = 120" | "crece con D" | Cuantificador: de dos extremos a una afirmación monótona. El ledger da diferencias 0.33, 0.45, 0.49, 0.58, 0.55, 0.48 para D = 10, 20, 30, 50, 80, 120: no es monótona | REVERTIDO (extremos con ids L) |

## Cambios revisados y aceptados (con razón)

Sepia:
- 02: se quita "C-46 pendiente" del texto: andamiaje; el verbo "se puede leer" conserva la calificación. Duda menor abajo.
- 02: "Por eso lo formulamos" a "Lo formulamos": quita un conector causal; reduce énfasis, no sube.
- 02: se quita "en línea con el reencuadre de la tesis": residuo de proceso.
- 03: se borran "No es un resultado de este trabajo" y "Esta derivación no lleva cifras...": el estatus queda en "hipótesis de diseño (H2)" y "argumento algebraico (§3.3)"; no hay afirmación nueva.
- 04: se borra la traducción de la metáfora de alfa, beta y delta; la integración la repone en §3.1 ("guías (§2.1)").
- 05 §5.1.3: se funde "dos contraejemplos" en uno; el C-06 (64/18/8 y 40/3/47) sigue en la misma subsección (línea de C-06 de la tabla math), sin pérdida.
- 05: se borra "La suite tiene 20 problemas": el 20 queda en el título de la Tabla wtl_eng (id L:count:problems:eng).
- 05 §5.2: se quita "(2 a su favor y 0 a favor de GWO)" de CEC2014: las cifras L siguen en otras frases de la subsección y en §5.9; "las dos celdas ... favorecen a ILSMGWO" conserva el alcance.
- 05 §5.3: se quitan dos cifras menores de AUC (0.003, -0.001); la "mayor diferencia" 0.016 y 0.007 se conserva, y el claim C-34 no las requiere.
- 05 §5.4/5.8: se quitan cifras L de frases de discusión (C-10, C-11, C-47); las mismas cifras están en §5.4 con los mismos claims.
- 05 §5.8: se borra la frase de C-16 "...; no hay una traza de diversidad que lo demuestre" de §5.5: la misma calificación sigue en §5.8 ("sin traza de diversidad que la pruebe", C-16) y C-16 no queda sin texto.
- 05 §5.7: se borra "El rango es relativo a los seis algoritmos": ya está en la frase final de §5.7.2 ("El rango es relativo a los seis algoritmos: cambiar el conjunto...") y en la limitación 2 de §5.9.
- 05 interacción: se reescribe como "La lectura de §5.4.6 es consistente con ... con E = 5000". Mantiene "consistente con"; el alcance 5000×10 queda en §5.4.6 (excepción del orquestador).
- 05 Friedman: "más celdas que ILSMGWO en las tres suites (43 de 60 frente a 14 en desplazadas)". Verdadero con 31/19 y 26/19 en CEC2014 y math; las cifras completas están en §5.2.2.
- 06: se borran "Ese es el resultado central" (baja el énfasis) y "W1 queda como argumento sin atribución causal" (queda en la tabla de estado).
- 04: "Post hoc de Holm" a "Como prueba posterior, Holm...": sin cambio de compromiso.

Integración:
- Todas las excepciones del orquestador verificadas y coherentes entre secciones: 5000×10 en §5.4.6 y §5.9; C-51 con "mixto con D = 10 a 50 y desfavorable con D = 80 y 120" (ledger: 16/5/12, 15/6/12, 15/6/12, 12/8/13 mixtos; 8/7/18 y 8/3/22 desfavorables; corto e intermedio con más victorias que derrotas en los 6 D); "reflejan" a "son consistentes con"; constante por época borrada; "en desplazadas" en el resumen; PENDIENTE resueltos con ledger (alfa 0.05, umbrales A12 0.06, 0.14, 0.21, 51 objetivos, AUC 0.02, versiones, 51 corridas y 10000·D de CEC2014).
- Se quitan marcas PENDIENTE de niu2019defect, tanabe2013shade, zhang2009jade, kudela2022bias, liang2013cec2014, wilcoxon1945, vargha2000a12, iman1980friedman, luo2026searchstate: `citation-log.csv` los da como verified. Siguen con PENDIENTE deb2000constraint, friedman1937 y tsai2024corrections (pending en el log).
- 05 nuevo "Con 2000×25 la planificación sin memoria no pierde todas las pruebas (7/3/1)": acota el alcance, no lo amplía. Etiquetado C-22.
- 05 §5.4.1: el nuevo párrafo cita las cifras del ledger y dice "no pruebas" (conteos). Etiquetado C-51.
- 06: "perjudica a GWO con D alto" a "perjudica con D alto". El original estaba invertido (el cambio de distancia sola pierde frente a GWO con D alto, 0/27/83 y 0/2/108), así que es una corrección. Sin objeto explícito queda ambiguo; ver dudas.
- 06: "dar ids de ledger al primer lugar" a "reportar el primer lugar de Friedman por perfil con cifras por celda"; "el n mínimo lo fija el asesor" a "sale de resolver esa desigualdad": andamiaje, sin cambio de compromiso.
- 04: "ECDF ... con `anytime_ecdf.py` de la skill, sin modificar" a "nuestros scripts de análisis, publicados con el código"; igual para `compare_final.py`: pasa de referencia interna a descripción para el lector. Se pierde "sin modificar"; aceptado porque era detalle del proceso. Ver dudas.
- 04: la declaración de que no hubo prerregistro se pasa de §4.0 a §4.5 y se resume en §4.0/4.1/4.7: sin pérdida (la frase completa sigue en §4.5).
- Las columnas "Claims" de las Tablas estado y recomendación pasan a comentarios `<!-- C: -->` por fila; los claims C-13 y C-25 y C-23 solo en tabla se mantienen.
- Pie de figuras ILSM-full a ILSMGWO (rotulado ILSM-full): consistencia de nombre, sin cambio de compromiso.

## Dudas (no aplicadas)

1. C-46 sigue "pending" en `claims-register.csv` (R14 y R15 no están en el log) y §2 ya no lo marca en el texto. Se conserva "se puede leer como" y no hay cita, así que no hay compromiso nuevo. Proponer: dejar el estado en el registro, no en el texto.
2. 06, "el cambio de distancia por sí solo perjudica con D alto": se podría escribir "perjudica a la variante" para evitar la ambigüedad del objeto. Es redacción, no compromiso.
3. 04: "sin modificar" de los scripts de la skill ya no aparece. Si el revisor exige trazabilidad de los scripts, añadir en el repositorio.
4. C-51 "gana ... en todos los D" con horizontes cortos e intermedios: con D = 80 y 120 en cortos (16/15/2, 12/19/2) hay más empates que victorias; "gana" es por más victorias que derrotas. Está dentro de la excepción decidida, pero conviene que el texto lo diga como "tiene más victorias que derrotas".

## Reversiones aplicadas

Tres, todas en `secciones/05_resultados.md` (violaciones 1 a 3). No se tocó ningún otro archivo salvo este.
