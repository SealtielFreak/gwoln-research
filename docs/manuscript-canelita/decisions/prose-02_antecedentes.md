SEPIA REVIEW — artículo científico en español (IEEE TEVC), ruta "any other prose" (professional-pass + style-pass §5, sin listas léxicas EN/ZH)
Loaded: professional-pass.md, style-pass.md (§2-3 no aplican al español; §5 ritmo), prose-pass.md (Español, A3), ADAPTACION.md
Model: author=Claude Sonnet version=unknown (subagentes Sonnet) executor=Claude Sonnet 5.5
Prose layer: author=none executor=none
Venue corpus: none — no se suministró corpus; se usa la línea base de prosa de artículo y el registro formal académico
Style scan: muletillas del español (prose-pass): sin racimos; "Por eso" como conector repetido; sin gerundios encadenados ni pasivas reflejas en serie.

Failed: #2 Densidad — los párrafos de §2.2 repiten fila por fila el contenido de la tabla de trabajos cercanos ("Mittal et al. cuestionan el reparto mitad y mitad..." frente a la fila de la tabla)
Failed: #8 Plantilla — "X et al. + verbo + resumen" recurrente en §2.2 (inherente a la tabla/prosa; se deja)
Failed: #3 Relevancia — "C-46 pendiente" (id interno) en texto lector; "en línea con el reencuadre de la tesis" (residuo de proceso)
Failed: #8 Conector — "Por eso" 6 veces en la sección; 2 en W2/W3 sin función
Edits aplicadas (4): borrar "C-46 pendiente"; borrar "en línea con el reencuadre de la tesis"; quitar "Por eso" en W2 y W3.
Control de compromisos: sin cambio en frases con <!-- C: --> ni <!-- L: -->; los números y sus comentarios no se tocaron.
Deferred: #2 duplicación tabla/párrafos de §2.2 — decidir si se elimina la prosa o la tabla — necesita humano
Deferred: #7 "Hueco" cierra con el reencuadre exploratorio; la frase "No hicimos una búsqueda sistemática" es compromiso, no se toca — necesita humano si se quiere reordenar
Protected: ninguno nuevo; PENDIENTE y claves intactos (niu2019defect, tsai2024corrections siguen PENDIENTE)
Passed: 1, 4, 5, 6, 7, 9, 10
Verdict: isolated hits → refactor (hecho, mínimo)
