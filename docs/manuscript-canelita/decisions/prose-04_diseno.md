SEPIA REVIEW — artículo científico en español (IEEE TEVC), ruta "any other prose" (professional-pass + style-pass §5, sin listas léxicas EN/ZH)
Loaded: professional-pass.md, style-pass.md (§2-3 no aplican al español; §5 ritmo), prose-pass.md (Español, A3), ADAPTACION.md
Model: author=Claude Sonnet version=unknown (subagentes Sonnet) executor=Claude Sonnet 5.5
Prose layer: author=none executor=none
Venue corpus: none — no se suministró corpus; se usa la línea base de prosa de artículo y el registro formal académico
Style scan: muletillas del español (prose-pass): sin racimos; "Por eso" como conector repetido; sin gerundios encadenados ni pasivas reflejas en serie.

Failed: #7/#2 Residuo y repetición — la declaración "sin prerregistro / post hoc" aparece en la apertura, §4.1, §4.5.1, §4.5.3 y §4.7; la "traducción de la metáfora" se repite en 4.4.1 (ya en §2.1 y §3)
Failed: #10 Fluidez — "Se usan `compare_final.py`" (concordancia); "Post hoc de Holm de ILSMGWO" confunde el nombre del test con la etiqueta *post hoc*
Failed: #6 Formato — viñetas con etiqueta en negrita en todas las subsecciones y 13 en §4.7 (contenedor convencional de Métodos; se deja)
Edits aplicadas (3): borrar la frase de la metáfora en 4.4.1; "Se usa"; "Como prueba posterior, Holm con ILSMGWO como control...".
Control de compromisos: sin cambios en frases con <!-- C: --> ni <!-- L: -->; C-29 y todos los L:* intactos.
Deferred: #7 §4.7 repite lo ya dicho en §4.3 (condiciones comunes, pareo, tiempos) y en la apertura; decidir si §4.7 se reduce a referencias — necesita humano
Deferred: #3 menciones a "la skill canelita" y "compare_final.py de la skill" en el texto del artículo — necesita humano (redacción de divulgación)
Protected: PENDIENTE de alfa, umbrales A12, objetivos P1, SO, versiones y repositorio siguen abiertos; las tablas {TAB:preguntas}, {TAB:suites}, {TAB:variantes}, {TAB:contrastes}, {TAB:parametros}, {TAB:niveles} no se leyeron en detalle de prosa
Passed: 1, 3, 4, 5, 8, 9
Verdict: isolated hits → refactor (hecho, mínimo)
