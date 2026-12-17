SEPIA REVIEW — artículo científico en español (IEEE TEVC), ruta "any other prose" (professional-pass + style-pass §5, sin listas léxicas EN/ZH)
Loaded: professional-pass.md, style-pass.md (§2-3 no aplican al español; §5 ritmo), prose-pass.md (Español, A3), ADAPTACION.md
Model: author=Claude Sonnet version=unknown (subagentes Sonnet) executor=Claude Sonnet 5.5
Prose layer: author=none executor=none
Venue corpus: none — no se suministró corpus; se usa la línea base de prosa de artículo y el registro formal académico
Style scan: muletillas del español (prose-pass): sin racimos; "Por eso" como conector repetido; sin gerundios encadenados ni pasivas reflejas en serie.

Failed: #7 Residuo — "Esta derivación no lleva cifras y no se presenta como resultado experimental" (metacomentario; §3.6 lo dice ya)
Failed: #2 Densidad — "No es un resultado de este trabajo" tras "hipótesis de diseño (H2)", mismo aviso en §3.1 y M3; "en concreto" de relleno
Failed: #8 Plantilla — la salvedad "analítico, aritmética exacta, caja trasladada" se repite en §3.3, §3.6 (dos veces); se deja por ser salvedad de alcance
Edits aplicadas (3): borrar las dos frases metacomentario y "en concreto".
Control de compromisos: ninguna frase con <!-- C: --> ni <!-- L: --> se tocó (C-01, C-13, C-10, C-42 y los L:* intactos).
Deferred: #4 §3.7 "la constante por época es mayor por el muestreo de Cauchy..." se afirma sin medición y a la vez "no se hace ninguna afirmación de costo" — necesita humano (compromiso)
Deferred: #4 §3.6 "Los resultados de math con el óptimo en el origen reflejan el sesgo al origen de GWO" es causal firme; la sección 4 evitó importarla como resultado — necesita humano
Deferred: #6 el "Para traducir la metáfora" de la introducción repite §2.1; se dejó por ser apertura de sección
Protected: ecuaciones (1)-(9), pseudocódigo y tablas sin defectos de prosa; "PENDIENTE: ... \| curador" en la tabla de parámetros mezcla "Heredado de SHADE" con PENDIENTE (no editado)
Passed: 1, 3, 5, 6, 9, 10
Verdict: isolated hits → refactor (hecho, mínimo)
