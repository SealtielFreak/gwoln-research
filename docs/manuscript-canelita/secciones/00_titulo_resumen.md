# LCGWO frente a GWO: estudio exploratorio bajo distintas particiones de un presupuesto fijo de evaluaciones

## Resumen

LCGWO es una variante no publicada del Grey Wolf Optimizer (GWO) con selección codiciosa, y la comparamos solo con GWO. El estudio es exploratorio y *post hoc*, sin novedad algorítmica reclamada ni comparación con el estado del arte. Con 50,000 <!-- L:design:nfe --> evaluaciones repartidas en 10 <!-- L:design:profiles --> particiones épocas × población y 30 <!-- L:design:trials --> corridas por algoritmo, usamos la prueba de suma de rangos de Wilcoxon sobre el valor final, bilateral, con Holm dentro de cada bloque suite × D × perfil (en ingeniería, dentro de cada perfil y de cada dimensión del problema) y α = 0.05 <!-- L:design:alpha -->. Como conteo (no una prueba) sobre D y perfiles, LCGWO gana, empata y pierde 437/80/143 <!-- L:rs:sum:shifted --> pruebas en desplazadas, 675/534/291 <!-- L:rs:sum:cec --> en CEC2014 y 687/477/906 <!-- L:rs:sum:math --> en math sin desplazar; por D, en desplazadas va de 100/5/5 <!-- L:rs:d:shifted:10D --> con D = 10 a 49/11/50 <!-- L:rs:d:shifted:120D --> con D = 120 <!-- C:C-60, C-61, C-62 -->. En math por grupo de óptimo, GWO gana más con el óptimo en el origen y D = 120 (8/20/152 <!-- L:rs:d:origin:120D -->), y LCGWO fuera del origen con D ≤ 80 (69/14/7 <!-- L:rs:d:off-origin:20D --> con D = 20) <!-- C:C-64, C-65 -->. En ingeniería suma 115/44/51 <!-- L:rs:sum:eng --> sobre 21 <!-- L:rs:problems:eng --> problemas <!-- C:C-63 -->. Con las 8 <!-- L:rs:e2:functions --> funciones comunes a ambas suites, el resultado mejora al desplazarlas en 305 <!-- L:rs:e2:mejora --> de 480 <!-- L:rs:e2:cells --> celdas <!-- C:C-67 -->. A nivel suite, con el problema como unidad, es significativa en solo 2 <!-- L:sl-sig:cec --> de 50 <!-- L:sl-cells:cec --> celdas de CEC2014 y en ninguna de las 60 <!-- L:sl-cells:math --> de math ni de las 60 <!-- L:sl-cells:shifted --> de desplazadas <!-- C:C-27 -->. Los resultados valen para este diseño y no atribuimos la diferencia a ningún componente.

**Palabras clave:** metaheurísticas, optimización continua, Grey Wolf Optimizer, presupuesto fijo de evaluaciones, prueba de suma de rangos de Wilcoxon, funciones desplazadas

<!--
CLAIMS USADOS: C-27, C-60, C-61, C-63, C-64, C-65, C-67.
PENDIENTES CREADOS: ninguno.
Alcance (2026-12-16): solo ILSMGWO frente a GWO con la prueba original del barrido; rs:sum:* se presenta como conteo y no como prueba; nivel suite (2/50, 0/60, 0/60) visible; sin estado del arte; exploratorio y post hoc. Emphasis máximo 4 (conteos por prueba, sin atribución).
PROPUESTAS DE NUEVOS CLAIMS: ninguna.
Correcciones del revisor (2026-12-16): se añade la suma de math (rs:sum:math, conteo), el Holm de ingeniería por perfil y dimensión; análisis renombrados AP1-AP3 y H1-H2.
-->
