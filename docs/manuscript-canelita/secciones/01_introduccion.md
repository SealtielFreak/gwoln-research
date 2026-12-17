## 1. Introducción

### 1.1 Contexto y problema

Muchos problemas de ingeniería y de análisis de datos se plantean como la minimización de una función continua, evaluada como caja negra, dentro de una caja de límites y con un número fijo de evaluaciones. El Grey Wolf Optimizer (GWO) [mirjalili2014gwo] <!-- C:C-01 --> es una de las metaheurísticas que se aplican a ese problema, y existen variantes de GWO con parámetros adaptativos [meidani2022adaptive; zamani2026egwo; luo2026searchstate]. En este artículo describimos a GWO sin su metáfora: mantiene una población, toma las tres mejores soluciones como guías, muestrea un punto alrededor de cada guía con un paso proporcional a la distancia y promedia los tres puntos.

Con un presupuesto fijo de evaluaciones, el mismo total admite muchas particiones entre el número de épocas $E$ y el tamaño de la población $P$. En este estudio el presupuesto es de 50,000 <!-- L:design:nfe --> evaluaciones, repartidas en 10 <!-- L:design:profiles --> particiones $E \times P$, desde 10×5000 hasta 5000×10. La planificación lineal del factor $a$ de GWO dedica la mitad de las épocas a la fase de paso amplio, sea cual sea $E$ <!-- C:C-13 -->, de modo que lo que significa esa mitad cambia con la partición. Además, los bancos de prueba con el óptimo en el centro del dominio favorecen a los algoritmos con sesgo hacia el centro [kudela2022bias] <!-- C:C-04 -->, por lo que reportamos primero los resultados en funciones desplazadas.

La pregunta de este artículo es descriptiva: cómo se comparan LCGWO y GWO, prueba por prueba y por suite, cuando el mismo presupuesto se parte de diez maneras. El GWO que usamos como base no es el canónico: tiene reemplazo codicioso uno a uno y horizonte $T = E - 1$ <!-- C:C-42 -->.

### 1.2 La propuesta

LCGWO es una variante no publicada de GWO con selección codiciosa que reúne tres cambios (§3): (M1) una distancia $\lvert L - x\rvert$ al guía, con el coeficiente $C$ como factor positivo fuera del valor absoluto; (M2) una planificación de $a$ de la familia de potencias con exponente $\ln(t+1)$, cuya forma depende del horizonte, que mantiene $a > 1$ durante el 67 % <!-- L:sched-a-gt1-pct:10 --> de las épocas con $E = 10$ y el 92 % <!-- L:sched-a-gt1-pct:5000 --> con $E = 5000$, frente a la mitad con la planificación lineal <!-- C:C-13 -->; y (M3) la regla de adaptación por historial de éxitos de SHADE [tanabe2013shade] aplicada a un único multiplicador de paso. Describimos los tres cambios sin atribuirles efecto alguno en los resultados. No presentamos LCGWO como una mejora establecida sobre GWO ni reclamamos novedad algorítmica: lo comparamos con GWO bajo un mismo presupuesto y describimos dónde la diferencia favorece a cada uno.

### 1.3 Motivación de diseño

W1 es una motivación algebraica de M1, y H1 y H2 son motivaciones de diseño de M2 y M3. Ninguna se evalúa como tal en este artículo ni se declara como debilidad establecida de GWO. El detalle está en la §2.3.

- **W1.** M1 se motiva con un argumento algebraico: ante una traslación $o$ del problema, el término de distancia de GWO, $\lvert C\,L - x\rvert$, cambia en $(C-1)\,o$, y el de LCGWO, $\lvert L - x\rvert$, no cambia. Es una motivación de diseño que no se comprobó con trayectorias y que no afirmamos como propiedad demostrada (§3.6). La literatura aporta contexto sobre el sesgo al centro de los bancos de prueba [kudela2022bias] <!-- C:C-04 --> y sobre el desempeño de GWO según la distancia del óptimo al origen [niu2019defect]. En §5 comparamos las funciones con el óptimo en el origen con las que lo tienen fuera de él y las mismas funciones sin desplazar y desplazadas; esas lecturas son consistentes con W1, sin ser soporte independiente (§5.1.3, §5.4), porque comparan a LCGWO completo con GWO.
- **H1.** La fase de paso amplio debería depender del horizonte. Es una motivación de diseño de M2, no probada aquí, y no una debilidad declarada, porque las fuentes verificadas no tratan esa dependencia como limitación de GWO.
- **H2.** Los coeficientes de paso podrían adaptarse al historial de éxitos. Es una motivación de diseño de M3, no probada aquí.

### 1.4 Contribuciones

Todas las contribuciones son *post hoc* y valen por suite, D y partición $E \times P$. La prueba es la de suma de rangos de Wilcoxon (Mann-Whitney U), bilateral, sobre el valor final de las 30 <!-- L:design:trials --> corridas de cada algoritmo, con Holm dentro de cada bloque suite × D × perfil (en ingeniería, dentro de cada perfil y de cada dimensión del problema) y α = 0.05 <!-- L:design:alpha -->.

1. Una comparación de LCGWO con GWO por prueba, bajo 10 <!-- L:design:profiles --> particiones $E \times P$ de un presupuesto de 50,000 <!-- L:design:nfe --> evaluaciones, sobre funciones desplazadas, CEC2014, math sin desplazar e ingeniería (§4, §5.1). Como conteo sobre todos los D y perfiles, no como prueba, LCGWO gana, empata y pierde 437/80/143 <!-- L:rs:sum:shifted --> pruebas en desplazadas, 675/534/291 <!-- L:rs:sum:cec --> en CEC2014 y 115/44/51 <!-- L:rs:sum:eng --> en ingeniería (21 <!-- L:rs:problems:eng --> problemas), y pierde en math con 687/477/906 <!-- L:rs:sum:math --> <!-- C:C-60, C-61, C-62, C-63 -->. Los conteos por D están en la §5.1.
2. La lectura de math sin desplazar por grupo de óptimo: con el óptimo en el origen, GWO gana la mayoría de las pruebas con D ≥ 20 (con D = 120, 8/20/152 <!-- L:rs:d:origin:120D -->); fuera del origen, LCGWO gana más de las que pierde con D ≤ 80 y queda parejo con D = 120 (40/7/43 <!-- L:rs:d:off-origin:120D -->) <!-- C:C-64, C-65 -->. Es consistente con W1, sin ser soporte independiente (§5.1.3, §5.4).
3. La lectura a nivel suite, con el problema como unidad, la mediana por problema y Holm por suite: la diferencia es significativa en 2 <!-- L:sl-sig:cec --> de 50 <!-- L:sl-cells:cec --> celdas de CEC2014 y en ninguna de las 60 <!-- L:sl-cells:math --> de math ni de las 60 <!-- L:sl-cells:shifted --> de desplazadas <!-- C:C-27 -->. En desplazadas, con 11 <!-- L:sl-nmin:shifted --> problemas, el menor $p$ ajustado alcanzable es 0.0586 <!-- L:sl-floor:shifted -->, así que ninguna celda puede ser significativa <!-- C:C-29 -->.
4. Una lectura descriptiva del desempeño en el tiempo con la ECDF y su área (AUC): en desplazadas, LCGWO supera a GWO por más del umbral de empate en 33 <!-- L:auc-count:shifted:all:ilsm --> bloques y GWO en 0 <!-- L:auc-count:shifted:all:gwo --> <!-- C:C-34 -->; en CEC2014 los 50 <!-- L:auc-count:cec:all:tie --> bloques empatan, y el empate refleja la elección de objetivos y no paridad <!-- C:C-35 -->.
5. La comparación de las mismas funciones sin desplazar y desplazadas (AP3): con las 8 <!-- L:rs:e2:functions --> funciones presentes en ambas suites, el resultado de LCGWO frente a GWO mejora en 305 <!-- L:rs:e2:mejora --> de 480 <!-- L:rs:e2:cells --> celdas, queda igual en 173 <!-- L:rs:e2:igual --> y empeora en 2 <!-- L:rs:e2:empeora --> <!-- C:C-67 -->. Es descriptiva y sus celdas no son independientes.

**Lo que no afirmamos.**

- No hay comparación con el estado del arte ni con variantes cercanas de GWO, y ningún algoritmo se ajustó (§4).
- No reclamamos novedad algorítmica de LCGWO ni de ninguno de sus tres cambios, y no atribuimos la diferencia con GWO a ningún componente: el estudio compara LCGWO completo con GWO.
- No afirmamos novedad del movimiento con distancia $\lvert L - x\rvert$: el texto completo de Tsai y Shi [tsai2024corrections, PENDIENTE] no se ha leído (§2.2).
- A nivel suite, la diferencia casi nunca es significativa: solo en 2 <!-- L:sl-sig:cec --> de 50 <!-- L:sl-cells:cec --> celdas de CEC2014 y en ninguna de math ni de desplazadas <!-- C:C-27 -->.
- No afirmamos que LCGWO mejore a GWO sin alcance: gana más pruebas en desplazadas y CEC2014, y pierde más en math sin desplazar y en ingeniería con 5000×10 (6/4/11 <!-- L:rs:p:eng:5000x10 -->) <!-- C:C-62, C-63 -->.
- El diseño no fue prerregistrado: todos los análisis son *post hoc* (§4).
- Las corridas de ambos algoritmos comparten semillas (1000-1029 <!-- L:design:seeds -->), pero la prueba, que es la original del barrido, no las empareja. Mantenerla es una decisión que consta entre las amenazas a la validez (§4.7 y §5.7).

### 1.5 Organización del artículo

La §2 presenta GWO, sus variantes cercanas y la motivación W1, H1 y H2. La §3 describe LCGWO. La §4 fija el diseño experimental: suites, presupuesto, algoritmos, métricas y plan estadístico. La §5 reporta los resultados por prueba, a nivel suite, en el tiempo y en AP3, y discute su alcance y sus amenazas a la validez. La §6 resume las conclusiones y el trabajo futuro. La sección de disponibilidad declara la disponibilidad del código y los datos y el uso de IA generativa.

<!--
CLAIMS USADOS: C-01, C-04, C-13, C-27, C-29, C-34, C-35, C-42, C-60, C-61, C-62, C-63, C-64, C-65, C-67.
No se afirman: C-69, C-70 (suggested; no usados aquí). W1/H1/H2 como motivación de diseño, sin claim afirmado.
PENDIENTES CREADOS: tsai2024corrections sigue con PENDIENTE (texto completo sin leer). niu2019defect es verified.
Alcance (2026-12-16): solo ILSMGWO frente a GWO de v4 con la prueba original; sin atribución a componentes; techo de énfasis sin cambios (nivel 3 en resultados, 4 en interpretación de W1 con "consistente con"); el nivel suite (2/50, 0/60, 0/60) está en la contribución 3 y en "Lo que no afirmamos".
PROPUESTAS DE NUEVOS CLAIMS: ninguna.
Correcciones del revisor (2026-12-16): análisis renombrados AP1-AP3 y H1-H2; Holm de ingeniería por perfil y dimensión; W1 como 'consistente, sin ser soporte independiente (§5.1.3, §5.4)'.
-->
