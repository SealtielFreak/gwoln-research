## 1. Introducción

### 1.1 Contexto y problema

Muchos problemas de ingeniería y de análisis de datos se plantean como la minimización de una función continua, evaluada como caja negra, dentro de una caja de límites y con un número fijo de evaluaciones. El Grey Wolf Optimizer (GWO) [mirjalili2014gwo] <!-- C:C-01 --> es una de las metaheurísticas que se aplican a ese problema, y existen variantes de GWO con parámetros adaptativos [meidani2022adaptive; zamani2026egwo; luo2026searchstate]. En este artículo describimos a GWO sin su metáfora: mantiene una población, toma las tres mejores soluciones como guías, muestrea un punto alrededor de cada guía con un paso proporcional a la distancia y promedia los tres puntos.

Con un presupuesto fijo de evaluaciones, el mismo total admite muchas particiones entre el número de épocas $E$ y el tamaño de la población $P$. En este estudio el presupuesto es de 50,000 <!-- L:design:nfe --> evaluaciones, repartidas en 10 <!-- L:design:profiles --> particiones $E \times P$, desde 10×5000 hasta 5000×10. La planificación lineal del factor $a$ de GWO dedica la mitad de las épocas a la fase de paso amplio, sea cual sea $E$ <!-- C:C-13 -->, de modo que lo que significa esa mitad cambia con la partición. Además, los bancos de prueba con el óptimo en el centro del dominio favorecen a los algoritmos con sesgo hacia el centro [kudela2022bias] <!-- C:C-04 -->, por lo que evaluamos primero en funciones desplazadas.

El problema que motiva este trabajo es de atribución. Una variante de GWO que reúne varios cambios puede ganar o perder frente a GWO, y esa comparación global no dice cuál de los cambios es responsable ni bajo qué partición del presupuesto. La comparación de ILSMGWO con GWO que reportamos más adelante lo ilustra: ILSMGWO gana más pruebas que GWO en varias celdas por prueba y, a nivel suite, la diferencia solo es significativa en 2 <!-- L:sl-sig:cec --> de 50 <!-- L:sl-cells:cec --> celdas de CEC2014 <!-- C:C-27 -->. El GWO que usamos como base no es el canónico: tiene reemplazo codicioso uno a uno y horizonte $T = E - 1$ <!-- C:C-42 -->.

### 1.2 La propuesta

ILSMGWO es una variante no publicada de GWO con selección codiciosa que reúne tres cambios (§3): (M1) una distancia $\lvert L - x\rvert$ al guía, con el coeficiente $C$ como factor positivo fuera del valor absoluto; (M2) una planificación de $a$ de la familia de potencias con exponente $\ln(t+1)$, cuya forma depende del horizonte, que mantiene $a > 1$ durante el 67 % <!-- L:sched-a-gt1-pct:10 --> de las épocas con $E = 10$ y el 92 % <!-- L:sched-a-gt1-pct:5000 --> con $E = 5000$, frente a la mitad con la planificación lineal <!-- C:C-13 -->; y (M3) la regla de adaptación por historial de éxitos de SHADE [tanabe2013shade] aplicada a un único multiplicador de paso. M2 y M3 actúan sobre el mismo multiplicador, una en lazo abierto y otra en lazo cerrado. No presentamos ILSMGWO como una mejora establecida sobre GWO ni reclamamos novedad algorítmica: lo evaluamos con una ablación de un factor por paso para describir cómo cambia su diferencia con GWO al quitar cada componente.

### 1.3 Debilidades e hipótesis

W1 es una motivación algebraica de M1 y H2 y H3 son hipótesis de diseño; ninguna se declara como debilidad establecida de GWO. El detalle está en la §2.3.

- **W1.** M1 se motiva con un argumento algebraico: ante una traslación $o$ del problema, el término de distancia de GWO, $\lvert C\,L - x\rvert$, cambia en $(C-1)\,o$, y el de ILSMGWO, $\lvert L - x\rvert$, no cambia. Es una motivación de diseño que no se comprobó con trayectorias y que no afirmamos como propiedad demostrada (§3.6). La literatura aporta contexto sobre el sesgo al centro de los bancos de prueba [kudela2022bias] <!-- C:C-04 --> y sobre el desempeño de GWO según la distancia del óptimo al origen [niu2019defect]. W1 queda como argumento sin atribución causal.
- **H2.** La fase de paso amplio debería depender del horizonte. Es una hipótesis de diseño y no una debilidad declarada, porque las fuentes verificadas no tratan esa dependencia como limitación de GWO.
- **H3.** Los coeficientes de paso podrían adaptarse al historial de éxitos. Es también una hipótesis de diseño.

Los resultados de §5 se leen contra W1, H2 y H3 con su alcance, y los que incluyen a ILSMGWO no se usan como soporte de W1.

### 1.4 Contribuciones

Todas las contribuciones son *post hoc* y valen por suite, D y partición $E \times P$.

1. Una ablación de un factor por paso de ILSMGWO bajo 10 <!-- L:design:profiles --> particiones $E \times P$ de un presupuesto de 50,000 <!-- L:design:nfe --> evaluaciones, con 30 <!-- L:design:trials --> corridas pareadas por celda, sobre funciones desplazadas, CEC2014, math e ingeniería (§4, §5.4) <!-- C:C-11, C-17, C-18, C-47 -->.
2. El hallazgo de que, en funciones desplazadas, la variante sin memoria gana más pruebas de las que pierde frente a GWO con horizontes cortos e intermedios en todos los D, y con horizontes largos el resultado es mixto con D = 10 a 50 y desfavorable con D = 80 y 120 (§5.4.1) <!-- C:C-51 -->.
3. La memoria de éxitos de ILSMGWO mejora a la variante sin memoria con horizontes largos y la empeora con horizontes cortos en desplazadas con D ≥ 20 (§5.4.2, §5.4.3) <!-- C:C-17, C-18, C-47, C-19, C-20 -->. El mecanismo es una lectura sugerida <!-- C:C-21 -->.
4. La planificación de $a$ con exponente $\ln(t+1)$ casi no produce pérdidas y su efecto crece con D (§5.4.4) <!-- C:C-11, C-12 -->. La lectura por grupo de horizonte (§5.4.4) no muestra un efecto que crezca con $E$, y por eso no sostenemos que la ganancia provenga de prolongar la fase de paso amplio.
5. Una lectura de la comparación con GWO por alcance, con las lecturas por prueba, por celda y a nivel suite reportadas juntas, incluidas las dos lecturas de Friedman y de nivel suite sin elegir la favorable (§5.1, §5.2) <!-- C:C-23, C-24, C-25, C-27, C-30, C-32, C-33 -->.
6. La caracterización del cambio de distancia por sí solo, que ayuda con D bajo y perjudica con D alto, y de las funciones math con el óptimo en el origen, donde GWO gana con D alto, consistente con W1 sin atribuirle causa (§5.4.5, §5.1.3) <!-- C:C-10, C-05 -->.

**Lo que no afirmamos.**

- No hay comparación con el estado del arte ni con variantes cercanas de GWO, y ningún algoritmo se ajustó (§4.7).
- No reclamamos novedad algorítmica de ILSMGWO ni de ninguno de sus tres cambios, y no afirmamos que un componente explique la diferencia con GWO: la ablación de un factor por paso no incluye el brazo con la distancia de GWO más M2 y M3 (§5.9).
- No afirmamos novedad del movimiento con distancia $\lvert L - x\rvert$: el texto completo de Tsai y Shi [tsai2024corrections, PENDIENTE] no se ha leído (§2.2).
- No afirmamos significancia a nivel suite salvo en 2 <!-- L:sl-sig:cec --> de 50 <!-- L:sl-cells:cec --> celdas de CEC2014 <!-- C:C-27 -->. En desplazadas, con 11 <!-- L:sl-nmin:shifted --> problemas, el menor $p$ ajustado alcanzable es 0.0586 <!-- L:sl-floor:shifted -->, y ninguna celda puede ser significativa <!-- C:C-29 -->.
- No afirmamos que ILSMGWO mejore a GWO sin alcance, ni que sea la mejor configuración de su ablación: ILSM-noMem tiene el mejor rango medio de Friedman en 43 <!-- L:fr-first:shifted:ILSM-noMem --> de 60 <!-- L:fr-cells:shifted --> celdas de desplazadas, frente a 14 <!-- L:fr-first:shifted:ILSMGWO --> de ILSMGWO <!-- C:C-30 -->.
- El diseño no fue prerregistrado: todos los análisis de la comparación principal, la ablación y los análisis P1 a P3 son *post hoc* (§4.7).

### 1.5 Organización del artículo

La §2 presenta GWO, sus variantes cercanas y la debilidad W1 y las hipótesis H2 y H3. La §3 describe ILSMGWO. La §4 fija el diseño experimental: suites, presupuesto, algoritmos, métricas y plan estadístico. La §5 reporta los resultados por prueba, a nivel suite, en el tiempo y en la ablación, y discute su alcance y sus amenazas a la validez. La §6 resume las conclusiones y el trabajo futuro. La §7 declara la disponibilidad del código y los datos y el uso de IA generativa.

<!--
CLAIMS USADOS: C-01, C-04, C-05, C-10, C-11, C-12, C-13, C-17, C-18, C-19, C-20, C-21, C-23, C-24, C-25, C-27, C-29, C-30, C-32, C-33, C-42, C-47, C-51.
No se afirman: C-02, C-07, C-09 (pending); W1 va como argumento, sin claim afirmado.
PENDIENTES CREADOS:
- C-51 etiquetado en §5.4.1 (integración).
- tsai2024corrections sigue con PENDIENTE (pending en el log); niu2019defect ya es verified.
Gate 6: R-02 (sin novedad ni causa), R-07 (W1 como motivación algebraica, sin claim), R-08 (sin superlativo), R-04 (C-16 sin etiqueta; propuesto retracted).
PROPUESTAS DE NUEVOS CLAIMS: N-A (ver respuestas_review.md).
-->
