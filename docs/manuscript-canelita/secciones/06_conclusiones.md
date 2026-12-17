## 6. Conclusiones y trabajo futuro

Este estudio exploratorio y *post hoc* compara LCGWO con GWO con selección codiciosa bajo 10 <!-- L:design:profiles --> particiones E × P de un presupuesto de 50,000 <!-- L:design:nfe --> evaluaciones, con la prueba de suma de rangos de Wilcoxon sobre el valor final de 30 <!-- L:design:trials --> corridas por algoritmo. Por prueba, LCGWO gana más de las que pierde en funciones desplazadas y en CEC2014, y pierde más en math sin desplazar <!-- C:C-60, C-61, C-62 -->. La ventaja es más estrecha a nivel suite: solo 2 <!-- L:sl-sig:cec --> celdas de CEC2014 son significativas, y ninguna de math ni de desplazadas <!-- C:C-27 -->. Los resultados no se atribuyen a ningún componente de LCGWO.

### 6.1 Estado de cada debilidad e hipótesis

**Tabla {TAB:estado}. Estado de la motivación W1 y de las hipótesis de diseño H1 y H2. Alcance: suites desplazada, CEC2014, math e ingeniería, por D y partición E × P; análisis *post hoc*.**

| Motivación o hipótesis | Estado |
|---|---|
| W1: el término de distancia depende del origen | Argumento algebraico con lecturas consistentes en math (origen frente a fuera del origen) y en AP3; sin atribución causal, porque comparan a LCGWO completo con GWO, y sin prueba de trayectorias <!-- C:C-04, C-64, C-65, C-67 --> |
| H1: la fase de paso amplio depende del horizonte | No evaluada en este artículo; motivación de diseño de M2. Solo se describe la forma de la planificación <!-- C:C-13 --> |
| H2: los coeficientes de paso se adaptan al historial de éxitos | No evaluada en este artículo; motivación de diseño de M3 |
| Comparación LCGWO frente a GWO | Descrita por prueba y por D, con celdas de ventaja y de pérdida; a nivel suite, solo 2 <!-- L:sl-sig:cec --> celdas de CEC2014 <!-- C:C-60, C-61, C-62, C-63, C-27, C-29 --> |

**W1.** M1 se motivó con un argumento algebraico sobre cómo el término de distancia de GWO cambia ante una traslación (§3), sin comprobación con trayectorias, y los benchmarks con el óptimo cerca del centro favorecen al sesgo hacia él [kudela2022bias] <!-- C:C-04 -->. Con el óptimo en el origen y D ≥ 20, GWO gana la mayoría de las pruebas (con D = 120, 8/20/152 <!-- L:rs:d:origin:120D -->) <!-- C:C-64 -->; fuera del origen, LCGWO gana más de las que pierde con D ≤ 80 <!-- C:C-65 -->, y al desplazar las 8 <!-- L:rs:e2:functions --> funciones comunes el resultado de LCGWO mejora en 305 <!-- L:rs:e2:mejora --> de 480 <!-- L:rs:e2:cells --> celdas <!-- C:C-67 -->. Estas lecturas son consistentes con W1, sin ser soporte independiente (§5.1.3, §5.4), y no la prueban: cada comparación enfrenta a LCGWO completo con GWO.

**H1 y H2.** Son motivaciones de diseño de M2 y M3 y no se evaluaron aquí. La planificación de $a$ con exponente $\ln(t+1)$ mantiene $a > 1$ durante el 67 % <!-- L:sched-a-gt1-pct:10 --> de las épocas con $E = 10$ y el 92 % <!-- L:sched-a-gt1-pct:5000 --> con $E = 5000$, frente a la mitad con la planificación lineal <!-- C:C-13 -->. Eso describe la planificación, no su efecto en los resultados.

**Comparación LCGWO frente a GWO.** Por prueba, LCGWO gana más de las que pierde en desplazadas con D = 10 a 80 y en CEC2014 con los cinco D <!-- C:C-60, C-61 -->, pierde más en math sin desplazar con D ≥ 20 <!-- C:C-62 -->, y en ingeniería suma 115/44/51 <!-- L:rs:sum:eng --> con 6/4/11 <!-- L:rs:p:eng:5000x10 --> con 5000×10 <!-- C:C-63 -->. A nivel suite, la diferencia es significativa en 2 <!-- L:sl-sig:cec --> de 50 <!-- L:sl-cells:cec --> celdas de CEC2014 <!-- C:C-27 -->.

### 6.2 Contribuciones (*post hoc*)

La primera contribución es la comparación por prueba de LCGWO con GWO bajo diez particiones del presupuesto, por suite, D y perfil, con la prueba original del barrido y sin elegir los bloques favorables <!-- C:C-60, C-61, C-62, C-63 -->. La segunda es la lectura de math sin desplazar por grupo de óptimo, donde el grupo del óptimo coincide con el signo del conteo <!-- C:C-64, C-65 -->. La tercera es la lectura a nivel suite, con el problema como unidad, que reduce la diferencia a 2 de 50 celdas de CEC2014 y a ninguna de math ni de desplazadas <!-- C:C-27 -->. La cuarta es la lectura descriptiva con ECDF y AUC, que en desplazadas favorece a LCGWO en 33 <!-- L:auc-count:shifted:all:ilsm --> bloques y a GWO en 0 <!-- L:auc-count:shifted:all:gwo --> <!-- C:C-34 -->, y que en CEC2014 empata por la elección de objetivos <!-- C:C-35 -->. La quinta es AP3, la comparación de las mismas funciones sin desplazar y desplazadas <!-- C:C-67 -->. LCGWO es una variante no publicada que reúne el movimiento con distancia $\lvert L - x\rvert$, la planificación de $a$ con exponente $\ln(t+1)$ y una memoria de éxitos de un solo multiplicador de paso; ninguna de las tres piezas se presenta como propuesta nueva (§3).

### 6.3 Limitaciones principales

Las conclusiones valen para este diseño y no más allá. No hubo prerregistro: todas las pruebas son *post hoc*. No hay comparador del estado del arte, no se ajustó ningún algoritmo, y el GWO comparado es una reimplementación con selección codiciosa que no se validó contra el GWO canónico <!-- C:C-42 -->. No atribuimos la diferencia con GWO a ningún componente de LCGWO ni reclamamos novedad algorítmica. Las corridas comparten semillas, pero la prueba no las empareja: mantuvimos la prueba original del barrido. Holm corrige dentro de cada bloque y no entre los 4,440 <!-- L:rs:tests --> contrastes, y los conteos sumados sobre D y perfiles son resúmenes y no pruebas. La suite desplazada mide sesgo y no invarianza, depende de una sola semilla de desplazamiento, y con n = 11 <!-- L:sl-nmin:shifted --> problemas su suelo de significancia a nivel suite es 0.0586 <!-- L:sl-floor:shifted --> <!-- C:C-29 -->. En CEC2014 no seguimos el protocolo oficial y la AUC empata por los objetivos congelados, no por paridad <!-- C:C-35 -->. En ingeniería, la prueba compara el valor final penalizado por violación, sin regla de factibilidad primero, y RobotGripperProblem y SCPP pueden ser el mismo problema. El grupo de math con óptimo no verificado se reporta sin interpretar su calidad. AP3 es descriptiva y sus celdas no son independientes. No reportamos tiempos. El texto completo de Tsai y Shi 2024 [tsai2024corrections, PENDIENTE] sigue sin leerse, así que no afirmamos novedad en el término de distancia. El detalle está en §5.

### 6.4 Trabajo futuro derivado de las limitaciones

- **Sin estado del arte.** Comparar LCGWO con un algoritmo de la familia SHADE, por ejemplo L-SHADE [tanabe2014lshade], y con variantes de GWO con retroalimentación de búsquedas exitosas [luo2026searchstate], bajo el protocolo oficial de CEC2014 [liang2013cec2014] y con el presupuesto por dimensión que ese protocolo fija.
- **Atribución a componentes.** Un estudio que atribuya la diferencia con GWO a los tres cambios de LCGWO, con un diseño que lo planee desde el inicio y con sus propias hipótesis, necesario para probar o descartar H1 y H2.
- **Prueba que use las semillas compartidas.** Repetir la comparación con una prueba que aproveche las semillas compartidas y con números aleatorios comunes entre algoritmos, y reportar la sensibilidad de las conclusiones a la elección de prueba.
- **Potencia en desplazadas.** Añadir más funciones desplazadas por D hasta que el suelo $2/2^{n}$ multiplicado por el número de celdas quede por debajo de α; el $n$ mínimo sale de resolver esa desigualdad.
- **Sesgo sin invarianza.** Escribir la prueba unitaria de trayectorias idénticas con la caja trasladada y añadir una suite rotada además de desplazada, para medir invarianza y no solo sesgo [hansen2011invariance]. Separar el sesgo al origen del sesgo al centro con desplazamientos que muevan el óptimo respecto de uno y no del otro, y usar más de una semilla de desplazamiento.
- **Sin prerregistro.** Prerregistrar una réplica confirmatoria con el alcance observado aquí.
- **Ingeniería.** Repetir la comparación con una regla de factibilidad primero y aclarar si RobotGripperProblem y SCPP son el mismo problema.
- **Mecanismos.** Registrar trazas de diversidad y de distancia al óptimo por fase para fundamentar W1, H1 y H2 con datos de trayectorias.
- **AUC en CEC2014.** Recalcular la ECDF con objetivos adaptados al rango de error que alcanzan las corridas, para que las curvas se separen y el empate deje de depender de la elección de objetivos <!-- C:C-35 -->.
- **Tiempos.** Medir el costo por evaluación con un solo proceso y sin compilación JIT en la medida.
- **Citas pendientes.** Leer las ecuaciones de [tsai2024corrections, PENDIENTE] para fijar si sacar $C$ del término de distancia ya está publicado, y verificar el origen de los detalles de la memoria en [tanabe2013shade].

<!--
CLAIMS USADOS: C-04, C-13, C-27, C-29, C-34, C-35, C-42, C-60, C-61, C-62, C-63, C-64, C-65, C-67.
No se afirman: C-69, C-70 (suggested; no usados), C-66 (solo se menciona que se reporta sin interpretar).
H1 y H2: no evaluadas; W1: consistente, sin atribución causal. Techo de énfasis sin cambios: la zona D no introduce magnitudes que no estén en §5 (el 4,440 es rs:tests, conteo de pruebas).
PENDIENTES CREADOS: tsai2024corrections (PENDIENTE); confirmar con los usuarios la redacción "ILSMGWO es una variante no publicada".
PROPUESTAS DE NUEVOS CLAIMS: ninguna.
Correcciones del revisor (2026-12-16): H1-H2 y AP3 renombrados; W1 'sin ser soporte independiente (§5.1.3, §5.4)'; tanabe2013shade es verified.
-->
