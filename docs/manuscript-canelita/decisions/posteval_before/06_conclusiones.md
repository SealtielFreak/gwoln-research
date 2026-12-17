## 6. Conclusiones y trabajo futuro

Un estudio exploratorio y *post hoc* de ILSMGWO frente a GWO con selección codiciosa, con ablación de un factor por paso bajo 10 <!-- L:design:profiles --> particiones E × P de un presupuesto de 50,000 <!-- L:design:nfe --> evaluaciones, describe cómo el efecto de cada componente cambia con la partición y con D en estas suites. La ventaja de ILSMGWO sobre GWO es más estrecha de lo que sugiere la comparación por prueba, porque a nivel suite solo 2 <!-- L:sl-sig:cec --> celdas de CEC2014 son significativas <!-- C:C-27 -->. En desplazadas con D ≥ 20, la memoria, que distingue a la propuesta de su variante más simple, gana a la variante sin memoria con horizontes largos y pierde con cortos <!-- C:C-17, C-18 -->; en math con D alto la memoria gana también con cortos (§5.4.2).

### 6.1 Estado de cada debilidad e hipótesis

**Tabla {TAB:estado}. Estado de la debilidad W1 y de las hipótesis H2 y H3 tras la ablación. Alcance: suites desplazada, CEC2014 y math, por D y partición E × P; análisis *post hoc*.**

| Debilidad o hipótesis | Estado |
|---|---|
| W1: el término de distancia depende del origen | Argumento algebraico con apoyo consistente; sin atribución causal y sin prueba de trayectorias <!-- C:C-04, C-05, C-06, C-10, C-48 --> |
| H2: la fase de paso amplio depende del horizonte | Efecto de la planificación demostrado por D (casi sin pérdidas, crece con D); por grupo de horizonte es menor con horizontes largos, lo que no apoya el mecanismo de prolongar $a > 1$ <!-- C:C-11, C-12, C-13, C-22 --> |
| H3: los coeficientes de paso se adaptan al historial de éxitos | Consistente con horizontes largos y no con cortos en desplazadas con D ≥ 20; en math con D alto la memoria gana también con cortos; mecanismo sugerido <!-- C:C-17, C-18, C-19, C-20, C-21, C-47 --> |
| Interacción entre planificación y memoria | Sugerida, sin prueba formal <!-- C:C-22 --> |
| Comparación global ILSMGWO frente a GWO | Descrita por prueba y por celda, con celdas de ventaja y de pérdida; a nivel suite, solo 2 <!-- L:sl-sig:cec --> celdas de CEC2014 <!-- C:C-23, C-24, C-25, C-26, C-27, C-29, C-30, C-32, C-33 --> |

**W1.** M1 se motivó con un argumento algebraico sobre cómo el término de distancia de GWO cambia ante una traslación (§3.3), sin comprobación con trayectorias, y los benchmarks con el óptimo cerca del centro favorecen al sesgo hacia él [kudela2022bias] <!-- C:C-04 -->. Nuestros datos son consistentes con W1: GWO gana donde el óptimo está en el origen con D alto <!-- C:C-05 -->, ILSMGWO gana fuera del origen con D bajo <!-- C:C-06 -->, y al desplazar las mismas funciones el resultado de ILSMGWO mejora <!-- C:C-48 -->. No es soporte independiente, porque esas comparaciones incluyen a la propuesta, y el cambio de distancia por sí solo perjudica con D alto <!-- C:C-10 -->.

**H2.** La planificación con exponente $\ln(t+1)$ casi no produce pérdidas y su efecto crece con D <!-- C:C-11 --><!-- C:C-12 -->. Por grupo de horizonte, su efecto es menor con horizontes largos y no se invierte (§5.4.4), así que no sostenemos que la ganancia provenga de mantener $a > 1$ durante más épocas. No basta sola: con E = 5000 pierde frente a GWO en desplazadas <!-- C:C-22 -->.

**H3.** La memoria mejora a la variante sin memoria con horizontes largos <!-- C:C-17 --><!-- C:C-47 --> y la empeora con horizontes cortos en desplazadas con D ≥ 20 <!-- C:C-18 -->; en math con D alto la mejora también con cortos (§5.4.2). El aprendizaje de $M_f$ aporta frente al muestreo sin aprendizaje <!-- C:C-20 -->, y el ruido del muestreo Cauchy sin aprendizaje perjudica <!-- C:C-19 -->. El balance entre ambos es consistente con el efecto neto observado <!-- C:C-21 -->.

**Comparación global.** ILSMGWO gana más pruebas que GWO en desplazadas con D bajo y en CEC2014 <!-- C:C-23 --><!-- C:C-24 -->, pierde en math con el óptimo en el origen y D alto <!-- C:C-05 --> y cambia de signo con el perfil en ingeniería <!-- C:C-26 -->. A nivel suite, la diferencia es significativa en 2 <!-- L:sl-sig:cec --> de 50 <!-- L:sl-cells:cec --> celdas de CEC2014 <!-- C:C-27 -->. ILSM-noMem tiene el mejor rango medio de Friedman en más celdas que ILSMGWO en las tres suites <!-- C:C-30 -->, y ILSMGWO nunca es significativamente peor que ILSM-noMem <!-- C:C-33 -->.

### 6.2 Contribuciones (*post hoc*)

La primera contribución es la ablación por partición del presupuesto: un estudio de un factor por paso sobre las suites desplazada, CEC2014, math e ingeniería que muestra cómo cambia la diferencia con GWO al quitar cada componente de ILSMGWO y en qué horizonte <!-- C:C-11 --><!-- C:C-17 --><!-- C:C-18 --><!-- C:C-47 -->. La segunda es la lectura por alcance de la comparación con GWO: por prueba, por celda y a nivel suite, con las dos lecturas del post hoc de Friedman y del nivel suite reportadas juntas, sin elegir la favorable <!-- C:C-27 --><!-- C:C-32 -->. La tercera es el hallazgo de que, en desplazadas con D ≥ 20, la memoria de éxitos de ILSMGWO gana a la variante sin memoria con horizontes largos y pierde con cortos <!-- C:C-17 --><!-- C:C-18 -->; en math con D alto no ocurre así con cortos (§5.4.2). ILSMGWO es una variante no publicada que reúne el movimiento con distancia $\lvert L - x\rvert$, la planificación de $a$ con exponente $\ln(t+1)$ y una memoria de éxitos de un solo multiplicador de paso; ninguna de las tres piezas se presenta como propuesta nueva sin su alcance (§3).

### 6.3 Limitaciones principales

Las conclusiones valen para este diseño y no más allá. No hubo prerregistro: todas las pruebas son *post hoc*. No hay comparador del estado del arte, no se ajustó ningún algoritmo, el GWO comparado es una reimplementación con selección codiciosa que no se validó contra el GWO canónico <!-- C:C-42 -->, y la ablación no tiene el brazo con la distancia de GWO más M2 y M3, así que no reclamamos novedad algorítmica ni atribuimos a un componente la diferencia con GWO. La suite desplazada mide sesgo y no invarianza, depende de una sola semilla de desplazamiento, y con n = 11 <!-- L:sl-nmin:shifted --> problemas su suelo de significancia a nivel suite es 0.0586 <!-- L:sl-floor:shifted --> <!-- C:C-29 -->. En CEC2014 no seguimos el protocolo oficial y la AUC empata por los objetivos congelados, no por paridad <!-- C:C-35 -->. La población inicial es compartida y los números aleatorios no. E2 es descriptiva y sus celdas no son independientes. No reportamos tiempos. El texto completo de Tsai y Shi 2024 [tsai2024corrections, PENDIENTE] sigue sin leerse, así que no afirmamos novedad en el término de distancia. El detalle está en §5.9.

### 6.4 Trabajo futuro derivado de las limitaciones

- **Sin estado del arte.** Comparar ILSMGWO con un algoritmo de la familia SHADE, por ejemplo L-SHADE [tanabe2014lshade], y con variantes de GWO con retroalimentación de búsquedas exitosas [luo2026searchstate], bajo el protocolo oficial de CEC2014 [liang2013cec2014] y con el presupuesto por dimensión que ese protocolo fija.
- **Sin ajuste y memoria condicionada al horizonte.** Estudiar la sensibilidad de la memoria a $H$ (6 <!-- L:design:memory-H --> en este estudio) y a la escala de Cauchy, y comprobar si un $H$ distinto cambia el resultado con horizontes cortos.
- **Potencia en desplazadas.** Añadir más funciones desplazadas por D hasta que el suelo $2/2^{n}$ multiplicado por el número de celdas quede por debajo de α; el $n$ mínimo sale de resolver esa desigualdad.
- **Sesgo sin invarianza.** Escribir la prueba unitaria de trayectorias idénticas con la caja trasladada y añadir una suite rotada además de desplazada, para medir invarianza y no solo sesgo [hansen2011invariance]. Separar el sesgo al origen del sesgo al centro con desplazamientos que muevan el óptimo respecto de uno y no del otro.
- **Pareo parcial.** Repetir la comparación con números aleatorios comunes entre brazos, con más de una semilla de desplazamiento y con un análisis de sensibilidad con una prueba no pareada (suma de rangos) incluido en el plan.
- **Sin prerregistro e interacción.** Prerregistrar una réplica confirmatoria de H2 y H3 con el alcance observado aquí, con una prueba formal de interacción planificación × memoria y con las celdas de ablación que faltan: el brazo con la distancia de GWO más la planificación y la memoria (y GWO más cada una por separado), y el GWO canónico sin selección codiciosa.
- **Mecanismos sugeridos.** Registrar trazas de diversidad y de distancia al óptimo por fase para probar o descartar que la ganancia de la planificación venga de prolongar la fase de paso amplio, cuya gradación por horizonte no apoya esa lectura (§5.4.4), y reportar el primer lugar de Friedman por perfil con cifras por celda.
- **AUC en CEC2014.** Recalcular la ECDF con objetivos adaptados al rango de error que alcanzan las corridas, para que las curvas se separen y el empate deje de depender de la elección de objetivos <!-- C:C-35 -->.
- **Tiempos.** Medir el costo por evaluación con un solo proceso y sin compilación JIT en la medida, para poder reportar el costo de la memoria.
- **Citas pendientes.** Leer las ecuaciones de [tsai2024corrections, PENDIENTE] para fijar si sacar $C$ del término de distancia ya está publicado, y verificar el origen de los detalles de la memoria en [tanabe2013shade].

<!--
CLAIMS USADOS: C-04, C-05, C-06, C-10, C-11, C-12, C-17, C-18, C-19, C-20, C-21, C-22, C-23, C-24, C-26, C-27, C-29, C-30, C-32, C-33, C-35, C-42, C-47, C-48.
En la Tabla {TAB:estado} los claims van como etiquetas de comentario al final de cada fila.
No se afirman: C-02, C-07, C-08, C-09, C-31, C-37, C-38 (pending).

PENDIENTES CREADOS:
1. Ninguno de números nuevos: se evitó "4 suites" por no tener id.
2. Confirmar con los usuarios la redacción de "ILSMGWO es una variante no publicada" (decisión previa de usuarios).
3. Las demás pendientes de 5.9.

Gate 6 (R-04, R-05, R-07, R-08, R-12, R-30): C-16 sin etiqueta (propuesto retracted); "solo se justifica" y "explica" eliminados; W1 como motivación; ver respuestas_review.md.
PROPUESTAS DE NUEVOS CLAIMS (no afirmados):
- C-51 (schedule_only por grupo de horizonte) y N-A (dependencia del horizonte de la planificación) de 5.8.
- N-C: la memoria solo se justifica con horizontes largos, enunciada como contribución (hoy se apoya en C-17, C-18, C-47 por separado).
-->
