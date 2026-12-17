## 3. Método propuesto: ILSMGWO

Esta sección describe el algoritmo tal como está implementado, en terminología estándar de optimización. Los mecanismos nuevos son tres cambios sobre el GWO con selección codiciosa que se define en §3.3. El nombre ILSMGWO identifica al algoritmo y no se le atribuye ningún papel explicativo. Para traducir la metáfora, las tres mejores soluciones de la población, que aquí llamamos guías, son las que la literatura de GWO denomina alfa, beta y delta. En el código no hay jerarquía entre ellas: las tres pesan igual.

### 3.1 Visión general

ILSMGWO es una variante de GWO. En cada época toma las tres mejores soluciones como guías, muestrea un punto alrededor de cada guía con una dispersión proporcional a la distancia entre el individuo y el guía, promedia los tres puntos, recorta el resultado a la caja y acepta el hijo solo si mejora a su padre. Las tres diferencias con el GWO de referencia son estas:

- **M1, distancia con C fuera del valor absoluto.** M1 apunta a W1 (§2.3): el término de distancia de GWO depende del origen de coordenadas. W1 se sostiene en este trabajo por un argumento algebraico (§3.3); sus citas están PENDIENTES (§2.3).
- **M2, planificación de a con exponente ln(t + 1).** M2 apunta a H2 (§2.3), una hipótesis de diseño y no una debilidad declarada: la fase de paso amplio debería depender del horizonte E. Con la planificación lineal esa fase ocupa la mitad de las épocas sea cual sea E.
- **M3, memoria de éxitos para un único multiplicador de paso.** M3 apunta a H3 (§2.3), también una hipótesis de diseño: los coeficientes aleatorios de GWO tienen una distribución fija y podrían adaptarse con el historial de éxitos, como en SHADE [tanabe2013shade, PENDIENTE].

M2 y M3 actúan sobre el mismo multiplicador de paso: a(t) es un controlador en lazo abierto, fijado de antemano, y M_f es un controlador en lazo cerrado, retroalimentado por los éxitos. El diseño experimental de §4 aísla cada mecanismo con variantes de un factor (ILSM-lin-noMem, ILSM-noMem, ILSM-noUpd, ILSM-lin e ILSMGWO completo). El efecto esperado de cada mecanismo es una hipótesis de diseño; lo que muestran los datos está en §5.

### 3.2 Notación y parámetros

Para el individuo $i$, el guía $j \in \{1,2,3\}$ y la coordenada $d \in \{1,\dots,D\}$: $x_i \in \mathbb{R}^D$ es la posición actual, $L_j$ el guía $j$ (las tres mejores posiciones de la población actual, en orden estable), $r_1, r_2 \sim U(0,1)$ números aleatorios independientes por $(i,j,d)$, y $t$ la época de evolución, con $t = 1,\dots,T$. Ningún parámetro se ajustó: ni con irace ni con un análisis de sensibilidad, y los valores son los mismos en todos los problemas.

**Tabla {TAB:parametros}. Símbolos, rangos, valores usados y origen de cada parámetro de ILSMGWO.**

| Símbolo | Significado | Rango | Valor usado | Origen |
|:--|:--|:--|:--|:--|
| $N$ | Tamaño de la población | entero ≥ 3 | por perfil; $E \cdot N$ = 50,000 <!-- L:design:nfe --> en los 10 <!-- L:design:profiles --> perfiles $(E, N)$ | Elección de diseño fija (factor del diseño, no ajustado) |
| $E$ | Épocas, contando la inicialización | entero ≥ 2 | por perfil | Elección de diseño fija |
| $T$ | Horizonte de las planificaciones | $T = \max(E-1, 1)$ | $E - 1$ | Elección de diseño fija, igual en GWO y en ILSMGWO |
| Guías | Número de guías | — | 3 | Heredado de GWO |
| $a(t)$ | Factor global de paso | $[0, 2]$ | ecuación (5) | Elección de diseño fija (M2) |
| $H$ | Ranuras de la memoria $M_f$ | entero ≥ 1 (en el código, 0 equivale a $H = N$) | 6 <!-- L:design:memory-H --> | Heredado de SHADE (el valor $H$: PENDIENTE: pasaje de L-SHADE que lo confirme \| curador) |
| $M_f[k]$ | Ranura $k$ de la memoria | $[0, 1]$ | valor inicial 0.5 | Elección de diseño fija: con $f_A = f_C = 0.5$ se recuperan las distribuciones de $A$ y $C$ de GWO |
| Escala de Cauchy | Escala del muestreo de $f_A$ y $f_C$ | — | 0.1 <!-- L:design:cauchy-scale --> | Heredado de SHADE (Cauchy de JADE [zhang2009jade, PENDIENTE]) |
| Tope de $f$ | Truncamiento de $f_A$ y $f_C$ | — | $f \le 1$; se remuestrea si $f < 0$ | Elección de diseño fija |
| Constantes de $A$ y $C$ | Escalas de los coeficientes | — | 2 en $A$, 4 en $C$ | Elección de diseño fija (con $f = 0.5$ equivalen a las de GWO) |
| NFE | Presupuesto de evaluaciones | — | 50,000 <!-- L:design:nfe --> | Elección de diseño fija, igual para todos los algoritmos |

### 3.3 Mecanismos

**GWO de referencia.** El algoritmo base es el GWO de Mirjalili, Mirjalili y Lewis [mirjalili2014gwo] <!-- C:C-01 --> en la implementación del laboratorio, con dos precisiones que importan para la comparación (§3.7). Este GWO usa selección codiciosa, como la colección de cmenlab, y un horizonte $T = E - 1$, de modo que $a$ llega a 0 en la última actualización. No es el GWO canónico <!-- C:C-42 -->. Por época $t = 1,\dots,T$:

$$a_{\mathrm{GWO}}(t) = 2 - \frac{2t}{T}, \qquad T = E - 1 \tag{1}$$

$$A = a\,(2 r_1 - 1), \qquad C = 2 r_2 \tag{2}$$

$$Y_{j,d} = L_{j,d} - A\,\bigl|\,C\,L_{j,d} - x_{i,d}\,\bigr|, \qquad x_i' = \operatorname{clip}\!\Bigl(\tfrac{1}{3}\textstyle\sum_{j=1}^{3} Y_j,\ lb,\ ub\Bigr) \tag{3}$$

$$x_i \leftarrow x_i' \ \text{ si } f(x_i') < f(x_i); \qquad x_i \ \text{ en otro caso} \tag{4}$$

**M2: planificación de $a$.** ILSMGWO sustituye la ecuación (1) por una potencia de $t/T$ cuyo exponente depende de la época:

$$a(t) = 2\left(1 - \left(\frac{t}{T}\right)^{\ln(t+1)}\right), \qquad t = 1,\dots,T \tag{5}$$

Es una ley de potencias con exponente $\ln(t+1)$. Pertenece a la familia $2\bigl(1 - (t/T)^k\bigr)$; el término $\ln(t+1)$ se usa para que $a > 0$ en $t = 1$. Con la planificación lineal, $a > 1$ si y solo si $t < T/2$, sea cual sea $T$. Con la ecuación (5) la fracción de épocas con $a > 1$ depende de $E$: es 67 % <!-- L:sched-a-gt1-pct:10 --> con $E = 10$ y 92 % <!-- L:sched-a-gt1-pct:5000 --> con $E = 5000$, frente a la mitad con la lineal <!-- C:C-13 -->. La {TAB:fraccion_a} da el valor para los 10 perfiles y la {FIG:fig_schedule} muestra las curvas.

**Tabla {TAB:fraccion_a}. Forma de la ecuación (5) según el número de épocas $E$ (cálculo directo de la fórmula, sin corridas; la planificación lineal da la mitad de las épocas con $a > 1$ en todos los casos).**

| $E$ | $T = E - 1$ | Épocas con $a > 1$ (%) | $a(1)$ |
|--:|--:|--:|--:|
| 10 | 9 | 67 <!-- L:sched-a-gt1-pct:10 --> | 1.564 <!-- L:sched-a-first:10 --> |
| 25 | 24 | 79 <!-- L:sched-a-gt1-pct:25 --> | 1.779 <!-- L:sched-a-first:25 --> |
| 50 | 49 | 82 <!-- L:sched-a-gt1-pct:50 --> | 1.865 <!-- L:sched-a-first:50 --> |
| 100 | 99 | 85 <!-- L:sched-a-gt1-pct:100 --> | 1.917 <!-- L:sched-a-first:100 --> |
| 200 | 199 | 87 <!-- L:sched-a-gt1-pct:200 --> | 1.949 <!-- L:sched-a-first:200 --> |
| 250 | 249 | 88 <!-- L:sched-a-gt1-pct:250 --> | 1.956 <!-- L:sched-a-first:250 --> |
| 500 | 499 | 89 <!-- L:sched-a-gt1-pct:500 --> | 1.973 <!-- L:sched-a-first:500 --> |
| 1000 | 999 | 90 <!-- L:sched-a-gt1-pct:1000 --> | 1.983 <!-- L:sched-a-first:1000 --> |
| 2000 | 1999 | 91 <!-- L:sched-a-gt1-pct:2000 --> | 1.990 <!-- L:sched-a-first:2000 --> |
| 5000 | 4999 | 92 <!-- L:sched-a-gt1-pct:5000 --> | 1.995 <!-- L:sched-a-first:5000 --> |

![Factor global de paso a(t) de ILSMGWO para cuatro horizontes y de GWO (lineal), en función de la iteración normalizada t/T](figures/fig_schedule.png)
*Figura {FIG:fig_schedule}. Planificación de $a$ de la ecuación (5) con $T = 9, 99, 999$ y $4999$ (azul) y planificación lineal de la ecuación (1) (naranja, discontinua). La línea horizontal marca $a = 1$. Curvas calculadas con la fórmula; no hay pruebas estadísticas ni corridas. Con $T = 9$ la curva empieza en $t/T = 1/9$, porque $t$ parte de 1.*

El efecto esperado de M2 es una hipótesis de diseño (H2): prolongar la fase de paso amplio con horizontes largos. No es un resultado de este trabajo.

**M1: distancia con $C$ fuera del valor absoluto.** El movimiento de ILSMGWO es

$$Y_{j,d} = L_{j,d} - A\,C\,\bigl|\,L_{j,d} - x_{i,d}\,\bigr|, \qquad x_i' = \operatorname{clip}\!\Bigl(\tfrac{1}{3}\textstyle\sum_{j=1}^{3} Y_j,\ lb,\ ub\Bigr) \tag{6}$$

con $A$ y $C$ como en el código (ecuación (8)). Frente a la ecuación (3), el término de distancia pasa de $|C L_j - x|$ a $|L_j - x|$, y $C$ queda como factor positivo fuera del valor absoluto: el multiplicador de paso pasa de $A$ a $\kappa = A\,C$. Con $f_A = f_C = 0.5$ las distribuciones de $A$ y $C$ son las de las ecuaciones (2).

La diferencia tiene una consecuencia algebraica. Sea $o$ una traslación. En GWO, $|C(L + o) - (x + o)| = |CL - x + (C - 1)\,o|$, que depende de $o$ salvo cuando $C = 1$ (ese es el argumento de W1). En ILSMGWO, $|(L + o) - (x + o)| = |L - x|$. Con los mismos números aleatorios, la inicialización uniforme sobre la caja y el recorte, ambos trasladados junto con la caja, $x_i'$ se traslada en $o$: el movimiento es equivariante a traslaciones. Esto vale como propiedad algebraica, en aritmética exacta y con la caja trasladada (§3.6). No es invariancia a rotaciones, porque los factores son por coordenada, igual que en GWO. Esta derivación no lleva cifras y no se presenta como resultado experimental.

El valor absoluto de la ecuación (6) no cambia la ley de $Y_j$ dado $x$: $A$ es simétrico en torno a 0 e independiente de $C$ y de $x$, así que $-A\,C\,|L_j - x|$ y $A\,C\,(x - L_j)$ tienen la misma distribución. El movimiento equivale, en distribución, a un punto aleatorio sobre la recta que pasa por el guía y el individuo, con interpolación o extrapolación independiente por coordenada, y el hijo es el promedio de tres puntos así. No afirmamos novedad para este movimiento. Se diferencia del término de GWO únicamente por la posición de $C$. El trabajo cercano que modifica ese término es Tsai y Shi (2024): PENDIENTE: clave Tsai y Shi 2024 \| curador. Si ese trabajo ya quita $C$ de dentro de la distancia, lo propio de ILSMGWO se reduce a conservar $C$ como factor positivo fuera de ella, con el multiplicador $A \cdot C$. Por separado, este cambio no basta: sin la planificación de $a$ y sin memoria, la variante con solo esta distancia pierde frente a GWO en desplazadas con $D$ alto (§5) <!-- C:C-10 -->.

**M3: memoria de éxitos de un único multiplicador.** ILSMGWO mantiene una memoria $M_f$ de $H$ ranuras. Cada individuo elige una ranura al azar y muestrea de ella dos factores:

$$k_i \sim U\{1,\dots,H\}, \qquad f_{A,i} = \operatorname{RandC}(M_f[k_i]), \quad f_{C,i} = \operatorname{RandC}(M_f[k_i]) \tag{7}$$

donde $\operatorname{RandC}(m) = \min(1, f)$ con $f \sim \mathrm{Cauchy}(m, 0.1)$, remuestreada mientras $f < 0$. Los dos factores usan la misma ranura $k_i$ y muestras independientes. Entran en los coeficientes de la ecuación (6):

$$A = 2 f_{A,i}\, a(t)\,(2 r_1 - 1), \qquad C = 4 f_{C,i}\, r_2, \qquad \kappa = A\,C = 8 f_{A,i} f_{C,i}\, a(t)\,(2 r_1 - 1)\, r_2 \tag{8}$$

Después de la selección, sea $S = \{\, i : f(x_i') < f(x_i) \,\}$ el conjunto de éxitos y $\Delta_i = |f(x_i) - f(x_i')|$ la mejora del éxito $i$. Si $S$ no está vacío, los pesos son $w_i = \Delta_i / \sum_{l \in S} \Delta_l$ (y $w_i = 1/|S|$ si esa suma no es finita o no es positiva). Los $f_{A,i}$ y los $f_{C,i}$ de los éxitos se juntan en un solo vector, cada uno con peso $w_i / 2$, y la memoria se actualiza con su media de Lehmer ponderada:

$$M_f[s] \leftarrow \frac{\sum_{i \in S} \tfrac{w_i}{2}\left(f_{A,i}^2 + f_{C,i}^2\right)}{\sum_{i \in S} \tfrac{w_i}{2}\left(f_{A,i} + f_{C,i}\right)}, \qquad s \leftarrow (s \bmod H) + 1 \tag{9}$$

La actualización se hace solo si hay éxitos y el denominador es mayor que 0. En otro caso la memoria y el puntero $s$ no cambian. La ranura se sobrescribe y no hay valor terminal: $f = 0$ es admisible.

Esta es la estructura de adaptación de $F$ de SHADE [tanabe2013shade, PENDIENTE]: memoria de $H$ ranuras, ranura aleatoria por solución, muestreo de Cauchy truncado [zhang2009jade, PENDIENTE] y media de Lehmer ponderada por la mejora. Se transfiere a un único multiplicador de paso, aplicado dentro del muestreo guiado por cada guía. No es L-SHADE: no hay reducción de población, archivo externo ni mutación current-to-pbest [tanabe2014lshade]. En una variante de GWO con memoria de éxitos de 6 ranuras, el objetivo de adaptación también es un multiplicador del desplazamiento de GWO (Luo, Zhou y Hong 2026: PENDIENTE: clave Luo, Zhou y Hong 2026 \| curador). ILSMGWO se distingue en que no tiene difusión complementaria, sobrescribe la ranura, aplica el multiplicador a $f_A$ y $f_C$ dentro de cada $Y_j$ y lo acopla a una $a(t)$ no lineal. Que la memoria adapte $A$ y $C$ significa, en concreto, que adapta su producto $\kappa$ por medio de $f_A f_C$. El efecto esperado de M3 es una hipótesis de diseño (H3): ajustar el paso al estado de la búsqueda. La relación entre M2 y M3 es parte de lo que prueba la ablación, no un supuesto.

**Selección codiciosa y recorte.** La selección es la ecuación (4), uno a uno y estricta: el hijo reemplaza al padre solo si lo mejora. Con ella, la población conserva la mejor posición encontrada por cada individuo. Esta regla es la del GWO comparado y no es una contribución de este trabajo. El recorte es $\operatorname{clip}(y, lb, ub) = \min(\max(y, lb), ub)$ por coordenada, también igual en los dos algoritmos.

**Variantes de ablación.** Cada variante apaga un factor de la ecuación (8) o de la ecuación (5): ILSM-noUpd muestrea $f_A, f_C$ de $M_f$ pero nunca actualiza la memoria (queda en 0.5); ILSM-noMem fija $f_A = f_C = 0.5$, sin muestreo ni memoria; ILSM-lin usa la memoria completa con $a(t) = 2 - 2t/T$; ILSM-lin-noMem usa la $a$ lineal con $f_A = f_C = 0.5$, de modo que es el GWO comparado con un solo cambio, la forma de la distancia. ILSM-full es ILSMGWO.

### 3.4 Pseudocódigo

```
Algoritmo 1: ILSMGWO
Entrada: f, caja [lb, ub] en R^D, tamaño de población N, épocas E (E·N = NFE), H
Salida: la mejor solución de la población y su valor f

 1  T <- max(E - 1, 1)
 2  X <- InicializaUniforme(N, lb, ub);  F <- evalúa(X)            // N evaluaciones, cuentan en el NFE
 3  M_f[1..H] <- 0.5;  s <- 1
 4  para t = 1, ..., T hacer                                       // el único paro es el tope exacto de NFE
 5      a <- Planificación(t, T)                                   // ecuación (5)
 6      ordena X por F con orden estable; L_1, L_2, L_3 <- las tres mejores posiciones
 7      (f_A, f_C) <- MuestreaFactores(M_f)                        // ecuación (7)
 8      para cada individuo i, guía j y coordenada d hacer
 9          r1, r2 <- U(0, 1) independientes
10          A <- 2 f_A[i] a (2 r1 - 1);  C <- 4 f_C[i] r2          // ecuación (8)
11          Y_j[d] <- L_j[d] - A C |L_j[d] - X[i][d]|              // ecuación (6)
12      fin para
13      hijo_i <- recorta( (Y_1 + Y_2 + Y_3) / 3, lb, ub )         // pesos iguales
14      evalúa los hijos                                           // N evaluaciones
15      éxitos S <- { i : f(hijo_i) < f(X[i]) };  X[i] <- hijo_i para i en S
16      ActualizaMemoria(M_f, s, S, f_A, f_C, mejoras)             // ecuación (9)
17  fin para
18  devuelve la mejor posición de X y su valor

Subrutina Planificación(t, T)
 1  devuelve 2 (1 - (t / T)^ln(t + 1))

Subrutina MuestreaFactores(M_f)
 1  para cada individuo i: k_i <- entero uniforme en {1, ..., H}
 2  para cada i: f_A[i] <- RandC(M_f[k_i]);  f_C[i] <- RandC(M_f[k_i])   // misma ranura, muestras independientes
 3  devuelve (f_A, f_C)

Subrutina RandC(m)
 1  f <- m + 0.1 · Cauchy estándar
 2  mientras f < 0: vuelve a muestrear ese f
 3  devuelve min(f, 1)

Subrutina ActualizaMemoria(M_f, s, S, f_A, f_C, mejoras)
 1  si S está vacío: sale
 2  Δ_i <- |f(X[i]) - f(hijo_i)| para i en S;  suma <- Σ Δ_i
 3  w_i <- Δ_i / suma si suma es finita y > 0; en otro caso w_i <- 1 / |S|
 4  valores <- {f_A[i]} ∪ {f_C[i]} para i en S;  pesos <- w_i / 2, repetidos para f_A y f_C
 5  den <- Σ pesos · valores
 6  si den > 0:
 7      M_f[s] <- Σ pesos · valores^2 / den                        // media de Lehmer ponderada
 8      s <- s mod H + 1
```

La elección de guías y la selección usan solo comparaciones; ni ellas ni el recorte consumen números aleatorios. Si $T = 1$ el bucle corre una vez. GWO es el mismo algoritmo con las líneas 3, 7 y 16 eliminadas, $A \leftarrow a(2 r_1 - 1)$, $C \leftarrow 2 r_2$, la distancia $|C L_j[d] - X[i][d]|$ y la planificación lineal de la ecuación (1).

### 3.5 Diferencias frente a GWO

**Tabla {TAB:diferencias}. Diferencias entre el GWO de referencia (con selección codiciosa y $T = E - 1$) e ILSMGWO, y debilidad o hipótesis a la que apunta cada una.**

| Componente | GWO | ILSMGWO | W_i |
|:--|:--|:--|:--|
| Guías | Las 3 mejores soluciones, con pesos iguales | Igual | — |
| Horizonte | $T = E - 1$ | Igual | — |
| Selección | Codiciosa, uno a uno, estricta | Igual | — |
| Inicialización y límites | Uniforme en la caja; recorte | Igual | — |
| Término de distancia | $\lvert C\,L_j - x \rvert$, con $C$ dentro | $\lvert L_j - x \rvert$, con $C$ como factor positivo fuera | W1 |
| Multiplicador de paso | $A = a(2r_1 - 1)$; la dispersión de $C$ está dentro de la distancia | $\kappa = A\,C = 8 f_A f_C\, a\,(2r_1 - 1)\, r_2$ | W1 |
| Planificación de $a$ | Lineal, $2 - 2t/T$ | $2(1 - (t/T)^{\ln(t+1)})$ | H2 |
| Coeficientes $A$ y $C$ | Distribución fija | Escalados por $f_A$ y $f_C$, muestreados de $M_f$ | H3 |
| Memoria | Ninguna | $M_f$ con $H$ ranuras, ranura aleatoria por individuo, Cauchy de escala 0.1 y media de Lehmer ponderada | H3 |
| Traslaciones | El movimiento depende de la traslación salvo si $C = 1$ | Equivariante a traslaciones con la caja trasladada (algebraico) | W1 |
| Transformaciones monótonas de $f$ | Solo usa comparaciones | Los pesos de la memoria usan $\lvert \Delta f \rvert$, así que depende de la escala de $f$ | — |
| Interacción de controladores | $a$ lineal, sin retroalimentación | $a(t)$ en lazo abierto y $M_f$ en lazo cerrado sobre el mismo multiplicador | H2 × H3 |

### 3.6 Manejo de límites y sesgo

**Límites.** Los hijos se recortan a la caja con la función $\operatorname{clip}$ de §3.3 y después pasan por la selección codiciosa. La población inicial es uniforme en la caja. GWO, ILSMGWO y las cinco variantes de ablación usan el mismo par recorte y selección. No hay reparación evaluada, búsqueda local ni reinicio, así que todas las evaluaciones cuentan en el NFE.

**Sesgo al origen y al centro: qué se comprobó.**

1. **Por inspección del código.** El operador de ILSMGWO no tiene ningún término que dependa del origen ni del centro de la caja. El de GWO, $|C\,L_j - x|$ con $C \sim U(0, 2)$, sí: $C\,L_j$ escala la posición del guía respecto del origen.
2. **Analítica.** La equivarianza a traslaciones de §3.3, que vale en aritmética exacta, con la inicialización y el recorte trasladados junto con la caja, y sin la salvedad del redondeo de punto flotante.

**Qué no se comprobó.**

- La prueba empírica de la equivarianza no está hecha: PENDIENTE: prueba unitaria con la misma semilla, $f(x)$ frente a $f(x - o)$ y caja trasladada, con trayectorias iguales para ILSMGWO y distintas para GWO con $C \neq 1$ \| orquestador. Sin ella no se afirma que el código cumple la propiedad.
- La suite desplazada no la comprueba. Se define $f_s(x) = f(x - o)$ con la **misma** caja, y la inicialización y el recorte dependen de la caja. Esa suite mide la sensibilidad a la ubicación del óptimo respecto del origen y del centro de la caja, es decir, el sesgo al origen. Que se mida sesgo al origen no prueba invarianza: la invarianza solo se afirma analíticamente, en aritmética exacta y con la caja desplazada.
- La comprobación empírica del sesgo al centro es la comparación de la misma función sin desplazar y desplazada (análisis *post hoc* E2, §5). Esa comparación mide una diferencia de resultados y no la propiedad del operador.
- Los resultados de math con el óptimo en el origen reflejan el sesgo al origen de GWO. No se leen como evidencia de calidad de ninguno de los dos algoritmos y no se suman sin separar por grupo de ubicación del óptimo (§5).
- No se atribuye la ganancia de ILSMGWO en las funciones desplazadas a la invarianza: el cambio de distancia, aislado, no la explica (§3.3).

**Alcance de la propiedad.** El movimiento es equivariante a traslaciones y, por tanto, a escalamientos por coordenada alrededor de cualquier centro. No es invariante a rotaciones. Por los pesos $|\Delta f|$ de la ecuación (9), ILSMGWO pierde la invarianza a transformaciones monótonas de $f$ que sí tiene el GWO comparado.

### 3.7 Complejidad por iteración e implementación

**Complejidad por época.** Cada época evalúa $N$ hijos. Sin contar el costo de $f$, el movimiento de la ecuación (6) cuesta $O(N \cdot D)$, porque cada individuo recorre 3 guías y $D$ coordenadas. La selección y el recorte cuestan $O(N \cdot D)$. Elegir los guías implica ordenar la población, $O(N \log N)$, igual que en GWO. ILSMGWO añade a eso el muestreo de $f_A$ y $f_C$, $O(N)$ por época, y la actualización de la ecuación (9), $O(|S|) \le O(N)$. La memoria ocupa $O(H)$ de espacio y $O(H)$ de inicialización, con $H = 6$ <!-- L:design:memory-H --> fijo, sin dependencia de $N$ ni de $D$. En total ILSMGWO cuesta $O(N \cdot D)$ por época más $O(H)$, el mismo orden que GWO. No se midió el costo en tiempo de pared; la constante por época es mayor por el muestreo de Cauchy y la actualización de la memoria, y no se hace ninguna afirmación de costo en este trabajo.

**Declaración del GWO comparado.** El GWO de §3.3 es una reimplementación que hereda el kernel `hunt` de cmenlab. Frente al GWO de la colección (`base/gwo_cmenlab_2145c99.py`), que ya usa selección codiciosa y $a = 2 - 2(e+1)/E$ con $E$ el número de épocas, la única diferencia es el horizonte $T = E - 1$. Frente al GWO de Mirjalili et al. [mirjalili2014gwo] la diferencia es la selección codiciosa del padre y el hijo, heredada de la colección y compartida con ILSMGWO, de modo que la diferencia entre los dos brazos no proviene de la selección. No se validó contra un código de referencia: PENDIENTE: decisión de si se valida el GWO contra código de referencia \| orquestador.

**Implementación.** Python, con cmenpy y cmenlab; los núcleos numéricos están precompilados. ILSMGWO y GWO corresponden a las clases `ILSMGWO` y `GWO` del commit 2145c99 <!-- S:count:commit:v4 --> (v4), y las variantes de ablación al commit d69111f <!-- S:count:commit:v5 --> (v5). Las versiones de cmenpy, cmenlab y Python están en los manifiestos de las corridas: PENDIENTE: ids de ledger para las versiones de software \| orquestador. El repositorio: PENDIENTE: URL del repositorio \| orquestador. Los valores efectivos del diseño, entre ellos las semillas 1000-1029 <!-- L:design:seeds --> y la semilla de desplazamiento 2027 <!-- L:design:shift-seed -->, se declaran en §4. La docstring del archivo de ILSMGWO afirma que la trayectoria es idéntica bajo traslación; este texto no la usa como evidencia, por lo expuesto en §3.6.

<!--
Claims usados: C-01 (demonstrated), C-13 (demonstrated), C-10 (demonstrated, solo cualitativo y remitido a §5), C-42 (pending: se escribe solo como enunciado de diseño de nivel 1 sobre la implementación, por indicación de claims-register.csv; no se afirma nada más).
Derivaciones sin cifras, no afirmadas como claim: C-02, C-07 (pending), equivalencia en distribución del movimiento (C-46, pending). C-08 (pending) no se afirma.

PENDIENTES creados:
- PENDIENTE: clave Tsai y Shi 2024 | curador
- PENDIENTE: clave Luo, Zhou y Hong 2026 | curador
- PENDIENTE: pasaje de L-SHADE que confirme H = 6 | curador (P-17)
- PENDIENTE: prueba unitaria de equivarianza (misma semilla, f(x) frente a f(x - o), caja trasladada) | orquestador (P-03)
- PENDIENTE: decisión de si se valida el GWO contra código de referencia | orquestador (P-A1)
- PENDIENTE: ids de ledger para las versiones de software | orquestador
- PENDIENTE: URL del repositorio | orquestador
- Citas con estado distinto de verified en el registro: tanabe2013shade y zhang2009jade (pending), escritas con PENDIENTE.

Propuestas de nuevos claims (no afirmados en el texto):
- Equivarianza a traslaciones del movimiento de ILSMGWO como propiedad algebraica (C-07), hasta que exista la prueba unitaria.
- Ids de diseño para constantes de código que hoy no tienen id: valor inicial de M_f (0.5), tope de f (1), número de guías (3), constantes 2 y 4 de A y C.
- Si el curador agrega bare-bones PSO y QPSO al registro, citar la equivalencia en distribución del movimiento (C-46).
- Orden asintótico de la complejidad por época (O(N·D) más O(H)) como claim de mecanismo.
-->
