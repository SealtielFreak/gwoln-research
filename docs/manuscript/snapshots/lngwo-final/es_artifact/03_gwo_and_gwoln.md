## 3. GWO y GWO_LN

Esta sección fija la notación, enuncia los dos algoritmos tal como se ejecutaron, da la justificación de la variante evaluada y analiza qué cambia en GWO_LN. Nada de lo que contiene es un resultado experimental. Los valores del calendario de la Tabla 2 se derivan de expresiones de forma cerrada.

### 3.1 Notación

La función f:ℝ^D → ℝ se minimiza sobre la caja [l, u]. La población tiene N agentes X_1, …, X_N. La ejecución tiene E épocas. La población inicial consume una época del presupuesto, por lo que hay T = E - 1 pasos de actualización, indexados t = 1, …, T, y el presupuesto es de N E evaluaciones. El operador ⊙ es el producto por componentes y |·| se aplica por componentes. Cada vector aleatorio r ~ U(0,1)^D se sortea de forma independiente para cada agente, cada líder y cada actualización. La función clip proyecta un vector sobre la caja. Al inicio de cada actualización, los tres agentes con menor f son los líderes X_1^(L), X_2^(L), X_3^(L) (los empates se resuelven por índice), escritos X_L para L = 1, 2, 3. Corresponden a α, β y δ en Mirjalili et al. (2014). Los líderes se fijan durante toda la actualización: todos los agentes se mueven respecto al mismo ranking.

### 3.2 GWO (con reemplazo voraz)

GWO (Mirjalili et al., 2014), en la forma en que la ejecutamos, construye un candidato por líder para cada agente X,

```latex
\mathbf{D}_L = \left| \mathbf{C}_L \odot \mathbf{X}_L - \mathbf{X} \right|, \qquad
\mathbf{X}'_L = \mathbf{X}_L - \mathbf{A}_L \odot \mathbf{D}_L, \tag{1}
```

con

```latex
\mathbf{A}_L = a\,(2\mathbf{r}_1 - 1), \qquad \mathbf{C}_L = 2\,\mathbf{r}_2, \tag{2}
```

y toma la media recortada de los tres candidatos,

```latex
\mathbf{X}^{\mathrm{new}} = \mathrm{clip}\!\left(\tfrac{1}{3}\left(\mathbf{X}'_1 + \mathbf{X}'_2 + \mathbf{X}'_3\right)\right). \tag{3}
```

El escalar a decrece linealmente de 2 a 0,

```latex
a_{\mathrm{GWO}}(t) = 2 - \frac{2t}{T}, \qquad t = 1, \dots, T. \tag{4}
```

El horizonte es T = E - 1, por lo que a = 0 en la última actualización para ambos calendarios. El reemplazo voraz evalúa entonces el candidato y lo conserva solo si es estrictamente mejor que el agente de origen,

```latex
\mathbf{X} \leftarrow \begin{cases} \mathbf{X}^{\mathrm{new}} & \text{if } f(\mathbf{X}^{\mathrm{new}}) < f(\mathbf{X}), \\ \mathbf{X} & \text{otherwise.} \end{cases} \tag{5}
```

El algoritmo original de Mirjalili et al. (2014) mueve cada agente a su candidato sin esta prueba, por lo que la ecuación (5) es una tercera diferencia respecto a él y es compartida por ambos algoritmos de este artículo. Llamamos a la línea base GWO (con reemplazo voraz).

Cada coordenada de A_L es uniforme en [-a, a], así que para a > 1 la probabilidad de que |A_L,j| > 1 es (a-1)/a, y para a ≤ 1 es cero. Mirjalili et al. (2014) asocian |A| > 1 con movimientos alejándose de los líderes y |A| < 1 con movimientos hacia ellos. Esa lectura se cumple por coordenada y en distribución. Tomamos como cantidad operativa el tamaño del paso. El factor C_L es uniforme en [0,2]^D, con media 1 en cada iteración.

### 3.3 GWO_LN

GWO_LN (GWOLN) conserva las ecuaciones (1), (3) y (5) y cambia la (2) y la (4). Su calendario es

```latex
a_{\mathrm{LN}}(t) = 2\left(1 - \left(\frac{t}{T}\right)^{\ln(\max(t,\,2))}\right), \qquad t = 1, \dots, T. \tag{6}
```

y sus coeficientes son

```latex
\mathbf{A}_L = a\,(2\mathbf{r}_1 - 1), \qquad \mathbf{C}_L = a\,\mathbf{r}_2, \tag{7}
```

de modo que D_L = | a r_2 ⊙ X_L - X |.

*Justificación.* GWO_LN se diseñó a partir de una sola idea: el coeficiente C debería ser una variable de control ligada al calendario. En GWO el coeficiente de paso A se escala con a y por tanto sigue el calendario, mientras que C se mantiene con media 1 durante toda la ejecución. La ecuación (7) hace que a escale ambos, de modo que un solo parámetro fija cuánto pueden alejarse los candidatos de los líderes y cuánto influyen las propias coordenadas de los líderes en el paso. El calendario (6) mantiene a en un valor grande durante la mayor parte de la ejecución y luego lo reduce rápidamente. Ambas decisiones se tomaron con la esperanza de un error final menor. Si lo logran, y para qué presupuestos y problemas, es lo que evalúan las Secciones 4 a 6, y ningún resultado de la Sección 5 se deriva de esta justificación.

El max(t, 2) en el exponente lo aleja de ln 1 = 0, que daría a = 0 en t = 1 y congelaría la primera actualización. Para t ≥ 2 el exponente es ln t, así que (t/T)^(ln t) = exp(ln t (ln t - ln T)).

### 3.4 Qué cambia

**El calendario.** Escribamos u = ln t y L = ln T. Para t ≥ 2 el exponente u(u - L) es una parábola en u con su mínimo en u = L/2, es decir en t = √T. La ecuación (6) tiene por tanto allí su máximo, tratando t como continuo:

```latex
a_{\mathrm{LN}}\bigl(\sqrt{T}\bigr) = 2\left(1 - e^{-(\ln T)^2/4}\right). \tag{8}
```

Para T = 4999 el exponente es -18.1, así que a está a menos de 10⁻⁷ de 2 en su pico. El calendario no es monótono. Comienza por debajo del pico, porque (1/T)^(ln 2) no es cero, sube hasta la meseta cerca de t = √T, se mantiene cerca de 2 durante la mayor parte de la ejecución y luego cae rápidamente a 0. En la penúltima actualización, t = T - 1 (en t = T ambos calendarios dan a = 0),

```latex
a_{\mathrm{LN}}(T-1) \approx \frac{2\ln(T-1)}{T}, \qquad a_{\mathrm{GWO}}(T-1) = \frac{2}{T}, \tag{9}
```

así que la penúltima actualización de GWO_LN es mayor que la de GWO en un factor de aproximadamente ln(T-1). La fracción de actualizaciones con a > 1, que es la fracción en la que |A|>1 es posible, de modo que un paso puede superar D_L, está entre 0.44 y 0.50 para el calendario lineal y entre 0.67 y 0.92 para el calendario de la ecuación (6) en los diez perfiles (Tabla 2). La ecuación (6) depende de T en sí mismo a través de ln t además de t/T. Dos perfiles del mismo presupuesto ejecutan curvas distintas, y la curva en T = 9 difiere en naturaleza de la de T = 4999 (Figura 1). El inicio discreto importa en todo T: t = 1 y t = 2 comparten el exponente ln 2, así que a_LN(1) > a_LN(2) siempre. En T = 9 la mayor a es el primer valor, 1.564, porque el máximo de la parábola en √9 = 3 es menor (1.402 en t = 3). Esta es la pequeña caída a la izquierda de las curvas más cortas de la Figura 1.

**Tabla 2.** Calendarios en los diez perfiles de presupuesto, actualizaciones t = 1, …, T con T = E - 1, calculados a partir de las ecuaciones (4) y (6). "Máx" es el mayor valor de a_LN sobre las actualizaciones ejecutadas. Las fracciones son la proporción de las T actualizaciones con a > 1. Ambos calendarios alcanzan a = 0 en t = T, por lo que las dos últimas columnas dan la penúltima actualización, t = T-1.

| E | T | N | a_LN(1) | Máx a_LN | Fracción a>1, LN | Fracción a>1, lineal | a_LN(T-1) | a_GWO(T-1) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 10 | 9 | 5000 | 1.564 | 1.564 | 0.667 | 0.444 | 0.435 | 0.222 |
| 25 | 24 | 2000 | 1.779 | 1.840 | 0.750 | 0.458 | 0.250 | 0.083 |
| 50 | 49 | 1000 | 1.865 | 1.955 | 0.816 | 0.490 | 0.153 | 0.041 |
| 100 | 99 | 500 | 1.917 | 1.990 | 0.848 | 0.495 | 0.091 | 0.020 |
| 200 | 199 | 250 | 1.949 | 1.998 | 0.869 | 0.497 | 0.053 | 0.010 |
| 250 | 249 | 200 | 1.956 | 1.999 | 0.876 | 0.498 | 0.044 | 0.008 |
| 500 | 499 | 100 | 1.973 | 2.000 | 0.892 | 0.499 | 0.025 | 0.004 |
| 1000 | 999 | 50 | 1.983 | 2.000 | 0.903 | 0.499 | 0.014 | 0.002 |
| 2000 | 1999 | 25 | 1.990 | 2.000 | 0.911 | 0.500 | 0.008 | 0.001 |
| 5000 | 4999 | 10 | 1.995 | 2.000 | 0.921 | 0.500 | 0.003 | 0.0004 |

Figura 1 grafica ambos calendarios frente a t/T para los diez horizontes de la Tabla 2: la ecuación (6) como curvas continuas y la ecuación (4) como línea discontinua. La figura se generó con el horizonte T = E - 1 usado en las ejecuciones, por lo que ambas curvas terminan en a = 0 en t = T.

*[Figura 1 — figures/fig_schedule.png, en el repositorio y el PDF]*

**Figura 1.** Parámetro de control a frente a t/T en los diez horizontes T = E - 1 de la Tabla 2. Para T ≥ 24 la curva de GWO_LN no es monótona: comienza por debajo de 2 (Tabla 2), sube hasta un máximo tras aproximadamente √T actualizaciones y luego cae a 0. Para T = 9 cae desde la primera actualización y nunca supera 1.564.

**El coeficiente C.** En GWO, C_L = 2 r_2 tiene media 1. Escribiendo la distancia de la ecuación (1) como

```latex
\mathbf{C}_L \odot \mathbf{X}_L - \mathbf{X} = (\mathbf{X}_L - \mathbf{X}) + (\mathbf{C}_L - \mathbf{1}) \odot \mathbf{X}_L \tag{10}
```

muestra que es la distancia entre líder y agente más un término proporcional a las propias coordenadas del líder. Ese segundo término se mide desde el origen, por lo que la actualización no es invariante a trasladar el problema, y su comportamiento cerca de un óptimo en 0 difiere de su comportamiento cerca de un óptimo desplazado. Con `\mathbf{C}_L \equiv \mathbf{1}` el segundo término se anula y la actualización es equivariante a traslaciones salvo por el recorte. El promediado de la ecuación (3) es equivariante afín y no es la fuente de la dependencia. Niu et al. (2019) reportan la degradación de GWO bajo óptimos desplazados. La ecuación (10) muestra un lugar de la actualización por donde entra tal dependencia. Es un mecanismo de la actualización, y no afirmamos que sea la única causa del efecto que ellos observan.

Con C_L = a r_2 el segundo término de la ecuación (10) se convierte en (a r_2 - 1) ⊙ X_L, con media (a/2 - 1) X_L. En a = 2 la media es cero, como en GWO. A medida que a decrece se desplaza hacia -X_L, y en el límite

```latex
\mathbf{D}_L = \left| a\,\mathbf{r}_2 \odot \mathbf{X}_L - \mathbf{X} \right| \;\longrightarrow\; |\mathbf{X}| \qquad (a \to 0). \tag{11}
```

Hacia el final de la ejecución, entonces, el paso de GWO_LN es aproximadamente a |2r_1 - 1| ⊙ |X|, proporcional a la posición medida desde el origen, y no a la distancia al líder. Cuando la población está cerca de un óptimo en el origen, |X| es pequeño y el paso se encoge con él. Cuando el óptimo está en `\mathbf{o} \ne \mathbf{0}`, |X| se mantiene cerca de |o| y el paso lo controla solo a. Como a → 0, los candidatos siguen tendiendo a los líderes y la población sigue colapsando sobre su media, así que la ecuación (11) no dice que GWO_LN no converja. Dice cómo depende la contracción final de dónde esté el óptimo. GWO tiene la misma dependencia con aproximadamente la mitad de magnitud en esperanza: su término (C_L - 1) ⊙ X_L tiene media cero y `\mathbb{E}|C_{L,j} - 1| = 1/2`, frente a aproximadamente 1 para GWO_LN una vez que a es pequeño. El cambio en C no apunta, por tanto, a la dependencia del origen y, según la ecuación (11), no la elimina. Si la empeora en problemas desplazados es una cuestión para los datos (hipótesis H2 en la Tabla 1).

Los dos cambios actúan conjuntamente. El calendario fija cuánto tiempo permanece grande a, y el acoplamiento hace que a también escale C. La comparación de la Sección 5 prueba el par frente a GWO. Sin una ablación factorial, que no se ejecutó, el efecto de cada uno no es separable.

### 3.5 Pseudocódigo y costo

**Algoritmo 1.** GWO (con reemplazo voraz) y GWO_LN. Las líneas marcadas GWO o LN se aplican solo a ese algoritmo.

```
Entrada: f, límites [l, u], tamaño de población N, épocas E, T = E - 1
 1  X_i ~ U([l, u]) para i = 1..N;  evaluar f(X_i)                 # N evaluaciones
 2  para t = 1 .. T hacer
 3      elegir líderes X_1, X_2, X_3 = tres agentes con menor f (orden estable)
 4      GWO:  a = 2 - 2t/T                                          # ec. (4)
        LN:   a = 2 (1 - (t/T)^ln(max(t,2)))                        # ec. (6)
 5      para cada agente X_i (todos usan los mismos líderes):
 6          para cada líder L y dimensión j: sortear r1, r2 ~ U(0,1)
 7          GWO:  Y_L = X_L - a(2 r1 - 1) |2 r2 X_L - X_i|          # ec. (1), (2)
            LN:   Y_L = X_L - a(2 r1 - 1) |a r2 X_L - X_i|          # ec. (1), (7)
 8          Z_i = clip((Y_1 + Y_2 + Y_3) / 3)
 9      evaluar f(Z_i) para todo i                                   # N evaluaciones
10      reemplazar X_i por Z_i donde f(Z_i) < f(X_i)                 # ec. (5)
11  devolver el mejor X_i
```

Cada actualización evalúa un candidato por agente, así que cada algoritmo cuesta N evaluaciones por época, sin evaluaciones adicionales para líderes ni recorte. La población inicial cuesta N evaluaciones, que equivalen a una época. El total es N + TN = N E = 50,000 para cada uno de los diez perfiles, y los dos algoritmos reciben el mismo presupuesto. El número de actualizaciones es T = 9, 24, 49, 99, 199, 249, 499, 999, 1999, 4999, para (E, N) = (10, 5000), (25, 2000), …, (5000, 10). Con 10 × 5000 la búsqueda consiste en una muestra aleatoria de 5000 puntos y nueve actualizaciones. Con 5000 × 10 los tres líderes son el 30% de la población. El ordenamiento cuesta O(N log N) por época, y construir los candidatos cuesta O(N D) con una constante de tres líderes. Ambos son pequeños frente a las evaluaciones cuando f es costosa.
