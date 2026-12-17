## 3. GWO y LCGWO

LCGWO significa *Log-Cauchy GWO*: el nombre recoge dos de sus operadores, la planificación logarítmica de $a$ y el muestreo de Cauchy de la memoria de éxitos. El código y los datos de las corridas conservan el nombre interno anterior, `ILSMGWO`, y las variantes de la ablación el prefijo `ILSM-` (aquí `LC-`); los dos nombres designan el mismo algoritmo.

Esta sección enuncia ambos algoritmos tal como se ejecutaron, y luego las propiedades de LCGWO que sondean los experimentos: invarianza a la traslación, el calendario y la memoria. Cuando la configuración de un experimento difiere de una descripción de libro de texto, se usa la configuración enunciada aquí.

### 3.1 Notación

La función objetivo es f: ℝ^D → ℝ, que se minimiza sobre la caja B = ∏_{d=1}^{D} [lb_d, ub_d]. La población tiene N miembros x_i^t ∈ B y la corrida tiene E épocas. La población inicial se evalúa en la primera época, de modo que el presupuesto es exactamente N·E evaluaciones, y el movimiento se aplica en las actualizaciones t = 1, …, T con T = E − 1. En la actualización t, los tres miembros con los valores objetivo más bajos, con empates resueltos por índice, son los líderes X_1, X_2, X_3. Para el miembro i, el líder j ∈ {1,2,3} y la coordenada d, r_{1,ijd} y r_{2,ijd} son extracciones independientes de U(0,1). Las operaciones sobre vectores actúan coordenada por coordenada, y clip proyecta sobre B. Un candidato x_i' reemplaza a su padre solo si f(x_i') < f(x_i) (reemplazo voraz estricto); en caso contrario se conserva el padre. Escribimos Δ_i = f(x_i) − f(x_i') > 0 para la ganancia de un miembro cuyo candidato fue aceptado.

### 3.2 GWO (con reemplazo voraz)

GWO (con reemplazo voraz) se ejecuta con el calendario y el movimiento

```latex
a_t = 2 - \frac{2t}{T}, \qquad A_{ijd} = a_t\,(2 r_{1,ijd} - 1), \qquad C_{ijd} = 2\, r_{2,ijd}, \tag{3}
```

```latex
Y_{ijd} = X_{jd} - A_{ijd}\,\bigl\lvert C_{ijd} X_{jd} - x_{id}\bigr\rvert, \qquad x_i' = \operatorname{clip}\Bigl(\tfrac{1}{3}\sum_{j=1}^{3} Y_{ij}\Bigr). \tag{4}
```

El calendario alcanza a_T = 0 en la última actualización, y A y C se extraen de forma independiente para cada miembro, líder y coordenada. La única desviación respecto de la actualización de Mirjalili et al. (2014) que introducimos es el reemplazo voraz y el horizonte T = E − 1, que concuerda con la contabilidad del presupuesto anterior.

### 3.3 LCGWO

LCGWO tiene el mismo esqueleto: inicialización uniforme sobre B, tres líderes, una media de tres tirones, recorte y reemplazo voraz estricto. Se diferencia en el calendario, el término de distancia y los factores de escala. En la actualización t,

```latex
a_t = 2\Bigl(1 - \bigl(t/T\bigr)^{\ln(t+1)}\Bigr). \tag{5}
```

El tiempo t es el índice absoluto de actualización, no una fracción de T, de modo que la forma de la curva depende de T (Sección 3.5). Una memoria M_f ∈ (0,1]^H de H = 6 ranuras, todas inicializadas en 0.5, guarda valores exitosos pasados de un factor de escala, y un puntero de escritura k_w comienza en la ranura 1. Para el miembro i se extrae uniformemente una ranura k_i de {1,…,H}, y se extraen dos valores independientes

```latex
f_{A,i},\ f_{C,i} \sim \operatorname{randc}\bigl(M_f[k_i]\bigr) \tag{6}
```

donde randc(μ) es una distribución de Cauchy con ubicación μ y escala 0.1, que se vuelve a extraer mientras el valor sea negativo y se limita a 1. Ambos valores usan la misma ranura. Para cada líder j y coordenada d,

```latex
A_{ijd} = 2 f_{A,i}\, a_t\,(2 r_{1,ijd} - 1), \qquad C_{ijd} = 4 f_{C,i}\, r_{2,ijd}, \tag{7}
```

```latex
Y_{ijd} = X_{jd} - A_{ijd}\,C_{ijd}\,\bigl\lvert X_{jd} - x_{id}\bigr\rvert, \qquad x_i' = \operatorname{clip}\Bigl(\tfrac{1}{3}\sum_{j=1}^{3} Y_{ij}\Bigr). \tag{8}
```

Sea S el conjunto de miembros cuyos candidatos fueron aceptados. Si S no es vacío, los pesos son w_i = Δ_i / Σ_{l∈S} Δ_l para i ∈ S, o pesos iguales 1/|S| si esa suma no es finita. Los valores f_{A,i} y f_{C,i} de los miembros de S se agrupan en una muestra de 2|S| valores, cada uno con peso w_i/2, y la memoria se actualiza con su media de Lehmer ponderada:

```latex
M_f[k_w] \leftarrow \frac{\sum_{i \in S}\tfrac{w_i}{2}\,\bigl(f_{A,i}^2 + f_{C,i}^2\bigr)}{\sum_{i \in S}\tfrac{w_i}{2}\,\bigl(f_{A,i} + f_{C,i}\bigr)}, \qquad k_w \leftarrow (k_w \bmod H) + 1, \tag{9}
```

y solo si el denominador es positivo. Si S es vacío, o si el denominador no es positivo, ni la memoria ni el puntero cambian. La ranura que se escribe es el puntero k_w, que no tiene relación con las ranuras k_i que se muestrearon.

En términos de operadores, LCGWO es una media de tres tirones hacia líderes en la que cada tirón se escala por una distancia, un calendario que fija la amplitud de un factor, y una memoria de historial de éxitos que fija la escala de dos factores. Una única memoria sirve tanto a f_A como a f_C, por lo que no puede representar mejores valores distintos para cada uno. Con f_{A,i} = f_{C,i} = 0.5, A y C en la Ecuación (7) tienen las mismas distribuciones que en la Ecuación (3). El movimiento sigue sin ser el de GWO, porque el término de distancia difiere: A C |X_j − x| frente a A |C X_j − x|. Las variantes de ablación de la Sección 4 usan esta identidad, cambiando cada una un componente: muestreo de Cauchy alrededor de 0.5 sin actualizaciones de memoria, f = 0.5 fijo, y el calendario lineal de la Ecuación (3) en lugar de la Ecuación (5). La memoria es la que usan SHADE y L-SHADE (Tanabe & Fukunaga, 2013, 2014): un arreglo circular de H ranuras, una ranura aleatoria por individuo, muestreo de Cauchy truncado tomado de JADE [[NEEDS-REF: JADE, Zhang & Sanderson 2009]], y una media de Lehmer ponderada sobre los éxitos con pesos proporcionales a la ganancia. LCGWO la aplica a factores de escala de un movimiento de tirón hacia líderes, en lugar de aplicarla al factor de mutación y a la tasa de cruce de la evolución diferencial.

### 3.4 Invarianza a la traslación y paso residual

Consideremos dos problemas, f sobre una caja B y g(z) = f(z − o) sobre la caja B + o, para un vector fijo o. Ejecutamos LCGWO en ambos con el mismo flujo de números aleatorios. Las trayectorias se corresponden, z_i^t = x_i^t + o para cada miembro y cada actualización, siempre que se cumplan todas las siguientes condiciones:

- los límites se desplazan junto con el problema, de modo que la caja es B + o;
- la población inicial se extrae uniformemente sobre la caja desplazada, mediante el mismo mapa afín de las mismas extracciones uniformes;
- el recorte es sobre la caja desplazada;
- A, C, f_A, f_C y las elecciones de ranura se extraen de forma independiente de las posiciones, lo que es cierto para las Ecuaciones (6) y (7);
- la aritmética es exacta. En punto flotante las trayectorias coinciden salvo redondeo y no necesariamente coinciden bit a bit.

El argumento es por inducción sobre t. Supongamos z_i^t = x_i^t + o. Entonces g(z_i^t) = f(x_i^t), por lo que coinciden el ordenamiento, los líderes (los de g son los de f más o) y cada decisión de aceptación, y también coinciden las ganancias Δ_i y, por tanto, la actualización de memoria de la Ecuación (9), que usa solo ganancias y factores de escala. En el movimiento, (X_{jd} + o_d) − (x_{id} + o_d) = X_{jd} − x_{id}, así que el término de distancia no cambia, y con A y C iguales el candidato de la Ecuación (8) satisface Y_{ij}^{(g)} = Y_{ij}^{(f)} + o. La media de los tirones se desplaza por o, el recorte a B + o conmuta con el desplazamiento, y la afirmación se cumple en t + 1.

La misma argumentación muestra la invarianza a un escalado positivo por coordenada z_d = s_d x_d, s_d > 0, cuando los límites se escalan de la misma forma: la distancia en cada coordenada se escala por s_d, y lo mismo ocurre con los líderes y los límites de recorte. El movimiento de GWO también tiene esta propiedad, porque |C s_d X_{jd} − s_d x_{id}| = s_d |C X_{jd} − x_{id}|, así que la invarianza a escalado no es una ventaja de LCGWO. Ninguno de los dos movimientos es invariante a rotaciones, porque el valor absoluto en las Ecuaciones (4) y (8) actúa sobre cada coordenada por separado y una rotación mezcla coordenadas. Los dos movimientos difieren en la traslación. El movimiento de GWO de la Ecuación (4) no es invariante a traslaciones: bajo el mismo desplazamiento, C(X_{jd} + o_d) − (x_{id} + o_d) = C X_{jd} − x_{id} + (C − 1) o_d, lo que añade un término que depende de la C aleatoria y de o.

Los dos movimientos difieren de forma más marcada cuando un miembro coincide con un líder. Con x = X_j, el paso de GWO es A |(C − 1) X_j| y deja un residuo de tamaño proporcional a |X_{jd}|, que se anula en una coordenada solo cuando la coordenada del líder es cero o C = 1. El paso de LCGWO es A C |X_j − x| = 0 exactamente, para cada posición del líder. Esta es la propiedad que el movimiento pretende dar: una búsqueda que no favorece los óptimos en el origen. También significa que un miembro en un líder no se aleja del tirón de ese líder, lo que puede importar hacia el final de la corrida (la Sección 7 lo discute como una explicación candidata, no como un resultado). Esta explicación del paso residual se enuncia aquí una vez y se referencia en otros lugares.

El conjunto desplazado de la Sección 4 no mueve los límites, así que prueba la sensibilidad a dónde se encuentra el óptimo y no esta invarianza. Mostramos la invarianza solo analíticamente.

### 3.5 El calendario

*[Figura 1 — figures/fig_schedule.png, en el repositorio y el PDF]*

*Figura 1.* Parámetro de control a frente al índice de actualización normalizado t/T para LCGWO, Ecuación (5), en cuatro horizontes (T = 9, 99, 999, 4999, correspondientes a 10, 100, 1000 y 5000 épocas), y el calendario lineal de GWO (con reemplazo voraz), Ecuación (3). Ambos alcanzan a = 0 en t = T.

La Ecuación (5) se evalúa en t entero, con t/T elevado a una potencia que crece con el índice absoluto t, de modo que la curva no es una única función de t/T (Figura 1). Para horizontes largos, a se mantiene cerca de 2 durante la mayor parte de la corrida y cae al final, y la caída se concentra en la última fracción de las actualizaciones a medida que T crece. Para horizontes cortos la curva es más baja desde el inicio y no es monótona. Con T = 9 el valor trazado de a es 1.564  en el primer quinto de la corrida y 1.590  en el segundo, de modo que a primero sube y luego cae a cero en t = T. El calendario lineal es el mismo para cada T cuando se grafica contra t/T y decrece monótonamente. Describimos esta forma y no damos una justificación para el exponente ln(t+1) más allá de esto: mantiene a > 0 en t = 1, algo que un exponente proporcional a ln t no haría, y eso es todo para lo que lo usamos. La comparación de los dos calendarios, con y sin memoria, es un contraste de la Sección 6.

### 3.6 La memoria

La memoria de la Ecuación (9) cambia la escala efectiva de A y C durante la corrida. Como f_A multiplica la amplitud de A y f_C multiplica a C, un valor cercano a 1 duplica los rangos de ambos factores en relación con GWO, y un valor cercano a 0 los reduce. Una ranura solo se escribe después de una época con al menos un candidato aceptado, de modo que, hacia el final de una corrida en la que pocos candidatos son aceptados, la memoria cambia con poca frecuencia. Dado que el puntero avanza solo en una escritura, las H ranuras guardan los valores de las H épocas más recientes que tuvieron éxitos.

Dos mecanismos empujan los factores muestreados por encima de 0.5 incluso cuando no actúa ninguna selección. El primero es la media de Lehmer ponderada de la Ecuación (9), que es al menos tan grande como la media aritmética ponderada de los mismos valores, con igualdad solo cuando todos los valores son iguales. Es una propiedad del estimador y se cumple sin señal de selección: si los miembros de S se hubieran elegido al azar e independientemente de sus valores f, el valor escrito aun así tendería a superar el promedio de los valores muestreados. El segundo es el truncamiento de randc, que vuelve a extraer los valores negativos y limita en 1, de modo que la media muestreada supera a su ubicación. En LC-noUpd, cuya ubicación se mantiene en 0.5 y que no tiene selección de valores en absoluto, la media de f_A muestreada en el último quinto con 5000 × 10 es 0.534 . Parte de cualquier aumento de M_f o de los factores muestreados a lo largo de una corrida puede, por tanto, reflejar estas dos fuentes de deriva ascendente y no aprendizaje. No se ejecutó ningún control sin selección, y volvemos a este punto en la Sección 7.

### 3.7 Pseudocódigo y costo por época

```
Algorithm 1. GWO (with greedy replacement)
Input: f, bounds B, N, E.  T <- E - 1.
Initialize x_1..x_N uniformly on B; evaluate.
for t = 1..T:
    X_1, X_2, X_3 <- the three best members (ties by index)
    a <- 2 - 2t/T
    for each member i, leader j, coordinate d:
        A <- a(2 r1 - 1);  C <- 2 r2
        Y_ij,d <- X_j,d - A * |C X_j,d - x_i,d|
    x_i' <- clip(mean_j Y_ij);  evaluate x_i'
    if f(x_i') < f(x_i): x_i <- x_i'
```

```
Algorithm 2. LCGWO
Input: f, bounds B, N, E, H = 6.  T <- E - 1.
Initialize x_1..x_N uniformly on B; evaluate.  M_f[1..H] <- 0.5;  k_w <- 1
for t = 1..T:
    X_1, X_2, X_3 <- the three best members (ties by index)
    a <- 2 (1 - (t/T)^ln(t+1))
    for each member i:
        draw slot k_i uniformly;  fA_i, fC_i <- randc(M_f[k_i]) (two draws)
        for each leader j, coordinate d:
            A <- 2 fA_i a (2 r1 - 1);  C <- 4 fC_i r2
            Y_ij,d <- X_j,d - A * C * |X_j,d - x_i,d|
        x_i' <- clip(mean_j Y_ij);  evaluate x_i'
    S <- {i : f(x_i') < f(x_i)};  replace those parents
    if S nonempty:
        w_i <- gain_i / sum_S gain  (equal weights if the sum is not finite)
        pool {fA_i, fC_i : i in S} with weights w_i / 2
        if sum(weights * f) > 0:
            M_f[k_w] <- sum(weights * f^2) / sum(weights * f)
            k_w <- k_w mod H + 1
```

Ambos algoritmos evalúan N candidatos por época. El movimiento cuesta O(N D) por época para tres líderes, y el ordenamiento cuesta O(N log N). Los dos algoritmos extraen el mismo número de variables uniformes por época, 2 · 3 N D. LCGWO también extrae 2N valores de randc, con un número esperado pequeño de nuevas extracciones por cada valor negativo, y realiza una actualización de memoria O(N) con una memoria O(H). El trabajo extra no depende de D más allá del propio movimiento. En cuanto al costo de la función objetivo, el tiempo medio de ejecución por corrida es una cantidad descriptiva: para el conjunto desplazado en 10 × 5000 es 0.5907 s para LCGWO  y 0.5877 s  para GWO (con reemplazo voraz), y en 5000 × 10 es 2.5106 s  y 2.0629 s . Estos tiempos incluyen la evaluación de la función objetivo y dependen de la máquina, así que los usamos solo para mostrar que el sobrecosto por época es pequeño frente a la evaluación con pocas épocas, y que es visible cuando el número de épocas es grande y la población pequeña.

### 3.8 Relación con otras variantes de GWO

Muchas variantes cambian el calendario de GWO. Mittal et al. (2016) reemplazan la disminución lineal de a por una exponencial, y Long et al. (2018) usan un factor de convergencia no lineal para problemas de gran escala. La Ecuación (5) pertenece a esta familia: cambia la forma de a_t y, a diferencia de esos calendarios, tiene una forma que depende de T. Nadimi-Shahraki et al. (2021) añaden un paso de caza basado en aprendizaje de dimensiones al movimiento de tirón hacia líderes, lo que cambia cómo se generan los candidatos y no las distribuciones de los coeficientes. Las revisiones de Faris et al. (2018) y Makhadmeh et al. (2024) catalogan estas y otras modificaciones. LCGWO difiere en el término de distancia del movimiento, que es la fuente de su invarianza a la traslación, y en la memoria de parámetros, que no tiene contraparte en las variantes anteriores hasta donde sabemos (aplica la advertencia sobre el estudio de la Sección 2.1). Si la combinación es lo bastante distinta como para importar es la pregunta de los experimentos. En el espíritu de Camacho Villalón et al. (2020) y Camacho-Villalón et al. (2022, 2026), la enunciamos como una composición de operadores: un paso proporcional a la distancia, una amplitud programada y una escala de historial de éxitos.
