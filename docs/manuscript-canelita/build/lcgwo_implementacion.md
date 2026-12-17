# LCGWO: funcionamiento, operadores e implementación

## 1. Cómo funciona

**Nombre.** LCGWO significa *Log-Cauchy GWO*: el nombre recoge los dos operadores que se analizan a fondo en las secciones 2 y 3, la planificación logarítmica de a y el muestreo de Cauchy de la memoria. El código conserva el nombre interno anterior del algoritmo, `ILSMGWO` (por ejemplo, la clase `ILSMGWO` de la sección 7); los dos nombres designan el mismo algoritmo.

LCGWO es una variante de GWO (Grey Wolf Optimizer). Una población de P lobos, cada uno una solución dentro de los límites [lb, ub], se mueve guiada por los tres mejores lobos. El presupuesto es de E·P evaluaciones: la población inicial gasta las primeras P y después se repiten T = E − 1 ciclos. Cada ciclo hace seis pasos:

1. **Parámetro a.** Calcula a = 2(1 − (t/T)^ln(t+1)). Es alto al principio, cuando predomina la exploración, y llega a 0 en el último ciclo, cuando predomina la explotación. A diferencia del descenso lineal de GWO, se mantiene alto más tiempo y cae al final.
2. **Guías.** Ordena la población y toma los tres mejores lobos, L1, L2 y L3.
3. **Factores adaptativos.** Cada lobo elige al azar una de las 6 casillas de una memoria compartida. Con el valor de esa casilla sortea dos factores, fA y fC, de una distribución de Cauchy truncada a [0, 1]. Al inicio todas las casillas valen 0.5, y con ese valor A y C se comportan como en GWO.
4. **Movimiento.** Para cada coordenada y cada guía propone Y = L − A·C·|L − x|, con A = 2·fA·a·(2r1 − 1) y C = 4·fC·r2, donde r1 y r2 son aleatorios uniformes. El hijo es el promedio de las tres propuestas, recortado a los límites. C multiplica la distancia y no a la guía, de modo que trasladar el problema traslada igual toda la búsqueda; así se evita el sesgo de GWO hacia el origen.
5. **Selección.** Se evalúan los hijos y cada uno reemplaza a su padre solo si lo mejora.
6. **Aprendizaje de la memoria.** Si algún hijo mejoró, se toman los fA y fC de esos lobos, ponderados por cuánto mejoraron. Su media de Lehmer se escribe en la siguiente casilla, que se recorre de forma circular. Así la memoria se desplaza hacia los factores que están funcionando.

Al agotar el presupuesto, el algoritmo devuelve el mejor lobo encontrado.

## 2. Operador logarítmico: el programa de a

### 2.1 Definición

En cada ciclo t = 1, …, T, con T = E − 1, LCGWO calcula

$$a(t) = 2\left(1 - \left(\frac{t}{T}\right)^{\ln(t+1)}\right)$$

En el código es una sola línea, dentro de `evolve`:

```
t = e + 1                                                   # cmenpy cuenta épocas desde 0
a = 2.0 * (1.0 - (t / horizon(ctx)) ** np.log(t + 1.0))     # horizon(ctx) = E - 1
```

GWO usa en su lugar el descenso lineal a(t) = 2 − 2t/T.

### 2.2 Qué controla a

El parámetro a fija la amplitud del coeficiente A = 2·fA·a·(2r1 − 1). Como 2r1 − 1 está entre −1 y 1, |A| ≤ 2·fA·a; con fA = 0.5, |A| ≤ a, igual que en GWO.

- **Con a grande,** la propuesta Y = L − A·C·|L − x| puede quedar lejos de la guía L, incluso del otro lado. Es la fase de exploración.
- **Con a pequeño,** las propuestas se concentran alrededor de las guías. Es la fase de explotación.
- **Con a = 0,** que ocurre en el último ciclo (t = T), A = 0 y cada propuesta es exactamente su guía. Todos los hijos de ese ciclo son el mismo punto: el promedio de L1, L2 y L3, recortado a los límites. Esto vale también para GWO.

El programa no depende del estado de la búsqueda: con el mismo E, la curva es siempre la misma. La parte adaptativa de LCGWO es la memoria (sección 3).

### 2.3 Por qué el exponente es logarítmico

La fórmula es una potencia 2(1 − x^k) de x = t/T, con un exponente k = ln(t + 1) que crece a lo largo de la corrida:

- **Primer ciclo.** k = ln 2 ≈ 0.69 es menor que 1. Usar ln(t + 1) en lugar de ln t evita k = 0 en t = 1, que daría a = 0 desde el inicio.
- **A partir del segundo ciclo.** k > 1, así que (t/T)^k se mantiene cerca de 0 mientras t/T no se acerque a 1, y a se queda cerca de 2. Al final (t/T)^k sube rápido y a cae a 0.
- **Cuanto más larga la corrida,** mayor es el exponente a mitad de camino: k ≈ 1.79 con E = 10 y k ≈ 7.82 con E = 5000. Por eso, cuanto mayor es E, más tarde y más bruscamente cae a.

Un efecto secundario del exponente variable es que a no es monótona al principio: sube durante unos pocos ciclos antes de empezar a bajar. Con E = 10 pasa de 1.564 en t = 1 a 1.617 en t = 2. Con E = 100 alcanza su máximo, 1.992, en t = 8. Desde ese máximo baja de forma monótona hasta 0.

### 2.4 La forma depende de E

Con el descenso lineal, a > 1 durante la mitad de los ciclos y cruza 1 en t/T = 0.5, sea cual sea E. Con el operador logarítmico estos valores cambian con E. La tabla los calcula directamente de la fórmula; no hay corridas:

| E | T | a(1) | a a mitad de corrida | Ciclos con a > 1 (%) | t/T donde a cruza 1 | Media de a en el último 20 % | Lo mismo con GWO lineal |
|--:|--:|--:|--:|--:|--:|--:|--:|
| 10 | 9 | 1.564 | 1.302 | 67 | 0.778 | 0.228 | 0.111 |
| 25 | 24 | 1.779 | 1.662 | 79 | 0.833 | 0.452 | 0.167 |
| 50 | 49 | 1.865 | 1.777 | 82 | 0.837 | 0.580 | 0.184 |
| 100 | 99 | 1.917 | 1.864 | 85 | 0.859 | 0.685 | 0.192 |
| 200 | 199 | 1.949 | 1.916 | 87 | 0.879 | 0.774 | 0.196 |
| 250 | 249 | 1.956 | 1.929 | 88 | 0.880 | 0.800 | 0.197 |
| 500 | 499 | 1.973 | 1.956 | 89 | 0.894 | 0.873 | 0.198 |
| 1000 | 999 | 1.983 | 1.973 | 90 | 0.904 | 0.938 | 0.199 |
| 2000 | 1999 | 1.990 | 1.983 | 91 | 0.912 | 0.997 | 0.200 |
| 5000 | 4999 | 1.995 | 1.991 | 92 | 0.921 | 1.066 | 0.200 |

![Programa de a del operador logarítmico para cuatro horizontes, frente al descenso lineal de GWO](impl_figs/fig_op_log.png)

*Figura 1. a(t) del operador logarítmico con T = 9, 99, 999 y 4999 (negro, con distinto trazo) y descenso lineal de GWO (gris). La línea horizontal marca a = 1. Curvas calculadas con la fórmula.*

### 2.5 Consecuencias para el funcionamiento

- **Exploración más larga.** Con el mismo número de ciclos, LCGWO pasa más tiempo con a > 1 que GWO: entre 67 % y 92 % de los ciclos, frente a 50 %.
- **Explotación comprimida al final.** Con E = 5000, a baja de 1 recién en el último 8 % de la corrida, y la media de a en el último 20 % todavía es mayor que 1 (1.066). Con E = 10 la transición es más gradual.
- **Mismo presupuesto, comportamiento distinto.** Dos particiones del mismo número de evaluaciones, por ejemplo 10 ciclos de 5000 lobos o 5000 ciclos de 10 lobos, producen curvas de a muy distintas. Con GWO la curva, vista en t/T, es la misma.
- **Lo que no hace.** El operador no reacciona a lo que pasa en la búsqueda; solo depende de t y de T. No se analiza aquí si esta forma mejora el resultado.

## 3. Operador de memoria

### 3.1 Estado

LCGWO guarda dos cosas entre ciclos:

- una memoria M_f de H = 6 casillas, todas iniciadas en 0.5;
- un puntero s que indica cuál casilla se escribe la próxima vez, iniciado en la primera.

```
self.m_f = np.full(self.memory_size or cm.PopulationSwarm(ctx.buff).size, 0.5)   # H = 6
self.slot = 0
```

El operador funciona en tres pasos: muestrea factores de la memoria (3.2), los usa en el movimiento (3.3) y aprende de los lobos que mejoraron (3.4).

### 3.2 Paso 1: muestreo de factores

Al inicio de cada ciclo, cada lobo i elige al azar una casilla k_i y sortea dos factores con el valor m = M_f[k_i] de esa casilla:

```
loc = self.m_f[ctx.rng.integers(0, len(self.m_f), n)]   # una casilla al azar por lobo
f_a, f_c = randc(ctx.rng, loc), randc(ctx.rng, loc)      # misma casilla, sorteos independientes
```

El sorteo RandC(m) tiene tres pasos:

1. Toma f = m + 0.1·Cauchy(0, 1).
2. Si f < 0, vuelve a sortear.
3. Si f > 1, lo recorta a 1.

La distribución de Cauchy tiene colas pesadas, así que la mayoría de los factores quedan cerca de m pero algunos caen lejos. El truncamiento desplaza los factores hacia el centro del intervalo [0, 1]:

- **Con m pequeño,** volver a sortear los negativos sube la media de los factores por encima de m.
- **Con m grande,** el recorte acumula masa en f = 1 y baja la media por debajo de m.

La tabla lo cuantifica con 1 000 000 de sorteos por valor de m, hechos con la misma función `randc` (semilla fija). Describe el sorteo, no corridas de optimización:

| m | Media de f | Mediana de f | Rango intercuartílico | P[f = 1] (%) |
|--:|--:|--:|:-:|--:|
| 0.1 | 0.221 | 0.141 | 0.080 – 0.249 | 4.7 |
| 0.3 | 0.364 | 0.316 | 0.239 – 0.417 | 5.0 |
| 0.5 | 0.533 | 0.510 | 0.426 – 0.610 | 6.7 |
| 0.7 | 0.705 | 0.707 | 0.619 – 0.807 | 10.7 |
| 0.9 | 0.864 | 0.905 | 0.815 – 1.000 | 26.0 |

![Densidad de los factores sorteados por RandC para tres valores de la casilla](impl_figs/fig_op_randc.png)

*Figura 2. Densidad de f = RandC(m) para m = 0.2, 0.5 y 0.8, estimada con 1 000 000 de sorteos por curva. La masa en f = 1, que el recorte acumula, no se dibuja; su probabilidad aparece en la leyenda.*

### 3.3 Paso 2: cómo entran los factores al movimiento

Los factores escalan los dos coeficientes del movimiento:

$$A = 2 f_A\, a\,(2 r_1 - 1), \qquad C = 4 f_C\, r_2, \qquad Y = L - A\,C\,|L - x|$$

Lo que multiplica a la distancia |L − x| es el producto κ = A·C = 8·fA·fC·a·(2r1 − 1)·r2. Su tamaño máximo es |κ| ≤ 8·fA·fC·a, así que la memoria escala el paso de forma multiplicativa:

| fA = fC | Cota de \|κ\| | Frente al valor inicial |
|--:|--:|--:|
| 0 | 0 | sin movimiento: la propuesta es la guía |
| 0.25 | 0.5·a | un cuarto |
| 0.5 (valor inicial) | 2·a | igual; A y C tienen las distribuciones de GWO |
| 1 | 8·a | cuatro veces |

Como fA y fC salen de la misma casilla, un valor alto de m tiende a subir los dos a la vez, y el efecto sobre κ es cuadrático.

### 3.4 Paso 3: aprendizaje

Después de evaluar a los hijos y aplicar la selección codiciosa, el operador actualiza la memoria con los lobos que mejoraron:

1. **Éxitos.** S es el conjunto de lobos cuyo hijo mejoró a su padre. Para cada uno, Δ_i = F_padre − F_hijo es la mejora.
2. **Pesos.** w_i = Δ_i / Σ Δ. Si la suma no es finita o es 0, todos pesan igual, w_i = 1/|S|.
3. **Valores.** Se juntan los fA y los fC de los éxitos en un solo conjunto, y cada valor recibe la mitad del peso de su lobo, w_i/2.
4. **Media de Lehmer ponderada.** Se calcula M = Σ peso·f² / Σ peso·f.
5. **Escritura.** M se guarda en la casilla s, y s avanza a la siguiente; después de la sexta vuelve a la primera.

Si no hay éxitos, o si el denominador es 0, la memoria y el puntero no cambian.

```
if good.any():
    diff = np.abs(gain[good])
    total = diff.sum()
    usable = np.isfinite(total) and total > 0
    w = diff / total if usable else np.full(len(diff), 1.0 / len(diff))
    f = np.concatenate([f_a[good], f_c[good]])
    weights = np.concatenate([w, w]) / 2.0
    den = np.sum(weights * f)
    if den > 0:
        self.m_f[self.slot] = np.sum(weights * f**2) / den
        self.slot = (self.slot + 1) % len(self.m_f)
```

### 3.5 Ejemplo numérico

Ejemplo ilustrativo, con valores inventados para mostrar la cuenta. En un ciclo mejoran dos lobos:

| Lobo | Mejora Δ | Peso w | fA | fC |
|:-:|--:|--:|--:|--:|
| 1 | 3 | 0.75 | 0.8 | 0.6 |
| 2 | 1 | 0.25 | 0.3 | 0.2 |

Cada factor pesa w/2: 0.375 para los del lobo 1 y 0.125 para los del lobo 2.

- Numerador: 0.375·(0.8² + 0.6²) + 0.125·(0.3² + 0.2²) = 0.375 + 0.01625 = 0.39125
- Denominador: 0.375·(0.8 + 0.6) + 0.125·(0.3 + 0.2) = 0.525 + 0.0625 = 0.5875
- Valor escrito en la casilla: 0.39125 / 0.5875 ≈ 0.666

La media aritmética ponderada de los mismos valores es 0.5875. La media de Lehmer queda por encima y más cerca de los factores del lobo que más mejoró.

### 3.6 Propiedades del aprendizaje

- **Sesgo hacia factores grandes.** La media de Lehmer ponderada siempre es mayor o igual que la media aritmética ponderada, y solo son iguales cuando todos los valores coinciden. Por eso la memoria tiende hacia factores, y pasos, más grandes que el promedio de los éxitos.
- **Cuenta cuánto se mejora, no cuántas veces.** Un éxito con mejora grande pesa más que varios con mejoras pequeñas. Los pesos se normalizan dentro del ciclo, así que la escala de la función objetivo no importa.
- **Un solo valor para A y C.** La memoria no distingue entre fA y fC: aprende una sola escala, que actúa sobre su producto.
- **Memoria corta.** Cada casilla se sobrescribe cada 6 ciclos con éxitos, así que la memoria refleja solo los últimos seis ciclos que produjeron mejoras. Los ciclos sin éxitos no la cambian.
- **Diversidad dentro del ciclo.** Las 6 casillas pueden tener valores distintos y cada lobo elige una al azar, así que en un mismo ciclo conviven pasos de distinto tamaño.
- **Retorno hacia el centro.** Por el truncamiento de la sección 3.2, los factores sorteados tienden hacia el centro de [0, 1] aunque la casilla esté en un extremo.

## 4. Cómo interactúan los dos operadores

El tamaño del paso depende de los dos operadores a la vez, a través del producto |κ| ≤ 8·fA·fC·a:

- **El logarítmico fija la escala en el tiempo.** Es igual para todos los lobos y solo depende de t y T.
- **La memoria ajusta esa escala según los éxitos recientes.** Además, puede variar de un lobo a otro.

Con E grande, a se mantiene cerca de 2 durante la mayor parte de la corrida, como muestra la tabla de la sección 2.4. En ese tramo, lo que cambia el tamaño del paso de un ciclo a otro es casi solo la memoria. En el tramo final, a cae a 0 y lleva el paso a 0 sea cual sea el valor de la memoria. Con E pequeño, a cambia durante toda la corrida, y los dos operadores actúan a la vez.

En resumen, el operador logarítmico decide cuándo termina la fase de pasos amplios, y la memoria decide qué tan amplios son mientras tanto.

## 5. Pseudocódigo

```
Algoritmo 1: LCGWO
Entrada: f, caja [lb, ub] en R^D, tamaño de población P, épocas E (E·P = NFE), H
Salida: la mejor solución de la población y su valor f

 1  T <- max(E - 1, 1)
 2  X <- InicializaUniforme(P, lb, ub);  F <- evalúa(X)            // P evaluaciones, cuentan en el NFE
 3  M_f[1..H] <- 0.5;  s <- 1
 4  para t = 1, ..., T hacer                                       // el único paro es el tope exacto de NFE
 5      a <- Planificación(t, T)
 6      ordena X por F con orden estable; L_1, L_2, L_3 <- las tres mejores posiciones
 7      (f_A, f_C) <- MuestreaFactores(M_f)
 8      para cada individuo i, guía j y coordenada d hacer
 9          r1, r2 <- U(0, 1) independientes
10          A <- 2 f_A[i] a (2 r1 - 1);  C <- 4 f_C[i] r2
11          Y_j[d] <- L_j[d] - A C |L_j[d] - X[i][d]|
12      fin para
13      hijo_i <- recorta( (Y_1 + Y_2 + Y_3) / 3, lb, ub )         // pesos iguales
14      Fh <- evalúa(hijos)                                        // P evaluaciones
15      éxitos S <- { i : Fh[i] < F[i] }
16      mejoras[i] <- F[i] - Fh[i] para i en S                     // antes de reemplazar al padre
17      X[i] <- hijo_i;  F[i] <- Fh[i] para i en S                 // selección codiciosa
18      ActualizaMemoria(M_f, s, S, f_A, f_C, mejoras)
19  fin para
20  devuelve la mejor posición de X y su valor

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
 2  suma <- Σ mejoras[i] para i en S                                // mejoras[i] = Δ_i, ya calculadas
 3  w_i <- mejoras[i] / suma si suma es finita y > 0; en otro caso w_i <- 1 / |S|
 4  valores <- {f_A[i]} ∪ {f_C[i]} para i en S;  pesos <- w_i / 2, repetidos para f_A y f_C
 5  den <- Σ pesos · valores
 6  si den > 0:
 7      M_f[s] <- Σ pesos · valores^2 / den                        // media de Lehmer ponderada
 8      s <- s mod H + 1
```

GWO es el mismo algoritmo sin las líneas 3, 7, 16 y 18, con $A \leftarrow a(2 r_1 - 1)$, $C \leftarrow 2 r_2$, la distancia $|C L_j[d] - X[i][d]|$ y la planificación lineal $a = 2 - 2t/T$.

## 6. Diferencias frente a GWO

| Elemento | GWO | LCGWO |
|---|---|---|
| Programa de a | 2 − 2t/T (lineal) | 2(1 − (t/T)^ln(t+1)) |
| Movimiento | L − A·\|C·L − x\| | L − A·C·\|L − x\| (invariante a traslaciones) |
| A | a(2r1 − 1) | 2·fA·a(2r1 − 1) |
| C | 2r2 | 4·fC·r2 |
| Memoria adaptativa | no tiene | 6 casillas, Cauchy truncada, media de Lehmer ponderada |
| Selección | codiciosa | codiciosa |
| Presupuesto | 50 000 NFE exactas, T = E − 1 actualizaciones | igual |

Con fA = fC = 0.5, A y C coinciden con los de GWO; la diferencia que queda en el movimiento es dónde se aplica C.

## 7. Implementación de LCGWO

### 7.1 Núcleo del movimiento

```
@cm.module
class Kernels:
    @cm.precompile
    def invariant_hunt(  # noqa: PLR0913
        x: np.ndarray,
        leaders: np.ndarray,
        r1: np.ndarray,
        r2: np.ndarray,
        f_a: np.ndarray,
        f_c: np.ndarray,
        a: float,
    ) -> np.ndarray:
        """Mean over the leaders of ``X - A * C * |X - x|``; ``A`` and ``C`` are drawn per dimension."""
        out = np.empty_like(x)
        for i in range(x.shape[0]):
            for d in range(x.shape[1]):
                total = 0.0
                for j in range(leaders.shape[0]):
                    big_a = 2.0 * f_a[i] * a * (2.0 * r1[i, j, d] - 1.0)  # f_a = 0.5 -> GWO's A
                    big_c = 4.0 * f_c[i] * r2[i, j, d]  # f_c = 0.5 -> GWO's C = 2 rand
                    total += leaders[j, d] - big_a * big_c * abs(leaders[j, d] - x[i, d])
                out[i, d] = total / leaders.shape[0]
        return out
```

### 7.2 Funciones auxiliares

```
def horizon(ctx: Context) -> int:
    """T_eff = epochs - 1: the initial population spends one epoch of the exact budget (epoch * pop_size
    evaluations), so evolve runs t = 1 .. epochs - 1 and the schedules reach a = 0 at the last update."""
    return max(int(ctx.epochs) - 1, 1)


def ranked(ctx: Context) -> tuple[np.ndarray, np.ndarray]:
    """Positions and the three best of them (the lab always minimises)."""
    pop = cm.PopulationSwarm(ctx.buff)
    x = np.array(cm.cast(pop.X), dtype=float)
    return x, x[np.argsort(np.array(cm.cast(pop.F), dtype=float), kind="stable")[:3]]


def randc(rng: np.random.Generator, loc: np.ndarray) -> np.ndarray:
    """Truncated Cauchy: f ~ Cauchy(loc, 0.1), redrawn while f < 0, capped at 1."""
    f = loc + 0.1 * rng.standard_cauchy(len(loc))
    negative = f < 0
    while negative.any():
        f[negative] = loc[negative] + 0.1 * rng.standard_cauchy(int(negative.sum()))
        negative = f < 0
    return np.asarray(np.minimum(f, 1.0))
```

### 7.3 Clase LCGWO (`ILSMGWO` en el código)

```
@cm.template
class ILSMGWO(Kernels):
    """
    ILSMGWO: Invariant Log-nonlinear Shared-Memory Grey Wolf Optimizer.

    LSMGWO without its bias toward the origin. The move uses the distance C·|X_j - x| instead of
    |C·X_j - x|, and A and C are drawn per dimension, so the search is invariant to translating the
    problem (f(x) and f(x - o) on shifted bounds give the same trajectory for the same seed). The adaptive
    memory is L-SHADE's (H = 6 slots at 0.5, a random slot per wolf, truncated Cauchy, weighted Lehmer mean
    over successes) and it scales A and C.

    Per epoch t of T (1-based):
        * a = 2 * (1 - (t / T) ** ln(t + 1))                              (ln(t + 1): a > 0 at t = 1)
        * leaders X_1..X_3 = the 3 best wolves
        * for wolf i: fA_i, fC_i = randc(M_f[random slot])
          for each leader j and dimension d:
              A = 2 * fA_i * a * (2 * rand - 1),   C = 4 * fC_i * rand
              Y_j = X_j - A * C * |X_j - x_i|
          x_i' = mean(Y_1, Y_2, Y_3), clipped to the bounds
        * greedy parent/child selection
        * S = wolves whose child improved; if S is not empty:
          w_i = |f_child - f_parent| / sum over S;
          M_f[k] = weighted Lehmer mean of {fA_i, fC_i : i in S};  k = (k + 1) mod H
    """

    CATEGORY = "swarm"

    memory_size: cm.Argument[int, (0, 10000), 6]  # slots H (L-SHADE uses 6); 0 means H = pop_size

    def initialize(self, ctx: Context) -> None:
        uniform_init(ctx)
        self.m_f = np.full(self.memory_size or cm.PopulationSwarm(ctx.buff).size, 0.5)
        self.slot = 0

    def evolve(self, e: int, ctx: Context) -> None:
        t = e + 1  # cmenpy counts epochs from 0
        a = 2.0 * (1.0 - (t / horizon(ctx)) ** np.log(t + 1.0))
        x, leaders = ranked(ctx)
        n, ndim = x.shape
        loc = self.m_f[ctx.rng.integers(0, len(self.m_f), n)]
        f_a, f_c = randc(ctx.rng, loc), randc(ctx.rng, loc)
        shape = (n, len(leaders), ndim)
        children = self.invariant_hunt(x, leaders, ctx.rng.random(shape), ctx.rng.random(shape), f_a, f_c, a)
        good, gain = greedy(ctx, ctx.bounds.clip(children))

        if good.any():
            diff = np.abs(gain[good])
            total = diff.sum()
            usable = np.isfinite(total) and total > 0
            w = diff / total if usable else np.full(len(diff), 1.0 / len(diff))
            f = np.concatenate([f_a[good], f_c[good]])
            weights = np.concatenate([w, w]) / 2.0
            den = np.sum(weights * f)
            if den > 0:
                self.m_f[self.slot] = np.sum(weights * f**2) / den
                self.slot = (self.slot + 1) % len(self.m_f)
```

## 8. Implementación de GWO

### 8.1 Clase GWO

Usa el horizonte T = E − 1, igual que LCGWO.

```
@cm.template
class GWO(GWOKernels):
    """The collection's GWO with the sweep's horizon: a = 2 - 2 t / T_eff, so a = 0 at the last update."""

    CATEGORY = "swarm"

    def initialize(self, ctx: Context) -> None:
        uniform_init(ctx)

    def evolve(self, e: int, ctx: Context) -> None:
        x, leaders = ranked(ctx)
        a = 2.0 - 2.0 * (e + 1) / horizon(ctx)
        shape = (len(x), len(leaders), x.shape[1])
        greedy(ctx, ctx.bounds.clip(self.hunt(x, leaders, ctx.rng.random(shape), ctx.rng.random(shape), a)))
```

### 8.2 Núcleo del movimiento de GWO

```
@cm.module
class _Kernels:
    @cm.precompile
    def hunt(x: np.ndarray, leaders: np.ndarray, r1: np.ndarray, r2: np.ndarray, a: float) -> np.ndarray:
        """Mean pull of the leaders: ``L - A * |C * L - x|`` with ``A = a(2 r1 - 1)``, ``C = 2 r2``."""
        out = np.empty_like(x)
        for i in range(x.shape[0]):
            for j in range(x.shape[1]):
                total = 0.0
                for k in range(leaders.shape[0]):
                    distance = abs(2.0 * r2[i, k, j] * leaders[k, j] - x[i, j])
                    total += leaders[k, j] - a * (2.0 * r1[i, k, j] - 1.0) * distance
                out[i, j] = total / leaders.shape[0]
        return out
```

## 9. Notas

- El código sortea primero fA para todos los lobos y después fC para todos; el pseudocódigo lo escribe lobo por lobo. Solo cambia el orden en que se consumen los números aleatorios.
- `memory_size = 0` haría H igual al tamaño de la población; no se usó: todas las corridas tienen H = 6.
