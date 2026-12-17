## 2. Operador logarítmico: el programa de a

### 2.1 Definición

En cada ciclo t = 1, …, T, con T = E − 1, ILSMGWO calcula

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

El programa no depende del estado de la búsqueda: con el mismo E, la curva es siempre la misma. La parte adaptativa de ILSMGWO es la memoria (sección 3).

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

- **Exploración más larga.** Con el mismo número de ciclos, ILSMGWO pasa más tiempo con a > 1 que GWO: entre 67 % y 92 % de los ciclos, frente a 50 %.
- **Explotación comprimida al final.** Con E = 5000, a baja de 1 recién en el último 8 % de la corrida, y la media de a en el último 20 % todavía es mayor que 1 (1.066). Con E = 10 la transición es más gradual.
- **Mismo presupuesto, comportamiento distinto.** Dos particiones del mismo número de evaluaciones, por ejemplo 10 ciclos de 5000 lobos o 5000 ciclos de 10 lobos, producen curvas de a muy distintas. Con GWO la curva, vista en t/T, es la misma.
- **Lo que no hace.** El operador no reacciona a lo que pasa en la búsqueda; solo depende de t y de T. No se analiza aquí si esta forma mejora el resultado.

## 3. Operador de memoria

### 3.1 Estado

ILSMGWO guarda dos cosas entre ciclos:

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
