# Dinámica de Búsqueda y Escalabilidad Dimensional de GWOLN frente a GWO: Análisis de Regímenes Poblacionales y Fenómenos de Convergencia

**Autores:**
- **Ing. Diego-Sealtiel Valderrama Garcia** *(Propuesta, implementación, pruebas y evaluación)*
- **Dr. Erik Cuevas** *(Supervisión y dirección metodológica)*
- **Dra. Alma Nayeli Rodriguez Vazquez** *(Supervisión y dirección metodológica)*
- **Ing. Carlos Donaldo Hernandez** *(Colaborador activo en conceptualización, análisis y pruebas)*
- **Ariel Alejandro Cazares Ventura** *(Colaborador y dirección de pruebas)*
- **Mtro. Oscar Alan Gonzales** *(Coautor)*
- **Mtro. Fernando Vegas** *(Coautor)*

---

## Resumen

El Optimizador de Lobos Grises con Decaimiento Logarítmico Natural (**GWOLN**) modifica el GWO canónico mediante tres cambios acoplados: (i) un planificador potencia-logarítmico $t(e, E_{\max}) = (e/E_{\max})^{\ln(\max(e,2))}$ para el parámetro de control $a(e)$, (ii) el acoplamiento del vector de cercado $\mathbf{C}_k = a(e)\mathbf{r}_{2,k}$ y (iii) selección voraz elitista por individuo. Este trabajo evalúa qué mejoras reales producen estas modificaciones frente al GWO canónico sobre 14 funciones continuas de `Opfunu`, analizadas **dimensión por dimensión** ($d \in \{10, 30, 50, 80, 120, 300, 500\}$) bajo seis regímenes $E_{\max} \times N$ de $50,000$ evaluaciones nominales (30 corridas por instancia).

Los resultados demuestran que la ventaja de GWOLN depende fuertemente de la dimensión y de la proporción épocas $\times$ población. En poblaciones masivas (`10×5000`), la selección voraz y la caída rápida de $a(e)$ permiten a GWOLN dominar de forma uniforme desde 30D hasta 500D (11–12 victorias sobre 14 funciones, rango de Friedman $1.00$–$1.14$). En el régimen de referencia de horizonte largo `5000×10`, el desglose por dimensión revela un equilibrio estadístico global ($p_{\text{Friedman}} \geq 0.1088$) producto de especializaciones opuestas: en 10D–30D ambos algoritmos saturan en empates sobre funciones centradas; en 50D GWOLN alcanza su mejor rango de Friedman ($1.2857$ frente a $1.7143$); y en 300D–500D GWOLN supera con claridad en paisajes multimodales separables como `Alpine01` (100% de éxito) y `Rastrigin` ($5.00\times 10^{-13}$ vs. $4.4737$ en 300D), además de `Salomon_500D` y `DixonPrice_500D`, mientras GWO conserva ventaja en valles no separables (`Zacharov`), ruido aditivo (`Quartic`) y óptimos desplazados (`ShiftedAckley`).

**Palabras clave:** Optimización continua; Grey Wolf Optimizer; GWOLN; Escalabilidad dimensional; Selección voraz; Estadística no paramétrica.

---

## 1. Introducción

El Optimizador de Lobos Grises canónico (**GWO**; Mirjalili et al., 2014) regula la transición entre exploración y explotación con un decaimiento lineal fijo ($a = 2(1 - e/E_{\max})$), perturba la presa mediante $\mathbf{C}_k = 2\mathbf{r}_{2,k}$ y reemplaza a toda la población en cada época sin filtro elitista individual. Aunque es simple y eficaz en problemas de baja dimensión, ese esquema suele perder diversidad prematuramente en paisajes multimodales de alta dimensión o carecer de presión selectiva cuando la población es grande y el número de épocas es reducido.

Para superar estas limitaciones, **GWOLN** introduce tres modificaciones simultáneas sobre GWO:
1. **Planificador potencia-logarítmico:** reemplaza la recta lineal por $a_{\text{GWOLN}}(e) = 2\bigl(1 - (e/E_{\max})^{\ln(\max(e,2))}\bigr)$, adaptando la duración de la fase exploratoria ($a \geq 1$) al horizonte $E_{\max}$.
2. **Vector de cercado acoplado:** sustituye $\mathbf{C}_k = 2\mathbf{r}_{2,k}$ por $\mathbf{C}_k = a_{\text{GWOLN}}(e)\mathbf{r}_{2,k}$, reduciendo progresivamente la amplitud de perturbación conforme avanza la búsqueda.
3. **Selección voraz elitista:** conserva al candidato únicamente si mejora o iguala la aptitud previa del individuo, evitando retrocesos generacionales.

En lugar de resumir el desempeño con un promedio mezclado sobre todas las dimensiones —lo que distorsiona la comparativa al combinar escalas con comportamientos opuestos—, este artículo evalúa **dimensión por dimensión** ($10\text{D}$ a $500\text{D}$) sobre 14 funciones de prueba y seis regímenes $E_{\max} \times N$. El objetivo es directo: explicar **en qué se diferencia GWOLN del GWO canónico**, **en qué dimensiones y paisajes lo mejora** y **por qué ocurren las inversiones de desempeño** observadas en los datos experimentales.

---

## 2. Trabajos Relacionados

Dentro de la familia GWO (Faris et al., 2018; Rezaei et al., 2018), diversas variantes han buscado corregir la pérdida temprana de diversidad del decaimiento lineal. Propuestas como **mGWO** (Mittal et al., 2016) e **IGWO** (Long et al., 2018) emplean planificadores no lineales basados únicamente en la fracción $e/E_{\max}$, manteniendo intacto el vector $\mathbf{C}_k = 2\mathbf{r}_2$ y el reemplazo generacional. Por su parte, **I-GWO** (Nadimi-Shahraki et al., 2021) incorpora aprendizaje dimensional (DLH) junto con selección voraz individual.

Al mismo tiempo, análisis teóricos y empíricos recientes han mostrado que los operadores tipo GWO son sensibles al sesgo hacia el origen (Niu et al., 2019; Kůdela, 2022) y a la asignación de evaluaciones entre población y épocas (Piotrowski et al., 2017). A diferencia de mGWO, IGWO e I-GWO, GWOLN combina un exponente dependiente de la época $\ln(\max(e,2))$, el acoplamiento $\mathbf{C}_k = a\mathbf{r}_2$ y selección voraz directa, generando un perfil dimensional propio que se caracteriza a continuación.

---

## 3. Diferencias de GWOLN frente a GWO Canónico

### 3.1. Comparación estructural y formulación

En un espacio acotado $X = \prod_{j=1}^d [P_{\text{lb},j}, P_{\text{ub},j}] \subset \mathbb{R}^d$, ambos algoritmos ordenan la población por aptitud para identificar la tríada líder $\{\mathbf{X}_\alpha, \mathbf{X}_\beta, \mathbf{X}_\delta\}$ y generan tres candidatos por agente $i$ mediante $\mathbf{D}_k = |\mathbf{C}_k \odot \mathbf{X}_k - \mathbf{X}_i^{(e-1)}|$ y $\mathbf{X}_{\text{cand},k} = \mathbf{X}_k - \mathbf{A}_k \odot \mathbf{D}_k$, promediando $\mathbf{X}_{\text{new},i} = \frac{1}{3}(\mathbf{X}_{\text{cand},\alpha} + \mathbf{X}_{\text{cand},\beta} + \mathbf{X}_{\text{cand},\delta})$. La Tabla 1 resume exactamente qué cambia en GWOLN frente al GWO canónico.

| Componente | GWO Canónico | GWOLN | Efecto operativo directo |
| :--- | :--- | :--- | :--- |
| **Planificador $a(e)$** | $2\bigl(1 - e/E_{\max}\bigr)$ (cruce $a=1$ fijo al 50%) | $2\bigl(1 - (e/E_{\max})^{\ln(\max(e,2))}\bigr)$ | Acelera explotación si $E_{\max}=10$; prolonga $a \geq 1$ hasta 92.11% si $E_{\max}=5000$. |
| **Vector de cercado $\mathbf{C}_k$** | $\mathbf{C}_k = 2\mathbf{r}_{2,k}$ ($\mathbb{E}[\mathbf{C}_k]=\mathbf{1}$) | $\mathbf{C}_k = a(e)\mathbf{r}_{2,k}$ ($\mathbb{E}[\mathbf{C}_k]=\frac{a}{2}\mathbf{1}$) | Contrae la amplitud del cercado hacia $\mathbf{0}$ conforme $a \to 0$. |
| **Reemplazo poblacional** | Generacional directo: $\mathbf{X}_i^{(e)} = \mathbf{X}_{\text{new},i}$ | Voraz elitista: $\arg\min_{\mathbf{z}\in\{\mathbf{X}_i^{(e-1)}, \mathbf{X}_{\text{new},i}\}} f(\mathbf{z})$ | Garantiza no retroceso individual $f(\mathbf{X}_i^{(e)}) \leq f(\mathbf{X}_i^{(e-1)})$. |
| **Complejidad por época** | $O(N(d + \log N))$ | $O(N(d + \log N))$ | Mismo orden asintótico; sobrecosto temporal medido entre $+4.6\%$ y $+6.2\%$. |

*Tabla 1. Diferencias estructurales entre GWO canónico y GWOLN.*

```text
Algoritmo 1: GWOLN
Entrada: N (población), d (dimensión), E_max (épocas), límites [P_lb, P_ub]^d, f(x)
 1: Inicializar P^(0) en [P_lb, P_ub]^d, evaluar f(X_i^(0)) e identificar {X_alpha, X_beta, X_delta}
 2: Para e = 1 hasta E_max hacer:
 3:   t <- (e / E_max) ** ln(max(e, 2)) ;  a <- 2.0 * (1.0 - t)
 4:   Para cada agente i = 1..N y líder k en {alpha, beta, delta} hacer:
 5:     A_k <- a * (2.0 * r_1 - 1) ;  C_k <- a * r_2          // r_1, r_2 ~ U(0, 1)^d
 6:     D_k <- |C_k ⊙ X_k - X_i^(e-1)| ;  X_cand,k <- X_k - A_k ⊙ D_k
 7:   X_new,i <- promedio(X_cand,alpha, X_cand,beta, X_cand,delta) con reparación de fronteras
 8:   Evaluar f(X_new,i) y aplicar selección voraz: X_i^(e) <- argmin_{X_i^(e-1), X_new,i} f(z)
 9:   Actualizar {X_alpha, X_beta, X_delta} sobre P^(e)
10: Retornar X_alpha, f(X_alpha)
```

La Tabla 2 y la Figura 1 cuantifican el desplazamiento de la fase exploratoria ($a \geq 1$) inducido por el planificador de GWOLN en los seis horizontes evaluados.

| Régimen ($E_{\max} \times N$) | $a_{\text{GWOLN}}(1)$ | $a_{\text{GWOLN}}(2)$ | Máximo local ($\sqrt{E_{\max}}$) | Cruce $a = 1$ ($\%\,E_{\max}$) | 1.ª época $a \leq 1$ | Pendiente final | Media $\bar{a}_{\text{GWOLN}}$ vs. $\bar{a}_{\text{GWO}}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `10×5000` | 1.5946 | 1.3445 | 3.16 (1.4686) | 70.04% | 8 (80.00%) | -4.6052 | 1.0545 vs. 0.9000 |
| `50×1000` | 1.8671 | 1.7852 | 7.07 (1.9564) | 83.02% | 42 (84.00%) | -7.8240 | 1.5134 vs. 0.9800 |
| `100×500` | 1.9178 | 1.8671 | 10.00 (1.9900) | 85.57% | 86 (86.00%) | -9.2103 | 1.6002 vs. 0.9900 |
| `500×100` | 1.9731 | 1.9565 | 22.36 (1.9999) | 89.26% | 447 (89.40%) | -12.4292 | 1.7084 vs. 0.9980 |
| `1000×50` | 1.9833 | 1.9731 | 31.62 (2.0000) | 90.32% | 904 (90.40%) | -13.8155 | 1.7370 vs. 0.9990 |
| `5000×10` | 1.9945 | 1.9912 | 70.71 (2.0000) | 92.11% | 4606 (92.12%) | -17.0344 | 1.7847 vs. 0.9998 |

*Tabla 2. Parámetros exactos del planificador $a_{\text{GWOLN}}(e)$ en los seis regímenes evaluados.*

![Comparación de planificadores de control entre GWO lineal y GWOLN](../figures/fig01_decay_schedule.svg)

*Figura 1. Planificador de control $a(e)$: (a) evolución frente al progreso normalizado $e/E_{\max}$; (b) porcentaje de épocas con $a \geq 1$ por régimen (del 70.0% en `10×5000` al 92.1% en `5000×10`).*

### 3.2. Resumen de fenómenos dinámicos

Los tres cambios de GWOLN producen cuatro fenómenos concretos que explican su comportamiento frente a GWO:
- **Meseta exploratoria dependiente de $E_{\max}$:** en `10×5000`, $a_{\text{GWOLN}}(1)=1.59$ arranca por debajo de GWO ($1.80$) y explota de inmediato; en `500×100` y `5000×10`, $\ln(\max(e,2))$ sostiene $a \approx 2$ hasta el $89.4\%$–$92.1\%$ del horizonte antes de caer bruscamente. Sin embargo, `500×100` solo dispone de $54$ épocas finales con $a < 1$, mientras `5000×10` conserva $395$ épocas completas para refinar.
- **Contracción radial hacia el origen:** como $\mathbb{E}[\mathbf{C}_k] = (a/2)\mathbf{1} \to \mathbf{0}$, la presa virtual $\mathbf{C}_k \odot \mathbf{X}_k$ se contrae hacia $\mathbf{0}$. Esto acelera la convergencia en óptimos centrados ($\mathbf{x}^*=\mathbf{0}$, como `Alpine01` y `Rastrigin`), pero introduce una distancia residual $(1-a)|x_j^*|$ que dificulta el muestreo fino en óptimos desplazados (`ShiftedAckley`).
- **Filtro voraz y diversidad aparente:** la selección voraz acelera el descenso cuando $N$ es grande (`10×5000`) o en paisajes multimodales separables, pero bajo $N$ pequeño y $a \approx 2$ rechaza casi toda perturbación amplia, manteniendo alta diversidad aparente hasta que $a$ cae, y puede retener picos favorables de ruido puntual en `Quartic`.
- **Sensibilidad a acoplamiento cruzado:** al operar coordenada a coordenada sin rotación de covarianza, la rigidez del filtro voraz penaliza el avance diagonal en valles no separables como `Zacharov` en dimensiones medias y altas.

---

## 4. Protocolo Experimental

Las pruebas abarcan 14 funciones continuas de `Opfunu` (Van Thieu, 2024) con óptimo global $f^* = 0.0$: 11 centradas en $\mathbf{0}$ (`Ackley01`, `Alpine01`, `ChungReynolds`, `Csendes`, `Griewank`, `Quartic`, `Rastrigin`, `Salomon`, `Sphere`, `XinSheYang01`, `Zacharov`), 2 no centradas (`Rosenbrock` en $\mathbf{1}$, `DixonPrice` en $x_j^* \neq 0$) y 1 desplazada (`ShiftedAckley`, $\mathbf{x}^* = \mathbf{o} \neq \mathbf{0}$). Cada función se evalúa en siete dimensiones ($d \in \{10, 30, 50, 80, 120, 300, 500\}$) con $30$ corridas independientes y tolerancia de éxito $10^{-8}$, bajo seis configuraciones $E_{\max} \times N$ (`10×5000`, `50×1000`, `100×500`, `500×100`, `1000×50` y `5000×10`) con paridad exacta de evaluaciones entre GWOLN y GWO dentro de cada régimen ($50,010$ NFE en `5000×10`).

Para evitar distorsiones por escalabilidad diferencial, **el análisis se realiza dimensión por dimensión**: en cada corte $d$ se evalúan por separado las 14 funciones mediante el rango medio de Friedman ($k=2$; Friedman, 1937; Derrac et al., 2011) —tanto en su versión consciente de empates (*tie-aware*) como estricta— y el contraste pareado de Wilcoxon (Wilcoxon, 1945) con corrección de Holm-Bonferroni dentro de cada dimensión ($m=14$, $\alpha=0.05$; Holm, 1979), reportando victorias/empates/derrotas (`+/=/-`) y efectividad global $\text{OE}\% = \frac{14 - L}{14} \times 100$.

---

## 5. Resultados y Comparativa frente a GWO

### 5.1. Análisis dimensión por dimensión en el régimen base `5000×10`

El régimen `5000×10` ($5,000$ épocas $\times$ $10$ individuos, $50,010$ NFE) representa la configuración de referencia más equilibrada en presupuesto ($+0.02\%$ sobre $50,000$). La Tabla 3 y la Figura 2 muestran la evolución de GWOLN frente a GWO corte por corte de `10D` a `500D`.

| Dimensión | Friedman (tie-aware) GWOLN / GWO | $p_{\text{Friedman}}$ | Friedman estricto GWOLN / GWO | Wilcoxon crudo (+/=/-) | Holm por dimensión (+/=/-) | OE% (Holm dim.) | Div. media (GWOLN / GWO) | Expl.% (GWOLN / GWO) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **10D** | 1.5357 / 1.4643 | 0.7893 | 1.5357 / 1.4643 | 2 / 11 / 1 | 1 / 12 / 1 | 92.9% | 0.136 / 0.087 | 1.50% / 0.97% |
| **30D** | 1.4286 / 1.5714 | 0.5930 | 1.2500 / 1.7500 | 2 / 12 / 0 | 0 / 14 / 0 | 100.0% | 0.169 / 0.115 | 1.95% / 1.30% |
| **50D** | **1.2857** / 1.7143 | 0.1088 | **1.1429** / 1.8571 | 2 / 11 / 1 | 2 / 11 / 1 | 92.9% | 0.189 / 0.127 | 2.26% / 1.50% |
| **80D** | 1.4643 / 1.5357 | 0.7893 | 1.2857 / 1.7143 | 2 / 10 / 2 | 2 / 10 / 2 | 85.7% | 0.203 / 0.135 | 2.76% / 1.71% |
| **120D** | 1.6071 / 1.3929 | 0.4227 | 1.5000 / 1.5000 | 2 / 9 / 3 | 2 / 10 / 2 | 85.7% | 0.219 / 0.139 | 3.34% / 1.92% |
| **300D** | 1.5714 / 1.4286 | 0.5930 | 1.5000 / 1.5000 | 2 / 7 / 5 | 2 / 8 / 4 | 71.4% | 0.247 / 0.158 | 4.64% / 2.47% |
| **500D** | 1.5000 / 1.5000 | 1.0000 | 1.4286 / 1.5714 | 4 / 6 / 4 | **4 / 6 / 4** | 71.4% | 0.319 / 0.186 | 7.77% / 3.58% |

*Tabla 3. Desempeño de GWOLN frente a GWO dimensión por dimensión en `5000×10` (14 funciones por corte).*

![Desempeño dimensión por dimensión en 5000x10](../figures/fig02_dimensional_5000_10.svg)

*Figura 2. Perfil dimensional en `5000×10`: (a) rango medio de Friedman por dimensión; (b) balance Holm-Bonferroni (`+/=/-`) sobre 14 funciones por dimensión.*

El desglose por dimensión revela tres zonas diferenciadas:
- **Baja dimensión (`10D`–`30D`):** ambos algoritmos resuelven con precisión similar las funciones centradas (`Sphere_10D`: `0.0000` en ambos; `Ackley01_10D`: `3.64e-15` vs. `3.52e-15`), concentrando 12 y 14 empates Holm respectivamente. En `10D`, GWOLN supera en `Quartic` (`1.92e-04` vs. `3.51e-04`, $p_{\text{Holm}}=0.0333$) y cede en `ShiftedAckley` (`1.1096` vs. `0.9833`, $p_{\text{Holm}}=0.0158$). En `30D`, GWOLN obtiene mejores medias crudas en 10 de 14 funciones (rango estricto `1.2500`), con $\text{OE} = 100.0\%$.
- **Dimensión media (`50D`–`80D`):** en `50D` GWOLN alcanza su mejor rango de Friedman (`1.2857` tie-aware; `1.1429` estricto), impulsado por sus primeras victorias significativas en `Alpine01` y `Rastrigin` frente a una sola derrota en `Zacharov`.
- **Alta dimensión (`120D`–`500D`):** los empates se reducen de `14` (`30D`) a `6` (`500D`), exponiendo una **especialización por paisaje (`4/6/4` en `500D`)**: GWOLN gana en 4 funciones multimodales/no centradas (`Alpine01`, `Rastrigin`, `Salomon`, `DixonPrice`), empata en 6 funciones unimodales/no separables y cede en 4 (`Zacharov`, `Quartic`, `ShiftedAckley`, `XinSheYang01`).

### 5.2. Resultados por función en `5000×10`: dónde supera GWOLN a GWO

La Tabla 4 detalla el resultado exacto de las 14 funciones a través de las siete dimensiones en `5000×10`.

| Función | Óptimo $\mathbf{x}^*$ | 10D | 30D | 50D | 80D | 120D | 300D | 500D | Balance (+/=/-) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `Ackley01` | $\mathbf{0}$ | = | = | = | = | = | = | = | 0/7/0 |
| `Alpine01` | $\mathbf{0}$ | = | = | **+** | **+** | **+** | **+** | **+** | **5/2/0** |
| `ChungReynolds` | $\mathbf{0}$ | = | = | = | = | = | = | = | 0/7/0 |
| `Csendes` | $\mathbf{0}$ | = | = | = | = | = | = | = | 0/7/0 |
| `DixonPrice` | $x_j^* \neq 0$ | = | = | = | **-** | **-** | **-** | **+** | 1/3/3 |
| `Griewank` | $\mathbf{0}$ | = | = | = | = | = | = | = | 0/7/0 |
| `Quartic` | $\mathbf{0}$ | **+** | = | = | = | = | **-** | **-** | 1/4/2 |
| `Rastrigin` | $\mathbf{0}$ | = (+) | = (+) | **+** | **+** | **+** | **+** | **+** | **5/2/0** |
| `Rosenbrock` | $\mathbf{1}$ | = | = | = | = | = | = | = | 0/7/0 |
| `Salomon` | $\mathbf{0}$ | = | = (+) | = | = | = | = | **+** | 1/6/0 |
| `Sphere` | $\mathbf{0}$ | = | = | = | = | = | = | = | 0/7/0 |
| `XinSheYang01` | $\mathbf{0}$ | = | = | = | = | = | = (-) | **-** | 0/6/1 |
| `Zacharov` | $\mathbf{0}$ | = | = | **-** | **-** | **-** | **-** | **-** | 0/2/5 |
| `ShiftedAckley` | $\mathbf{o} \neq \mathbf{0}$ | **-** | = | = | = | = (-) | **-** | **-** | 0/4/3 |

*Tabla 4. Resultados por función y dimensión en `5000×10` bajo corrección Holm-Bonferroni por dimensión ($m=14$; entre paréntesis el signo crudo cuando difiere).*

![Matriz visual de desempeño por función y dimensión en 5000x10](../figures/fig04_5000_10_function_dim_matrix.svg)

*Figura 3. Mapa visual de la Tabla 4 en `5000×10`: signo Holm (`+` azul, `=` gris, `-` naranja) y tasa de éxito de GWOLN (%) para cada función y dimensión.*

![Tasa de éxito y error medio dimensional en 5000x10](../figures/fig05_success_rate_profiles.svg)

*Figura 4. Escalamiento dimensional en `5000×10` (`10D` a `500D`): (a) tasa de éxito ($f < 10^{-8}$); (b) error medio en escala logarítmica para paisajes contrastantes.*

Comparado con el GWO canónico, las Figuras 3–5 muestran cuatro comportamientos bien definidos:
1. **Superioridad de GWOLN en multimodales separables (`Alpine01`, `Rastrigin`, `Salomon`):** En `Alpine01`, GWOLN alcanza **100% de éxito** en `300D` (`9.80e-60` vs. `8.29e-05`, $p_{\text{Holm}}=2.61\times 10^{-8}$) y `500D` (`9.43e-43` vs. `1.33e-04`), frente a 83% y 70% de GWO. En `Rastrigin_300D`, GWOLN reduce el error medio a `5.00e-13` (100% éxito) mientras GWO queda atrapado en `4.4737` (47% éxito); en `500D`, mantiene `5.88e-01` (93% éxito) frente a `5.4790` (40% éxito). La combinación de retención elitista durante la meseta $a \approx 2$ y contracción final $\mathbf{C}_k = a\mathbf{r}_2 \to \mathbf{0}$ explica esta mejora sustancial, también visible en `Salomon_500D` (`0.4272` vs. `0.5065`, $p_{\text{Holm}}=6.10\times 10^{-3}$).
2. **Paridad en unimodales centradas (`Sphere`, `ChungReynolds`, `Csendes`, `Griewank`, `Ackley01`):** Con $5,000$ épocas ambos alcanzan 100% de éxito (`Sphere_500D`: `6.90e-69` vs. `5.79e-60`; `Ackley01_500D`: `1.95e-14` vs. `2.32e-14`), resultando estadísticamente equivalentes.
3. **Ventaja de GWO en valles no separables y ruido (`Zacharov`, `Quartic`):** En `Zacharov`, el acoplamiento cruzado favorece al reemplazo flexible de GWO desde `50D` (`1.72e-15` vs. `1.62e-13`) hasta `500D` (`2,630.2` vs. `3,292.4`, $p_{\text{Holm}}=2.61\times 10^{-8}$). En `Quartic`, GWO es más estable en `300D`–`500D` (`9.73e-03` vs. `1.56e-02` en `500D`) porque no fija fluctuaciones de ruido puntual. En `DixonPrice`, ambos convergen cerca de $2/3$, pero en `500D` GWOLN conserva estabilidad (`0.6667 ± 1.30e-05` vs. `0.6778 ± 0.0609`, $p_{\text{Holm}}=6.35\times 10^{-4}$). En `XinSheYang01`, ambos logran 100% de éxito hasta `120D`, pero en `500D` el término exponencial amplifica el rezago de GWOLN (`2.17e+148` vs. `1.53e+36`).
4. **Efecto del desplazamiento (`Ackley01` vs. `ShiftedAckley`, Figura 5):** Al desplazar el óptimo fuera del origen, ambos bajan a 0% de éxito y GWO supera a GWOLN en `10D`, `300D` (`17.078` vs. `17.353`) y `500D` (`17.241` vs. `17.465`, $p_{\text{Holm}}=2.61\times 10^{-8}$) porque mantiene $\mathbb{E}[\mathbf{C}_k]=\mathbf{1}$ sin atracción residual hacia $\mathbf{0}$.

![Contraste controlado Ackley01 frente a ShiftedAckley](../figures/fig06_shifted_vs_centered_ackley.svg)

*Figura 5. Efecto del desplazamiento del óptimo (`Ackley01` vs. `ShiftedAckley`): (a) error medio en `5000×10` de `10D` a `500D`; (b) signo Holm en los seis regímenes y siete dimensiones.*

### 5.3. Escalabilidad cruzada entre regímenes y dimensiones

Al comparar los seis regímenes $E_{\max} \times N$ dimensión por dimensión (Tabla 5 y Figura 6), se observa con nitidez dónde gana GWOLN y dónde se invierte el balance.

| Régimen ($E_{\max} \times N$) | 10D | 30D | 50D | 80D | 120D | 300D | 500D |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `10×5000` | 1.32 (5/8/1) | **1.00** (11/3/0) | **1.00** (12/2/0) | **1.07** (11/3/0) | **1.14** (12/2/0) | **1.00** (12/2/0) | **1.07** (12/1/1) |
| `50×1000` | 1.50 (4/9/1) | 1.25 (8/4/2) | 1.14 (11/1/2) | 1.21 (11/1/2) | 1.14 (12/0/2) | 1.29 (10/0/4) | 1.29 (10/0/4) |
| `100×500` | 1.68 (0/13/1) | 1.36 (7/4/3) | 1.39 (8/3/3) | 1.25 (9/3/2) | 1.36 (9/1/4) | **1.57** (6/0/8) | **1.57** (6/0/8) |
| `500×100` | 1.39 (2/11/1) | 1.54 (1/12/1) | 1.61 (2/10/2) | 1.32 (2/9/3) | 1.54 (2/7/5) | 1.68 (2/5/7) | **1.86** (1/2/11) |
| `1000×50` | 1.32 (0/13/1) | 1.50 (0/14/0) | 1.32 (2/11/1) | 1.46 (2/9/3) | 1.57 (1/10/3) | 1.54 (3/5/6) | 1.68 (2/4/8) |
| `5000×10` | 1.54 (1/12/1) | 1.43 (0/14/0) | 1.29 (2/11/1) | 1.46 (2/10/2) | 1.61 (2/10/2) | 1.57 (2/8/4) | **1.50** (4/6/4) |

*Tabla 5. Rango medio de Friedman (tie-aware) de GWOLN y balance Holm por dimensión (`+/=/-` sobre 14 funciones) en los seis regímenes.*

![Mapa dimensional transversal por régimen y dimensión](../figures/fig03_cross_regime_dim_heatmap.svg)

*Figura 6. Escalabilidad conjunta $E_{\max} \times N$ frente a dimensión $d$: (a) rango de Friedman de GWOLN (azul = ventaja GWOLN, rojo = ventaja GWO); (b) balance neto $W - L$ sobre 14 funciones.*

Tres conclusiones emergen de esta matriz: (1) en `10×5000` y `50×1000`, la población masiva más la selección voraz superan a GWO de `30D` a `500D`; (2) en `100×500` ocurre un cruce dimensional entre `120D` (`9/1/4`) y `300D` (`6/0/8`), que se agrava en `500×100` (`1/2/11` en `500D`, rango `1.86`) porque la meseta $a \approx 2$ deja solo 54 épocas finales de explotación; y (3) `5000×10` recupera competitividad en `500D` (`4/6/4`, rango `1.50`) al disponer de 395 épocas tras cruzar $a=1$.

### 5.4. Trayectorias de convergencia y dinámica de diversidad

Las Figuras 7–10 muestran la evolución temporal y dimensional de la búsqueda. En `10×5000` (Figura 7), GWOLN desciende más rápido desde las primeras evaluaciones. En `5000×10` (Figura 8), las curvas de `Alpine01` y `Rastrigin` confirman la caída en cascada al final del presupuesto (llevando a GWOLN hasta $10^{-60}$ en `Alpine01_300D` y superando ampliamente a GWO en `50D` y `500D`), mientras en `Zacharov` y `Quartic_500D` GWO mantiene trayectorias más bajas. Finalmente, las Figuras 9 y 10 explican la paradoja de la diversidad: GWOLN sostiene mayor diversidad media y porcentaje de exploración al crecer $d$ (`0.319` vs. `0.186` y `7.77%` vs. `3.58%` en `500D`) porque el filtro voraz rechaza saltos amplios durante la meseta $a \approx 2$ hasta que $a$ desciende por debajo de $1$.

![Trayectorias de convergencia media en Sphere, Rastrigin y ShiftedAckley](../figures/fig07_convergence_regimes.svg)

*Figura 7. Trayectorias de convergencia media (30 corridas) en `Sphere`, `Rastrigin` y `ShiftedAckley` para `30D` y `300D`.*

![Galería de convergencia 50D vs 500D en 5000x10](../figures/fig08_convergence_5000_10_gallery.svg)

*Figura 8. Galería de convergencia en `5000×10` (`50D` frente a `500D`) para `Alpine01`, `Rastrigin`, `Zacharov` y `Quartic`.*

![Dinámica de diversidad media y porcentaje de exploración](../figures/fig09_diversity_exploration.svg)

*Figura 9. Evolución temporal de la diversidad euclidiana media (izquierda) y porcentaje de exploración (derecha) en `Rastrigin (30D)` y `ShiftedAckley (300D)`.*

![Evolución dimensional de diversidad, exploración y estancamiento en 5000x10](../figures/fig10_exploration_exploitation_dim.svg)

*Figura 10. Perfil dimensional en `5000×10` (`10D` a `500D`): (a) diversidad euclidiana media; (b) porcentaje promedio de exploración; (c) épocas promedio sin mejora.*

Para profundizar en el acople entre dinámica poblacional y convergencia en `5000×10`, las Figuras 11–13 desglosan el comportamiento temporal al estilo MEALPY:
- **Doble eje causal (Figura 11):** en `Alpine01_300D` y `Rastrigin_300D`, la caída de aptitud en GWOLN ocurre justo cuando la exploración desciende hacia el tramo final, mientras en `Zacharov_300D` GWOLN mantiene un nivel elevado de exploración sin traducirse en menor error.
- **Balance Exploración vs. Explotación (Figura 12):** las curvas complementarias en `Rastrigin` (`50D` y `500D`) muestran una transición limpia hacia la explotación, frente a `Zacharov_500D`, donde GWOLN sostiene ~30% de exploración aparente hasta los últimos 4,000 NFE.
- **Galería ampliada por familias (Figura 13):** confirma la paridad en `Sphere` y `Ackley01`, la ventaja tardía de GWOLN en `Salomon_500D`, la estabilidad en `DixonPrice_500D`, el estancamiento común en `Rosenbrock` y el rezago en `ShiftedAckley`.

![Doble eje causal de convergencia y exploración en 300D](../figures/fig11_dual_axis_convergence_exploration.svg)

*Figura 11. Doble eje causal (aptitud media en escala logarítmica y porcentaje de exploración) en `300D` bajo `5000×10` para `Alpine01`, `Rastrigin`, `Zacharov` y `ShiftedAckley`.*

![Curvas complementarias de exploración y explotación estilo MEALPY](../figures/fig12_exploration_vs_exploitation_mealpy.svg)

*Figura 12. Dinámica complementaria de exploración (`Expl.%`) frente a explotación (`Expt.%`) en `5000×10` para `Rastrigin` y `Zacharov` en `50D` y `500D`.*

![Galería ampliada de convergencia en seis familias de funciones](../figures/fig13_convergence_extended_families.svg)

*Figura 13. Galería de convergencia en `5000×10` (`50D` frente a `500D`) para `Sphere`, `Salomon`, `DixonPrice`, `Rosenbrock`, `Ackley01` y `ShiftedAckley`.*

### 5.5. Perfiles de rendimiento, escalamiento NFE, error espacial y costo temporal

Finalmente, las Figuras 14–17 sintetizan la comparación global entre GWOLN y GWO desde métricas estándar de evaluación en $\mathbb{R}^d$:
- **Perfiles de Dolan–Moré (Figura 14):** sobre aptitud final media en las 98 instancias de `5000×10`, GWOLN alcanza un perfil superior desde $\tau=1$ ($\rho(1)=0.69$ frente a $0.67$ de GWO), reflejando mayor precisión terminal; en cambio, sobre `AUC_Norm` ($\rho(1)=0.25$ vs. $0.75$), GWO desciende más rápido en etapas tempranas debido a su decaimiento lineal sin meseta.
- **Escalamiento NFE y `AUC_Norm` (Figura 15):** la meseta $a \approx 2$ hace que GWOLN requiera más evaluaciones iniciales para cruzar el umbral $10^{-8}$ en `Alpine01` y `Rastrigin` (lo que eleva ligeramente su `AUC_Norm` en `300D`), aunque finalmente alcanza tasas de éxito muy superiores (100% frente a 47%–83%).
- **Radar por familia y error espacial $\mathbf{x}^*$ (Figura 16):** el gráfico radial resume la especialización de GWOLN en paisajes multimodales centrados frente a la ventaja de GWO en valles no separables. En el espacio de decisión (`X_Err_Mean`), GWOLN logra distancias hasta $10^{-9}$ en `Rastrigin_300D`, mientras en `ShiftedAckley` ambos permanecen alejados de $\mathbf{o}$.
- **Costo temporal y dispersión entre corridas (Figura 17):** el sobrecosto temporal de GWOLN es acotado en todos los regímenes ($+4.62\%$ en `5000×10`: $4.142\,\text{s}$ vs. $3.959\,\text{s}$), y los intervalos `[Mejor, Mediana, Peor]` en `300D` confirman la menor dispersión de GWOLN en `Alpine01` y `Rastrigin` frente a la mayor estabilidad de GWO en `Zacharov`.

![Perfiles de rendimiento de Dolan-Moré en 5000x10](../figures/fig14_dolan_more_performance_profiles.svg)

*Figura 14. Perfiles de rendimiento de Dolan–Moré en `5000×10`: (a) sobre aptitud media final (98 instancias); (b) sobre velocidad global `AUC_Norm` (97 instancias válidas).*

![Escalamiento NFE al objetivo y comparación AUC_Norm en 300D](../figures/fig15_ert_and_auc_scaling.svg)

*Figura 15. Velocidad de convergencia en `5000×10`: (a) escalamiento `log-log` de NFE para alcanzar $10^{-8}$ entre `10D` y `500D`; (b) comparación de `AUC_Norm` en `300D`.*

![Perfil radial por familia y error espacial en R^d](../figures/fig16_radar_and_xerr.svg)

*Figura 16. Síntesis multidimensional en `5000×10`: (a) gráfico radial normalizado por familia de funciones y estabilidad (`1 - AUC_Norm`); (b) error espacial medio `X_Err_Mean` respecto a $\mathbf{x}^*$ de `10D` a `500D`.*

![Tiempo medio por régimen e intervalos Mejor-Mediana-Peor en 300D](../figures/fig17_runtime_and_iqr_spread.svg)

*Figura 17. Costo y dispersión: (a) tiempo medio de ejecución por corrida en los seis regímenes; (b) intervalos `[Mejor, Mediana, Peor]` en `300D` bajo `5000×10`.*

---

## 6. Conclusiones

La evaluación **dimensión por dimensión** (`10D` a `500D`) demuestra que las modificaciones de **GWOLN** frente al **GWO canónico** no producen un efecto uniforme, sino ventajas y compromisos claros según el régimen y la geometría del problema:

1. **Mejora en regímenes poblacionales y paisajes multimodales separables:** en `10×5000`, la selección voraz y la caída rápida de $a(e)$ permiten a GWOLN dominar en 11–12 de 14 funciones desde `30D` hasta `500D`. En el régimen base `5000×10`, GWOLN alcanza su mejor rango en `50D` (`1.2857`) y supera claramente a GWO en `300D`–`500D` sobre `Alpine01` (100% éxito), `Rastrigin`, `Salomon_500D` y `DixonPrice_500D`.
2. **Inversión por horizonte y recuperación en `5000×10`:** al reducir la población y alargar $E_{\max}$, el exponente $\ln(\max(e,2))$ retiene $a \approx 2$ hasta el $89.4\%$–$92.1\%$ del presupuesto. En `500×100` quedan apenas 54 épocas de explotación y GWOLN cae en `500D` (`1/2/11`), mientras que `5000×10` conserva 395 épocas finales con $a < 1$ y recupera el equilibrio (`4/6/4` en `500D`).
3. **Compromiso del acoplamiento $\mathbf{C}_k = a\mathbf{r}_2$ y la selección voraz:** la contracción hacia el origen acelera las funciones centradas en $\mathbf{0}$, pero limita el refinamiento en óptimos desplazados (`ShiftedAckley`) y cede frente a GWO en valles no separables (`Zacharov`) o paisajes ruidosos en alta dimensión (`Quartic`).

---

## Referencias

- Derrac, J., García, S., Molina, D., & Herrera, F. (2011). A practical tutorial on the use of nonparametric statistical tests as a methodology for comparing evolutionary and swarm intelligence algorithms. *Swarm and Evolutionary Computation*, 1(1), 3-18. DOI: `10.1016/j.swevo.2011.02.002`
- Faris, H., Aljarah, I., Al-Betar, M. A., & Mirjalili, S. (2018). Grey wolf optimizer: a review of recent variants and applications. *Neural Computing and Applications*, 30(2), 413-435. DOI: `10.1007/s00521-017-3272-5`
- Friedman, M. (1937). The use of ranks to avoid the assumption of normality implicit in the analysis of variance. *Journal of the American Statistical Association*, 32(200), 675-701. DOI: `10.1080/01621459.1937.10503522`
- Holm, S. (1979). A simple sequentially rejective multiple test procedure. *Scandinavian Journal of Statistics*, 6(2), 65-70.
- Kůdela, J. (2022). A critical problem in benchmarking and analysis of evolutionary computation methods. *Nature Machine Intelligence*, 4(12), 1238-1245. DOI: `10.1038/s42256-022-00579-0`
- Long, W., Jiao, J., Liang, X.-M., & Tang, M.-Z. (2018). Inspired grey wolf optimizer for solving large-scale function optimization problems. *Applied Mathematical Modelling*, 60, 112-126. DOI: `10.1016/j.apm.2018.03.005`
- Mirjalili, S., Mirjalili, S. M., & Lewis, A. (2014). Grey Wolf Optimizer. *Advances in Engineering Software*, 69, 46-61. DOI: `10.1016/j.advengsoft.2013.12.007`
- Mittal, N., Singh, U., & Sohi, B. S. (2016). Modified Grey Wolf Optimizer for global engineering optimization. *Applied Computational Intelligence and Soft Computing*, 2016, Article 7950348, 1-16. DOI: `10.1155/2016/7950348`
- Nadimi-Shahraki, M.-H., Taghian, S., & Mirjalili, S. (2021). An improved grey wolf optimizer for solving engineering problems. *Expert Systems with Applications*, 166, Article 113917. DOI: `10.1016/j.eswa.2020.113917`
- Niu, P., Niu, S., Liu, N., & Chang, L. (2019). The defect of the Grey Wolf optimization algorithm and its verification method. *Knowledge-Based Systems*, 171, 37-43. DOI: `10.1016/j.knosys.2019.01.018`
- Piotrowski, A. P., Napiorkowski, M. J., Napiorkowski, J. J., & Rowinski, P. M. (2017). Swarm intelligence and evolutionary algorithms: Performance versus speed. *Information Sciences*, 384, 34-85. DOI: `10.1016/j.ins.2016.12.028`
- Rezaei, H., Bozorg-Haddad, O., & Chu, X. (2018). Grey Wolf Optimization (GWO) algorithm. In O. Bozorg-Haddad (Ed.), *Advanced Optimization by Nature-Inspired Algorithms*, Studies in Computational Intelligence, Vol. 720, 81-91. Springer. DOI: `10.1007/978-981-10-5221-7_9`
- Van Thieu, N. (2024). Opfunu: An open-source Python library for optimization benchmark functions. *Journal of Open Research Software*, 12(1), 8. DOI: `10.5334/jors.508`
- Wilcoxon, F. (1945). Individual comparisons by ranking methods. *Biometrics Bulletin*, 1(6), 80-83. DOI: `10.2307/3001968`
