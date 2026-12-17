### 6.3 Dinámica de la memoria

Las trazas (Sección 4.4) cubren LC-full, LC-lin y LC-noUpd, y sus valores son promedios sobre las cuatro suites salvo que se indique otra cosa. Un movimiento tiene éxito cuando el hijo reemplaza a su padre. Como f_A y f_C se extraen alrededor de la misma ranura, sus medias son casi idénticas (0.630  y 0.630  en la última fase con 10 × 5000), y reportamos M_f solo.

*El valor de la memoria.* La Figura 6 y la Tabla 27 muestran M_f por perfil y fase. En los perfiles de épocas cortas sube de alrededor de 0.51–0.58 a alrededor de 0.63–0.70 a lo largo de la corrida: de 0.511  a 0.629  en 10 × 5000 y de 0.554  a 0.700  en 50 × 1000. En los perfiles con 200 épocas o más empieza en alrededor de 0.57–0.59, baja a mitad de la corrida y vuelve a subir en el último quinto (en 5000 × 10, 0.592 , 0.564  y 0.614  en la primera, tercera y última fase). El valor de la última fase es similar entre suites (0.659  en desplazadas, 0.664  en CEC2014, 0.669  en matemáticas, 0.620  en ingeniería). Bajo el calendario lineal, M_f sube de forma más constante, hasta alrededor de 0.80 (0.815  en 200 × 250).

*[Figura 6 — figures/fig_memory.png, en el repositorio y el PDF]*

*Figura 6.* Valor medio de la memoria M_f de LC-full (izquierda) y LC-lin (derecha) a lo largo de cinco fases de la corrida, una línea por perfil, promediado sobre las cuatro suites.

**Tabla 27.** Valor medio de la memoria M_f de LC-full por perfil y fase de la corrida (proporción de la corrida; promediado sobre las cuatro suites).

| Perfil | 0–20 % | 20–40 % | 40–60 % | 60–80 % | 80–100 % |
|---|---|---|---|---|---|
| 10 × 5000 | 0.511  | 0.530  | 0.560  | 0.597  | 0.629  |
| 25 × 2000 | 0.528  | 0.581  | 0.613  | 0.641  | 0.686  |
| 50 × 1000 | 0.554  | 0.610  | 0.627  | 0.647  | 0.700  |
| 100 × 500 | 0.581  | 0.615  | 0.611  | 0.618  | 0.687  |
| 200 × 250 | 0.593  | 0.589  | 0.577  | 0.592  | 0.679  |
| 250 × 200 | 0.591  | 0.578  | 0.570  | 0.583  | 0.672  |
| 500 × 100 | 0.578  | 0.561  | 0.552  | 0.561  | 0.647  |
| 1000 × 50 | 0.572  | 0.557  | 0.544  | 0.548  | 0.616  |
| 2000 × 25 | 0.575  | 0.556  | 0.540  | 0.541  | 0.599  |
| 5000 × 10 | 0.592  | 0.574  | 0.564  | 0.564  | 0.614  |

*La tasa de éxito.* La Figura 7 y la Tabla 28 dan la tasa de éxito. Para LC-full cae a lo largo de la primera parte de la corrida y se recupera en el último quinto en todos los perfiles excepto 5000 × 10, donde sigue cayendo (de 0.181  a 0.174 ). En 5000 × 10 la tasa de la última fase es 0.000  para LC-lin (calendario lineal con memoria), 0.038  para LC-noUpd (calendario logarítmico, muestreo de Cauchy sin adaptación) y 0.174 para LC-full. En 2000 × 25 los valores son 0.019 , 0.195  y 0.216 , de modo que LC-noUpd falla solo en el horizonte más largo.

Lo que las trazas pueden atribuir depende de lo que cada comparación mantiene fijo. LC-noUpd y LC-full comparten el calendario logarítmico, y su a en el último quinto es el mismo (1.030  y 1.030 ), así que entre las tres variantes trazadas solo este par aísla las actualizaciones de memoria, que se asocian con la mayor tasa de éxito tardía. LC-lin difiere de LC-full en el calendario, y su a en el último quinto es 0.192  frente a 1.030, así que ese contraste está confundido con la amplitud del paso. Multiplicadores mayores por sí solos no impiden el estancamiento: LC-lin tiene un M_f más alto (0.700 ) que LC-full (0.614 ) en el último quinto con 5000 × 10 y aun así tiene cero éxitos. No hay trazas de LC-noMem ni de LC-lin-noMem, así que el calendario y la memoria no pueden separarse más.

*[Figura 7 — figures/fig_success_phase.png, en el repositorio y el PDF]*

*Figura 7.* Tasa de éxito (fracción de movimientos en los que el hijo reemplaza a su padre) a lo largo de cinco fases de la corrida para LC-full, LC-lin y LC-noUpd, una línea por perfil, promediada sobre las cuatro suites.

**Tabla 28.** Tasa de éxito en el último quinto de la corrida (80–100 %) por perfil para las tres variantes trazadas, promediada sobre las cuatro suites.

| Perfil | LC-full | LC-lin | LC-noUpd |
|---|---|---|---|
| 10 × 5000 | 0.811  | 0.826  | 0.820  |
| 25 × 2000 | 0.675  | 0.742  | 0.722  |
| 50 × 1000 | 0.603  | 0.686  | 0.658  |
| 100 × 500 | 0.535  | 0.627  | 0.574  |
| 200 × 250 | 0.436  | 0.518  | 0.504  |
| 250 × 200 | 0.403  | 0.456  | 0.479  |
| 500 × 100 | 0.326  | 0.256  | 0.390  |
| 1000 × 50 | 0.259  | 0.099  | 0.292  |
| 2000 × 25 | 0.216  | 0.019  | 0.195  |
| 5000 × 10 | 0.174  | 0.000  | 0.038  |

*Dos fuentes de deriva ascendente en los factores muestreados.* La media de Lehmer ponderada que actualiza la memoria está sesgada hacia arriba respecto de la media aritmética ponderada, incluso cuando los pesos no llevan información sobre qué muestras tuvieron éxito. El truncamiento de la extracción de Cauchy es una segunda fuente: LC-noUpd nunca actualiza su memoria y no actúa ninguna selección sobre sus valores, y aun así su media de f_A muestreada en el último quinto con 5000 × 10 es 0.534 , por encima de su ubicación de 0.5. Parte del aumento de M_f en la Figura 6 puede, por tanto, ser deriva y no aprendizaje, y sin un control sin selección no podemos decir cuánto. La ablación muestra que el bloque de memoria afecta el desempeño, pero las trazas no muestran que M_f siga un factor útil.

### 6.4 Dónde encontrar la ablación completa

El Apéndice B da, para cada contraste, suite y dimensión, los conteos W/T/L y la media de Â_12 por perfil, no resultados por problema: Tablas B1–B18 para schedule_only, B19–B36 para memory_total, B37–B54 para adaptation, B55–B72 para cauchy, B73–B90 para schedule_mem, B91–B108 para schedule_nomem y B109–B126 para invariant. Dentro de cada contraste, las tablas recorren las seis dimensiones desplazadas, las cinco dimensiones de CEC2014, las seis dimensiones matemáticas y la ingeniería. Los resultados por problema de cada contraste, con el valor p, el valor p ajustado por Holm, A_12 y el resultado de cada prueba pareada, están en el archivo suplementario S1. La Sección 7 discute los mecanismos como explicaciones candidatas.
