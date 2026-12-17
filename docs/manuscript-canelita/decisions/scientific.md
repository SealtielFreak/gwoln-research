# Asesor científico: cierre del Gate 0 y Gate 1

Fecha: 2026-12-15. Rol: asesor científico (`references/subagent-roles.md`). Este documento no es texto del artículo.

## Insumos

- **Gate 0 del revisor adversarial:** `decisions/gate0.md`.
- **Evidencia de la comparación principal y de la ablación:**
  - `docs/analysis/2026-12-15-ilsmgwo/results.md`: Wilcoxon de rangos con signo pareado por semilla, Holm por contraste × suite × D × perfil, A12.
  - Ledger `docs/manuscript/ledger/claims_ledger_v3.json`.
- **Análisis post hoc congelados** (`decisions/analisis_posthoc_congelados.md`):
  - `results/generated/suite_level_signed_rank.csv`
  - `friedman_all.csv`
  - `posthoc_all.csv`
  - `anytime/auc_all.csv` (incompleto)
  - Ledger `ledger/claims_ledger_canelita.json`.
- **Trazas:** `docs/analysis/2026-12-14-ilsm-ablation/trace_summary.md` (ids `trace:*` del ledger v3).
- **Citas:** `citations/citation-log.csv`. Las referencias R1–R22 de gate0.md que **no** están en ese log no cuentan como citas verificadas.

## Decisiones de los usuarios que no se reabren

- ILSMGWO es un algoritmo propio y no publicado.
- El estudio es exploratorio: ILSMGWO frente a GWO más ablación, sin estado del arte y sin corridas nuevas.
- El artículo se escribe en español. Venue: IEEE TEVC.

## Convenciones

- Los W/T/L se cuentan desde el primer brazo.
- Los recuentos `wtl-d` suman sobre los 10 perfiles de un mismo D y **nunca** suman sobre D.
- Cada prueba es una celda problema × D × perfil (30 corridas pareadas) con Holm por contraste × suite × D × perfil.
- A12 es la media de la celda, id `a12:<contraste>:<suite>:<D>:<perfil>`.

---

## 1. Lo que dice la evidencia, resumido para decidir

| Hallazgo | Evidencia (ids) | Lectura |
|---|---|---|
| **Principal por problema.** En desplazadas, ILSMGWO gana la mayoría de las pruebas con D = 10 y 20. La ventaja se reduce con D hasta empatar en D = 120. | `wtl-d:main:shifted:10D` = 91/14/5; `:20D` = 89/17/4; `:120D` = 50/10/50 | Favorable y acotado por D |
| **Principal por problema en CEC.** ILSMGWO gana más pruebas de las que pierde en los 5 valores de D. Con D = 100 y E = 10 pierde. | `wtl-d:main:cec:<D>` (de 114/155/31 a 135/72/93); `wtl:main:cec:100D:10x5000` = 2/14/14, A12 0.327 | Favorable, con caída en E corto y D alto |
| **Principal por problema en math.** Para D ≥ 50, GWO gana más pruebas. La pérdida se concentra en el grupo con óptimo en el origen. | `wtl-d:main:math-all:120D` = 83/44/193; `wtl-d:main:origin:120D` = 8/26/146 | Desfavorable. Es consistente con W1: el sesgo de GWO al origen lo favorece donde el óptimo está en el origen. |
| **Nivel suite** (unidad = problema; Holm sobre D × perfil de cada suite) | `sl-sig:cec` = 2 de `sl-cells:cec` = 50; `sl-sig:math` = 0 de 60; `sl-sig:shifted` = 0 de 60; `sl-floor:shifted` = 0.0586 | La ventaja por problema **no** se sostiene a nivel suite. En desplazadas no hay potencia: ni con 11 de 11 problemas a favor (`sl:shifted:10D:200x250` = 11/0/0) se alcanza la significancia. |
| **Friedman** (GWO + 5 variantes) | `fr-first:<suite>:ILSM-noMem` = 31 / 43 / 26 frente a `fr-first:<suite>:ILSMGWO` = 19 / 14 / 19 (cec / shifted / math); `ph-sig-worse:<suite>:ILSM-noMem` = 0 | La configuración propuesta **no** es la mejor de su propia ablación por rango medio. El post hoc de Holm por celda nunca la da como significativamente peor que ILSM-noMem. Esto **no** demuestra equivalencia. |
| **Solo la distancia** (ILSM-lin-noMem vs GWO) | `wtl-d:invariant:shifted:10D` = 78/20/12; `:80D` = 0/27/83; `:120D` = 0/2/108; `wtl-d:invariant:cec:100D` = 5/108/187 | El cambio de distancia, por sí solo, mejora a GWO en D bajo y lo empeora en D alto. |
| **Planificación de a** (noMem vs lin-noMem; full vs lin) | `wtl-d:schedule_nomem:shifted:120D` = 95/13/2; `wtl-d:schedule_nomem:cec:100D` = 220/74/6; `wtl-d:schedule_mem:shifted:80D` = 74/34/2 | Es el componente con el efecto más consistente. Casi no tiene pérdidas y el efecto crece con D. |
| **Planificación sola frente a GWO** (noMem vs GWO) | `wtl:schedule_only:shifted:<D>:5000x10` = 0/0/11 en los 6 D; `wtl:schedule_only:shifted:80D:2000x25` = 0/6/5; `:120D:2000x25` = 0/2/9; `wtl:schedule_only:cec:100D:2000x25` = 0/15/15 | Sin memoria se conserva la ventaja sobre GWO en los horizontes cortos e intermedios. Con E = 5000 pierde todas las pruebas de desplazadas en todos los D. Con E = 2000 pierde en D alto (desplazadas con D ≥ 80; CEC con D ≥ 50). |
| **Memoria completa** (full vs noMem) | `wtl:memory_total:shifted:<D>:5000x10`: entre 8/3/0 y 10/1/0, A12 de 0.973 a 1.000; `wtl:memory_total:shifted:50D:50x1000` = 0/1/10, A12 0.122 | La memoria aporta con horizontes largos: con E = 5000 en todos los D, y con E = 2000 en D alto (`wtl:memory_total:shifted:120D:2000x25` = 8/1/2; `wtl:memory_total:cec:100D:2000x25` = 22/6/2). Con horizontes cortos pierde en las pruebas pareadas de desplazadas con D ≥ 20. |
| **Ruido frente a aprendizaje** (noUpd vs noMem; full vs noUpd) | `wtl-d:cauchy:shifted:120D` = 24/8/78; `wtl-d:adaptation:shifted:120D` = 89/13/8 | El muestreo Cauchy sin aprendizaje empeora el resultado y el aprendizaje de M_f lo mejora. El balance neto es consistente con C-21 (`suggested`). |
| **Anytime (AUC)** | `auc-blocks:shifted` = 60; `auc-blocks:cec` = 40 de 50; `auc-blocks:math` = 27 de 60 | El análisis es descriptivo y está incompleto. En CEC la AUC ronda 0.015 (`auc:cec:100D:1000x50:ILSM-noMem`), un efecto suelo con los objetivos 1e2…1e-8: el empate no indica paridad. |

---

## 2. Veredictos del Gate 0

### Tesis implícita de partida

"ILSMGWO mejora a GWO y cada uno de sus tres componentes contribuye."

**Veredicto: downgrade obligatorio.** La evidencia contradice las dos mitades de la frase:
- **Nivel suite:** solo 2 de 170 celdas son significativas.
- **Ablación:**
  - La configuración completa no tiene el mejor rango medio en la mayoría de las celdas.
  - La distancia sola empeora a GWO en D alto.
  - La memoria pierde con horizontes cortos.

La redacción que se permite depende de la opción de la sección 3.

### C1. ILSMGWO como combinación

**Veredicto: downgrade.**

Redacción permitida:

> "Presentamos ILSMGWO, una variante no publicada de GWO que reúne tres cambios sobre el GWO con selección codiciosa:
> - la distancia |L − x| al guía, con C como factor positivo fuera del valor absoluto;
> - una planificación de `a` de la familia de potencias con exponente ln(t + 1), cuya forma depende del horizonte T;
> - la regla de adaptación por historial de éxitos de SHADE aplicada a un único multiplicador de paso.
>
> Las dos últimas actúan sobre el mismo multiplicador, una en lazo abierto y otra en lazo cerrado."

Queda prohibido:
- "nuevo algoritmo" como mérito;
- "mejora a GWO" sin alcance;
- cualquier frase que presente la combinación completa como la mejor configuración. `fr-first:*:ILSM-noMem` > `fr-first:*:ILSMGWO` en las 3 suites.

### C2. El movimiento invariante

**Veredicto: missing.** Como contribución, la invarianza no se puede reivindicar. Lo que sí puede entrar al texto es la propiedad de diseño, con la redacción de abajo.

Hay dos motivos independientes:
1. **Novedad.** Si Tsai y Shi (2024, R3) quitan C de dentro de D, la distancia |L − x| ya está publicada. Falta su texto completo y no está en el log de citas.
2. **Evidencia.** El cambio de distancia, aislado, empeora a GWO a partir de D = 50 en desplazadas y de D = 30 en CEC (`wtl-d:invariant:*`). Solo es útil combinado con la planificación.

Redacción permitida:

> "El operador de movimiento es equivariante a traslaciones, a diferencia del de GWO, salvo cuando C = 1 (demostración de una línea en §3). Aislado, este cambio no basta: sin la planificación de `a` y sin memoria, la variante pierde frente a GWO en desplazadas con D ≥ 50."

Queda prohibido:
- "invariante" sin decir a qué;
- atribuir la ganancia de ILSMGWO en desplazadas a la invarianza;
- presentar la suite desplazada como prueba de la invarianza. Prueba el sesgo al centro, no la equivarianza (gate0, advertencia 1).

Lo que lo cerraría:
- el texto completo de R3, que aporta el curador de literatura;
- la prueba unitaria de equivarianza, que aporta el orquestador.

### C3. La planificación de `a`

**Veredicto: downgrade.** La novedad es de forma dentro de una familia conocida. En la ablación es el componente con el efecto más consistente, y la redacción lo recoge con su alcance.

Redacción permitida:

> "Una planificación de la familia 2(1 − (t/T)^k) con exponente k = ln(t + 1). Su forma depende del horizonte: mantiene a > 1 durante el 67 % de las épocas con E = 10 y durante el 92 % con E = 5000, frente a la mitad con la planificación lineal. En la ablación, añadirla a la variante sin memoria casi no produce pérdidas (como máximo 19 por D, sumando perfiles) y gana la mayoría de las pruebas en desplazadas con D ≥ 20, en CEC con D ≥ 50 y en math con D ≥ 30."

- Los ids de las cifras son `sched-a-gt1-pct:10` y `sched-a-gt1-pct:5000`.
- Las cifras de la ablación van **por D**, con sus ids.

Queda prohibido:
- "nueva planificación logarítmica";
- "óptima";
- afirmar que la planificación produce la ganancia "porque prolonga la exploración". Esa lectura es `suggested` (C-16).

### C4. La memoria

**Veredicto: downgrade condicional al horizonte.**

Redacción permitida:

> "Transferimos la regla de adaptación de F de SHADE (Cauchy de escala 0.1, media de Lehmer ponderada, H = 6) a un único multiplicador de paso, aplicado dentro del muestreo guiado por cada líder. Lo hacemos como en Luo et al. (2026), pero sin difusión complementaria, con sobrescritura de ranura y acoplada a una `a(t)` no lineal.
>
> Su efecto neto depende del horizonte:
> - Con E = 5000 mejora a la variante sin memoria en todas las suites y en todos los D.
> - Con E = 2000 la mejora aparece solo en D alto.
> - Con horizontes cortos, la variante sin memoria gana más pruebas en desplazadas con D ≥ 20. Esto es consistente con que el coste del muestreo Cauchy supere al beneficio del aprendizaje cuando hay pocas épocas."

Queda prohibido:
- "memoria L-SHADE";
- "primera memoria adaptativa en GWO";
- "adapta A y C" sin decir que se adapta su producto;
- "la memoria mejora a ILSMGWO" sin el alcance por horizonte y por D.

Lo que lo cerraría:
- verificar R5 y R11–R13 en el log de citas, tarea del curador;
- dar ids de ledger al primer lugar de Friedman por perfil, tarea del analista.

### C5. Ablación por perfil de presupuesto

**Veredicto: holds como contribución empírica.** Con la opción recomendada pasa a ser la contribución central.

Redacción permitida:

> "Un estudio exploratorio, no prerregistrado (los análisis de Friedman, ECDF y nivel suite son post hoc), del efecto de cada componente bajo 10 particiones E × P de un presupuesto fijo de 50,000 NFE, con ablación de un factor por paso sobre 4 suites."

Queda prohibido:
- presentarlo como novedad metodológica (la disyuntiva población–generaciones ya está estudiada, R20);
- decir que la ablación es completa. Faltan las celdas de planificación y de memoria sobre la distancia original de GWO (gate0, advertencia 4).

---

## 3. Regla de alto: **SE ACTIVA**

**Motivo.** El reencuadre A11 (sin estado del arte) resuelve la falta de competidores, pero no dos problemas que dejan sin apoyo la tesis implícita:

1. **La comparación principal no se sostiene en la unidad de análisis que pide la skill** (el problema).
   - Son significativas 2 de 50 celdas de CEC, 0 de 60 de math y 0 de 60 de desplazadas.
   - En desplazadas la significancia es imposible por construcción (`sl-floor:shifted` = 0.0586).
   - Las ventajas por prueba (W/T/L) son reales en su alcance, pero no autorizan una frase de nivel 5 sobre la suite.
2. **La propuesta queda por debajo de su propia ablación** en rango medio de Friedman (`fr-first:*`).
   - Un revisor de TEVC preguntará por qué se propone la versión con memoria y no ILSM-noMem.
   - El marco ya decidido no contesta esa pregunta.
   - Elegir ILSM-noMem ahora sería seleccionar la propuesta después de ver los resultados. Además, la ablación muestra que ILSM-noMem pierde frente a GWO con horizontes largos.

No elijo entre las opciones; esa decisión corresponde a los usuarios.

| Opción | Qué cambia | Coste | Riesgo |
|---|---|---|---|
| **1. Debilitar la tesis** | ILSMGWO sigue como protagonista. Cada afirmación de desempeño baja a "por problema, por suite × D × perfil". La memoria se declara condicional a E = 5000. El nivel suite y Friedman aparecen como caídas del arco. | Bajo: no cambia la estructura y se reescriben la zona A y la sección 1.4. | Alto. La zona A anuncia una propuesta que su propia ablación supera en rango medio, y la objeción "¿por qué no ILSM-noMem?" queda abierta. Es el patrón de rechazo de la objeción 3 de gate0. |
| **2. Añadir experimento** | Por ejemplo: <ul><li>más problemas desplazados por D (con Holm sobre 60 celdas, n = 11 no alcanza; el n mínimo para que el suelo baje de 0.05 lo debe fijar el asesor metodológico);</li><li>las celdas de ablación que faltan (planificación y memoria sobre la distancia de GWO);</li><li>una prueba de interacción planificación × memoria.</li></ul> | **Reabre la decisión "no habrá corridas nuevas".** Exige un nuevo Gate 2 (prerregistro) y cómputo cuyo coste no está estimado en el paquete. La prueba de interacción sobre los datos v5 no necesita corridas, pero sí congelarse como post hoc antes de calcularse. | Retrasa el artículo, y el resultado puede no cambiar la conclusión. |
| **3. Reencuadrar** ← **recomendada** | La tesis pasa de "ILSMGWO mejora a GWO" a "qué componente de ILSMGWO explica su diferencia con GWO, y bajo qué partición E × P del presupuesto". Se conservan los mismos algoritmos y contrastes, el mismo marco ("ILSMGWO frente a GWO + ablación, exploratorio") y el título con ILSMGWO. C5 pasa a ser la contribución central; C3 y C4 se leen como componentes con su alcance. | Medio: se reescriben título, resumen, introducción y contribuciones. Las secciones 4 y 5 cambian poco. | TEVC puede leerlo como un resultado mixto. Se mitiga con la coherencia del hallazgo: la ventaja se conserva sin memoria con horizontes cortos e intermedios y depende de ella con horizontes largos. |

**Por qué recomiendo la 3:**
- **Mismo marco.** No reabre ninguna decisión de los usuarios: los mismos algoritmos, contrastes y datos, sin estado del arte.
- **Sin pregunta abierta.** Convierte la objeción "¿por qué no ILSM-noMem?" en un resultado del artículo: la memoria solo se justifica con horizontes largos, donde la planificación sola pierde frente a GWO.
- **Coherente con la evidencia más sólida.** Pone el énfasis donde la evidencia es más fuerte (la ablación) y no donde es más débil (el nivel suite).
- **Plan B.** La opción 1 es la alternativa si los usuarios quieren conservar a ILSMGWO como "propuesta".

---

## 4. Tesis (Gate 1)

### Tesis provisional (opción 3 recomendada; pendiente de la decisión de los usuarios, P-27)

> En un estudio exploratorio a presupuesto fijo (50,000 NFE en 10 particiones E × P) y sin estado del arte, la ablación de ILSMGWO muestra que su ventaja por problema sobre GWO con selección codiciosa en las suites desplazada y CEC se conserva sin la memoria con horizontes cortos e intermedios y depende de ella con horizontes largos (E = 5000 en todos los D y E = 2000 con D alto), que a nivel suite esa diferencia solo es significativa en 2 de 50 celdas de CEC y que en math GWO obtiene menor error en las funciones con óptimo en el origen.

Claims de apoyo: C-11, C-17, C-22, C-47, C-23, C-24, C-27, C-05.

### Tesis alternativa si se elige la opción 1

> ILSMGWO, una variante no publicada de GWO, obtiene menor error que GWO con selección codiciosa en la mayoría de las pruebas pareadas por problema de las suites desplazada (D ≤ 30) y CEC, pero no en math con óptimo en el origen. A nivel suite la diferencia solo es significativa en 2 de 50 celdas de CEC, y su variante sin memoria obtiene mejor rango medio en la mayoría de las celdas.

### Tesis si se elige la opción 2

No se fija hasta que exista el nuevo prerregistro.

**Clasificación.** Es una variante modificada de GWO, no un algoritmo nuevo ni un híbrido. El algoritmo base es el GWO de Mirjalili et al. (2014) **con selección codiciosa y horizonte T = E − 1**: no es el GWO canónico y el artículo debe decirlo (C-42).

---

## 5. Debilidades de GWO que el artículo aborda

Una debilidad solo se declara con soporte independiente de la propuesta.

| ID | Debilidad | Soporte | Estado del soporte |
|---|---|---|---|
| **W1** | El término de distancia \|C·L − x\| depende del origen de coordenadas: \|C(L + o) − (x + o)\| = \|CL − x + (C − 1)o\|. El movimiento no es equivariante a traslaciones y favorece los óptimos cerca del origen. | <ul><li>**(a) Mecanístico:** demostración algebraica de una línea (gate0 §2).</li><li>**(b) Cita:** Liu et al. 2019 (R2), con el defecto "el rendimiento empeora al alejar el óptimo de 0"; Kudela 2022 (`kudela2022bias` en el log), sobre el sesgo al centro en los benchmarks.</li><li>**(c) Consistente con W1, pero NO es soporte** (es una comparación con la propuesta): GWO obtiene menor error que ILSMGWO en math con óptimo en el origen (`wtl-d:main:origin:<D>`) mientras que fuera del origen, con D ≤ 50, pierde más pruebas de las que gana (`wtl-d:main:off-origin:<D>`).</li></ul> | (a) basta para declararla en el texto como argumento, no como cifra; C-02 queda `pending` hasta la comprobación de trazas (P-03). (b) PENDIENTE: R2 no está en el log y `kudela2022bias` está `pending`. El soporte empírico que solo depende de GWO sería su tasa de éxito por D con el óptimo en el origen y fuera de él; hoy `hit:*` suma sobre D (P-28). |
| **W2** | La planificación lineal de `a` fija en la mitad de las épocas la fase con a > 1, sea cual sea el horizonte E. Con presupuesto fijo, E varía entre 10 y 5000. | <ul><li>**(a) Mecanístico:** con a = 2(1 − t/T), a > 1 si y solo si t < T/2, con independencia de T.</li><li>**(b) Cita:** variantes que proponen `a` no lineal (Mittal et al. 2016, R8; Long et al. 2018, R9; Rodríguez et al. 2021, R10).</li></ul> | (a) describe una propiedad, no un defecto. **Se declara como debilidad solo si (b) se verifica y esas fuentes la tratan como limitación.** Si no, se redacta como **hipótesis de diseño H2**, "la fase de paso amplio debería depender del horizonte", sin la palabra debilidad. |
| **W3** | Los coeficientes aleatorios A y C tienen una distribución fija que no se adapta al estado de la búsqueda. | <ul><li>**(b) Cita:** variantes de GWO con parámetros adaptativos (Luo et al. 2026, R5; Zamani et al. 2026, R6; Meidani et al. 2022, R7). En DE la adaptación de parámetros por historial está consolidada (SHADE, `tanabe2013shade`; JADE, `zhang2009jade`).</li></ul> | PENDIENTE: R5–R7 no están en el log, y `tanabe2013shade` y `zhang2009jade` están `pending`. Mientras tanto se redacta como **hipótesis de diseño H3**. |

### Lo que no se declara como debilidad de GWO

- **La selección no codiciosa.** El GWO comparado ya es codicioso (C-42).
- **La metáfora.** Es una crítica de presentación (R16, `aranha2022metaphor`) y va en la zona B como contexto, no como W_i.

---

**Estado del registro** (`claims-register.csv`, 47 claims, recuento por script):

| Estado | Claims |
|---|---|
| demonstrated | 20 |
| suggested | 5 |
| pending | 19 |
| retracted | 3 |

- Toda fila `demonstrated` tiene al menos un id de ledger que existe, o una `key` del log con estado `verified`.
- C-02 y C-07 quedan `pending` hasta la prueba de trazas P-03. Su álgebra puede presentarse como derivación en §3, sin cifras.
- La lista de faltantes está en `pending.csv`: 29 ítems, uno de ellos la decisión de los usuarios ante la regla de alto (P-27).

## 6. Avisos para los demás roles

- **Asesor metodológico.**
  - Las dos familias de Holm no coinciden:
    - post hoc de Friedman: Holm dentro de cada celda (5 comparaciones);
    - nivel suite: Holm sobre las 50 o 60 celdas.
  - Hay que reportar las dos lecturas sin elegir la favorable (plan congelado).
  - `ph-sig:shifted:GWO` = 28 de 60 frente a `sl-sig:shifted` = 0 de 60. Es la discrepancia más visible.
  - Hay que decidir si se congela una prueba de interacción 2 × 2 sobre v5 (sin corridas nuevas).
- **Analista de resultados.**
  - Agregar al ledger los recuentos por suite × D:
    - el primer lugar de Friedman por perfil;
    - las significancias del post hoc frente a ILSM-noMem por perfil;
    - los recuentos de AUC por D.
  - Los recuentos que hice con pandas no tienen id y **no** deben entrar al texto.
- **Redactores.**
  - No usar ids que suman sobre D: `wtl-sum:*`, `a12-mean:*:all`, `hit:*`, `auc-count:*:<perfil>` y `auc-count:*:all`.
  - Los ids `trace:*` promedian sobre suites y D. Solo sirven para afirmaciones `suggested`, salvo los de `a`, que no dependen del problema ni de D.

---

## 7. Traza debilidad → mecanismo → experimento → figura/tabla → claims

| Debilidad | Mecanismo en ILSMGWO | Experimento / ablación | Figura / tabla | Claims |
|---|---|---|---|---|
| **W1** sesgo al origen del término de distancia | Distancia \|L − x\| con C fuera del valor absoluto (`invariant_hunt`) | <ul><li>GWO → ILSM-lin-noMem (contraste `invariant`), por suite × D × perfil.</li><li>Comparación principal en math por grupo de óptimo (origin / off-origin).</li><li>Prueba unitaria de equivarianza (PENDIENTE).</li></ul> | `fig_wtl_heatmap`; tabla W/T/L por D × perfil (desplazadas primero); tabla de math por grupo de óptimo | C-02, C-03, C-04, C-05, C-06, C-07, C-08, C-09, C-10, C-46 |
| **W2 / H2** fase con a > 1 independiente del horizonte | a(t) = 2(1 − (t/T)^{ln(t+1)}) | <ul><li>ILSM-lin-noMem → ILSM-noMem (`schedule_nomem`).</li><li>ILSM-lin → ILSM-full (`schedule_mem`).</li><li>ILSM-noMem → GWO (`schedule_only`).</li><li>Fracción de épocas con a > 1 por E.</li></ul> | `fig_schedule`; `fig_ablation`; tabla de ablación por D × perfil | C-11, C-12, C-13, C-14, C-15, C-16, C-40 |
| **W3 / H3** coeficientes de paso con distribución fija | Memoria M_f (regla de SHADE) sobre el producto f_A·f_C | <ul><li>ILSM-noMem → ILSM-noUpd (`cauchy`, solo ruido).</li><li>ILSM-noUpd → ILSM-full (`adaptation`).</li><li>ILSM-noMem → ILSM-full (`memory_total`).</li><li>Trazas de M_f y de la tasa de éxito por fase.</li></ul> | `fig_memory`; `fig_success_phase`; `fig_ablation` | C-17, C-18, C-19, C-20, C-21, C-38, C-39, C-47 |
| **Interacción H2 × H3** (dos controladores sobre el mismo multiplicador) | a(t)·f_A·f_C | Tabla 2 × 2 completa (lin-noMem, noMem, lin, full). Con E = 5000 (todos los D) y E = 2000 (D alto): `schedule_only` frente a `memory_total` | `fig_ablation` (perfil 5000×10); tabla 2 × 2 por D | C-22, C-17, C-47, C-11 |
| **Comparación global** (sin W propia) | La combinación completa | <ul><li>ILSMGWO vs GWO por problema, Wilcoxon pareado.</li><li>Nivel suite, con la unidad en el problema.</li><li>Friedman + post hoc frente a las 5 variantes.</li><li>AUC/ECDF.</li></ul> | `fig_wtl_heatmap`; `fig_convergence_ilsm`; tabla nivel suite; tabla Friedman; figuras ECDF (PENDIENTES) | C-23, C-24, C-25, C-26, C-27, C-28, C-29, C-30, C-31, C-32, C-33, C-34, C-35, C-36, C-37 |
| **C5** (ninguna W; se apoya en H2 y H3: el efecto de cada componente depende de la partición E × P) | Los tres componentes, aislados por la ablación de un factor | Los 8 contrastes × 10 perfiles E × P × suite × D; Friedman y post hoc sobre las 6 configuraciones | `fig_ablation`; `fig_wtl_heatmap`; tabla Friedman; tabla post hoc | C-10, C-11, C-17, C-18, C-22, C-27, C-29, C-30, C-31, C-33, C-47 |
| Contexto (zona B) | — | — | Tabla de diferencias (pivote) | C-01, C-41, C-42 |
| Historial retirado | — | — | — | C-43, C-44, C-45 |
