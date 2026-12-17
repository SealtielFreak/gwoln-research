# Anotaciones de Revisión de Audios y Veredicto del Equipo (GWOLN)

**Fecha:** 2026-11-27  
**Contexto:** Auditoría integral de los tres audios de retroalimentación del colaborador frente a las reglas del repositorio ([AGENTS.md](../AGENTS.md), [CONTRIBUTING.md](../CONTRIBUTING.md), [AUTHORS.md](../AUTHORS.md)) y el estado actual del manuscrito ([gwoln_vs_gwo_es.md](../manuscript/gwoln_vs_gwo_es.md)).

---

## 1. Desglose Fiel de Ambos Audios

### Audio 1 (02:43) — Revisión Técnica de Código y Diseño Experimental
1. **Validación del código base:** *"De lo que alcancé a revisar, el código se ve bien."*
2. **Prohibición de agrupar dimensiones:** Se están evaluando 14 funciones objetivo en 7 dimensiones distintas. Comparar todas las dimensiones juntas distorsiona la evaluación porque los algoritmos escalan distinto (unos están diseñados para bajas dimensiones y otros para altas).
3. **Evaluación dimensión por dimensión:** Se deben reunir las corridas de todas las funciones objetivo dentro de **una sola dimensión a la vez** (p. ej. `10D`), calcular el rango de **Friedman** y la prueba de **Wilcoxon** únicamente para esa dimensión, y luego repetir por separado para `30D`, `50D`, `80D`, `120D` (y `300D`, `500D`). Así se determina si GWOLN mejora de forma general o en un rango dimensional específico.
4. **Número de funciones:** Recomienda ampliar a **~30 funciones** estándar (aunque las 14 actuales sirven como prueba rápida).
5. **Régimen base validado:** Confirma que la mejor configuración observada es **`5000` épocas y `10` partículas (`5000×10`)** (*"eso está perfecto y ahí sí ya no le muevas"*).
6. **Comparación contra variantes de GWO:** Iniciar corridas comparativas frente a distintas variantes de Grey Wolf Optimizer (`mGWO`, `IGWO`, `I-GWO`) para caracterizar la mejora.

### Audio 2 (02:00) — Crítica Editorial y Protocolo de Colaboración Humana (dirigido a Sealtiel)
1. **Rechazo a métricas y pruebas no estándar:** *"Sigue siendo lo mismo... pone pruebas que no son estándar... te pone tablas muy típicas de clasificación, como si fuera un clasificador, eso está mal."* Señala que los *prompts* genéricos de IA introducen métricas ajenas a la metaheurística continua.
2. **Exigencia de transparencia y co-edición humana:** *"Compárteme lo que estás haciendo... necesitas dejarme que te ayude... si me mostraras yo podría enseñarte cómo se podría hacer para que quedara algo bien."*
3. **Instrucciones humanas de estructura y redacción:** *"Ocupa instrucciones humanas que yo puedo hacer, porque sé de escritura, sé lo que debe de llevar."*
4. **Principio de trabajo conjunto:** *"Así no se avanza, se avanza cuando se juntan cerebros."*

### Audio 3 (02:27) — Enfoque *No Zero-Bias*, Suites `CEC` / `ENOPPY` y Gráficas Clásicas
1. **Enfoque obligatorio en *no zero-bias* (sin sesgo al origen):** El artículo con la variación **GWOLN** (logarítmico natural) debe enfocarse en pruebas de **`Opfunu` con desplazamiento** (*shifted*), procurando que el desplazamiento sea original.
2. **Escalamiento de NFE por dimensión y reparto épocas/población:** Mantener pruebas variadas entre épocas y población (alcanzando `50,000` NFE como base), pero **ajustar el número de llamadas (`MaxNFE`) al número de dimensiones** (a mayor dimensión, mayor número de evaluaciones, siguiendo las reglas de cada edición CEC).
3. **Suites faltantes (`CEC` 2014–reciente y `ENOPPY` de ingeniería):**
   - Incluir las familias **CEC dentro de `Opfunu`** desde **CEC 2014 hasta la última edición disponible** (p. ej. 2022/2024/2025).
   - Incluir los problemas de **ingeniería de `ENOPPY`** (*ENOPPI*), ya que el artículo —al formar parte de la tesis— debe dirigirse también a problemas de ingeniería.
4. **Gráficas estándar y funciones clásicas visibles:** Eliminar las gráficas no estándar y conservar las usuales para dar una vista detallada del artículo; en particular, no centrar las figuras únicamente en `Rastrigin`, sino incluir también funciones clásicas clave como **`Ackley`**, **`Schwefel`/`Schaffer`** y demás clásicas de referencia.
5. **Aplicación inmediata y siguiente manuscrito:** Tomar estas observaciones tanto para la corrección actual como para el siguiente artículo.

---

## 2. Veredicto Conjunto de Subagentes

La auditoría paralela realizada por los tres asesores del proyecto (**Benchmark Protocol Advisor**, **Statistical Forensics Advisor** y **Editorial & Q1 Review Advisor**) emite el siguiente veredicto:

> **VEREDICTO GLOBAL: SANEADO EN FORMATO DIAGNÓSTICO, PERO INCOMPLETO PARA SUMISIÓN Q1 Y CON BRECHA DE PROCESO COLABORATIVO.**  
> El manuscrito actual [gwoln_vs_gwo_es.md](../manuscript/gwoln_vs_gwo_es.md) ya corrigió los síntomas más visibles señalados en ambos audios (evaluación dimensión por dimensión y purga de métricas tipo clasificación), por lo que es apto **únicamente como reporte diagnóstico interno de 14 funciones**. No es apto todavía para sumisión Q1 (*IEEE TEVC* / *ACM TELO*) hasta cerrar las brechas experimentales de `AGENTS.md` y activar el flujo colaborativo de `CONTRIBUTING.md`.

### 2.1. Lo que ya cumple el proyecto
- **Evaluación dimensión por dimensión (Audio 1):** Implementada en las Tablas 3–6 y Figura 2 de [gwoln_vs_gwo_es.md](../manuscript/gwoln_vs_gwo_es.md), calculando Friedman (tie-aware y estricto) y Wilcoxon con Holm-Bonferroni dentro de cada corte dimensional (`10D` a `500D`, $m=14$).
- **Purga de métricas de clasificación en el manuscrito principal (Audio 2):** Cero referencias a `AUC_Norm`, `OE%`, gráficos de radar o perfiles Dolan–Moré en [gwoln_vs_gwo_es.md](../manuscript/gwoln_vs_gwo_es.md). Se usan únicamente estadísticos estándar de metaheurísticas (`Best`, `Mean ± Std`, `Median`, Friedman, Wilcoxon-Holm, convergencia, diversidad/exploración y tiempo).
- **Régimen `5000×10` fijado como referencia (Audio 1):** Adoptado como régimen base en la Sección 5.1 y 5.2.
- **Flujo Markdown-first (`AGENTS.md` / `CONTRIBUTING.md`):** El manuscrito y las notas viven en `.md` con figuras `.svg` en `figures/`.

### 2.2. Residuos técnicos y brechas abiertas frente a `AGENTS.md`
| Área | Hallazgo | Estado |
| :--- | :--- | :--- |
| **Benchmarks (`AGENTS.md` + Audios 1 y 3)** | Los archivos `tables/cec_50k_dims_*.xlsx` contienen solo 14 funciones `Opfunu` (11 centradas en $\mathbf{0}$, 1 desplazada, 0 rotadas), no ~30 funciones, ni suites **IEEE CEC (2014 hasta la edición más reciente en `Opfunu`) desplazadas/rotadas** (*no zero-bias*), ni problemas de ingeniería **`ENOPPY`**. | **Pendiente (Fase experimental)** |
| **Comparadores (`AGENTS.md` + Audio 1)** | Solo hay corridas `GWOLN` vs. `GWO` canónico. Faltan variantes GWO (`mGWO`, `IGWO`, `I-GWO`) y SOTA obligatorios (`L-SHADE`, `NL-SHADE-RSP`, `CMA-ES`). | **Pendiente (Fase experimental)** |
| **Ablación factorial (`AGENTS.md`)** | Faltan experimentos que aíslen los 3 cambios acoplados de GWOLN (planificador $a(e)$, $\mathbf{C}_k = a\mathbf{r}_2$, selección voraz). | **Pendiente (Fase experimental)** |
| **Presupuesto NFE (`AGENTS.md` vs. Audio 1)** | `5000×10` (`50k` NFE) es válido para comparar variantes de GWO, pero en $\ge 30\text{D}$ queda por debajo del estándar CEC (`10,000×D` NFE) frente a SOTA. | **Acordar doble bloque experimental** |
| **Forense estadística (`AGENTS.md`)** | Falta el tamaño del efecto **Vargha-Delaney $A_{12}$** porque `tables/*.xlsx` no almacena los 30 vectores crudos por corrida (solo estadísticos agregados). | **Documentado en Sec. 4 y 5.5; archivar vectores en próxima corrida** |
| **Artefactos legados en repo** | Persisten menciones residuales a `OE%` en tablas auxiliares (`manuscript/tables/table_01_regime_summary.md`, `table_02_dims_*.md`, `table_dim_5000_10.md`) y figuras huérfanas (`fig14`–`fig16`) en `figures/` y `output/build/figures/`. | **Limpieza pendiente** |

---

## 3. Reglas de Colaboración y Recomendaciones Accionables

Para responder directamente al **Audio 2** y cumplir [CONTRIBUTING.md](../CONTRIBUTING.md):

1. **Protocolo obligatorio de co-edición humana (sin *prompts* genéricos a ciegas):**
   - Antes de redactar o cerrar secciones nuevas en [gwoln_vs_gwo_es.md](../manuscript/gwoln_vs_gwo_es.md), compartir el esquema, las métricas exactas y las tablas propuestas con el colaborador (**Ing. Carlos Donaldo Hernandez** / **Ariel Alejandro Cazares Ventura**) para validación humana de estructura.
   - Trabajar exclusivamente sobre ramas desde `main` (`docs/...`, `feat/...`, `fix/...`) con **Pull Requests acotados** por sección o experimento, usando *Conventional Commits* y revisión obligatoria de al menos un coautor antes de fusionar o exportar `DOCX`/`PDF`.
   - Registrar acuerdos de diseño experimental y observaciones como *Issues* en el repositorio.

2. **Hoja de ruta experimental para la versión Q1:**
   - **Bloque A (Comparativa de familia GWO, régimen `5000×10`):** Ejecutar ~30 funciones estándar (**IEEE CEC en `Opfunu`**, desde CEC 2014 hasta la última edición disponible, desplazadas y rotadas bajo enfoque *no zero-bias* con desplazamientos originales) en `10D, 30D, 50D` comparando `GWOLN` frente a `GWO`, `mGWO`, `IGWO` e `I-GWO`, más ablación factorial de los 3 mecanismos y problemas de ingeniería de **`ENOPPY`**.
   - **Bloque B (Comparativa SOTA, presupuesto CEC escalado con $d$):** Evaluar `GWOLN` frente a `L-SHADE`, `NL-SHADE-RSP` y `CMA-ES` ajustando `MaxNFE` a la dimensión según el estándar CEC (p. ej. `10,000×D` NFE), archivando los 30 valores crudos por corrida para calcular **Vargha-Delaney $A_{12}$**, Wilcoxon exacto ($p_{\min} = 2^{-29}$), Holm-Bonferroni/FDR y análisis dimensión por dimensión.
   - **Gráficas estándar:** Asegurar en las figuras de convergencia la presencia de funciones clásicas (`Ackley`, `Schwefel`/`Schaffer`, `Rastrigin`, etc.) además de eliminar artefactos no estándar.

3. **Saneamiento de artefactos auxiliares:**
   - Retirar `OE%` de `manuscript/tables/table_dim_5000_10.md` y tablas `table_01`/`table_02` legadas, y purgar `fig14`–`fig16` de `figures/` y `output/build/figures/`.
