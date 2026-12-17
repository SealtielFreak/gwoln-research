# Renombre del algoritmo: ILSMGWO → LCGWO (2026-12-16)

## Decisión

El algoritmo se llama **LCGWO**, *Log-Cauchy GWO*. Lo decidieron los autores el 2026-12-16 y pidieron aplicarlo en todo: el documento de implementación, el artículo canelita y el manuscrito de `docs/manuscript/`.

El nombre recoge dos de sus operadores:

- **Log:** la planificación logarítmica de `a`, `a(t) = 2(1 − (t/T)^ln(t+1))`.
- **Cauchy:** el muestreo de Cauchy truncado de la memoria de éxitos, que escala A y C.

El tercer cambio frente a GWO, el término de distancia con C fuera del valor absoluto, no aparece en el nombre. El nombre anterior, *Invariant Log-nonlinear Shared-Memory GWO*, solo aparecía en el docstring del código.

## Qué cambia y qué no

| Elemento | Nombre que usa | Por qué |
|---|---|---|
| Texto, tablas, figuras y apéndices de los artículos | LCGWO, y las variantes de ablación `LC-full`, `LC-lin`, `LC-noMem`, `LC-noUpd` y `LC-lin-noMem` | Es lo que ve el lector |
| Código de cmenlab (clase `ILSMGWO`, commit 2145c99) | ILSMGWO | El repositorio es de solo lectura y las corridas ya se hicieron con ese código |
| Datos de las corridas, tabla de pruebas `ILSMGWO_vs_GWO.xlsx` y CSV generados | ILSMGWO, `ILSM-*` | Cambiarlos rompería las sumas de verificación y la trazabilidad con v4 y v5 |
| Ids del registro de valores (`L:…ILSMGWO…`) y nombres de archivo (`03_ilsmgwo.md`, `fig_convergence_ilsm`, etc.) | Sin cambio | Son internos, no los ve el lector y los usan los verificadores |
| Snapshots, revisiones y registros de decisiones anteriores | Sin cambio | Son históricos |

Cada artículo explica la equivalencia de nombres en el método y en la sección de disponibilidad:

- **canelita:** `secciones/03_metodo.md` y `07_disponibilidad_declaracion.md`;
- **manuscript:** `sections/03_ilsmgwo.md` y `08_conclusions.md`, y lo mismo en `es_artifact/`.

## Cómo se aplicó

`tools/rename_lcgwo.py` reemplaza `ILSMGWO` por `LCGWO` y `ILSM-<variante>` por `LC-<variante>` fuera de los comentarios HTML y de los fragmentos de código entre comillas invertidas. En español también cambia "e" por "y" delante del nombre, porque "GWO e ILSMGWO" pasa a "GWO y LCGWO". Se usa así:

- **Fuentes, una vez:**
  - `manuscript-canelita/secciones/0*.md` y `README.md`;
  - `manuscript/sections/0*.md`, `manuscript/es_artifact/0*.md`, `BRIEF.md` y `es_artifact/tools/BRIEF_ES.md`.
- **Salidas generadas, en cada compilación:**
  - `manuscript-canelita/tools/assemble.py` lo aplica a `build/manuscrito.md`, que incluye las tablas y el apéndice generados;
  - `manuscript/make_appendix_v3.py` lo aplica al apéndice A/B.
- **Figuras:** las etiquetas se cambiaron en `make_figures_es.py` y `make_ecdf_figs.py` (canelita), en `make_figures_v3.py` (manuscript) y en `implementacion_operadores_figs.py`. Los filtros de datos siguen usando `ILSMGWO`.
- **Documento de implementación** (`tools/make_implementacion_md.py`): cambian la prosa y el pseudocódigo; el código copiado conserva `ILSMGWO`, porque es el código real.

## Verificación

- **canelita:**
  - `make_all.sh` termina con EXIT 0 y `check_ledger.py` da PASS.
  - `build/manuscrito.md` no tiene ninguna mención visible de `ILSM`; quedan 5 entre comillas invertidas, en las notas de equivalencia y en los nombres de archivo.
  - Salida: `build/lcgwo_canelita_es.docx`.
- **manuscript:**
  - `qa/check_ledger_v3.py` da PASS.
  - El apéndice regenerado es idéntico al anterior una vez aplicado el renombre (diff vacío).
  - Figuras regeneradas.
  - `build/lcgwo_en.pdf`: el texto extraído solo menciona ILSMGWO en las dos notas de equivalencia. El PDF anterior se movió a `snapshots/ilsmgwo_en_pre-lcgwo.pdf`.
- **Respaldo previo:**
  - `manuscript/snapshots/pre-lcgwo_20261216.tar.gz`;
  - `manuscript-canelita/decisions/pre_lcgwo_20261216.tar.gz`.

## Búsqueda del nombre

Una búsqueda web rápida de "LCGWO" junto con "grey wolf optimizer" (2026-12-16) no encontró ningún trabajo que use esa sigla. No fue una búsqueda sistemática.

## Estado del arte, actualizado el mismo día (canelita, §2.2 y §3.3)

- **L-SHADE 2014.** Se leyó el texto completo. Describe la memoria de SHADE, y de ahí salen todas las piezas de la memoria de LCGWO:
  - H ranuras iniciadas en 0.5 y una ranura al azar por individuo;
  - Cauchy de escala 0.1, recortada a 1 y remuestreada si el valor es ≤ 0;
  - media de Lehmer ponderada por la mejora y escritura circular;
  - ningún cambio en la memoria si no hay éxitos.

  H = 6 es el valor que L-SHADE ajustó para su propio algoritmo. LCGWO difiere en tres cosas: usa un solo valor para fA y fC, solo remuestrea los valores negativos y aplica la memoria a A y C de GWO.
- **Luo, Zhou y Hong 2026.** Se leyó en la página de MDPI. Usan una memoria con las mismas piezas, pero difieren de LCGWO en cuatro cosas:
  - la aplican al coeficiente que mezcla el paso de GWO con una difusión de Lévy;
  - sus ranuras empiezan en 1;
  - promedian el valor anterior de la ranura con el nuevo;
  - su movimiento es el GWO estándar.
- **Pendientes:**
  - **Tsai y Shi 2024:** no está en acceso abierto. El texto dice que, si sus variantes quitan C de la distancia, lo propio de M1 se reduce a conservar C fuera de ella.
  - **SHADE 2013 y JADE:** no se leyeron sus textos originales. L-SHADE atribuye el recorte y el remuestreo a JADE.
- **Detalle de la lectura:** `citations/lectura_fuentes_2026-12-16.md`. Las versiones anteriores de las secciones están en `decisions/02_antecedentes_before_sota.md` y `decisions/03_metodo_before_sota.md`.

## Copia de entrega de la tabla (2026-12-16)

`tools/make_xlsx_lcgwo.py` genera `LCGWO_vs_GWO.xlsx` a partir de la tabla original, que no se modifica. Esa copia renombra 8,897 celdas de texto: encabezados como `Wins_LCGWO(+)`, `Friedman_rank_LCGWO` o `mean_LCGWO`, y los valores de `Target_Algorithm` y `algorithm`.

Se verificó que ninguna de las 520,344 celdas comparadas tiene diferencias numéricas y que no queda `ILSM` en ellas. La hoja Info agrega dos filas: la equivalencia de nombres y el sha256 del original.

La copia entregada está en `output/entrega_2026-12-16/`, junto con `lcgwo_implementacion_es.docx`.
