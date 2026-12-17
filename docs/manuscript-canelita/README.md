# Paquete de evidencia: artículo LCGWO frente a GWO con la skill canelita

> **Nombre (2026-12-16).** El algoritmo se llama ahora **LCGWO** (*Log-Cauchy GWO*). En el código, los datos, los nombres de archivo y los ids del registro conserva su nombre interno `ILSMGWO`; la capa de presentación (`tools/rename_lcgwo.py`, llamado desde `tools/assemble.py` y en las etiquetas de las figuras) muestra LCGWO. Decisión: `decisions/renombre_lcgwo.md`.

**Alcance desde 2026-12-16 (`decisions/alcance_ilsmgwo_vs_gwo.md`):**
- Solo la comparación LCGWO frente a GWO de la corrida original v4.
- La prueba es la original del sweep: Wilcoxon de suma de rangos con Holm por bloque.
- Sin variantes de LCGWO, sin ablación, sin Friedman de seis algoritmos y sin datos de la corrida v5.
- El registro de la auditoría está en `decisions/auditoria_alcance.md`.

Lo comparten todos los roles. Los roles de redacción **no leen** `docs/manuscript/sections/`, `docs/manuscript/BRIEF.md`, `docs/manuscript/es_artifact/`, `docs/manuscript/snapshots/` ni el Word o PDF anteriores. Ver adaptación A16 en `.claude/skills/canelita/ADAPTACION.md`.

## Código
- `base/gwo_cmenlab_2145c99.py`: GWO canónico de cmenlab. Es referencia; el GWO comparado es la clase `GWO` del archivo siguiente.
- `proposal/gwo_budget_sweep_2145c99.py`: clases `ILSMGWO` y `GWO` (con reemplazo codicioso), tal como se ejecutaron en v4. La tercera clase del archivo está fuera del artículo y no se menciona.
- `proposal/gwo_v4_2145c99.py`: lanzador de la corrida v4. `gwo_v3_2145c99.py` es de una corrida anterior y no se usa.
- `proposal/gwo_v5_ablation_d69111f.py`: **fuera de alcance**. Se conserva solo como historial.

## Datos crudos (solo lectura, no se copian)
- `/home/deal/Development/LTSIM/cmenpylab/examples_output/gwo_budget_sweep_v4/`
  - commit 2145c99; 180 bloques.
- **Diseño:** 30 corridas, semillas 1000–1029 compartidas entre algoritmos, 50,000 NFE y 10 perfiles E×P.
  - Perfiles: 10×5000, 25×2000, 50×1000, 100×500, 200×250, 250×200, 500×100, 1000×50, 2000×25, 5000×10.
  - Semilla de desplazamiento: 2027.
- **Hardware y software:** i5-12600KF, 16 CPU, 31 GB; Python 3.13.15.

## Tabla original LCGWO frente a GWO (evidencia principal)
- `results/raw/ilsmgwo_vs_gwo_v4/`: entregable de la sesión cmenlab-development. Contiene:
  - `ILSMGWO_vs_GWO.zip` (sha256 6db563d4…);
  - `ILSMGWO_vs_GWO.xlsx` (sha256 649aed7e…);
  - `MANIFEST.json`, `PSEUDOCODIGO.md`;
  - el script `ilsmgwo_vs_gwo_v4.py` (rama refactoring/cmenpy-2026b2, commit 05b89de).
- **Método:**
  - Wilcoxon de suma de rangos (Mann-Whitney U), bilateral, α = 0.05, sobre el valor final de las 30 corridas de cada algoritmo.
  - Holm por bloque (suite, D, perfil) y por dimensión del problema.
  - Recalculado desde `runs.csv` de v4, sin corridas nuevas. El mismo código reproduce las pruebas que guardó el sweep.
- **4440 pruebas:**
  - desplazadas 660, CEC2014 1500, math 2070;
  - ingeniería 210 (21 problemas, incluido RobotGripperProblem), comparada por valor final penalizado, sin regla de factibilidad primero.

## Análisis del artículo (todos generados por `make_all.sh`)
- **`tools/build_ledger_rs.py`**
  - Entrada: el xlsx.
  - Salidas: `results/generated/rs_tests.csv` (con grupo de óptimo de math desde `docs/analysis/2026-12-07-sweep/optima.csv`), `e2_shift_same_function_rs.csv` y `ledger/claims_ledger_rs.json` (ids `rs:` y `sched-last20:`).
- **`tools/run_anytime.py`** (P1, *post hoc*): ECDF, AUC, ERT y presupuesto fijo, solo para LCGWO y GWO. Salida en `results/generated/anytime/`.
- **`tools/run_suite_level.py`** (P3, *post hoc*): nivel suite, con el problema como unidad. Salida en `results/generated/suite_level_signed_rank.csv`.
- **`tools/run_gate3_extras.py`**: tamaño de efecto a nivel suite y fracción de corridas de CEC con error ≤ 1e2.
- **`tools/build_ledger_canelita.py`**: ids de diseño, planificación, P1 y P3.
- **Tablas y figuras:**
  - `tools/make_tablas_es.py` → `results/generated/tablas/`;
  - `make_figures_es.py`, `make_ecdf_figs.py` → `figures/`;
  - `make_apendices_es.py` → `secciones/A_apendices.md`.
- **`qa/check_ledger.py`**: comprueba números, claims y la guardia de alcance.
- **`tools/assemble.py`, `tools/build_docx.py`**: generan `build/manuscrito.md` y `build/lcgwo_canelita_es.docx`.

## Fuera de alcance (historial, no es evidencia)
- `results/generated/fuera_de_alcance/`:
  - Friedman y post hoc de seis algoritmos;
  - conteos no pareados de compare_final;
  - E2 pareado;
  - pruebas pareadas S1;
  - ECDF/AUC con las variantes (`anytime_6alg/`).
- `docs/analysis/2026-12-15-ilsmgwo/tests.csv` (prueba pareada por semilla, con contrastes de ablación) y el ledger `docs/manuscript/ledger/claims_ledger_v3.json`.
  - De ese ledger solo se usan ids de conteo de problemas, hardware y errores medios de v4.
  - La guardia de `qa/check_ledger.py` bloquea los demás.
- `ledger/claims_ledger_canelita_before_alcance.json`, `secciones_before_alcance/`, `decisions/claims-register_before_alcance.csv`: estado anterior a la auditoría.

## Archivos de trabajo
- `claims-register.csv`: estados `out_of_scope` y `superseded` añadidos el 2026-12-16.
- `pending.csv`, `citations/citation-log.csv`, `decisions/`, `secciones/`.
