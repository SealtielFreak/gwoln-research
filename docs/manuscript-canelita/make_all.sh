#!/usr/bin/env bash
# Regenera tablas, figuras, ledgers y el Word del artículo canelita. Solo ILSMGWO frente a GWO de la corrida v4
# (solo lectura) con la prueba original (decisions/alcance_ilsmgwo_vs_gwo.md, 2026-12-16).
# Uso: bash docs/manuscript-canelita/make_all.sh   (desde la raíz de F56-GWOLN)
set -euo pipefail
cd "$(dirname "$0")/../.."
PY=.venv/bin/python
sha256sum -c <(echo "649aed7e4caedd52be896b5b9f96abcf0d12d71c74e71bdbeafaa307b27b03c8  docs/manuscript-canelita/results/raw/ilsmgwo_vs_gwo_v4/ILSMGWO_vs_GWO.xlsx")
$PY docs/manuscript-canelita/tools/build_ledger_rs.py                 # prueba original rank-sum (xlsx de cmenlab) -> rs_tests.csv, ids rs:
$PY docs/manuscript-canelita/tools/run_anytime.py                     # P1: ECDF/AUC/ERT, solo ILSMGWO y GWO (anytime_ecdf.py de la skill)
$PY docs/manuscript-canelita/tools/run_suite_level.py                 # P3: nivel suite (unidad = problema)
$PY docs/manuscript-canelita/tools/run_gate3_extras.py                # efecto a nivel suite y fracción CEC bajo 1e2 (v4)
$PY docs/manuscript-canelita/tools/build_ledger_canelita.py           # ids de diseño, planificación, P1 y P3
$PY docs/manuscript-canelita/tools/make_tablas_es.py                  # tablas del cuerpo
$PY docs/manuscript-canelita/tools/make_figures_es.py                 # figuras en español
$PY docs/manuscript-canelita/tools/make_ecdf_figs.py                  # figuras ECDF
$PY docs/manuscript-canelita/tools/make_apendices_es.py               # apéndice A
$PY docs/manuscript-canelita/qa/check_ledger.py                       # números, claims y guardia de alcance
$PY docs/manuscript-canelita/tools/assemble.py                        # build/manuscrito.md
$PY docs/manuscript-canelita/tools/build_docx.py docs/manuscript-canelita/build/manuscrito.md \
    docs/manuscript-canelita/build/lcgwo_canelita_es.docx --fig-dir docs/manuscript-canelita/figures \
    --header "LCGWO frente a GWO: estudio exploratorio"
