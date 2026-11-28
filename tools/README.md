# Tools — Excel Parsing, Plotting & Table Utilities (`GWOLN Research`)

Python scripts managed with **`uv`** on **Python 3.15t (free-threaded)** for reading Excel workbooks (`.xlsx`, `.xls`) and CSV files, generating publication-ready **SVG** figures with **`garrettj403/SciencePlots`** (`['science', 'ieee']`), and formatting/validating **Markdown** tables.

## Environment Setup (`uv` + Python `3.15t`)

```bash
uv sync --python 3.15t
```

Run any script via `uv run`:

```bash
uv run python tools/plot_schedule.py --out figures/gwoln_schedule.svg
uv run python tools/table_tools.py --input data/results.xlsx --list-sheets
```

## Available Scripts

| Script | Purpose | Default Output |
| :--- | :--- | :--- |
| [data_loader.py](./data_loader.py) | Shared Excel (`.xlsx`/`.xls`) and CSV reader (`load_tabular`, `list_excel_sheets`) | `DataFrame` |
| [plot_style.py](./plot_style.py) | Shared `SciencePlots` (`science` + `ieee`) configuration and SVG exporter | `.svg` (`svg.fonttype='path'`) |
| [plot_schedule.py](./plot_schedule.py) | Plots GWOLN's power-logarithmic decay $t$ and $a = 2(1-t)$ vs. canonical GWO | `figures/gwoln_schedule.svg` |
| [plot_convergence.py](./plot_convergence.py) | Log-scale convergence curves (mean $\pm$ 95% CI) from Excel/CSV | `figures/convergence.svg` |
| [plot_boxplots.py](./plot_boxplots.py) | Multi-algorithm error distribution boxplots from Excel/CSV | `figures/boxplot.svg` |
| [plot_cd_diagram.py](./plot_cd_diagram.py) | Friedman + Nemenyi Critical Difference (CD) rank diagram from Excel/CSV | `figures/cd_diagram.svg` |
| [table_tools.py](./table_tools.py) | Inspects Excel sheets and converts Excel/CSV results to Markdown tables | `stdout` / `.md` |
