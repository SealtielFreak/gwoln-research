# Tabla 1. Resumen global por régimen computacional (`Epochs × Pop`, 98 instancias `Opfunu`, 30 corridas)

| Régimen (`Epochs × Pop`) | Épocas | Pob. ($N$) | `Mean_NFE` | $\Delta$ NFE vs 50k | Rank Friedman (`GWO_LN` / `GWO`) | W/T/L Crudo (`+`/`=`/`-`) | W/T/L Holm (`+`/`=`/`-`) | W/T/L BH-FDR (`+`/`=`/`-`) | `OE%` Crudo | `OE%` Holm | Tasa Victoria Holm (%) | Tiempo Medio `GWO_LN` / `GWO` (s) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `10×5000` | 10 | 5000 | 55,000 | +5,000 (+10.00%) | **1.0867** / 1.9133 | 76 / 20 / 2 | 74 / 22 / 2 | 76 / 20 / 2 | 97.96% | 97.96% | 75.51% | 3.723 / 3.529 |
| `50×1000` | 50 | 1000 | 51,000 | +1,000 (+2.00%) | **1.2653** / 1.7347 | 68 / 12 / 18 | 64 / 17 / 17 | 67 / 13 / 18 | 81.63% | 82.65% | 65.31% | 3.612 / 3.411 |
| `100×500` | 100 | 500 | 50,500 | +500 (+1.00%) | **1.4541** / 1.5459 | 47 / 21 / 30 | 39 / 32 / 27 | 46 / 22 / 30 | 69.39% | 72.45% | 39.80% | 3.590 / 3.381 |
| `500×100` | 500 | 100 | 50,100 | +100 (+0.20%) | 1.5561 / **1.4439** | 16 / 47 / 35 | 11 / 58 / 29 | 15 / 49 / 34 | 64.29% | 70.41% | 11.22% | 3.567 / 3.392 |
| `1000×50` | 1000 | 50 | 50,050 | +50 (+0.10%) | **1.4847** / 1.5153 | 18 / 58 / 22 | 9 / 68 / 21 | 12 / 64 / 22 | 77.55% | 78.57% | 9.18% | 3.629 / 3.419 |
| `5000×10` | 5000 | 10 | 50,010 | +10 (+0.02%) | **1.4745** / 1.5255 | 16 / 66 / 16 | 10 / 75 / 13 | 13 / 71 / 14 | 83.67% | 86.73% | 10.20% | 4.142 / 3.959 |

**Notas verificadas:**
- Todos los conteos cumplen estrictamente $W + T + L = 98$ (`14 funciones × 7 dimensiones`, `Category = 'Opfunu'`).
- Efectividad global definida conforme a `table-architect`: $\text{OE}\% = ((N - L) / N) \times 100$ con $N = 98$.
- El control BH-FDR (`scipy.stats.false_discovery_control(..., method='bh')`, $q < 0.05$) se recalculó directamente sobre los 98 `p_Value` de la hoja `Wilcoxon Analysis` de cada archivo.
- En `500×100`, `GWO` supera a `GWO_LN` en rango medio de Friedman (**1.4439** vs 1.5561) y en balance Holm (11 victorias vs 29 derrotas).
