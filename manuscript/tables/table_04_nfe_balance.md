# Tabla 4. Balance del presupuesto computacional (`NFE`) y costo temporal por régimen

| Régimen | Épocas ($T$) | Pob. ($N$) | `MaxNFE` nominal | `NFE` real ($N + T \cdot N$) | `Mean_NFE` observado (`LN` / `GWO`) | Exceso vs 50,000 | Exceso vs `5000×10` | Tiempo medio `GWO_LN` (s) | Tiempo medio `GWO` (s) | Sobrecosto temporal `GWO_LN` (%) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `10×5000` | 10 | 5000 | 50,000 | 55,000 | 55,000 / 55,000 | +5,000 (+10.00%) | +4,990 (+9.98%) | 3.723 | 3.529 | +5.49% |
| `50×1000` | 50 | 1000 | 50,000 | 51,000 | 51,000 / 51,000 | +1,000 (+2.00%) | +990 (+1.98%) | 3.612 | 3.411 | +5.88% |
| `100×500` | 100 | 500 | 50,000 | 50,500 | 50,500 / 50,500 | +500 (+1.00%) | +490 (+0.98%) | 3.590 | 3.381 | +6.17% |
| `500×100` | 500 | 100 | 50,000 | 50,100 | 50,100 / 50,100 | +100 (+0.20%) | +90 (+0.18%) | 3.567 | 3.392 | +5.17% |
| `1000×50` | 1000 | 50 | 50,000 | 50,050 | 50,050 / 50,050 | +50 (+0.10%) | +40 (+0.08%) | 3.629 | 3.419 | +6.15% |
| `5000×10` | 5000 | 10 | 50,000 | 50,010 | 50,010 / 50,010 | +10 (+0.02%) | +0 (+0.00%) | 4.142 | 3.959 | +4.62% |

**Diagnóstico de presupuesto NFE:** Aunque la etiqueta de los archivos indica `50k`, la evaluación inicial de la población ($N$ evaluaciones en $t=0$) más $T$ ciclos de $N$ evaluaciones produce `Mean_NFE = N + T * N`. El régimen `10×5000` consume **55,000 NFE** (+10.00% sobre 50,000 y +9.98% sobre `5000×10`), lo que introduce una asimetría presupuestaria favorable a las configuraciones de población grande.
