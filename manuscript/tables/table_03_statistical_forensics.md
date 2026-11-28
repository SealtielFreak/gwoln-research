# Tabla 3. Auditoría estadística forense: cotas de Wilcoxon, Holm-Bonferroni vs BH-FDR, MAE, anomalías `Effect_Size_r` y alcance $A_{12}$

## 3.1. Pruebas no paramétricas, FWER/FDR y Error Absoluto Medio (MAE)

| Régimen | $p_{\min}$ observado | $p$ mediana | $p < 0.05$ | Holm $p_{\text{Holm}} < 0.05$ (`+`/`-`) | BH-FDR $q_{\text{BH}} < 0.05$ (`+`/`-`) | Diff. máx. Holm | MAE Global 98 inst. (`GWO_LN` / `GWO`) | MAE 97 inst. sin `XSY_500D` (`GWO_LN` / `GWO`) | Filas $r \neq |Z|/\sqrt{30}$ | Filas $|r| > 1.0$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `10×5000` | `1.8626E-09` | `1.8626E-09` | 78 / 98 | 76 (74/2) | 78 (76/2) | `1.11E-16` | 1.1100E+188 / 1.6708E+206 | 9.5087E+87 / 4.0152E+94 | 0 | 0 |
| `50×1000` | `1.8626E-09` | `6.5193E-09` | 86 / 98 | 81 (64/17) | 85 (67/18) | `1.11E-16` | 2.8102E+208 / 5.3111E+166 | 3.2743E+72 / 5.2769E+59 | 5 | 1 |
| `100×500` | `1.8626E-09` | `4.4331E-07` | 77 / 98 | 66 (39/27) | 76 (46/30) | `1.11E-16` | 2.0636E+194 / 1.6841E+158 | 4.9351E+55 / 1.0448E+29 | 6 | 1 |
| `500×100` | `1.8626E-09` | `2.9661E-02` | 51 / 98 | 40 (11/29) | 49 (15/34) | `2.22E-16` | 7.8342E+165 / 1.3304E+78 | 2.9159E+25 / 7.7568E+01 | 15 | 3 |
| `1000×50` | `1.8626E-09` | `2.6403E-01` | 40 / 98 | 30 (9/21) | 34 (12/22) | `2.22E-16` | 1.5421E+158 / 4.4049E+54 | 1.6265E+12 / 7.1609E+01 | 17 | 3 |
| `5000×10` | `1.8626E-09` | `5.7727E-01` | 32 / 98 | 23 (10/13) | 27 (13/14) | `2.78E-17` | 2.2163E+146 / 1.5631E+34 | 6.0180E+01 / 4.9063E+01 | 23 | 2 |

## 3.2. Registro exacto de anomalías `|Effect_Size_r| > 1.0` en `Wilcoxon Analysis` (defecto de eliminación de empates en `suitelab`)

| Régimen | Problema | `Z_Score` | `Effect_Size_r` reportado | `p_Value` | `p_Value_Holm` | `Outcome_Holm` | Diagnóstico |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| `50×1000` | `Opfunu_XinSheYang01_10D` | 3.8439 | **1.1096** | `2.1878E-03` | `3.9380E-02` | `+` | $|r| > 1.0$ imposible ($n_{\text{nonzero}} < 30$ por empates) |
| `100×500` | `Opfunu_XinSheYang01_30D` | 8.3984 | **4.1992** | `2.7623E-06` | `1.2430E-04` | `+` | $|r| > 1.0$ imposible ($n_{\text{nonzero}} < 30$ por empates) |
| `500×100` | `Opfunu_XinSheYang01_50D` | 111.0000 | **111.0000** | `1.1058E-04` | `6.9666E-03` | `+` | $|r| > 1.0$ imposible ($n_{\text{nonzero}} < 30$ por empates) |
| `500×100` | `Opfunu_XinSheYang01_80D` | 153.3943 | **108.4661** | `2.2855E-01` | `1.0000E+00` | `=` | $|r| > 1.0$ imposible ($n_{\text{nonzero}} < 30$ por empates) |
| `500×100` | `Opfunu_Griewank_120D` | 14.1518 | **5.7775** | `2.6989E-03` | `1.5384E-01` | `=` | $|r| > 1.0$ imposible ($n_{\text{nonzero}} < 30$ por empates) |
| `1000×50` | `Opfunu_XinSheYang01_120D` | 53.5315 | **23.9400** | `5.9781E-01` | `1.0000E+00` | `=` | $|r| > 1.0$ imposible ($n_{\text{nonzero}} < 30$ por empates) |
| `1000×50` | `Opfunu_Griewank_300D` | 28.8642 | **16.6648** | `1.6413E-04` | `1.1653E-02` | `-` | $|r| > 1.0$ imposible ($n_{\text{nonzero}} < 30$ por empates) |
| `1000×50` | `Opfunu_Griewank_500D` | 38.3406 | **19.1703** | `2.0092E-02` | `1.0000E+00` | `=` | $|r| > 1.0$ imposible ($n_{\text{nonzero}} < 30$ por empates) |
| `5000×10` | `Opfunu_Zacharov_50D` | 15.6525 | **11.0680** | `5.7183E-07` | `5.0321E-05` | `-` | $|r| > 1.0$ imposible ($n_{\text{nonzero}} < 30$ por empates) |
| `5000×10` | `Opfunu_Griewank_300D` | 71.0000 | **71.0000** | `7.9625E-01` | `1.0000E+00` | `=` | $|r| > 1.0$ imposible ($n_{\text{nonzero}} < 30$ por empates) |

## 3.3. Verificación de cotas teóricas y nota auditada sobre tamaño de efecto $A_{12}$ de Vargha-Delaney

- **Cota inferior exacta de Wilcoxon ($N = 30$):** Para dos colas con 30 pares independientes sin empates, $p_{\min} = 2^{-(N-1)} = 2^{-29} \approx 1.862645E-09$. El mínimo observado en las 588 pruebas ($6 \times 98$) es exactamente `1.862645E-09` (cero violaciones sub-cota).
- **Inflación FWER sin ajuste:** Con $m = 98$ contrastes por régimen y $\alpha = 0.05$, la tasa de error familiar no ajustada asciende a $\alpha_{\text{FWER}} = 1 - (1 - 0.05)^{98} = 0.99344$ ($99.34\%$).
- **Definición de MAE:** $\text{MAE} = \frac{1}{NF}\sum |\text{Mean} - f^*|$, con $f^* = \texttt{f\_global} = 0.0$ verificado para las 14 funciones. Debido a que `XinSheYang01_500D` alcanza órdenes de $10^{56}$–$10^{210}$, se reporta tanto la MAE completa (98 instancias) como la MAE depurada (97 instancias).
- **Imposibilidad verificada de calcular $A_{12}$ exacto:** Ninguno de los 6 libros Excel en `tables/` archiva los vectores crudos de las 30 ejecuciones independientes por instancia (solo resumen estadístico `Best, Worst, Mean, Median, Std, IQR` y salida agregada de Wilcoxon). En consecuencia, **el tamaño de efecto no paramétrico exacto $A_{12}$ de Vargha-Delaney no es computable a partir de `tables/*.xlsx`** y no debe fabricarse ni reportarse como exacto.
