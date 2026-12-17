# Pseudocódigo de los algoritmos comparados: ILSMGWO vs GWO

Es el código que corrió en v4 (commit `2145c998fcd0efb26353ae9b485854f5f8696181`, sin cambios locales).
Entre ese commit y `d69111f` no cambió nada en `examples/gwo_budget_sweep.py` ni en `src/cmenlab/collections/`.

| Algoritmo | Clase | Archivo |
|---|---|---|
| GWO | `GWO(GWOKernels)` | `examples/gwo_budget_sweep.py:179`; kernel `hunt` en `src/cmenlab/collections/gwo.py:13` |
| ILSMGWO | `ILSMGWO(Kernels)` | `examples/gwo_budget_sweep.py:96`; kernel `invariant_hunt` en `examples/gwo_budget_sweep.py:37` |

LNGWO también corrió en v4, pero no forma parte de esta comparación.

## Partes comunes

```
Entrada: f (a minimizar; si un problema maximiza, se minimiza -f), límites [lb, ub] de dimensión D,
         perfil (E épocas, N lobos) con E·N = 50 000 evaluaciones (NFE)

Inicialización (cuesta N evaluaciones, es decir una época del presupuesto):
    X_i ~ U(lb, ub)   para i = 1..N
    F_i ← f(X_i)

T ← max(E − 1, 1)                      # horizonte efectivo: el número de actualizaciones
para t = 1..T:                         # cada época evalúa N hijos; al final NFE = E·N exacto
    ... paso propio del algoritmo ...

Líderes(X, F): los 3 lobos de menor F (ordenamiento estable), L_1, L_2, L_3
Recortar(Y): cada coordenada se lleva a [lb_d, ub_d]
Selección codiciosa: el hijo reemplaza a su padre solo si F'_i < F_i
Salida: el mejor lobo encontrado y su F
```

Ensayos: 30 por problema y perfil, con semillas 1000..1029. El ensayo k usa la misma semilla en los dos algoritmos.

## GWO

`a` decrece linealmente de 2 a 0 en el horizonte efectivo.

```
para t = 1..T:
    a ← 2 − 2·t / T
    L_1, L_2, L_3 ← Líderes(X, F)
    para cada lobo i = 1..N y dimensión d = 1..D:
        para j = 1..3:
            r1, r2 ~ U(0, 1)                         # independientes por (i, j, d)
            A ← a·(2·r1 − 1)
            C ← 2·r2
            Y_j ← L_j[d] − A·|C·L_j[d] − X_i[d]|
        X'_i[d] ← (Y_1 + Y_2 + Y_3) / 3
    X' ← Recortar(X')
    F' ← f(X')                                       # N evaluaciones
    Selección codiciosa entre (X, F) y (X', F')
```

## ILSMGWO

Es GWO con tres cambios:
- `a` decrece de forma logarítmica-no lineal;
- la distancia es `C·|L − x|` en lugar de `|C·L − x|`, lo que hace la búsqueda invariante a traslaciones;
- A y C se escalan con `fA` y `fC`, que se toman de una memoria compartida al estilo L-SHADE.

```
Parámetros: H = 6 casillas de memoria
Inicialización adicional: M_f ← [0.5, ..., 0.5] (H casillas),  k ← 0

randc(μ): f ← μ + 0.1·Cauchy(0, 1); se vuelve a sortear mientras f < 0; f ← min(f, 1)

para t = 1..T:
    a ← 2·(1 − (t / T)^ln(t + 1))                   # ln(t + 1) > 0, así que a > 0 en t = 1; a = 0 en t = T
    L_1, L_2, L_3 ← Líderes(X, F)
    para cada lobo i:  s_i ~ U{0..H−1}
    fA_i ← randc(M_f[s_i])  para todo i;  después  fC_i ← randc(M_f[s_i])  para todo i
    para cada lobo i = 1..N y dimensión d = 1..D:
        para j = 1..3:
            r1, r2 ~ U(0, 1)                         # independientes por (i, j, d)
            A ← 2·fA_i·a·(2·r1 − 1)                  # con fA = 0.5 es la A de GWO
            C ← 4·fC_i·r2                            # con fC = 0.5 es la C = 2·r2 de GWO
            Y_j ← L_j[d] − A·C·|L_j[d] − X_i[d]|
        X'_i[d] ← (Y_1 + Y_2 + Y_3) / 3
    X' ← Recortar(X')
    F' ← f(X')                                       # N evaluaciones
    S ← { i : F'_i < F_i },  Δ_i ← F_i − F'_i
    Selección codiciosa entre (X, F) y (X', F')
    si S ≠ ∅:                                        # actualización de la memoria (media de Lehmer ponderada)
        w_i ← |Δ_i| / Σ_{i∈S} |Δ_i|   (si la suma no es finita o es 0: w_i ← 1/|S|)
        valores {fA_i, fC_i : i ∈ S}, cada uno con peso w_i / 2
        den ← Σ peso·valor
        si den > 0:
            M_f[k] ← Σ peso·valor² / den
            k ← (k + 1) mod H
```

## Diferencias, en resumen

| | GWO | ILSMGWO |
|---|---|---|
| Programa de `a` | `2 − 2t/T` (lineal) | `2(1 − (t/T)^ln(t+1))` |
| Movimiento | `L − A·|C·L − x|` | `L − A·C·|L − x|` (invariante a traslación) |
| A | `a(2r1 − 1)` | `2·fA·a(2r1 − 1)` |
| C | `2r2` | `4·fC·r2` |
| Memoria adaptativa | no | M_f de H = 6 casillas, Cauchy truncada, media de Lehmer ponderada |
| Selección | codiciosa | codiciosa |
| Presupuesto | 50 000 NFE exactas, T = E − 1 actualizaciones | igual |
