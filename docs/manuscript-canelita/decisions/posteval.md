
# Ediciones posteriores a la evaluación (consistencia)

Copias previas en decisions/posteval_before/.

## 1. Rutas y nombres de código (antes → después)
- 03_metodo.md: hereda el kernel `hunt` de cmenlab. Frente al GWO de la colección (`base/gwo_cmenlab_2145c99.py`) → hereda el núcleo de actualización de la biblioteca experimental cmenlab. Frente al GWO de la colección (la implementación de referencia de la biblioteca)
- 03_metodo.md: corresponden a las clases `ILSMGWO` y `GWO` del commit 2145c99 → corresponden a las clases de ILSMGWO y de GWO del commit 2145c99
- 03_metodo.md: La docstring de la clase `ILSMGWO` en `proposal/gwo_budget_sweep_2145c99.py` afirma → La documentación interna de la clase de ILSMGWO en el código de la corrida afirma
- 03_metodo.md: en el comentario de `memory_size`, que → en el comentario sobre el tamaño de la memoria, que
- 03_metodo.md: prevalece el texto del artículo sobre la docstring → prevalece el texto del artículo sobre esa documentación interna
- 04_diseno.md: tomado de la tabla de óptimos del barrido (`2026-12-07-sweep/optima.csv`) → tomado de la tabla de óptimos del barrido (material suplementario)
- 04_diseno.md: como tope exacto de `MaxEvaluation`, igual → como tope exacto de evaluaciones, igual
- 04_diseno.md: `evolve` corre $T = E - 1$ generaciones → el bucle evolutivo corre $T = E - 1$ generaciones
- 04_diseno.md: se recortan a la caja (`np.clip`) y luego → se recortan a la caja y luego
- 04_diseno.md: sobre el GWO de cmenlab (`base/gwo_cmenlab_2145c99.py`), con la clase `GWO` de `proposal/gwo_budget_sweep_2145c99.py`. Se aparta → sobre el GWO de la implementación de referencia de cmenlab. Se aparta
- 04_diseno.md: Las variantes viven en `proposal/gwo_v5_ablation_d69111f.py`. Cada una → Las variantes están en el código del commit v5. Cada una
- 04_diseno.md: el código de `src/` cambia solo → el código de la biblioteca cambia solo
- 04_diseno.md: (`results/generated/S1_pruebas_pareadas.csv`, columna A12) → (columna A12)
- 05_resultados.md: (`results/generated/S1_pruebas_pareadas.csv`, columna A12) → (columna A12)
- 04_diseno.md: (`results/generated/anytime/<suite>/<D>/<perfil>/ert.csv` y `fixed_budget.csv`) → (material suplementario)
- 04_diseno.md: (`n_jobs=-1`) → (todos los núcleos lógicos)
- 04_diseno.md: con las versiones de `versions_v4.json` y `versions_v5.json`: → con las versiones registradas en los resultados publicados:
- 04_diseno.md: es `gwo_v4_2145c99.py`, que reutiliza `gwo_v3_2145c99.py`. El script del barrido (`gwo_budget_sweep_2145c99.py`) trae → es el script de v4 del commit 2145c99, que reutiliza el de v3. El script del barrido de presupuesto trae
- 04_diseno.md: `Runtime_s` se registró por corrida → El tiempo de ejecución se registró por corrida
- 05_resultados.md: `Runtime_s` se midió → El tiempo de ejecución se midió
- 04_diseno.md: funciones base de opfunu [opfunu]: Ackley01 → funciones base: Sphere, Rastrigin y Rosenbrock son implementaciones propias de la biblioteca experimental cmenlab, y las otras 8 vienen de opfunu [opfunu]: Ackley01
- 04_diseno.md: Sphere, Rastrigin y Rosenbrock son clases propias de cmenlab con → Sphere, Rastrigin y Rosenbrock son implementaciones propias de cmenlab, no de opfunu, con
- 03/04/05: `nombre` de contraste/grupo (invariant, schedule_*, memory_total, cauchy, adaptation, main, full_check, noisy, unverified, origin, off-origin) → *nombre* (cursiva)
## 2. Palabras de estado (§6.1)
- 06_conclusiones.md: Efecto de la planificación demostrado por D (casi sin pérdidas, crece con D) → Se observa un efecto de la planificación por D (casi sin pérdidas, crece con D)
- 06_conclusiones.md: en math con D alto la memoria gana también con cortos; mecanismo sugerido <!-- → en math con D alto la memoria gana también con cortos; el mecanismo es consistente con los datos, no contrastado <!--
- 06_conclusiones.md: | Sugerida, sin prueba formal <!-- → | Es consistente con los datos, sin prueba formal <!--
## 3. Origen de funciones base (§4.2)
- Sphere, Rastrigin y Rosenbrock: 'funciones base de opfunu' → implementaciones propias de cmenlab (verificado en opfunu_suite.py: clases Sphere, Rastrigin, Rosenbrock); las otras 8 de opfunu. Coherente en §4.2 construcción y valor de f*.

## 4. Resumen
- Añadida una frase con wtl-sum:main:shifted:all = 431/90/139 (C-23) y wtl-sum:main:cec:all = 676/532/292 (C-24), declarados como conteo sobre D y perfiles. Resumen de 317 → 247 palabras: se recortó la frase de Friedman (C-30, sigue en §5) y se condensaron la descripción de GWO y otras frases; se mantienen los compromisos (post hoc, sin novedad, sin estado del arte, 2/50 celdas, límites de diseño).

## 5. QA
- check_ledger.py PASS; assemble.py OK (35 tablas, 9 figuras, 25 PENDIENTE en texto).
