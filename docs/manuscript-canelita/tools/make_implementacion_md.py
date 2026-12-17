import re
from pathlib import Path
R = Path("/home/deal/Documents/Papers/F56-GWOLN/docs/manuscript-canelita")
src = (R/"proposal/gwo_budget_sweep_2145c99.py").read_text().splitlines()
base = (R/"base/gwo_cmenlab_2145c99.py").read_text().splitlines()
sec = (R/"secciones/03_metodo.md").read_text().splitlines()
def L(a,b,s=src): return "\n".join(s[a-1:b]).rstrip()
alg = re.sub(r"\s*// ecuación \(\d+\)$", "", "\n".join(sec[103:150]), flags=re.M).replace(", ecuación (4)", "")
fence="```"
md = f"""# LCGWO: funcionamiento, operadores e implementación

## 1. Cómo funciona

**Nombre.** LCGWO significa *Log-Cauchy GWO*: el nombre recoge los dos operadores que se analizan a fondo en las secciones 2 y 3, la planificación logarítmica de a y el muestreo de Cauchy de la memoria. El código conserva el nombre interno anterior del algoritmo, `ILSMGWO` (por ejemplo, la clase `ILSMGWO` de la sección 7); los dos nombres designan el mismo algoritmo.

ILSMGWO es una variante de GWO (Grey Wolf Optimizer). Una población de P lobos, cada uno una solución dentro de los límites [lb, ub], se mueve guiada por los tres mejores lobos. El presupuesto es de E·P evaluaciones: la población inicial gasta las primeras P y después se repiten T = E − 1 ciclos. Cada ciclo hace seis pasos:

1. **Parámetro a.** Calcula a = 2(1 − (t/T)^ln(t+1)). Es alto al principio, cuando predomina la exploración, y llega a 0 en el último ciclo, cuando predomina la explotación. A diferencia del descenso lineal de GWO, se mantiene alto más tiempo y cae al final.
2. **Guías.** Ordena la población y toma los tres mejores lobos, L1, L2 y L3.
3. **Factores adaptativos.** Cada lobo elige al azar una de las 6 casillas de una memoria compartida. Con el valor de esa casilla sortea dos factores, fA y fC, de una distribución de Cauchy truncada a [0, 1]. Al inicio todas las casillas valen 0.5, y con ese valor A y C se comportan como en GWO.
4. **Movimiento.** Para cada coordenada y cada guía propone Y = L − A·C·|L − x|, con A = 2·fA·a·(2r1 − 1) y C = 4·fC·r2, donde r1 y r2 son aleatorios uniformes. El hijo es el promedio de las tres propuestas, recortado a los límites. C multiplica la distancia y no a la guía, de modo que trasladar el problema traslada igual toda la búsqueda; así se evita el sesgo de GWO hacia el origen.
5. **Selección.** Se evalúan los hijos y cada uno reemplaza a su padre solo si lo mejora.
6. **Aprendizaje de la memoria.** Si algún hijo mejoró, se toman los fA y fC de esos lobos, ponderados por cuánto mejoraron. Su media de Lehmer se escribe en la siguiente casilla, que se recorre de forma circular. Así la memoria se desplaza hacia los factores que están funcionando.

Al agotar el presupuesto, el algoritmo devuelve el mejor lobo encontrado.

{{OPS}}

## 5. Pseudocódigo

{fence}
{alg}
{fence}

GWO es el mismo algoritmo sin las líneas 3, 7, 16 y 18, con $A \\leftarrow a(2 r_1 - 1)$, $C \\leftarrow 2 r_2$, la distancia $|C L_j[d] - X[i][d]|$ y la planificación lineal $a = 2 - 2t/T$.

## 6. Diferencias frente a GWO

| Elemento | GWO | ILSMGWO |
|---|---|---|
| Programa de a | 2 − 2t/T (lineal) | 2(1 − (t/T)^ln(t+1)) |
| Movimiento | L − A·\\|C·L − x\\| | L − A·C·\\|L − x\\| (invariante a traslaciones) |
| A | a(2r1 − 1) | 2·fA·a(2r1 − 1) |
| C | 2r2 | 4·fC·r2 |
| Memoria adaptativa | no tiene | 6 casillas, Cauchy truncada, media de Lehmer ponderada |
| Selección | codiciosa | codiciosa |
| Presupuesto | 50 000 NFE exactas, T = E − 1 actualizaciones | igual |

Con fA = fC = 0.5, A y C coinciden con los de GWO; la diferencia que queda en el movimiento es dónde se aplica C.

## 7. Implementación de LCGWO

### 7.1 Núcleo del movimiento

{fence}
{L(34,56)}
{fence}

### 7.2 Funciones auxiliares

{fence}
{L(72,92)}
{fence}

### 7.3 Clase LCGWO (`ILSMGWO` en el código)

{fence}
{L(95,150)}
{fence}

## 8. Implementación de GWO

### 8.1 Clase GWO

Usa el horizonte T = E − 1, igual que ILSMGWO.

{fence}
{L(178,191)}
{fence}

### 8.2 Núcleo del movimiento de GWO

{fence}
{L(10,24,base)}
{fence}

## 9. Notas

- El código sortea primero fA para todos los lobos y después fC para todos; el pseudocódigo lo escribe lobo por lobo. Solo cambia el orden en que se consumen los números aleatorios.
- `memory_size = 0` haría H igual al tamaño de la población; no se usó: todas las corridas tienen H = 6.
"""
md = md.replace('{OPS}', (R/'tools/implementacion_operadores.md').read_text().rstrip())
import sys as _s; _s.path.insert(0, str(R/"tools")); import rename_lcgwo
_parts = md.split("```")
for _k in range(len(_parts)):
    if _k % 2 == 0 or _parts[_k].lstrip().startswith("Algoritmo 1"):  # prose and pseudocode; real code keeps ILSMGWO
        _parts[_k] = rename_lcgwo.rename(_parts[_k])
md = "```".join(_parts)
(R/"build/lcgwo_implementacion.md").write_text(md)
