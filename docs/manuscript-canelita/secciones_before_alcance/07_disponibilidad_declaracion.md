## Disponibilidad de código y datos

**Código.** El GWO comparado y ILSMGWO se ejecutaron en dos commits: 2145c99 <!-- L:design:commit-v4 --> (v4, comparación principal; hash completo 2145c998fcd0efb26353ae9b485854f5f8696181 <!-- L:count:commit:v4 -->) y d69111f <!-- L:design:commit-v5 --> (v5, variantes de ablación; hash completo d69111f8994b60ecef995916fe4848150edcd7dd <!-- L:count:commit:v5 -->). Los contrastes `invariant`, `schedule_only` y `full_check` mezclan datos de ambos commits (§4.4.3). El código está en `proposal/` (`gwo_v4_2145c99.py`, que reutiliza `gwo_v3_2145c99.py`, y `gwo_v5_ablation_d69111f.py`) y el GWO de la colección cmenlab (codicioso, no el GWO canónico) en `base/gwo_cmenlab_2145c99.py`. Las versiones de software son Python 3.13.15 <!-- L:design:python -->, cmenpy 2026b2 <!-- L:design:pkg:cmenpy -->, cmenlab 2026a0 <!-- L:design:pkg:cmenlab -->, opfunu-core 2026.0 <!-- L:design:pkg:opfunu-core -->, enoppy-core 0.1.2.1 <!-- L:design:pkg:enoppy-core -->, numpy 2.5.4 <!-- L:design:pkg:numpy -->, numba 0.68.1 <!-- L:design:pkg:numba --> y pandas 3.1.2 <!-- L:design:pkg:pandas -->, en openSUSE Leap 16.0 <!-- L:design:os -->. Equipo: Intel Core i5-12600KF, 16 CPU lógicas, 31 GB de RAM; 16 procesos en paralelo (`n_jobs=-1`) <!-- S:count:hardware -->.

**Regeneración.** El comando `make_all.sh` regenera, desde los datos crudos y en modo de solo lectura, las tablas, las figuras, los apéndices y el registro de valores citados en el texto, y ejecuta el verificador `check_ledger.py`, que comprueba que cada número del texto coincide con ese registro.

**Datos y semillas.** Los datos crudos de v4 y v5 (resultados por corrida, por suite × D × perfil) no están copiados en el repositorio del manuscrito, y los de v5 son grandes. Cada celda usa 30 <!-- L:design:trials --> corridas con las semillas 1000-1029 <!-- L:design:seeds -->, las mismas en todos los algoritmos, y la semilla de desplazamiento de las funciones desplazadas es 2027 <!-- L:design:shift-seed -->. El presupuesto es de 50,000 <!-- L:design:nfe --> evaluaciones en 10 <!-- L:design:profiles --> particiones $E \times P$. Las versiones, el diseño y los commits de cada lote están en `results/raw/versions_v4.json` y `versions_v5.json`.

**Enlaces y licencia.**

- PENDIENTE: URL del repositorio público con el código, el manuscrito y el registro de valores | autores
- PENDIENTE: lugar de publicación de los datos crudos de v4 y v5 y su DOI | autores
- PENDIENTE: licencia del código y de los datos | autores

## Agradecimientos y declaración de uso de IA generativa

<!-- IEEE (TEVC) pide esta declaración en los agradecimientos (venues-and-policies.md); por eso va bajo este encabezado. -->

Los autores usaron un asistente de IA, Claude (modelos Opus y Sonnet) de Anthropic, mediante Claude Code, para orquestar subagentes que redactaron el texto y el análisis del manuscrito, verificaron citas en la web y revisaron el texto. Las secciones afectadas son todas: título, resumen, introducción, antecedentes, método, diseño experimental, resultados, conclusiones y esta declaración. Los modelos Opus se usaron para los asesores y el revisor, y los modelos Sonnet para la redacción, el análisis y las citas. El asistente de IA no figura como autor. Todo el contenido, los datos y las referencias fueron verificados por los autores (PENDIENTE: esta frase solo puede quedar cuando sea cierta).

PENDIENTE: confirmación de verificación por los autores de todo el contenido, los datos y las referencias | autores

<!--
CLAIMS USADOS: ninguno (sección administrativa; números de diseño con ids L).
PENDIENTES CREADOS: URL del repositorio, lugar y DOI de los datos crudos, licencia, confirmación de verificación por los autores (todos con marcador PENDIENTE | autores).
PROPUESTAS DE NUEVOS CLAIMS: ninguna.
-->
