# Análisis de la skill canelita y su adaptación a F56-GWOLN

Fecha: 2026-12-15.

- **Original:** `original/canelita/`, intacto. El sha256 de los archivos está en `ORIGINAL_FILES.sha256` y el del zip en `ORIGINAL_ZIP.sha256`.
- **Versión adaptada:** `F56-GWOLN/.claude/skills/canelita/`, con los cambios en `ADAPTACION.md`.

## 1. Qué es la skill

Es una skill para escribir, reestructurar y revisar artículos sobre metaheurísticas nuevas, modificadas o híbridas. Está formada por:

- `SKILL.md`, con 136 líneas;
- 10 referencias: plantilla de artículo, arco narrativo, roles de subagentes, checklists de benchmarking, de estadística y de revisor, protocolo de citas, registro de afirmaciones, pasada de prosa y políticas de revistas;
- 2 scripts en Python que solo usan numpy, pandas y scipy, sin red ni subprocesos: `compare_final.py` (Friedman/Holm/A12) y `anytime_ecdf.py` (ECDF/AUC/ERT);
- una imagen del arco narrativo.

Sus piezas centrales son estas:

| Pieza | Qué exige |
|---|---|
| Cadena auditable | Debilidad → mecanismo → experimento o ablación → afirmación. |
| Registro de afirmaciones | Cada afirmación tiene un estado (demonstrated / suggested / pending / retracted) y un techo de énfasis. |
| Arco narrativo | Las zonas A/B/pivote/C/D tienen niveles 1–5 y caídas obligatorias (antecedentes, pivote, diseño, empates y derrotas, amenazas). |
| Compuertas 0–6 | Novedad, encuadre, diseño congelado, interpretación, prosa, artefactos y revisión adversarial. Tienen una **regla de alto**. |
| Roles con contrato | Orquestador, asesores (el modelo más capaz), redactores y analistas, y trabajadores mecánicos. Cada rol escribe archivos, no mensajes. |
| Citas | No se cita nada de memoria. Cada cita lleva DOI/URL, coincidencia de metadatos y un pasaje que la respalde. |
| Estadística | La instancia es la unidad de análisis. Prueba pareada si el diseño es pareado. Holm, A12, vista en el tiempo (ECDF). |
| Prosa | Usa sepia (review → refactor) con control de compromisos: la prosa nunca cambia qué se afirma. |

## 2. Encaje con el flujo F56-GWOLN

### Coincide con el flujo existente (no requirió cambios)

- Asesores en Opus y redactores en Sonnet: es la misma división que ya usaba el proyecto.
- Ningún número se teclea; todos salen de los datos. El proyecto ya tenía el ledger con `<!-- L:id -->` y `check_ledger`.
- Negrita solo para ganadores significativos, Holm, A12, resultados por D y suites desplazadas.
- Todo se escribe en Markdown y la exportación es posterior.

### Choca con el flujo, y se adaptó

Cada choque tiene su número en `ADAPTACION.md`.

1. **A4, prueba no pareada.** `compare_final.py` usa rank-sum no pareado y una sola familia Holm, cuando nuestras corridas comparten semilla. La propia regla 1 de la skill pide la prueba pareada. Mantuvimos la prueba pareada existente y usamos el script solo para Friedman.
2. **A8, prerregistro.** El Gate 2 exige congelar el diseño antes de ver resultados, y eso era imposible porque los datos v4 y v5 ya se habían analizado. Se declaró la desviación y los análisis nuevos se congelaron por escrito antes de calcularlos, etiquetados *post hoc*.
3. **A1/A3, idioma.** sepia y su lista de vocabulario están calibradas para inglés y chino. Se escribió directo en español, con controles estructurales y una lista propia de muletillas en español.
4. **A3, versión de sepia.** La skill se escribió contra sepia 0.14.0 y en el proyecto está instalada la 0.13.0.
5. **A11, comparador del estado del arte.** La skill lo exige como obligatorio. Por decisión de los usuarios se reencuadró el artículo como exploratorio.
6. **A12, modelos.** La skill sugiere un modelo barato para el trabajo mecánico. Por decisión de los usuarios, todo lo que no es asesoría usa Sonnet.
7. **A16, independencia.** Los redactores no leyeron el manuscrito anterior, para que la comparación no midiera una paráfrasis.

### Lo que la skill pide y el proyecto no tenía

- Gate 0 de novedad: un revisor adversarial escribe primero el argumento de que el método "no es nuevo".
- Registro de afirmaciones con estado y techo de énfasis, y una etiqueta `<!-- C:id -->` verificada mecánicamente. Esto se añadió a `check_ledger.py`.
- Regla de alto con tres opciones para el usuario.
- Análisis por instancia (nivel suite), Friedman sobre la ablación y ECDF/AUC. (Friedman y ablación retirados del artículo el 2026-12-16; ver `informe_diferencias.md` §1c.)
- Registro de citas verificadas con pasaje de respaldo.
- Control de compromisos independiente después de cada edición de prosa.
- Gate 6 con respuesta punto por punto.

## 3. Evaluación de la skill en sí

### Lo que funcionó

- **El Gate 0 cambió el artículo.** El revisor adversarial encontró precedentes cercanos para la memoria (Luo et al. 2026) y para la distancia (Tsai y Shi 2024). Los tres componentes bajaron de "novedad" a "combinación". El flujo anterior hablaba de "nuestro algoritmo" sin esta prueba.
- **La regla de alto se activó por una razón real.** Con el problema como unidad, la ventaja sobre GWO solo es significativa en 2 de 170 celdas. Además, en Friedman la variante sin memoria queda primera más veces que ILSMGWO. La tesis cambió por decisión de los usuarios, y el resultado central pasó a ser la dependencia de cada componente respecto del horizonte.
- **Las citas mejoraron mucho.** El manuscrito anterior tenía 8 huecos `NEEDS-REF` y 0 citas verificadas con pasaje. El nuevo tiene 31 referencias verificadas y 5 pendientes declaradas. La verificación detectó además un autor mal atribuido ("Liu" era Niu et al. 2019) y un año de publicación en línea distinto del de la clave (Aranha).
- **El control de compromisos atrapó tres pérdidas de significado** en ediciones de sepia: una negación, un alcance y una precisión. Las tres se revirtieron.
- **El techo de énfasis funcionó.** El manuscrito nuevo tiene 0 superlativos sin número, frente a 3 en el anterior.

### Lo que falló o salió caro

- **Los análisis nuevos tuvieron limitaciones propias.**
  - Los objetivos por defecto de `anytime_ecdf.py` (1e2…1e-8) dejaron toda la suite CEC2014 en empate de AUC. Los objetivos quedaron congelados antes de ver los datos, así que hubo que declararlo como limitación.
  - La skill no dice cómo elegir objetivos para errores con escalas de 10^2 a 10^6.
- **Los agentes de interpretación cometieron errores** que solo atrapó la verificación contra el ledger:
  - una afirmación "en todos los D" que era falsa;
  - la explicación "el error casi nunca baja de 1e2", también falsa (entre 13 % y 49 % de las corridas bajan);
  - el alcance "D ≥ 50", que en realidad era D = 80 y 120.

  Sin el ledger, la skill sola no los habría detectado.
- **Coste.** Fueron 18 corridas de agentes: unos 3.45 M de tokens (0.86 M en Opus y 2.60 M en Sonnet) y unos 139 minutos de agente sumados. No hay cifras comparables del flujo anterior, así que no se estima la diferencia.
- **El texto resultó más largo.** Tiene 22,398 palabras de prosa frente a 20,304. La §5 creció con lecturas dobles y contraejemplos, y la pasada de sepia solo recortó 334 palabras.
- **El andamiaje de proceso se filtra al texto.** Hubo IDs de claims, "la skill", "asesor metodológico" y nombres de archivos dentro del manuscrito. Hizo falta una pasada de integración para limpiarlo.
- **Gate 6 pidió revisión mayor de todos modos**, con 35 hallazgos. El más grave fue una hipótesis declarada "sin contrastar" cuando los datos ya la contrastaban y la contradecían, lo que obligó a retirar C-16. La skill detecta esos fallos, pero no evita que los redactores los produzcan.

### Lo que la skill no cubre

- La exportación a Word con la plantilla de la casa se resolvió fuera de la skill, con el constructor derivado de `tools/export_publication.py`.
- No tiene guía para artículos en español: el registro académico en español, ni sepia en español.
- No tiene guía para separar "lo que exige la skill" de "lo que decidieron los usuarios" cuando chocan (SOTA, modelos). Se resolvió con `ADAPTACION.md`.
