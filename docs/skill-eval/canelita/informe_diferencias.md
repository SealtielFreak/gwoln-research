# Informe de diferencias: manuscrito anterior frente a manuscrito con canelita

Fecha: 2026-12-15.

- **Anterior:** manuscrito ILSMGWO de `docs/manuscript/`, el flujo previo del proyecto. Se comparó la versión en español (`es_artifact/`) y se usó la fuente en inglés para los conteos estructurales.
- **Canelita:** `docs/manuscript-canelita/` y `build/ilsmgwo_canelita_es.docx`.
- **Datos:** ambos usan los mismos (v4/v5, 30 corridas, 50,000 NFE, 10 perfiles).
- **Independencia:** los redactores de canelita no leyeron el manuscrito anterior.

## 1. Resultado de la revisión ciega (dos revisores Opus)

- Las asignaciones fueron aleatorias y la clave quedó sellada hasta el final (`clave_ciego_revelada.json`): **A = anterior, B = canelita**.
- Se compararon solo los cuerpos principales, sin apéndices ni referencias.

| Revisor | A (anterior) | B (canelita) | Recomendación A / B | Preferencia |
|---|---|---|---|---|
| Neutral, editor de TEVC (8 ejes, /80) | **52** | 43 | major / major | **A** |
| Checklist de canelita (7 ejes, /70) | **47** | 46 | — | **A** ("enviaría A, pero no aún") |

### Por eje

**Revisor neutral:**

| Eje | A | B |
|---|---|---|
| Claridad de la contribución | 8 | 4 |
| Estadística | 5 | **8** |
| Honestidad | 8 | 7 |
| Legibilidad | 8 | 5 |
| Extensión | 5 | 3 |
| Español | 7 | 5 |

Metodología e importancia quedaron empatadas.

**Revisor con el checklist:**

| Eje | A | B |
|---|---|---|
| Novedad honesta | 7 | **9** |
| Rigor estadístico | 6 | **8** |
| Trazabilidad | 7 | 6 |
| Empates y derrotas | 9 | 9 |
| Reproducibilidad | 6 | **7** |
| Prosa | 8 | 4 |
| Aceptación | 4 | 3 |

**Lectura:** los dos revisores coinciden.
- **Canelita** gana en rigor estadístico y en honestidad sobre la novedad.
- **El flujo anterior** gana en claridad de la contribución, legibilidad y extensión.
- Ninguno de los dos manuscritos se considera listo para TEVC.
- Ambos revisores recomiendan lo mismo: **el manuscrito anterior más los análisis que añadió canelita**. Esos análisis son el nivel suite, Friedman/post hoc, ECDF/AUC, la comparación de la misma función sin desplazar y desplazada, la tabla de diferencias, la tabla de parámetros, las citas verificadas y la declaración de IA.

### Sesgos del montaje ciego (declarados)

- **Residuos de las marcas borradas.** Al quitar las marcas que delataban el flujo quedaron restos en los dos textos, pero **no de forma simétrica**:
  - Canelita tenía 65 marcas `PENDIENTE: … | …`, y al borrarlas quedaron frases rotas ("::", "(: …)", "se marca con y no se atribuye").
  - El anterior tenía 14 `[[NEEDS-REF]]`, que dejaron menos daño ("de JADE .", "Deb :").

  El daño cae justo en los ejes donde ganó A: prosa (8 frente a 4), legibilidad (8 frente a 5) y español (7 frente a 5). **Esas brechas están infladas por el procedimiento de cegado.** Los ejes donde ganó B (estadística y novedad honesta) no se ven afectados.
- **Críticas válidas aunque se quiten los residuos:**
  - la contribución difusa;
  - la cautela en casi cada párrafo;
  - la extensión;
  - el resumen, que en la versión evaluada omitía el resultado ILSMGWO frente a GWO.
- **Referencias.** Ninguno de los dos llevaba la lista, así que "falta bibliografía" aplica a ambos. El Word de canelita sí tiene 29 referencias numeradas.
- **Figuras.** El texto anterior viene de un Claude Doc sin figuras, y el de canelita tiene enlaces a figuras. Ningún revisor vio imágenes.
- **Checklist.** El revisor con el checklist podría favorecer al texto escrito para cumplirlo. No se notó: prefirió A.
- **Falso positivo sobre el manuscrito anterior.** Los dos revisores señalaron en E3 (§7) que 0.629 "era el valor de 10×5000". Lo verifiqué contra el ledger:
  - 0.629 es la f_A media muestreada con 5000×10 (`trace:ILSM-full:5000x10:4:mean_fA`);
  - 0.614 es otra magnitud, la memoria M_f media en el mismo perfil (`trace:ILSM-full:5000x10:4:Mf_mean`).

  **No hay error** en el manuscrito anterior. La coincidencia con el 0.630 de 10×5000 confundió a los revisores.

### Qué es inherente a la skill y qué fue decisión de esta corrida

| Efecto observado | Inherente a la skill | Decisión de esta corrida |
|---|---|---|
| Contribución difusa: la propuesta queda rebajada | En parte: el techo de énfasis y la regla de alto empujan a bajar | Sí: los usuarios eligieron la opción 3 (reencuadrar), recomendada por el asesor. La opción 1 habría mantenido a ILSMGWO como protagonista |
| El resumen abría con ILSM-noMem y omitía ILSMGWO frente a GWO | No: C-23 y C-24 estaban demostradas | Sí: elección del redactor de la zona A. Corregido después de la evaluación |
| Familia Holm del nivel suite imposible de rechazar en desplazadas | No: la skill pide la instancia como unidad, no una familia concreta | Sí: la familia (todas las celdas D × perfil) se fijó en esta corrida |
| AUC de CEC2014 empatada | En parte: el script trae esos objetivos por defecto y la skill no da guía para elegirlos | Sí: se congelaron los objetivos por defecto |
| Prosa larga y con muchas cautelas | Sí: la lectura doble, los contraejemplos obligatorios y las caídas del arco alargan el texto, y sepia está calibrada para inglés | En parte: el refactor fue mínimo (−334 palabras) |
| Marcas PENDIENTE visibles | Sí, por diseño: la skill prohíbe rellenar lo que falta | — |
| Citas verificadas, novedad honesta y estadística por instancia | Sí | — |

## 1b. Ediciones posteriores a la evaluación

Después de la revisión ciega se aplicaron al Word las correcciones que señalaron los revisores (`docs/manuscript-canelita/decisions/posteval.md`):
- se quitaron rutas y nombres de código de la prosa;
- se cambiaron las palabras de estado del registro por evidencia;
- se corrigió el origen de las tres funciones base;
- se añadió al resumen el resultado principal ILSMGWO frente a GWO.

La versión evaluada se conserva en `ciego/`. Las ediciones del Gate 6 y de la limpieza pasaron por un control de compromisos independiente (`decisions/commitment_check_gate6.md`).

### 1c. Recorte de alcance (2026-12-16), posterior a la revisión ciega
Los usuarios decidieron que el artículo canelita compare solo ILSMGWO y GWO de la corrida original v4.
- Quedan fuera las variantes, la ablación, Friedman de seis algoritmos y la corrida v5.
- La prueba principal pasa a ser la original del barrido: suma de rangos de Wilcoxon con Holm por bloque, desde la tabla de cmenlab-development.
- El Word actual (222 páginas, 20 tablas, 6 figuras) ya **no es** el manuscrito B evaluado a ciegas. Las puntuaciones de §1 valen para la versión de `ciego/`.
- El registro del recorte está en `docs/manuscript-canelita/decisions/auditoria_alcance.md`.

Para la evaluación de la skill, el recorte deja tres observaciones:
- El registro de claims y el ledger permitieron retirar 20 claims y sustituir 13 de forma mecánica, con una guardia automática de alcance.
- La revisión adversarial (Gate 6) volvió a encontrar errores reales que el verificador no detecta: un conteo mal enunciado, un grupo de datos que no existe y una frase falsa sobre los análisis hechos.
- La tesis de la regla de alto («ILSM-noMem gana a GWO») dependía de la ablación y desapareció con ella. Lo que queda visible es el resultado a nivel suite: 2 de 50 celdas en CEC2014 y ninguna en desplazadas ni en math.

## 2. Diferencias de contenido

| Aspecto | Anterior | Canelita |
|---|---|---|
| Tesis | ILSMGWO gana a GWO en desplazadas y CEC2014 y pierde con el óptimo en el origen; los componentes son complementarios | Qué componente explica la diferencia con GWO y bajo qué partición E × P del presupuesto. La tesis la reencuadraron los usuarios cuando se activó la regla de alto |
| Novedad | Se afirma el movimiento invariante, con la "invarianza a la traslación" demostrada algebraicamente | No se afirma novedad. Los tres componentes se ubican frente a precedentes (Luo 2026, Tsai y Shi 2024 sin leer, SHADE, familia de potencias). La equivarianza queda pendiente de prueba unitaria |
| Planificación | "Calendario logarítmico" | "Ley de potencias con exponente ln(t+1)", con forma cuantificada (a > 1 durante el 67–92 % de las épocas) |
| Unidad de inferencia | Prueba por función × D × perfil, con sumas W/T/L | Igual, más nivel suite (unidad = problema). A nivel suite solo 2 de 170 celdas son significativas, y en desplazadas es imposible por construcción (suelo 0.0586) |
| Ablación | 8 contrastes por perfil | Igual, más Friedman/Iman-Davenport/Holm con 6 algoritmos. **ILSM-noMem queda primero** en más celdas que ILSMGWO |
| Vista en el tiempo | Curvas de mediana | ECDF/AUC de 170 bloques. En desplazadas la AUC favorece a ILSMGWO con D ≤ 50; en CEC2014 empata por los objetivos |
| Sesgo al origen | Tabla de math por ubicación del óptimo | Igual, más E2: con la misma función desplazada, 310 de 480 celdas mejoran para ILSMGWO y 6 empeoran |
| Afirmaciones | Sin registro; números con ledger (1,034) | Registro de 59 afirmaciones (35 demonstrated, 8 suggested, 12 pending, 4 retracted); 210 etiquetas de afirmación y 731 números con ledger, ambos verificados mecánicamente |
| Citas | 8 huecos `NEEDS-REF`, sin registro de verificación | 31 verificadas con pasaje, 5 pendientes declaradas y 1 rechazada (LSMGWO es propia). Corrigió "Liu" por Niu et al. 2019 |
| Superlativos sin número | 3 | 0 |
| Prosa | 20,304 palabras; desviación de longitud de frase 13.2 | 22,398 palabras; desviación 14.8; 9 rachas de 3 frases iguales (10 en el anterior) |
| Declaración de IA | No | Sí, en formato IEEE, con la confirmación de los autores pendiente |
| Word | Formato propio | El mismo formato visual del Word anterior (constructor derivado de `export_publication.py`): 280 páginas, 35 tablas en el cuerpo, 9 figuras y 3 apéndices |

## 3. Diferencias de proceso

| Aspecto | Anterior | Canelita |
|---|---|---|
| Compuertas | Gate 1 (FAIL), Gate 3 (MAJOR), verificación del ledger | Gate 0 novedad, Gate 1/2 asesores, regla de alto, Gate 3 interpretación, Gate 4 sepia + control de compromisos, Gate 5 `make_all.sh`, Gate 6 (35 hallazgos, todos respondidos) |
| Decisiones devueltas a los usuarios | Las del encuadre inicial | Además, la regla de alto (reencuadrar) y Tsai y Shi 2024 (pendiente) |
| Errores atrapados durante el proceso | — | Afirmación "todos los D" falsa (C-34); explicación de CEC falsa (C-35); alcance D ≥ 50 corregido a D = 80 y 120 (C-51); H2 contradicha por los datos (C-16 retracted); 3 pérdidas de significado de sepia revertidas; pseudocódigo con la actualización de memoria fuera de orden |
| Coste en agentes | Sin registro comparable | 18 corridas, unos 3.45 M de tokens (0.86 M Opus y 2.60 M Sonnet) y unos 139 min de agente sumados. A esto se suman 0.45 M de tokens Opus de la revisión ciega |

## 4. Conclusión de la evaluación

**Dónde canelita aporta valor real:**
- la auditoría de novedad;
- la verificación de citas;
- la estadística por instancia y la vista en el tiempo;
- la disciplina de afirmaciones: registro, techo de énfasis y control de compromisos;
- la detección de errores de interpretación de los propios agentes.

Estos aportes los reconocieron los dos revisores ciegos, que pidieron incorporarlos al manuscrito anterior.

**Dónde canelita empeoró el resultado:**
- El artículo es más largo, la contribución queda más difusa y la prosa es más pesada. Hay cautelas en casi cada párrafo y una curva de énfasis plana.
- Con evidencia mixta, la regla de alto y el techo de énfasis empujan hacia un texto que "rebaja tanto la propuesta que no le queda contribución". En esta corrida pesaron también el reencuadre elegido (opción 3) y el resumen del redactor (ver la tabla "inherente frente a decisiones de esta corrida").
- La skill sabe cuándo bajar el énfasis, pero no da guía para construir una contribución clara a partir de un resultado mixto.

**Recomendación para el flujo del proyecto:**
- Usar canelita como **capa de auditoría** (Gate 0, registro de citas, registro de afirmaciones, análisis por instancia, control de compromisos, Gate 6) sobre el manuscrito redactado con el flujo anterior, no como flujo de redacción completo.
- Fusionar en el manuscrito anterior lo que ambos revisores señalaron:
  - nivel suite, Friedman, ECDF y E2;
  - tabla de diferencias y tabla de parámetros;
  - las citas verificadas y la declaración de IA;
  - la retracción de "logarítmico" y de la novedad no verificada.

## Archivos

| Archivo | Contenido |
|---|---|
| `analisis_skill.md` | Qué es la skill, el encaje con el flujo y la evaluación en sí |
| `metricas.csv` y `compare_metrics.py` | Métricas mecánicas |
| `revision_ciega_neutral.md` y `revision_ciega_checklist.md` | Informes ciegos completos |
| `ciego/`, `prep_blind.py` | Entradas de la revisión ciega |
| `clave_ciego_revelada.json` | Clave de la revisión ciega |
| `proceso_evaluacion.csv` y `docs/manuscript-canelita/decisions/process-log.csv` | Coste |
| `docs/manuscript-canelita/decisions/` | Todas las compuertas, registros y respuestas |
