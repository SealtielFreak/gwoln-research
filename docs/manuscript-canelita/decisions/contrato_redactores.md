# Contrato común de redactores (skill canelita, plantilla de asignación de subagent-roles.md)

Aplica a todo rol que escriba texto del manuscrito. Cada asignación concreta añade objetivo, entradas y salida.

## Lee siempre
- `.claude/skills/canelita/SKILL.md` y `ADAPTACION.md`. Gana la adaptación.
- `.claude/skills/canelita/references/paper-template.md`: la sección que te toca, con su zona y su nivel de énfasis.
- `.claude/skills/canelita/references/narrative-arc.md`: escala de énfasis y regla del techo.
- `docs/manuscript-canelita/decisions/usuarios.md`: decisiones de los usuarios (reencuadre).
- `docs/manuscript-canelita/decisions/scientific.md`: tesis de la opción 3, veredictos C1–C5, W_i y traza.
- `docs/manuscript-canelita/claims-register.csv`: solo puedes afirmar los claims cuyo estado lo permita.
- `docs/manuscript-canelita/decisions/methodological.md`: plan congelado y desviaciones.

## Reglas de contenido
- **Idioma.** Español de México: punto decimal y coma en los miles (50,000). Usa "nosotros" (primera persona del plural).
- **Números.**
  - Todo número que venga de datos lleva justo después `<!-- L:<id> -->`, con un id que exista en `docs/manuscript/ledger/claims_ledger_v3.json` o en `docs/manuscript-canelita/ledger/claims_ledger_canelita.json`.
  - El texto inmediatamente anterior al comentario debe terminar con el valor exacto del ledger. Se permite redondear a la precisión impresa.
  - Los números de diseño, como el número de corridas, también llevan su id (`design:*`).
  - Si un número no tiene id, NO lo escribas: pon `PENDIENTE: id de ledger para <qué> | orquestador`.
- **Afirmaciones.** Cada frase de nivel 3 o más lleva `<!-- C:C-xx -->` con el claim que la respalda.
  - Un claim `suggested` se redacta con "sugiere" o "es consistente con".
  - Un claim `pending` o `retracted` no se afirma.
- **Citas.**
  - Solo claves del registro `docs/manuscript-canelita/citations/citation-log.csv`, con la forma `[clave]`.
  - Una clave con estado distinto de `verified` se escribe como `[clave, PENDIENTE]`.
  - No cites nada de memoria.
- **Alcance.**
  - Resultados por suite × D × perfil; nunca agregados sobre D como prueba.
  - Las funciones desplazadas van primero.
  - El diseño no se llama prerregistrado. Los análisis P1–P3 y E2 se etiquetan *post hoc*.
  - No hay comparación con el estado del arte: no la insinúes.
- **Nombres.**
  - El algoritmo se llama siempre ILSMGWO. Las variantes se llaman ILSM-noUpd, ILSM-noMem, ILSM-lin e ILSM-lin-noMem, y GWO es la base con selección codiciosa.
  - La planificación es una "ley de potencias con exponente ln(t+1)". No se llama "logarítmica" a secas.
  - Sin metáfora: "las tres mejores soluciones (guías)", no "lobos alfa, beta y delta". Como máximo, una frase que traduzca la metáfora.
- **Figuras y tablas.**
  - Las tablas se copian de `docs/manuscript-canelita/results/generated/tablas/*.md` sin cambiar ningún valor. Lleva negrita solo el ganador significativo, si lo indica la fuente.
  - Pie de tabla: `**Tabla N. ...**` en la línea anterior. Pie de figura: `![alt](figures/<nombre>.png)` y en la línea siguiente `*Figura N. ...*`. Cada pie declara la prueba, la corrección, α y el tamaño de efecto cuando corresponda.
  - Usa marcadores de numeración `{TAB:nombre}` y `{FIG:nombre}`. El orquestador asigna los números globales.
- **Ecuaciones.** LaTeX entre `$...$` o `$$...$$`.

## Prohibido
- Leer `docs/manuscript/sections/`, `docs/manuscript/BRIEF.md`, `docs/manuscript/es_artifact/`, `docs/manuscript/snapshots/`, `output/` y cualquier Word o PDF.
- Mencionar Clypto, Mealpy o LNGWO.
- Inventar números, citas, parámetros o comparaciones.
- Adjetivos de superioridad sin número ("novedoso", "robusto", "eficiente", "superior").

## Aceptación
- `python3 docs/manuscript-canelita/qa/check_ledger.py` pasa sobre tu archivo. Ejecútalo con `.venv/bin/python` desde la raíz de F56-GWOLN.
- Toda frase de nivel ≥ 3 tiene su claim ID.
- El énfasis queda dentro del rango de la zona.
- Al final del archivo, en un comentario HTML, van tres listas: claims usados, PENDIENTES creados y propuestas de nuevos claims. Un claim nuevo nunca se afirma en el texto.

## Erratas y aclaraciones del orquestador (Gate 3, 2026-12-15)
- Los ids `a12:*` del ledger v3 son la **mediana** de A12 por celda, no la media. Donde scientific.md diga "media", léase "mediana". Los W con efecto despreciable tienen ids `negl-w:*`, y hay que mencionarlos cuando no sean 0.
- "Liu et al. 2019" es `niu2019defect` (Niu et al. 2019).
- Ya existen tablas por D: `T_ablacion_<suite>` (contraste × D × grupo de horizonte, con ids `wtl-grp:*`), `T_posthoc_<suite>` (p de Holm del post hoc por celda; "+" significa ILSMGWO mejor, "−" peor; ids `ph-p:*` y `ph-sig-cell:*`) y `T_e2` (por D; ids `e2:*:<D>`).
- Las sumas sin D (`wtl-sum:*`, `wtl-grp-sum:*`, `wtl-frac:*`) son resúmenes de conteo y no pruebas. Se escriben con esa etiqueta.
- `fig_ablation` agrega sobre D. Solo puede ir como resumen visual, con esa salvedad en el pie.
- El empate de AUC en CEC se explica con C-35, ya corregido: entre 13 % y 49 % de las corridas bajan de 1e2. La causa no es que "casi nunca baje".
