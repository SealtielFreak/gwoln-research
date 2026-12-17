# Pasada de prosa (Gate 4): §5 y §6

```text
SEPIA REVIEW: artículo de investigación (metaheurísticas, IEEE TEVC), español; secciones/05_resultados.md y secciones/06_conclusiones.md
Loaded: SKILL.md, references/professional-pass.md, references/style-pass.md, references/discourse-pass.md §1-3, model-fingerprints.md; ruta "any other prose"; canelita prose-pass.md (sección Español), ADAPTACION A3, narrative-arc.md
Model: author=Claude Sonnet version=unknown executor=Claude Sonnet 5.5   (modelo: ejecutor tomado de mi contexto de sistema)
Prose layer: author=prior executor=prior   (no hay fila operativa para Sonnet 5.x)
Venue corpus: none — using domain baseline (no se entregó corpus; se usó el registro formal del manuscrito)
Discourse: outline test sobre §5.8 y §6.1: las aperturas en negrita ("Lo que muestra la ablación", "W1:", "H2:", "H3:", "Interacción...", "Cuándo se recomienda...", "Lo que la evidencia no sostiene") forman un esquema limpio. Es una convención de discusión por hipótesis, y el orden de secciones es de canelita; no se tocó. Dentro de cada subsección de §5.1 y §5.4 el orden resultado → contraejemplo → alcance se repite. Las caídas del arco (empates, derrotas) están visibles en todas las subsecciones.
Style scan: muletillas españolas (Cabe destacar, En este sentido, robusto, crucial, juega un papel, a lo largo de, En resumen, se observa/se aprecia, gerundio encadenado): 0 apariciones en ambos archivos. "Esta subsección ..." abría 6 subsecciones (5.1, 5.2, 5.3, 5.4, 5.5, 5.9): se variaron 4. "es consistente con": 14 usos en §5; codifica estatus "sugerido", no se cambió. Ritmo: sobre 423 frases de §5 (sin comentarios, tablas ni pies) hay 4 rachas de 3 frases largas de longitud similar (p. ej. "para cada celda D × perfil, un Wilcoxon de rangos con signo compara...", 22/22/23 palabras); en §6, 0 de 50. Indicio débil; no se partieron porque son frases con cifras y ids.
Failed: #2 densidad: §5.8 repetía cifras de §5.4.4, §5.4.2 y §5.2.2 ya presentes antes. #3 relevancia: "Esa es la postura que sostenemos...", "No hay separación entre curvas que explicar", el párrafo bajo el mapa de calor (repetía el pie), punteros repetidos a la Tabla de ablación. #7 residuo de conclusión: 5.4.4 repetía 5.8 H2 (planificación y fase de paso amplio); 5.8 "Interacción" re-narraba 5.4.6; §6.1 W1 cerraba con lo que dice la tabla; §6 abría con "Ese es el resultado central". #8 plantilla: apertura "Esta subsección ...".
Deferred: ver abajo.
Protected: ver abajo.
Passed: 1, 4, 5, 6, 9, 10
Verdict: isolated hits → refactor mínimo (hecho)
```

## Refactor (mínimo, borrar antes que insertar)

Edición solo por borrado o fusión. Los cambios y su control de compromisos (solo frases con `C:` o `L:`):

| Lugar | Cambio | Compromiso |
|---|---|---|
| §5.1, §5.2, §5.5, §5.9 aperturas | Se quita el marco "Esta subsección ..." | Sin claim |
| §5.1.3 contraejemplos | Se borra la segunda mención de 40/3/47 (ya está en el párrafo anterior) y su `L:` y `C-06`; el contraejemplo 3/33/0 se conserva | Intacto: el 40/3/47 sigue en el párrafo anterior con su id |
| §5.1.4 | Se borra "La suite tiene 20 problemas y" con su `L:count:problems:eng`; el 20 sigue en el pie y en "estos 20 problemas" | Intacto |
| §5.1.5 | Se borra la parte del párrafo que repetía el pie (familia y tamaño de efecto); se conserva la nota sobre efecto despreciable | Sin claim |
| §5.2.1 | Se borra "(2 a su favor y 0 a favor de GWO)" con sus dos `L:`, que repetía "favorecen a ILSMGWO"; se borra la frase "no autoriza a decir ... equivalentes en math", que repite §5.2.3 | Intacto: C-27 sigue; la no equivalencia sigue en §5.2.3 y §5.9 |
| §5.3.1 | Se borran dos diferencias de AUC (0.003, -0.001) que son celdas de tabla | Intacto: C-34 conserva 0.016 y 0.007 |
| §5.3.2 | Se borra "No hay separación entre curvas que explicar" | Sin claim |
| §5.4.3, §5.4.5 | Se borran dos punteros repetidos a la Tabla de ablación (el intro de §5.4 ya lo dice) | Sin claim |
| §5.4.4 | Se borra la frase sobre `a > 1` y la traza de diversidad (C-16), que repite §5.8 H2 | C-16 sigue en §5.8; el límite "sin traza de diversidad" sigue en §5.8, §5.7 y §6.4 |
| §5.6 | Se borran cuatro A12 repetidos dentro de la misma frase | Intacto: la frase conserva "sugiere" y C-48 |
| §5.8 | Se borra la frase "Esa es la postura..."; se quitan cifras de `invariant`, de `schedule_nomem`, de `schedule_only` y de Friedman que repiten §5.4 y §5.2.2; "Interacción" remite a §5.4.6; en el punto 3 de Friedman se borra "El rango es relativo a los seis algoritmos" (ya está en §5.2.2) | Intacto: cada afirmación conserva su `C:` y su alcance; las cifras siguen en §5.4 y §5.2.2 con sus `L:` |
| §6 | Se borra "Ese es el resultado central." y "W1 queda como argumento sin atribución causal." (la tabla 6.1 ya lo dice) | Sin claim |

Se conservaron a propósito: los cierres "**Alcance.**", "no indica equivalencia", "no es soporte independiente" y los contraejemplos de §5.1.1 a §5.1.4, §5.3.1, §5.6 y §5.9. Llevan negación y alcance, así que son compromisos y no residuo de recapitulación.

Comprobaciones: `check_ledger.py` PASS; cada claim conserva al menos una etiqueta `C:` en su archivo (C-06 pasa de 4 a 3 y C-16 de 2 a 1 en §5; ningún id desaparece).

Palabras de §5: antes 17,218 (`wc -w`, con tablas y comentarios), después 16,884 (-334). Solo prosa (sin comentarios, tablas ni pies): antes 7,788, después 7,520. §6: 1,524 a 1,512.

Deferred: 
- Inconsistencia de alcance (decisión de claims/orquestador): §5.4.6 limita la interacción a "desplazadas con 5000×10", mientras §5.8 la limita a "desplazadas con E = 5000 y E = 2000" (y la Tabla de interacción muestra las dos). Hay que fijar un solo alcance.
- Andamiaje del proceso dentro de la prosa, a retirar antes del Word: ids de ledger citados en el texto ("los ids citados en el texto", "`wtl-grp:*` y `wtl-d:*`", §5.1.5 y §5.4); "(C-13)" en §5.5; "El n mínimo lo fija el asesor metodológico" y "dar ids de ledger al primer lugar de Friedman" en §6.4; el pie de §5.4 remite a "Apéndice B" sin que exista aún.
- §6.2: "ILSMGWO es una variante no publicada" pendiente de confirmación con los usuarios (ya señalado en el comentario de §6).
- Outline test de §5.8 y §6.1: apertura en negritas que lee como esquema limpio; reordenar es decisión de estructura.
- "es consistente con" (14 usos en §5): marca de estatus; no se cambia sin revisar el registro de claims.
- Los comentarios `Claims usados` de §5 y §6 siguen listando C-16 aunque §5.4.4 ya no lo usa (sigue en §5.8): sin efecto.

Protected:
- Tabla {TAB:wtl_math} y su pie: dice "la separación por grupo está en la Tabla {TAB:math_grupos}", y la prosa dice que el grupo no verificado "no se interpreta"; sin defecto.
- Pie de la Figura {FIG:fig_wtl_heatmap} y de {FIG:fig_convergence_ilsm}: usan "ids" y "no está declarado el criterio" como jerga interna; ver Deferred (andamiaje).
- Tabla {TAB:sl_math}: "n = 32 a 36 problemas" aparece con el `L:` de math:10D; sin defecto.
- Marcadores PENDIENTE (14 en §5 y §6) y comentarios `<!-- C: -->`/`<!-- Claims usados -->`: intactos.
