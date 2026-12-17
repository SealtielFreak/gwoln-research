# ILSMGWO: ablación exploratoria de una variante de GWO con planificación de potencia y memoria de éxitos bajo distintas particiones del presupuesto

## Resumen

El Grey Wolf Optimizer (GWO) con selección codiciosa tiene un término de distancia que depende del origen de coordenadas y una planificación lineal del paso que no depende del horizonte. ILSMGWO, variante no publicada de GWO, cambia la distancia, la planificación de $a$ (potencia con exponente $\ln(t+1)$) y añade una memoria de éxitos de un único multiplicador de paso. Es un estudio exploratorio y *post hoc*, sin algoritmos del estado del arte: ILSMGWO, GWO y 5 <!-- L:design:ablation-variants --> variantes de ablación sobre funciones desplazadas, CEC2014, math e ingeniería, con 50,000 <!-- L:design:nfe --> evaluaciones en 10 <!-- L:design:profiles --> particiones épocas × población y 30 <!-- L:design:trials --> corridas pareadas. ILSM-noMem (sin memoria) gana a GWO en desplazadas con horizontes cortos e intermedios en todos los D (con D = 10, 30/3/0 <!-- L:wtl-grp:schedule_only:shifted:10D:corto --> y 44/0/0 <!-- L:wtl-grp:schedule_only:shifted:10D:interm -->, victorias/empates/derrotas por grupo); con horizontes largos el resultado es mixto con D = 10 (16/5/12 <!-- L:wtl-grp:schedule_only:shifted:10D:largo -->) y desfavorable con D = 120 (8/3/22 <!-- L:wtl-grp:schedule_only:shifted:120D:largo -->) <!-- C:C-51 -->. Con E = 5000 la memoria completa gana 10/1/0 <!-- L:wtl:memory_total:shifted:50D:5000x10 --> pruebas a la variante sin memoria en desplazadas con D = 50 <!-- C:C-17 -->. Las pruebas son Wilcoxon pareado con Holm, α = 0.05 <!-- L:design:alpha -->; los grupos son conteos. A nivel suite, la diferencia con GWO es significativa en 2 <!-- L:sl-sig:cec --> de 50 <!-- L:sl-cells:cec --> celdas de CEC2014 y en ninguna de las 60 <!-- L:sl-cells:shifted --> de desplazadas <!-- C:C-27 -->. ILSM-noMem tiene el mejor rango medio de Friedman en 43 <!-- L:fr-first:shifted:ILSM-noMem --> de 60 <!-- L:fr-cells:shifted --> celdas de desplazadas, ILSMGWO en 14 <!-- L:fr-first:shifted:ILSMGWO --> <!-- C:C-30 -->. Los resultados valen para este diseño y no permiten concluir frente al estado del arte.

**Palabras clave:** metaheurísticas, optimización continua, Grey Wolf Optimizer, estudio de ablación, memoria de éxitos, presupuesto fijo de evaluaciones

<!--
CLAIMS USADOS: C-17, C-27, C-30, C-51.
PENDIENTES CREADOS: ninguno. C-51 ya está etiquetado en §5.4.1 (integración).
PROPUESTAS DE NUEVOS CLAIMS: ninguna.
-->
