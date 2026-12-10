# *Nelima doriae*: informe consolidado de validación espacial, etapa 19

**Fuente:** archivos de diagnóstico de las dos ejecuciones de la etapa 19, recibidos el 7 de noviembre de 2026. **GBIF:** https://doi.org/10.15468/dl.vvfj7v.

## Integridad y alcance

Se verificaron 24 combinaciones únicas (4 diseños × 6 parametrizaciones) y 72 resultados por fold (3 para cada modelo). Todos los diseños utilizaron 484 presencias, repartidas entre Europa (450), Argentina (23) y Colombia (11). La evaluación fue exploratoria, mediante bandas latitudinales intrarregionales sin distancia de exclusión.

**Ningún modelo satisfizo el umbral exploratorio de omisión media de 10 %.** Es una evaluación de omisión por folds multirregionales, no por país.

## Modelos lineales L/RM1

| Diseño | AUC val. | CBI val. | Omisión media | Omisiones (484) | Fold 1 | Fold 2 | Fold 3 |
|---|---:|---:|---:|---:|---:|---:|---:|
| M200_proporcional_area | 0.706 | 0.832 | 10.52% | 51/484 | 39/162 | 9/160 | 3/162 |
| M200_igual_por_region | 0.709 | 0.705 | 15.44% | 75/484 | 54/162 | 4/160 | 17/162 |
| M500_proporcional_area | 0.707 | 0.760 | 15.24% | 74/484 | 65/162 | 4/160 | 5/162 |
| M500_igual_por_region | 0.704 | 0.678 | 14.83% | 72/484 | 62/162 | 4/160 | 6/162 |

En cada diseño L/RM1, el fold 1 presenta una omisión notablemente mayor que los otros dos. La proporción de las omisiones totales correspondiente al fold 1 fue 76,5 % para M200 proporcional, 72,0 % para M200 equilibrado, 87,8 % para M500 proporcional y 86,1 % para M500 equilibrado.

## Interpretación

- M200 proporcional L/RM1 conserva el menor número de omisiones (51 de 484). Sin embargo, supera el límite preestablecido por 0,52 puntos porcentuales en el promedio de folds.
- Los modelos LQ pueden obtener AUC o AICc más favorables dentro de un diseño, pero presentan omisiones elevadas; por ello, no hay evidencia suficiente para seleccionar uno como modelo definitivo.
- La evaluación por bandas combina los tres continentes en cada fold; por lo tanto, las omisiones de cada fold todavía no pueden asignarse a Europa, Argentina o Colombia.
- Las diferencias de AUC y AICc entre dominios o fondos no prueban superioridad biogeográfica porque las condiciones ambientales disponibles son distintas.
- Un número pequeño de fondos regionales en algunas particiones, especialmente Colombia fold 2 de M500 proporcional, limita la robustez de métricas regionales adicionales.

## Siguiente paso: etapa 20

Desagregar la omisión del candidato L/RM1 por región **dentro** de cada fold, sin exponer identificadores ni coordenadas. La etapa 20 utiliza una evaluación personalizada de ENMeval y verifica que la suma de omisiones por región reproduzca exactamente los resultados de la etapa 19. Si no los reproduce, detiene la ejecución y solicita revisión del cálculo.

**Decisión vigente:** priorizar M200 proporcional L/RM1 para la investigación de las causas de la omisión; mantener los otros tres diseños como análisis de sensibilidad. Ningún modelo definitivo seleccionado.

**Pendientes:** omisión por región y fold; novedad ambiental / extrapolación; representatividad de los fondos; justificación biogeográfica del área M; revisión de independencia espacial.