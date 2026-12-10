# *Nelima doriae* — cierre documental del componente de modelado

**Fecha:** 6 de diciembre de 2026  
**Manuscrito de referencia:** `Nelima_doriae_MIZA_observaciones_no_recolectadas.docx`  
**DOI GBIF del ajuste conjunto:** https://doi.org/10.15468/dl.vvfj7v  
**No confundir con el DOI europeo del piloto:** https://doi.org/10.15468/dl.rhq2jf

## Decisión propuesta

Conservar el candidato **M200, fondo proporcional al área, características lineales, RM = 1** como el modelo exploratorio principal del manuscrito. Su justificación no depende de un solo estadístico: dentro de las 24 configuraciones evaluadas tuvo la menor omisión en la evaluación intrarregional con tres bandas latitudinales (omisión media por fold 10,52%; 51/484 omisiones agregadas, equivalentes al 10,54%), AUC de validación 0,706 y CBI de validación 0,832. Supera, sin embargo, el criterio exploratorio de omisión ≤10%; no se debe describir como un modelo que cumplió dicho filtro.

El esquema M200 proporcional contiene 484 celdas ocupadas (450 Europa, 23 Argentina, 11 Colombia), cuatro variables WorldClim 2.1 a 5 minutos de arco (BIO1, BIO4, BIO12, BIO15), y un fondo de 10.000 puntos. Se compararon 4 diseños de área/fondo × 6 parametrizaciones L y LQ, RM 1/2/4.

## Mantener separadas dos evaluaciones

| Esquema | Qué prueba | Resultado del candidato M200 proporcional L/RM1 |
|---|---|---|
| Bandas latitudinales intrarregionales (3 folds; cada fold reúne regiones) | Heterogeneidad espacial dentro de cada región; no incluye distancia de exclusión | AUC 0,706; CBI 0,832; omisión media 10,52%; omisiones por fold 39/162, 9/160 y 3/162 (agrupado 51/484 = 10,54%) |
| Leave-one-region-out (Europa, Argentina, Colombia) | Transferencia a una región completamente retenida | Europa 18/450; Argentina 5/23; Colombia 0/11 omitidas |

El primer esquema fue dominante en presencias europeas y no garantiza independencia espacial completa. El segundo es una prueba de transferencia, pero los entrenamientos para excluir Europa usan solamente 34 presencias sudamericanas. Ninguno constituye una evaluación externa independiente del modelo finalmente ajustado con las 484 celdas de las tres regiones. En la versión actual del manuscrito se atribuyen además 45 omisiones europeas, seis argentinas y ninguna colombiana a la evaluación de bandas: verificar esa desagregación en la salida de la etapa 20 antes de fijarla como resultado publicado.

## Proyección y novedad ambiental

- Se proyectó el modelo a una ventana geográfica 118°W–33°W, 57°S–33°N, que no debe describirse como delimitación formal del reino Neotropical.
- La salida cloglog es idoneidad climática relativa, no probabilidad de presencia, colonización o invasión.
- El manuscrito consigna MESS negativo en **12.923 / 279.947 celdas (4,62%)**, usando como referencia la calibración combinada, incluidas las presencias y los fondos. Esta cifra requiere verificación final con los GeoTIFF de etapa 25.
- MESS ≥ 0 indica ausencia de extrapolación marginal univariada y no prueba analogía multivariada, accesibilidad ni establecimiento.
- Los pilotos calibrados exclusivamente con Europa mostraron MESS negativo en aproximadamente 85–88% de otra superficie de comparación. No presentar esos valores como inconsistentes con el 4,62%: usan referencias ambientales diferentes.
- La figura definitiva debe proceder de los GeoTIFF de etapa 25 y mostrar **87 registros iNaturalist, tres MACN-Ar y una localidad de colecta de autores destacada, sin contarla como un registro adicional**, previa comprobación de la procedencia del DWCA original.

## Qué queda por comprobar localmente

1. Identidad MD5 de los archivos de entrada, el modelo seleccionado y el esquema M200 proporcional.
2. Reproducción exacta de las omisiones 39/162, 9/160 y 3/162 y de las métricas principales a partir de la etapa 19.
3. Contraste de las omisiones regionales de la etapa 20 (45/6/0 en las bandas) frente a las de transferencia *leave-one-region-out* de la etapa 17 (18/5/0).
4. Conteos y geometría de las celdas MESS de la etapa 25 (12.923/279.947).
5. Comprobación del archivo cartográfico final de la etapa 27 (sin intercambiarlo con mapas europeos de M200/M500 L/RM4).

Para ello se preparó `28_cierre_modelo_Nelima_auditoria.R`. **No ajusta modelos ni exporta coordenadas, IDs o archivos privados.** Informa `OK`, `REVISAR` o `NO VERIFICADO` y entrega un `.tar.gz` de auditoría exclusivamente documental.

## Archivos producidos en esta revisión

- `Nelima_doriae_modelo_revision_20261206.docx`: revisiones en amarillo de los pasajes de modelado del Abstract, Methods, Results y Discussion. Conserva otros cambios y comentarios existentes del archivo de origen; no se deben aceptar todos indiscriminadamente.
- `28_cierre_modelo_Nelima_auditoria.R`: auditoría local no destructiva.
- Este informe.

## Base documental contrastada

- `Informe_Nelima_Etapa19_24_modelos_20261107.md`.
- `Informe_Nelima_etapa17_comparacion_24_modelos_20261107.md`.
- Scripts originales de las etapas 17, 19, 20, 24 y 27.
- Manuscrito actualizado y sus leyendas de figuras.
- Documentación de ENMeval: https://jamiemkass.github.io/ENMeval/reference/ENMevaluate.html.

**Nota editorial:** Estos son ajustes de transparencia y coherencia del modelo. No eliminan los pendientes independientes del modelado relativos a material examinado, fechas, figura taxonómica y referencias bibliográficas.