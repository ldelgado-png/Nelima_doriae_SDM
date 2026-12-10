# Nelima doriae — informe comparativo de la etapa 17

**Fecha:** 7 de noviembre de 2026. **Datos:** GBIF.org (2026), https://doi.org/10.15468/dl.vvfj7v.
**Entradas verificadas:** `diagnosticos_para_compartir.tar.gz` (M200 proporcional) y `diagnosticos_para_compartir.tar(1).gz` (otros tres diseños).

## Control de completitud

- **24 configuraciones** (6 por cada uno de los cuatro diseños); **72 resultados** de validación regional; sin duplicaciones de combinaciones modelo/fold.
- Para cada candidato se registraron tres folds (Europa, Argentina y Colombia). Los tamaños de presencia por fold son **450, 23 y 11**; en cada diseño los fondos suman **10 000**.
- Los modelos se ajustaron con **ENMeval 2.0.5.2**, **maxnet 0.1.4**, cuatro predictores (BIO1, BIO4, BIO12, BIO15), WorldClim 2.1 a 5′ y datos SWD. Los informes de ejecución no registran fallos. No se ha realizado una reejecución independiente del ajuste.
- Los manifiestos MD5 acompañan cada ejecución, pero la identidad actual de los archivos locales de entrada no se puede corroborar únicamente con estos paquetes de diagnósticos.

## Modelos L/RM1: comparación de diseños

| Dominio | Fondo | AUC (media regional) | CBI (media regional) | Omisión media 10p | Omisiones Europa / Argentina / Colombia | Omisión agrupada |
|---|---|---:|---:|---:|---:|---:|
| M200 | Proporcional | 0,683 | 0,510 | 8,58 % | 18/450 · 5/23 · 0/11 | 4,75 % |
| M200 | Equilibrado | 0,697 | 0,489 | 8,14 % | 12/450 · 5/23 · 0/11 | 3,51 % |
| M500 | Proporcional | 0,715 | 0,681 | 11,39 % | 56/450 · 5/23 · 0/11 | 12,60 % |
| M500 | Equilibrado | 0,707 | 0,601 | 9,62 % | 32/450 · 5/23 · 0/11 | 7,64 % |

**Nota:** La omisión media es el promedio simple de las tres proporciones regionales; la omisión agrupada pondera por 450/23/11 presencias y, por tanto, queda dominada por Europa. Ninguna por sí sola expresa la calidad de transferencia a cada región.

## Configuraciones con omisión media ≤10 %

| Diseño | FC/RM | AUC validación | CBI validación | Omisión media |
|---|---|---:|---:|---:|
| M200 · Proporcional | L/RM1 | 0,683 | 0,510 | 8,58 % |
| M200 · Proporcional | L/RM2 | 0,677 | 0,528 | 8,88 % |
| M200 · Proporcional | L/RM4 | 0,663 | 0,468 | 9,99 % |
| M200 · Equilibrado | L/RM1 | 0,697 | 0,489 | 8,14 % |
| M200 · Equilibrado | L/RM2 | 0,689 | 0,424 | 8,21 % |
| M200 · Equilibrado | L/RM4 | 0,675 | 0,390 | 8,43 % |
| M200 · Equilibrado | LQ/RM4 | 0,737 | 0,555 | 9,79 % |
| M500 · Equilibrado | L/RM1 | 0,707 | 0,601 | 9,62 % |

No existe ninguna configuración de M500 proporcional que cumpla este filtro. El filtro del 10 % es **exploratorio** y fue definido para el proyecto; no constituye un umbral universal ni un criterio suficiente para seleccionar modelo.

## Hallazgos regionales prioritarios

1. **Argentina es la limitación recurrente de los modelos lineales.** En los cuatro diseños L/RM1 se omiten cinco de 23 celdas argentinas (**21,74 %**). Ajustar M o equilibrar el fondo no resuelve por sí solo esta omisión.
2. **Colombia tiene solo 11 celdas de evaluación.** En L/RM1 las once se recuperan (0 omisiones), pero la precisión de esa estimación es limitada. No demuestra idoneidad generalizada en Colombia.
3. **LQ/RM1 en ambos diseños M500 omite 11/11 celdas colombianas (100 %),** pese a alcanzar AUC de aproximadamente 0,96 en ese fold. El AUC está condicionado al fondo de validación y no garantiza recuperación de presencias con el umbral usado.
4. En M200 equilibrado, **LQ/RM4** sí cumple el filtro de omisión media (**9,79 %**), pero omite **4/23 en Argentina** y **1/11 en Colombia**. Sigue siendo una alternativa de sensibilidad, no un ganador inequívoco.
5. Los modelos **LQ/RM1** alcanzan el menor AICc de cada diseño y AUC relativamente altos, pero presentan omisiones de **12,72 % a 50,66 %**. AICc y AUC por separado no justifican elegirlos.

## Limitaciones que afectan la interpretación

- La validación actual es **leave-one-region-out**. Si se excluye Europa, el ajuste usa solo 34 celdas sudamericanas; por tanto, esa partición es una prueba de transferencia excepcionalmente exigente.
- La configuración M200 equilibrada sitúa 3 333 puntos de fondo en las 3 401 celdas ambientales disponibles para Colombia: casi un censo del dominio M200, mientras otros fondos son mucho menos intensivos. Debe documentarse.
- Los valores de AUC, CBI y omisión dependen de qué región y fondo se retienen; **los valores de AICc no son comparables entre dominios M ni entre esquemas distintos de fondo**.
- M200 y M500 siguen siendo hipótesis exploratorias de accesibilidad, construidas desde las 505 celdas iniciales; el ajuste usa 484. Debe justificarse biogeográficamente el diseño definitivo.
- No se calcularon MESS, MOP ni mapas del nuevo modelo conjunto. Las asociaciones climáticas estimadas no prueban establecimiento, dispersión ni impacto de invasión.

## Decisión operativa y siguiente etapa

**No designar todavía un modelo definitivo.** Conservar como referencias de evaluación espacial intrarregional: **M200 proporcional L/RM1**, **M200 equilibrado L/RM1**, **M500 equilibrado L/RM1** y **M200 equilibrado LQ/RM4**. Mantener los seis candidatos por diseño disponibles para contrastar la selección con un nuevo esquema de validación.

La **etapa 18** debe preparar particiones espaciales dentro de Europa, Argentina y Colombia con al menos dos orientaciones (latitud y longitud), evitando que cada fold carezca de representación de una región. El guion adjunto es de **preparación y auditoría**, no ajusta modelos. Tras revisar la distribución y contigüidad de los grupos, se podrá hacer una nueva evaluación en ENMeval, `partitions="user"`, con exactamente los mismos fondos y predictores, sin confundir la validación intrarregional con la prueba leave-one-region-out.

**Datos sensibles:** los ID de celdas y coordenadas quedan en archivos locales privados; el paquete de diagnóstico contiene únicamente recuentos agregados y metadatos.

**Bibliografía técnica:** Kass et al. (2021), *Methods in Ecology and Evolution*, doi:10.1111/2041-210X.13628; ayuda de `ENMeval::ENMevaluate` y documentación de particiones de ENMeval.