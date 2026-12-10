# Nelima doriae — Neotropical climatic suitability

R scripts and model audit documentation supporting the scientific note on the introduced harvestman *Nelima doriae* (Opiliones: Sclerosomatidae) in the Colombian Andes and climatic suitability across the Americas.

**Status:** The model evaluation and final numerical audit were completed in December 2026. This repository archives the available scripts and methodological summaries. It is **not yet a fully self-contained reproduction package**: large climate grids, original background/occurrence tables, serialized model objects, local `config.R`, and the stage-25 MESS production script are not included here. See [REPRODUCIBILITY.md](docs/REPRODUCIBILITY.md).

## Sources

- **Occurrence records:** GBIF.org (2026), [Occurrence Download DOI: 10.15468/dl.vvfj7v](https://doi.org/10.15468/dl.vvfj7v). The processed data include research-grade iNaturalist observations and museum records.
- **Predictors:** WorldClim 2.1, 5 arc-minutes: BIO1 (annual mean temperature), BIO4 (temperature seasonality), BIO12 (annual precipitation), BIO15 (precipitation seasonality).
- **Software used for modelling:** R 4.6.1; ENMeval 2.0.5.2; maxnet 0.1.4; terra 1.9-46 (modelling environment). The local audit may use a later version of terra.

## Model overview

| Setting or result | Audited value |
| --- | --- |
| Calibration presences | 484 independent 5′ cells (Europe 450; Argentina 23; Colombia 11) |
| Background | 10,000 climate cells per design |
| Candidate grid | 4 designs × 6 feature/regularization settings = 24 |
| Selected candidate | M200, area-proportional background, linear features (L), RM = 1 |
| Spatial evaluation | Three within-region latitudinal folds, without spatial exclusion buffers |
| Validation AUC (mean) | 0.7055 |
| Validation continuous Boyce index (mean) | 0.8317 |
| Mean 10th-percentile omission among folds | 10.52% |
| Pooled omitted presences | 51/484 = 10.54%; folds: 39/162, 9/160, 3/162 |
| Regional omissions within the spatial folds | Europe 45; Argentina 6; Colombia 0 |
| Leave-one-region-out omitted presences | Europe 18; Argentina 5; Colombia 0 |
| Projection | 279,947 valid cells in the predefined geographic mapping window |
| Negative MESS | 12,923 cells (4.62%) |

**Interpretation:** The 10% omission threshold was an exploratory screening criterion, not a universal validity cutoff. The preferred candidate narrowly exceeded it. The regional leave-one-out evaluation and within-region spatial-fold evaluation are different experiments and must not be conflated. Colombian occurrences were included in final calibration, so the Colombia performance is *not* an independent external test. Cloglog output expresses relative modelled suitability, not probability of occurrence, establishment or invasion. MESS ≥ 0 establishes neither multivariate analogy nor biological accessibility.

The prediction region is a geographic bounding window in the Americas, **not** a formal biogeographic polygon of the Neotropical realm.

## Repository structure

- `R/`: available chronological processing, ENMeval, regional validation, mapping and audit scripts.
- `docs/REPRODUCIBILITY.md`: run order, limitations, required local inputs and safe data handling.
- `docs/MODEL_CLOSURE.md`: final model decision and audit limitations.
- `docs/`: supporting comparison reports derived from the project's original diagnostic packages.

## Reuse and data provenance

Download occurrence data from the **GBIF DOI** and climate grids from WorldClim under their own terms and cite the primary data publishers as appropriate. Original photographs, unlicensed third-party datasets, personal information, serialized models and local raw tables are not distributed in this repository. No software licence has been selected yet.

This repository is maintained for transparency of the submitted model and should be cited together with the GBIF occurrence download and the associated manuscript.
