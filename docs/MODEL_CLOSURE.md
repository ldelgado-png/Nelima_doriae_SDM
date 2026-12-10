# Model closure record — 6 December 2026

This record summarizes the audited results of the joint Europe–Argentina–Colombia Maxnet analysis of *Nelima doriae*.

| Audit item | Confirmed value |
| --- | --- |
| Source | GBIF.org 2026, DOI 10.15468/dl.vvfj7v |
| Retained calibration cells | 484: Europe 450, Argentina 23, Colombia 11 |
| Predictors | WorldClim 2.1 (5′): BIO1, BIO4, BIO12, BIO15 |
| Background | 10,000 points per design |
| Configurations | 24 across 4 domain/background designs |
| Candidate selected for reporting | M200 proportional-to-area, L/RM1 |
| Validation AUC (mean) | 0.7055 |
| Validation CBI (mean) | 0.8317 |
| Mean 10th-percentile omission | 0.1052 |
| Omission counts by spatial fold | 39/162, 9/160, 3/162; 51/484 total |
| Regional counts within latitude folds | Europe 45, Argentina 6, Colombia 0 omitted |
| Leave-one-region-out omitted counts | Europe 18, Argentina 5, Colombia 0 |
| Projection valid cells | 279,947 |
| Negative MESS cells | 12,923 (4.616%) |

An on-device audit of the original modelling project reported 15/15 consistency checks passing, including the MD5 check of the final map output. **The source raster/model objects were not independently re-run or deposited here.** The selected model exceeded the preliminary ≤10% mean omission criterion by 0.52 percentage points; the largest fold had 39/162 omitted presences. Within-region latitude folds had no exclusion-buffer distance and Colombian occurrences were included in calibration. No claim of independent Colombian validation or invasion probability is made.

The final model's novelty percentages cannot be compared directly with the Europe-only pilot (different calibration reference). MESS sign identifies univariate environmental novelty; a nonnegative value does not demonstrate multivariate analogy.
