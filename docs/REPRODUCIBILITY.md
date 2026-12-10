# Reproducibility and data availability

## Source data
- GBIF occurrence download: https://doi.org/10.15468/dl.vvfj7v (1,261 original occurrence rows in the project's archived download; subsequent quality control and 5 arc-minute thinning give 484 modelling cells).
- Original GBIF Darwin Core Archive used locally in stage 14: `data/raw/0005535-261104105008071.zip`. **Obtain this from the formal GBIF download page, not from this GitHub repository.**
- WorldClim 2.1 global bioclimatic layers at 5 arc-minute resolution: BIO1, BIO4, BIO12, BIO15. Local path is configured in the R scripts.

## Re-running the documented workflow
Open the local `Nelima_doriae_SDM.Rproj` project in RStudio, keep the original `config.R` and the previously generated inputs, and execute scripts in numerical order with `source(file.choose())`. Steps 14–16 handle the combined occurrence preparation and regional backgrounds; steps 17–20 evaluate candidate models and their regional/spatial performance; steps 21–24 examine environmental novelty and produce geographic projections; later scripts render figures and audit results.

Stages are *not independent*: scripts expect specific local `results/` subdirectories and verify input MD5 checksums before reusing a model. Do not rename input files or mix outputs from the earlier **Europe-only pilot** with the **combined Europe–Argentina–Colombia** model. The combined model used in the manuscript is `M200_proporcional_area / fc.L_rm.1`.

### Missing from the archived source
The full **stage-25 MESS production script**, and original geospatial data and serialized ENMeval models, are not available in the materials reviewed for this upload. Stage 26/27 scripts require GeoTIFFs produced by stage 25 and will not run from this repository alone. To achieve fully independent reproducibility these must be archived or the MESS process must be reconstructed and validated against the original rasters. The stage-28 closure script checks the user's local original products; its successful audit does not mean the original rasters are distributed here.

### Software
R 4.6.1; ENMeval 2.0.5.2; maxnet 0.1.4; terra 1.9-46 in the modelling environment. Other dependencies (such as `geodata`, `maps`, and raster/plotting tools) are invoked in individual scripts. Set seed to **20261107** for primary background sampling. Stage 16 applies deterministic design- and region-specific seed offsets; preserve its exact implementation.

## Model interpretation
The 24 evaluated combinations crossed two geographic backgrounds (M200 and M500), two regional background allocation schemes (area-proportional and equal-by-region), and six Maxnet settings (L or LQ with RM 1, 2, or 4). Selected: M200 area-proportional, L/RM1. Within-region latitude-band validation used 3 folds and no separation buffers, and includes Colombian presences as part of the calibration study. Leave-one-region-out is a separate assessment. CBI/AUC based on different backgrounds cannot alone establish superiority across accessible-area definitions; AICc should only be compared within the same definition of background.

## Data management
The original project contains occurrence IDs and coordinates, exact collection-site data, private local model files and possibly unpublished material. They are intentionally **not uploaded** here. The GBIF DOI makes the formally licensed input discoverable. Any supplementary photographs, private field notes or voucher details require an explicit licensing/privacy review before publication.
