# Northern Bobwhite Habitat Suitability and Abundance Analysis

This repository contains the data and code used to reproduce analyses associated with the manuscript:

**Parvin, L.K., K. Blake, S.K. Abubakar, J. Hall, L. Narine, M. Smith, and J.J. Valente. [in prep]. _Local habitat improvement is insufficient to offset Northern Bobwhite declines on managed public lands._**

## Overview

This study evaluates long-term changes in Northern Bobwhite (*Colinus virginianus*) habitat suitability and abundance across publicly managed lands in Alabama.

The analytical workflow has two primary components:

1. **Habitat-suitability modeling**
   - Fits a Random Forest presence–pseudo-absence model using contemporary survey data.
   - Evaluates model discrimination using temporally independent historic data.
   - Projects the fitted model onto historic and contemporary landscape conditions.
   - Quantifies temporal changes in predicted habitat suitability across the study area and individual management properties.
   - Evaluates retained predictors and reduced predictor sets used as collinearity sensitivity analyses.

2. **Abundance modeling**
   - Uses repeated bobwhite counts from three consecutive 4-minute intervals within each 12-minute point-count visit.
   - Fits hierarchical N-mixture models that separately estimate abundance and detection.
   - Relates abundance to local habitat suitability, survey period, and their interaction.
   - Compares Poisson and Negative Binomial abundance distributions.
   - Evaluates model goodness-of-fit using parametric-bootstrap simulations.
   - Conducts a sensitivity analysis using 2026 surveys that were independent of habitat-suitability model development.
   - Estimates temporal changes in predicted abundance and the increase in habitat suitability required to offset those changes.

## Repository contents

The main repository contains:

- `codeForJWM.R` — complete analysis script.
- `bobwhiteDeclinesTmp.Rproj` — RStudio project file.
- `nobo_prediction_t1_masked.tif` — saved historic habitat-suitability predictions.
- `nobo_prediction_t2_masked.tif` — saved contemporary habitat-suitability predictions.
- `data/` — input data, environmental predictor rasters, and associated metadata.
- `README.md` — repository documentation.

The `data/` directory contains:

- Historic and contemporary environmental predictor rasters required by the final Random Forest habitat-suitability model.
- Contemporary presence–pseudo-absence training data for the Random Forest model.
- Temporally independent historic presence–pseudo-absence data used for model evaluation.
- The processed visit-level Northern Bobwhite dataset used for the abundance analysis.
- Metadata describing the analysis datasets.

Raster layers for candidate predictors that were evaluated during model development but were not retained in the final Random Forest model are not included in the shared archive because of file-size limitations. Values for these candidate predictors at the presence and pseudo-absence locations used during model development remain available in `trainData.csv` and `testData.csv`. The supplied raster layers include all predictors required to regenerate the final historic and contemporary habitat-suitability surfaces and reproduce the spatial analyses reported in the manuscript.

The two habitat-suitability prediction rasters are provided in the repository root to reduce computation time. The analysis script reads these saved rasters by default. All environmental raster layers required to regenerate these final prediction surfaces are included in the `data/` directory. Code used to regenerate both rasters from the fitted Random Forest model is retained in `codeForJWM.R` but is commented out.

## Reproducing the analyses

Open `bobwhiteDeclinesTmp.Rproj` in RStudio, or otherwise set the repository root as the working directory, and run:

`codeForJWM.R`

from beginning to end in a fresh R session.

The script:

1. Loads the historic and contemporary environmental predictors retained in the final habitat-suitability model.
2. Fits and evaluates the final Random Forest habitat-suitability model.
3. Evaluates model discrimination using temporally independent historic data.
4. Summarizes changes in predicted habitat suitability across the study area and individual management properties.
5. Evaluates correlations among retained predictors and fits reduced-predictor sensitivity models.
6. Loads and prepares the analysis-ready bobwhite abundance dataset.
7. Fits candidate Poisson and Negative Binomial N-mixture models.
8. Evaluates model goodness-of-fit using parametric-bootstrap simulations.
9. Conducts an independent-2026 abundance sensitivity analysis.
10. Calculates habitat effect sizes, temporal abundance contrasts, and the habitat-suitability increases required to offset predicted abundance declines.

## Goodness-of-fit simulations

Parametric-bootstrap goodness-of-fit testing is computationally intensive. To reduce run time for reviewers, the shared version of `codeForJWM.R` uses:

```r
GOFNSim <- 2L
```

The goodness-of-fit results reported in the manuscript were generated using **100 simulations**.

To reproduce the manuscript goodness-of-fit results, change this line to:

```r
GOFNSim <- 100L
```

before running the analysis.

## R packages

The analysis uses the following R packages:

- `tidyverse`
- `dplyr`
- `tidyr`
- `tibble`
- `readxl`
- `terra`
- `sf`
- `randomForest`
- `unmarked`
- `pROC`
- `caret`
- `corrplot`
- `car`
- `viridis`
- `ggplot2`

Package installation is not performed automatically by the analysis script.

## Data notes

The shared datasets contain the information required to reproduce the analyses presented in the manuscript. Metadata files in the `data/` directory provide descriptions of variables, units, identifiers, and the roles of individual datasets in the analysis. To reduce archive size, spatial raster layers for candidate environmental predictors that were evaluated but not retained in the final Random Forest model are not included. Candidate predictor values used during model development remain available in the presence–pseudo-absence training and evaluation datasets, and all raster layers required to reproduce the final habitat-suitability predictions and downstream spatial analyses are provided.
