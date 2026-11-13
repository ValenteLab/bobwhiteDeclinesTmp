The purpose of this repository is to replicate the analyses associated with the manuscript:

Parvin, L.K., K. Blake, S.K. Abubakar, J. Hall, L. Narine, M. Smith, and J.J. Valente. [in prep]. *Local habitat improvement is insufficient to offset Northern Bobwhite declines on managed public lands.*

This repository contains the data and code used to evaluate long-term changes in Northern Bobwhite (*Colinus virginianus*) habitat suitability and abundance across publicly managed lands in Alabama. The workflow fits a temporally validated Random Forest habitat-suitability model, projects suitability under historic and contemporary conditions, quantifies temporal habitat change, and uses hierarchical N-mixture models to test whether changes in abundance can be explained by local habitat suitability and survey period.

Environmental predictor rasters and the presence–pseudo-absence datasets used for habitat-suitability modeling are stored in the `data` folder. The repository also includes the historic and contemporary bird-survey and point-location datasets used for the abundance analysis, as well as two saved prediction rasters: `nobo_prediction_t1_masked.tif` and `nobo_prediction_t2_masked.tif`. These rasters represent predicted habitat suitability under historic and contemporary conditions and are read directly by the workflow to reduce computation time. Code for regenerating them is retained in the script.

To replicate the analyses, run `finalAnalysis.R` from beginning to end in a fresh R session. The script:

1. Loads and processes historic and contemporary environmental and survey data.
2. Fits and evaluates the final Random Forest habitat-suitability model using temporally independent historic data.
3. Generates and summarizes continuous changes in habitat suitability across the study area and individual management properties.
4. Evaluates retained predictors and reduced non-collinear model sets.
5. Constructs repeated bobwhite counts from three consecutive 4-minute intervals within each 12-minute survey.
6. Fits N-mixture models relating abundance to local habitat suitability, survey period, and their interaction while modeling detection separately.
7. Compares Poisson and negative-binomial abundance distributions, evaluates model fit using parametric bootstrap simulations, and conducts an independent 2026 sensitivity analysis.
8. Calculates effect sizes and contrasts describing temporal changes in abundance and the habitat improvement required to offset those changes.

For exact reproduction of the goodness-of-fit results reported in the manuscript, set `GOFNSim <- 100`.
