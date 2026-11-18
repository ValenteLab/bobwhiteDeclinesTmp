# =============================================================================
# NORTHERN BOBWHITE HABITAT SUITABILITY AND ABUNDANCE ANALYSIS
# =============================================================================
#
# This script reproduces the analyses used to evaluate long-term changes in
# Northern Bobwhite habitat suitability and abundance across publicly managed
# lands in Alabama.
#
# The workflow contains two major components:
#
# PART I. HABITAT-SUITABILITY MODELING
#   - Loads landscape predictors representing historic and contemporary
#     environmental conditions.
#   - Fits the final Random Forest presence-pseudoabsence model using
#     contemporary survey data.
#   - Evaluates model discrimination using temporally independent historic data.
#   - Projects the fitted model onto historic and contemporary landscapes.
#   - Quantifies temporal change in predicted habitat suitability across the
#     study area and individual management properties.
#   - Summarizes changes in important habitat variables to aid interpretation
#     of the predicted suitability changes.
#
# PART II. ABUNDANCE MODELING
#   - Uses repeated within-visit bobwhite counts to fit hierarchical N-mixture
#     models that separately estimate abundance and detection.  
#   - Relates abundance to local habitat suitability, survey period, and their
#     interaction.
#   - Compares Poisson and Negative Binomial abundance distributions and
#     evaluates goodness-of-fit using parametric-bootstrap simulations.
#       - NOTE: Goodness-of-fit testing is computationally intensive. This script
#         uses 2 parametric-bootstrap simulations to reduce run time. Change 
#         GOFNSim to 100 to reproduce the manuscript goodness-of-fit results.
#   - Conducts an independent-2026 sensitivity analysis using contemporary
#     surveys withheld from habitat-suitability model development.
#   - Quantifies temporal changes in predicted abundance and the increase in
#     habitat suitability required to offset those changes.
#
# Notes for reproducibility:
#   - Input data and predictor rasters are stored in the "data/" directory.
#   - Historic and contemporary habitat-suitability rasters are supplied as
#     saved outputs to reduce computation time.
#   - Code used to regenerate those prediction rasters from the fitted Random
#     Forest model is retained below for full reproducibility.
#
#
# The original model-development workflow evaluated 95 candidate predictors.
# Candidate predictor values used during model development are retained in
# trainData.csv and testData.csv. To reduce the size of the archived data package,
# raster files for predictors not retained in the final Random Forest model are
# not distributed here and their loading commands are commented out below.
#
# The supplied raster files include all predictors required to regenerate the
# final historic and contemporary habitat-suitability surfaces and to reproduce
# the predictor-change summaries reported in the manuscript.
# =============================================================================

# =============================================================================
# PART I. NORTHERN BOBWHITE HABITAT-SUITABILITY MODELING
# =============================================================================
#
# This section fits and evaluates a Random Forest model relating Northern
# Bobwhite presence and pseudo-absence locations to landscape characteristics.
#
# The model is trained using contemporary survey data and evaluated using
# temporally independent historic data. The fitted model is then projected onto
# landscape conditions representing both periods to estimate changes in habitat
# suitability through time.
#
# Predictor variables represent vegetation composition, canopy cover, recent
# fire, topography, and geographic position measured at the focal pixel and/or
# across multiple surrounding spatial scales.
# =============================================================================

# =============================================================================
# LOAD REQUIRED PACKAGES
# =============================================================================

# Data manipulation and file import.
library(tidyverse)
library(dplyr)
library(tidyr)
library(tibble)
library(readxl)

# Spatial data processing and ecological modeling.
library(terra)         # raster data processing
library(sf)            # vector spatial data
library(randomForest)  # Random Forest model fitting and interpretation
library(unmarked)      # hierarchical abundance modeling used in Part II

# Model evaluation and diagnostics.
library(pROC)          # ROC curves and AUC
library(caret)         # classification-performance summaries
library(corrplot)      # correlation-matrix visualization
library(car)           # multicollinearity diagnostics

# Plotting.
library(viridis)
library(ggplot2)



# =============================================================================
# LOAD LANDSCAPE PREDICTORS
# =============================================================================
#
# Predictor rasters are loaded separately for the historic (T1) and contemporary
# (T2) periods. Temporally-dynamic predictors represent landscape conditions in each
# survey period, whereas temporally-fixed predictors are treated as such.
#
# Neighborhood-based predictors summarize landscape composition or structure
# within 450 m, 900 m, 1.8 km, 3.6 km, and 7.2 km of each raster cell. These
# multiple spatial extents allow habitat relationships to be evaluated across
# biologically relevant local-to-landscape scales.
#
# The resulting T1 and T2 predictor stacks are later restricted to the variables
# retained in the final Random Forest model and used to generate comparable
# historic and contemporary habitat-suitability surfaces.
# =============================================================================

# Load in predictor layers (rasters)

# --- Base rasters (time-invariant) ------------------------------------------

# Elevation -- RETAINED
elevation <- rast("data/elevationFinal.tif")

# Latitude -- RETAINED
northingPredictor <- init(elevation, fun = "y")

# Predictors evaluated during model development but not retained
# slope <- rast("data/slopeFinal.tif")
# aspect <- rast("data/aspectFinal.tif")
# ecoregions <- rast("data/ecoregionsFinal.tif")
# geology <- rast("data/geology_combined_labeled.tif")

# Time 1 layers correspond to the historic period used for temporal projection.
# These rasters represent landscape conditions near the original survey window
# and are later combined into the full historic predictor stack.

# --- Time 1 (2008–2010) -----------------------------------------------------

# NLCD categorical land cover -- not retained
# nlcd2008 <- rast("data/nlcd2008Final.tif")

# --- Open ---
# nlcd2008_open_prop450 <- rast("data/nlcd2008_open_prop450Final.tif")
# nlcd2008_open_prop900 <- rast("data/nlcd2008_open_prop900Final.tif")
# nlcd2008_open_prop1800 <- rast("data/nlcd2008_open_prop1800Final.tif")
# nlcd2008_open_prop3600 <- rast("data/nlcd2008_open_prop3600Final.tif")
# nlcd2008_open_prop7200 <- rast("data/nlcd2008_open_prop7200Final.tif")

# --- Developed ---
# nlcd2008_dev_prop450 <- rast("data/nlcd2008_dev_prop450Final.tif")
# nlcd2008_dev_prop900 <- rast("data/nlcd2008_dev_prop900Final.tif")
# nlcd2008_dev_prop1800 <- rast("data/nlcd2008_dev_prop1800Final.tif")
# nlcd2008_dev_prop3600 <- rast("data/nlcd2008_dev_prop3600Final.tif")
# nlcd2008_dev_prop7200 <- rast("data/nlcd2008_dev_prop7200Final.tif")

# --- Wetlands ---
# nlcd2008_wet_prop450 <- rast("data/nlcd2008_wet_prop450Final.tif")
# nlcd2008_wet_prop900 <- rast("data/nlcd2008_wet_prop900Final.tif")
# nlcd2008_wet_prop1800 <- rast("data/nlcd2008_wet_prop1800Final.tif")
# nlcd2008_wet_prop3600 <- rast("data/nlcd2008_wet_prop3600Final.tif")
# nlcd2008_wet_prop7200 <- rast("data/nlcd2008_wet_prop7200Final.tif")

# --- Shrub ---
# Retained scales
nlcd2008_shrub_prop450 <- rast("data/nlcd2008_shrub_prop450Final.tif")
nlcd2008_shrub_prop900 <- rast("data/nlcd2008_shrub_prop900Final.tif")

# Evaluated but not retained
# nlcd2008_shrub_prop1800 <- rast("data/nlcd2008_shrub_prop1800Final.tif")
# nlcd2008_shrub_prop3600 <- rast("data/nlcd2008_shrub_prop3600Final.tif")
# nlcd2008_shrub_prop7200 <- rast("data/nlcd2008_shrub_prop7200Final.tif")

# --- Deciduous ---
# Evaluated but not retained
# nlcd2008_decid_prop450 <- rast("data/nlcd2008_decid_prop450Final.tif")
# nlcd2008_decid_prop900 <- rast("data/nlcd2008_decid_prop900Final.tif")

# Retained scales
nlcd2008_decid_prop1800 <- rast("data/nlcd2008_decid_prop1800Final.tif")
nlcd2008_decid_prop3600 <- rast("data/nlcd2008_decid_prop3600Final.tif")

# Evaluated but not retained
# nlcd2008_decid_prop7200 <- rast("data/nlcd2008_decid_prop7200Final.tif")

# --- Evergreen ---
# nlcd2008_evergreen_prop450 <- rast("data/nlcd2008_evergreen_prop450Final.tif")
# nlcd2008_evergreen_prop900 <- rast("data/nlcd2008_evergreen_prop900Final.tif")
# nlcd2008_evergreen_prop1800 <- rast("data/nlcd2008_evergreen_prop1800Final.tif")
# nlcd2008_evergreen_prop3600 <- rast("data/nlcd2008_evergreen_prop3600Final.tif")
# nlcd2008_evergreen_prop7200 <- rast("data/nlcd2008_evergreen_prop7200Final.tif")

# --- Mixed ---
# nlcd2008_mixed_prop450 <- rast("data/nlcd2008_mixed_prop450Final.tif")
# nlcd2008_mixed_prop900 <- rast("data/nlcd2008_mixed_prop900Final.tif")
# nlcd2008_mixed_prop1800 <- rast("data/nlcd2008_mixed_prop1800Final.tif")
# nlcd2008_mixed_prop3600 <- rast("data/nlcd2008_mixed_prop3600Final.tif")
# nlcd2008_mixed_prop7200 <- rast("data/nlcd2008_mixed_prop7200Final.tif")

# Custom land-cover product was evaluated but not retained
# adc2008 <- rast("data/adcnrLandCover2008.tif")

# --- Tree Cover ---
# Pixel-scale canopy cover -- RETAINED
tree2008 <- rast("data/tree2008Final.tif")

# Neighborhood canopy-cover summaries were evaluated but not retained
# tree2008_mean450 <- rast("data/tree2008_mean450Final.tif")
# tree2008_mean900 <- rast("data/tree2008_mean900Final.tif")
# tree2008_mean1800 <- rast("data/tree2008_mean1800Final.tif")
# tree2008_mean3600 <- rast("data/tree2008_mean3600Final.tif")
# tree2008_mean7200 <- rast("data/tree2008_mean7200Final.tif")

# --- Burns ---
# Binary burn layer and other scales were evaluated but not retained
# burns0608 <- rast("data/burns0608_binary_aligned.tif")
# burns0608_prop450 <- rast("data/burns0608_prop_450m_aligned.tif")
# burns0608_prop900 <- rast("data/burns0608_prop_900m_aligned.tif")
# burns0608_prop1800 <- rast("data/burns0608_prop_1.8km_aligned.tif")

# 3.6-km burn history -- RETAINED
burns0608_prop3600 <- rast("data/burns0608_prop_3.6km_aligned.tif")

# burns0608_prop7200 <- rast("data/burns0608_prop_7.2km_aligned.tif")

# Time 2 layers correspond to the contemporary period used to estimate current
# habitat suitability and compare against the historic projection.

# --- Time 2 (contemporary landscape) ----------------------------------------

# NLCD categorical land cover -- not retained
# nlcd2024 <- rast("data/nlcd2024Final.tif")

# --- Open ---
# nlcd2024_open_prop450 <- rast("data/nlcd2024_open_prop450Final.tif")
# nlcd2024_open_prop900 <- rast("data/nlcd2024_open_prop900Final.tif")
# nlcd2024_open_prop1800 <- rast("data/nlcd2024_open_prop1800Final.tif")
# nlcd2024_open_prop3600 <- rast("data/nlcd2024_open_prop3600Final.tif")
# nlcd2024_open_prop7200 <- rast("data/nlcd2024_open_prop7200Final.tif")

# --- Developed ---
# nlcd2024_dev_prop450 <- rast("data/nlcd2024_dev_prop450Final.tif")
# nlcd2024_dev_prop900 <- rast("data/nlcd2024_dev_prop900Final.tif")
# nlcd2024_dev_prop1800 <- rast("data/nlcd2024_dev_prop1800Final.tif")
# nlcd2024_dev_prop3600 <- rast("data/nlcd2024_dev_prop3600Final.tif")
# nlcd2024_dev_prop7200 <- rast("data/nlcd2024_dev_prop7200Final.tif")

# --- Wetlands ---
# nlcd2024_wet_prop450 <- rast("data/nlcd2024_wet_prop450Final.tif")
# nlcd2024_wet_prop900 <- rast("data/nlcd2024_wet_prop900Final.tif")
# nlcd2024_wet_prop1800 <- rast("data/nlcd2024_wet_prop1800Final.tif")
# nlcd2024_wet_prop3600 <- rast("data/nlcd2024_wet_prop3600Final.tif")
# nlcd2024_wet_prop7200 <- rast("data/nlcd2024_wet_prop7200Final.tif")

# --- Shrub ---
nlcd2024_shrub_prop450 <- rast("data/nlcd2024_shrub_prop450Final.tif")
nlcd2024_shrub_prop900 <- rast("data/nlcd2024_shrub_prop900Final.tif")

# nlcd2024_shrub_prop1800 <- rast("data/nlcd2024_shrub_prop1800Final.tif")
# nlcd2024_shrub_prop3600 <- rast("data/nlcd2024_shrub_prop3600Final.tif")
# nlcd2024_shrub_prop7200 <- rast("data/nlcd2024_shrub_prop7200Final.tif")

# --- Deciduous ---
# nlcd2024_decid_prop450 <- rast("data/nlcd2024_decid_prop450Final.tif")
# nlcd2024_decid_prop900 <- rast("data/nlcd2024_decid_prop900Final.tif")

nlcd2024_decid_prop1800 <- rast("data/nlcd2024_decid_prop1800Final.tif")
nlcd2024_decid_prop3600 <- rast("data/nlcd2024_decid_prop3600Final.tif")

# nlcd2024_decid_prop7200 <- rast("data/nlcd2024_decid_prop7200Final.tif")

# --- Evergreen ---
# nlcd2024_evergreen_prop450 <- rast("data/nlcd2024_evergreen_prop450Final.tif")
# nlcd2024_evergreen_prop900 <- rast("data/nlcd2024_evergreen_prop900Final.tif")
# nlcd2024_evergreen_prop1800 <- rast("data/nlcd2024_evergreen_prop1800Final.tif")
# nlcd2024_evergreen_prop3600 <- rast("data/nlcd2024_evergreen_prop3600Final.tif")
# nlcd2024_evergreen_prop7200 <- rast("data/nlcd2024_evergreen_prop7200Final.tif")

# --- Mixed ---
# nlcd2024_mixed_prop450 <- rast("data/nlcd2024_mixed_prop450Final.tif")
# nlcd2024_mixed_prop900 <- rast("data/nlcd2024_mixed_prop900Final.tif")
# nlcd2024_mixed_prop1800 <- rast("data/nlcd2024_mixed_prop1800Final.tif")
# nlcd2024_mixed_prop3600 <- rast("data/nlcd2024_mixed_prop3600Final.tif")
# nlcd2024_mixed_prop7200 <- rast("data/nlcd2024_mixed_prop7200Final.tif")

# Custom land-cover product was evaluated but not retained
# adc2024 <- rast("data/adcnrLandCover2024.tif")

# --- Burns ---
# burns2224 <- rast("data/burns2224_binary_aligned.tif")
# burns2224_prop450 <- rast("data/burns2224_prop_450m_aligned.tif")
# burns2224_prop900 <- rast("data/burns2224_prop_900m_aligned.tif")
# burns2224_prop1800 <- rast("data/burns2224_prop_1.8km_aligned.tif")

burns2224_prop3600 <- rast("data/burns2224_prop_3.6km_aligned.tif")

# burns2224_prop7200 <- rast("data/burns2224_prop_7.2km_aligned.tif")

# --- Tree Cover ---
tree2023 <- rast("data/tree2023Final.tif")

# tree2023_mean450 <- rast("data/tree2023_mean450Final.tif")
# tree2023_mean900 <- rast("data/tree2023_mean900Final.tif")
# tree2023_mean1800 <- rast("data/tree2023_mean1800Final.tif")
# tree2023_mean3600 <- rast("data/tree2023_mean3600Final.tif")
# tree2023_mean7200 <- rast("data/tree2023_mean7200Final.tif")

# The T1 and T2 stacks below contain the predictors retained in the final
# Random Forest model. Raster layers for candidate predictors that were evaluated
# but not retained are documented above as commented code and are omitted from
# the archived data package to reduce file size.

# --- Time 1 Stack ------------------------------------------------------------

t1Stack <- c(
  elevation,
  northingPredictor,
  # slope,
  # aspect,
  # ecoregions,
  # geology,
  # nlcd2008,
  tree2008,
  # burns0608,
  
  # burns0608_prop450,
  # burns0608_prop900,
  # burns0608_prop1800,
  burns0608_prop3600,
  # burns0608_prop7200,
  
  # tree2008_mean450,
  # tree2008_mean900,
  # tree2008_mean1800,
  # tree2008_mean3600,
  # tree2008_mean7200,
  
  # nlcd2008_open_prop450,
  # nlcd2008_open_prop900,
  # nlcd2008_open_prop1800,
  # nlcd2008_open_prop3600,
  # nlcd2008_open_prop7200,
  
  # nlcd2008_dev_prop450,
  # nlcd2008_dev_prop900,
  # nlcd2008_dev_prop1800,
  # nlcd2008_dev_prop3600,
  # nlcd2008_dev_prop7200,
  
  # nlcd2008_wet_prop450,
  # nlcd2008_wet_prop900,
  # nlcd2008_wet_prop1800,
  # nlcd2008_wet_prop3600,
  # nlcd2008_wet_prop7200,
  
  nlcd2008_shrub_prop450,
  nlcd2008_shrub_prop900,
  # nlcd2008_shrub_prop1800,
  # nlcd2008_shrub_prop3600,
  # nlcd2008_shrub_prop7200,
  
  # nlcd2008_decid_prop450,
  # nlcd2008_decid_prop900,
  nlcd2008_decid_prop1800,
  nlcd2008_decid_prop3600
  # nlcd2008_decid_prop7200,
  
  # nlcd2008_evergreen_prop450,
  # nlcd2008_evergreen_prop900,
  # nlcd2008_evergreen_prop1800,
  # nlcd2008_evergreen_prop3600,
  # nlcd2008_evergreen_prop7200,
  
  # nlcd2008_mixed_prop450,
  # nlcd2008_mixed_prop900,
  # nlcd2008_mixed_prop1800,
  # nlcd2008_mixed_prop3600,
  # nlcd2008_mixed_prop7200
)

# --- Time 2 Stack ------------------------------------------------------------

t2Stack <- c(
  elevation,
  northingPredictor,
  # slope,
  # aspect,
  # ecoregions,
  # geology,
  # nlcd2024,
  tree2023,
  # burns2224,
  
  # burns2224_prop450,
  # burns2224_prop900,
  # burns2224_prop1800,
  burns2224_prop3600,
  # burns2224_prop7200,
  
  # tree2023_mean450,
  # tree2023_mean900,
  # tree2023_mean1800,
  # tree2023_mean3600,
  # tree2023_mean7200,
  
  # nlcd2024_open_prop450,
  # nlcd2024_open_prop900,
  # nlcd2024_open_prop1800,
  # nlcd2024_open_prop3600,
  # nlcd2024_open_prop7200,
  
  # nlcd2024_dev_prop450,
  # nlcd2024_dev_prop900,
  # nlcd2024_dev_prop1800,
  # nlcd2024_dev_prop3600,
  # nlcd2024_dev_prop7200,
  
  # nlcd2024_wet_prop450,
  # nlcd2024_wet_prop900,
  # nlcd2024_wet_prop1800,
  # nlcd2024_wet_prop3600,
  # nlcd2024_wet_prop7200,
  
  nlcd2024_shrub_prop450,
  nlcd2024_shrub_prop900,
  # nlcd2024_shrub_prop1800,
  # nlcd2024_shrub_prop3600,
  # nlcd2024_shrub_prop7200,
  
  # nlcd2024_decid_prop450,
  # nlcd2024_decid_prop900,
  nlcd2024_decid_prop1800,
  nlcd2024_decid_prop3600
  # nlcd2024_decid_prop7200,
  
  # nlcd2024_evergreen_prop450,
  # nlcd2024_evergreen_prop900,
  # nlcd2024_evergreen_prop1800,
  # nlcd2024_evergreen_prop3600,
  # nlcd2024_evergreen_prop7200,
  
  # nlcd2024_mixed_prop450,
  # nlcd2024_mixed_prop900,
  # nlcd2024_mixed_prop1800,
  # nlcd2024_mixed_prop3600,
  # nlcd2024_mixed_prop7200
)
# ----------------------------
# Name layers for clarity
# ----------------------------

names(t1Stack) <- c(
  "elevation",
  "northingPredictor",
  # "slope",
  # "aspect",
  # "ecoregions",
  # "geology",
  # "nlcdClass",
  "treeCover",
  # "burn",
  
  # "propBurn450m",
  # "propBurn900m",
  # "propBurn1.8km",
  "propBurn3.6km",
  # "propBurn7.2km",
  
  # "meanTree450m",
  # "meanTree900m",
  # "meanTree1.8km",
  # "meanTree3.6km",
  # "meanTree7.2km",
  
  # "propOpen450m",
  # "propOpen900m",
  # "propOpen1.8km",
  # "propOpen3.6km",
  # "propOpen7.2km",
  
  # "propDev450m",
  # "propDev900m",
  # "propDev1.8km",
  # "propDev3.6km",
  # "propDev7.2km",
  
  # "propWet450m",
  # "propWet900m",
  # "propWet1.8km",
  # "propWet3.6km",
  # "propWet7.2km",
  
  "propShrub450m",
  "propShrub900m",
  # "propShrub1.8km",
  # "propShrub3.6km",
  # "propShrub7.2km",
  
  # "propDecid450m",
  # "propDecid900m",
  "propDecid1.8km",
  "propDecid3.6km"
  # "propDecid7.2km"
)

names(t2Stack) <- c(
  "elevation",
  "northingPredictor",
  # "slope",
  # "aspect",
  # "ecoregions",
  # "geology",
  # "nlcdClass",
  "treeCover",
  # "burn",
  
  # "propBurn450m",
  # "propBurn900m",
  # "propBurn1.8km",
  "propBurn3.6km",
  # "propBurn7.2km",
  
  # "meanTree450m",
  # "meanTree900m",
  # "meanTree1.8km",
  # "meanTree3.6km",
  # "meanTree7.2km",
  
  # "propOpen450m",
  # "propOpen900m",
  # "propOpen1.8km",
  # "propOpen3.6km",
  # "propOpen7.2km",
  
  # "propDev450m",
  # "propDev900m",
  # "propDev1.8km",
  # "propDev3.6km",
  # "propDev7.2km",
  
  # "propWet450m",
  # "propWet900m",
  # "propWet1.8km",
  # "propWet3.6km",
  # "propWet7.2km",
  
  "propShrub450m",
  "propShrub900m",
  # "propShrub1.8km",
  # "propShrub3.6km",
  # "propShrub7.2km",
  
  # "propDecid450m",
  # "propDecid900m",
  "propDecid1.8km",
  "propDecid3.6km"
  # "propDecid7.2km"
)

# Training data are contemporary detections and pseudo-absences used to fit the
# final model. Test data provide a temporally independent evaluation dataset.

# Load training and testing data sets
trainData = read.csv("data/trainData.csv", header = TRUE)
testData = read.csv("data/testData.csv", header = TRUE) 

# Factor levels are aligned between training and testing data so predictions can
# be made safely on the independent test dataset and, if needed, on raster-derived
# data frames that include categorical predictors.

# Ensure factors are aligned
trainData$nlcdClass <- factor(trainData$nlcdClass)
testData$nlcdClass  <- factor(testData$nlcdClass, levels = levels(trainData$nlcdClass))
trainData$ecoregions <- factor(trainData$ecoregions)
testData$ecoregions  <- factor(testData$ecoregions, levels = levels(trainData$ecoregions))
trainData$geology <- factor(trainData$geology)
testData$geology  <- factor(testData$geology, levels = levels(trainData$geology))

# The response variable is coded as a binary factor: 0 = non-detection /
# pseudo-absence, 1 = detection / presence.

# Ensure binary classification
trainData$NOBO <- factor(trainData$NOBO, levels = c(0, 1))
testData$NOBO  <- factor(testData$NOBO,  levels = c(0, 1))


# The sections below fit the final SDM, evaluate predictive performance, and
# summarize variable importance for manuscript reporting.

# =====================================================
# FINAL MODEL FITTING & EVALUATION
# =====================================================

# ----------------------
# Selected Predictors 
# These predictors yielded the lowest OOB Error Rate of combinations tested
# ----------------------
final_vars <- c(
  "northingPredictor", 
  "propShrub900m", 
  "treeCover", 
  "elevation",
  "propShrub450m", 
  "propDecid3.6km", 
  "propBurn3.6km",
  "propDecid1.8km"
)

# ----------------------
# Build Formula & Fit Model
# ----------------------
final_formula <- as.formula(
  paste("NOBO ~", paste(final_vars, collapse = " + "))
)

set.seed(541)
rf_model_final <- randomForest(
  formula = final_formula,
  data = trainData,
  ntree = 1000,
  importance = TRUE
)

# =====================================================
# PERFORMANCE: OOB ERROR
# =====================================================

# --- OOB Error Rate ---
(oob_error <- rf_model_final$err.rate[nrow(rf_model_final$err.rate), "OOB"])

cat("OOB Error Rate:", round(oob_error, 4), "\n")

# =====================================================
# VARIABLE IMPORTANCE
# =====================================================

varImpPlot(
  rf_model_final,
  sort = TRUE,
  n.var = min(30, nrow(importance(rf_model_final))),
  main = "Random Forest Variable Importance"
)


# =====================================================
# MODEL EVALUATION ON TEST DATA
# =====================================================

test_probs <- predict(rf_model_final, testData, type = "prob")[, 2]
resp_test_num <- as.numeric(testData$NOBO) - 1

# ROC & AUC
roc_test <- roc(resp_test_num, test_probs)
auc_test <- auc(roc_test)

# Optimal threshold (Youden’s J)
opt_coords <- coords(
  roc_test, "best",
  ret = c("threshold", "specificity", "sensitivity"),
  best.method = "youden"
)
opt_thresh <- opt_coords$threshold[1]

# Class predictions
test_pred_class <- ifelse(test_probs >= opt_thresh, 1, 0)
conf_matrix <- confusionMatrix(
  factor(test_pred_class),
  factor(resp_test_num),
  positive = "1"
)

print(conf_matrix)

# =====================================================
# REPORT RESULTS
# =====================================================

cat("===== Final Model Results =====\n")
cat("AUC:", round(auc_test, 3), "\n")
cat("Optimal threshold:", round(opt_thresh, 3), "\n")
cat("Sensitivity:", round(conf_matrix$byClass["Sensitivity"] * 100, 1), "%\n")
cat("Specificity:", round(conf_matrix$byClass["Specificity"] * 100, 1), "%\n")
cat("Accuracy:", round(conf_matrix$overall["Accuracy"] * 100, 1), "%\n")
cat("Kappa:", round(conf_matrix$overall["Kappa"], 3), "\n")


# Variable labels are defined separately so importance outputs can be reported
# with readable names in tables or figures.

# ----------------------
# VARIABLE IMPORTANCE
# ----------------------

# Set custom labels
var_labels <- c(
  "northingPredictor" = "Latitude",
  "propShrub900m"     = "Shrubland (900 m)",
  "treeCover"         = "Canopy Cover (pixel)",
  "elevation"         = "Elevation (m)",
  "propShrub450m"     = "Shrubland (450 m)",
  "propDecid3.6km"    = "Deciduous Forest (3.6 km)",
  "propBurn3.6km"     = "Burn History (3.6 km)",
  "propDecid1.8km"    = "Deciduous Forest (1.8 km)"
)

# Extract and prepare importance data
imp_vals <- importance(rf_model_final)
imp_df <- data.frame(
  Variable = rownames(imp_vals),
  Accuracy = imp_vals[, "MeanDecreaseAccuracy"],
  Gini = imp_vals[, "MeanDecreaseGini"]
) %>%
  mutate(Label = var_labels[Variable]) %>%
  arrange(desc(Accuracy))
print(imp_df)

# This block is intentionally commented out. It documents how the saved T1 and
# T2 prediction rasters were generated from the final model and retained-predictor
# raster stacks, while allowing the script to default to reading the saved rasters below.

#----------------------------------------------------------------------
# CODE FOR USING FINAL MODEL TO CREATE PREDICTION LAYERS COMMENTED OUT
#----------------------------------------------------------------------

# ### --- T1 Predictions ---
# rf_model = rf_model_final
# 
# # Convert *only final predictor layers* to data frame
# t1_df <- as.data.frame(t1Stack[[final_vars]], xy = TRUE, cells = TRUE, na.rm = TRUE)
# 
# # Ensure nlcdClass matches training data levels (if it's among final_vars)
# if ("nlcdClass" %in% final_vars) {
#   t1_df$nlcdClass <- factor(
#     t1_df$nlcdClass,
#     levels = levels(trainData$nlcdClass)
#   )
# }
# 
# # Generate habitat-suitability predictions for T1
# t1_pred_vals <- predict(
#   rf_model,
#   newdata = t1_df,
#   type = "prob"
# )[, 2]
# 
# # Add predictions to T1 data frame
# t1_df$prediction <- t1_pred_vals
# 
# # Create raster for T1 predictions
# t1_pred_raster <- rast(t1Stack, nlyrs = 1)
# t1_pred_raster[t1_df$cell] <- t1_df$prediction
# 
# writeRaster(t1_pred_raster, "nobo_prediction_t1_masked.tif", overwrite = TRUE)
# 
# 
# ### --- T2 Predictions ---
# 
# # Convert only final predictor layers
# t2_df <- as.data.frame(t2Stack[[final_vars]], xy = TRUE, cells = TRUE, na.rm = TRUE)
# 
# if ("nlcdClass" %in% final_vars) {
#   t2_df$nlcdClass <- factor(
#     t2_df$nlcdClass,
#     levels = levels(trainData$nlcdClass)
#   )
# }
# 
# t2_pred_vals <- predict(
#   rf_model,
#   newdata = t2_df,
#   type = "prob"
# )[, 2]
# 
# t2_df$prediction <- t2_pred_vals
# 
# t2_pred_raster <- rast(t2Stack, nlyrs = 1)
# t2_pred_raster[t2_df$cell] <- t2_df$prediction
# 
# writeRaster(t2_pred_raster, "nobo_prediction_t2_masked.tif", overwrite = TRUE)

# Continuous change is represented as T2 - T1 predicted habitat suitability, so
# positive values indicate increasing suitability and negative values indicate
# declining suitability.

# ----------------------
# Read in saved prediction rasters to reduce run time
# ----------------------
# These rasters contain predicted bobwhite habitat-suitability values for the
# historic period (T1) and contemporary period (T2).
t1_pred_raster <- rast("nobo_prediction_t1_masked.tif")
t2_pred_raster <- rast("nobo_prediction_t2_masked.tif")

# ----------------------
# Calculate continuous change in predicted habitat suitability
# ----------------------
# Positive values indicate increased predicted suitability from T1 to T2;
# negative values indicate decreased predicted suitability.
change_raster <- t2_pred_raster - t1_pred_raster

# Convert the raster stack to a data frame for study-area summaries
change_df <- as.data.frame(
  c(t1_pred_raster, t2_pred_raster, change_raster),
  xy = TRUE,
  cells = TRUE,
  na.rm = TRUE
)

colnames(change_df) <- c("cell", "x", "y", "prediction_t1", "prediction_t2", "prob_change")

# ----------------------
# Summarize continuous change across the full study area
# ----------------------
overall_continuous_change_summary <- data.frame(
  Mean_Change = mean(change_df$prob_change, na.rm = TRUE),
  Median_Change = median(change_df$prob_change, na.rm = TRUE),
  SD_Change = sd(change_df$prob_change, na.rm = TRUE),
  Variance_Change = var(change_df$prob_change, na.rm = TRUE),
  Min_Change = min(change_df$prob_change, na.rm = TRUE),
  Max_Change = max(change_df$prob_change, na.rm = TRUE),
  Count_Increase = sum(change_df$prob_change > 0, na.rm = TRUE),
  Count_Decrease = sum(change_df$prob_change < 0, na.rm = TRUE),
  Count_NoChange = sum(change_df$prob_change == 0, na.rm = TRUE),
  Proportion_Increase = mean(change_df$prob_change > 0, na.rm = TRUE),
  Proportion_Decrease = mean(change_df$prob_change < 0, na.rm = TRUE),
  Proportion_NoChange = mean(change_df$prob_change == 0, na.rm = TRUE)
)

print(overall_continuous_change_summary)


# ----------------------
# Define WMA extents
# ----------------------
# Extents are used to summarize habitat change by property.
wma_extents <- list(
  LA = ext(391600, 409500, 3862200, 3875000),
  FH = ext(398000, 419000, 3828500, 3846500),
  SK = ext(567000, 602500, 3844000, 3873000),
  AU = ext(531500, 548000, 3602000, 3611500),
  CO = ext(547000, 564000, 3628000, 3653000),
  BA = ext(638900, 658000, 3533000, 3546000),
  RH = ext(461800, 471000, 3502000, 3519000),
  FS = ext(415000, 420000, 3468500, 3475500),
  US = ext(406000, 409500, 3489500, 3493400),
  PR = ext(438800, 463000, 3387000, 3415000),
  BW = ext(453800, 458900, 3369000, 3374600)
)

# get_raster_stats() is a small helper that standardizes summary statistics for
# any raster cropped to a WMA extent.

# ----------------------
# Helper function for raster summary statistics within a WMA
# ----------------------
get_raster_stats <- function(r, ext) {
  cropped <- crop(r, ext)
  vals <- values(cropped, na.rm = TRUE)
  
  data.frame(
    Mean = mean(vals, na.rm = TRUE),
    Median = median(vals, na.rm = TRUE),
    SD = sd(vals, na.rm = TRUE),
    Variance = var(vals, na.rm = TRUE),
    Min = min(vals, na.rm = TRUE),
    Max = max(vals, na.rm = TRUE),
    Cell_Count = length(vals)
  )
}

# get_wma_continuous_stats() combines historic suitability, contemporary
# suitability, and continuous change summaries for each WMA.

# ----------------------
# Summarize continuous change by WMA
# ----------------------
get_wma_continuous_stats <- function(ext, t1_raster, t2_raster, change_raster) {
  t1_stats <- get_raster_stats(t1_raster, ext)
  t2_stats <- get_raster_stats(t2_raster, ext)
  
  change_vals <- values(crop(change_raster, ext), na.rm = TRUE)
  
  change_stats <- data.frame(
    Mean_Change = mean(change_vals, na.rm = TRUE),
    Median_Change = median(change_vals, na.rm = TRUE),
    SD_Change = sd(change_vals, na.rm = TRUE),
    Variance_Change = var(change_vals, na.rm = TRUE),
    Min_Change = min(change_vals, na.rm = TRUE),
    Max_Change = max(change_vals, na.rm = TRUE),
    Cell_Count = length(change_vals),
    Count_Increase = sum(change_vals > 0, na.rm = TRUE),
    Count_Decrease = sum(change_vals < 0, na.rm = TRUE),
    Count_NoChange = sum(change_vals == 0, na.rm = TRUE),
    Proportion_Increase = mean(change_vals > 0, na.rm = TRUE),
    Proportion_Decrease = mean(change_vals < 0, na.rm = TRUE),
    Proportion_NoChange = mean(change_vals == 0, na.rm = TRUE)
  )
  
  names(t1_stats) <- paste0("ICP1_", names(t1_stats))
  names(t2_stats) <- paste0("ICP2_", names(t2_stats))
  
  cbind(t1_stats, t2_stats, change_stats)
}

wma_continuous_change_stats <- lapply(
  wma_extents,
  get_wma_continuous_stats,
  t1_raster = t1_pred_raster,
  t2_raster = t2_pred_raster,
  change_raster = change_raster
)

wma_continuous_change_summary <- do.call(rbind, wma_continuous_change_stats)
wma_continuous_change_summary <- cbind(
  WMA = rownames(wma_continuous_change_summary),
  wma_continuous_change_summary
)
rownames(wma_continuous_change_summary) <- NULL

# The resulting table provides one row per WMA summarizing continuous change on
# the habitat-suitability scale, including the proportions of pixels that increased,
# decreased, or remained unchanged.

print(wma_continuous_change_summary)

# Collinearity is assessed among retained final predictors to help interpret the
# final model and motivate the simplified sensitivity models below.

# ----------------------
# COLLINEARITY ANALYSIS
# ----------------------

# Desired variable order
var_order <- c(
  "northingPredictor",
  "propShrub900m",
  "propDecid1.8km",
  "elevation",
  "propDecid3.6km",
  "propShrub450m",
  "treeCover",
  "propBurn3.6km"
)

# Subset training data to only final variables, in correct order
train_final <- trainData[, var_order]

# Remove rows with NAs
train_final <- na.omit(train_final)

# --- Correlation Matrix ---
cor_mat <- cor(train_final, method = "pearson")

# Human-readable labels (same order)
var_labels <- c(
  northingPredictor = "Latitude",
  propShrub900m     = "Shrub (900 m)",
  propDecid1.8km    = "Deciduous (1.8 km)",
  elevation         = "Elevation",
  propDecid3.6km    = "Deciduous (3.6 km)",
  propShrub450m     = "Shrub (450 m)",
  treeCover         = "Canopy Cover",
  propBurn3.6km     = "Burn (3.6 km)"
)

# Apply labels AFTER ordering
colnames(cor_mat) <- var_labels[colnames(cor_mat)]
rownames(cor_mat) <- var_labels[rownames(cor_mat)]

print(cor_mat)

# ----------------------
# Re-running & evaluating model with no highly correlated variables
# Removing variables of lesser importance than the variables they are correlated with
# ----------------------
noCollinear_vars <- c(
  "northingPredictor",
  "propShrub900m",
  "treeCover",
  "propBurn3.6km"
)

# ----------------------
# Build Formula & Fit Model
# ----------------------
noCollinear_formula <- as.formula(
  paste("NOBO ~", paste(noCollinear_vars, collapse = " + "))
)

set.seed(541)
rf_model_noCollinear <- randomForest(
  formula = noCollinear_formula,
  data = trainData,
  ntree = 1000,
  importance = TRUE
)

# =====================================================
# PERFORMANCE: OOB ERROR
# =====================================================

# --- OOB Error Rate ---
(oob_error <- rf_model_noCollinear$err.rate[
  nrow(rf_model_noCollinear$err.rate), "OOB"
])

cat("OOB Error Rate:", round(oob_error, 4), "\n")

# =====================================================
# VARIABLE IMPORTANCE
# =====================================================

varImpPlot(
  rf_model_noCollinear,
  sort = TRUE,
  n.var = min(30, nrow(importance(rf_model_noCollinear))),
  main = "Random Forest Variable Importance (No Collinearity Model)"
)

importance(rf_model_noCollinear)

# =====================================================
# MODEL EVALUATION ON TEST DATA
# =====================================================

test_probs <- predict(rf_model_noCollinear, testData, type = "prob")[, 2]
resp_test_num <- as.numeric(testData$NOBO) - 1

# ROC & AUC
roc_test <- roc(resp_test_num, test_probs)
auc_test <- auc(roc_test)

# Optimal threshold (Youden’s J)
opt_coords <- coords(
  roc_test, "best",
  ret = c("threshold", "specificity", "sensitivity"),
  best.method = "youden"
)
opt_thresh <- opt_coords$threshold[1]

# Class predictions
test_pred_class <- ifelse(test_probs >= opt_thresh, 1, 0)

conf_matrix <- confusionMatrix(
  factor(test_pred_class),
  factor(resp_test_num),
  positive = "1"
)

print(conf_matrix)

# =====================================================
# REPORT RESULTS
# =====================================================

cat("===== No-Collinearity Model Results =====\n")
cat("AUC:", round(auc_test, 3), "\n")
cat("Optimal threshold:", round(opt_thresh, 3), "\n")
cat("Sensitivity:", round(conf_matrix$byClass["Sensitivity"] * 100, 1), "%\n")
cat("Specificity:", round(conf_matrix$byClass["Specificity"] * 100, 1), "%\n")
cat("Accuracy:", round(conf_matrix$overall["Accuracy"] * 100, 1), "%\n")
cat("Kappa:", round(conf_matrix$overall["Kappa"], 3), "\n")


# ----------------------
# Re-running & evaluating model with no highly correlated variables PART 2
# Removing variables of lesser importance than the variables they are correlated with
# Exception: swapping latitude with propDecid1.8km, given that latitude cannot be 
# manipulated by a land manager, whereas deciduous cover can.
# ----------------------
noCollinear_vars2 <- c(
  "propDecid1.8km", # swapped with latitude
  "propShrub900m",
  "treeCover",
  "propBurn3.6km"
)

# ----------------------
# Build Formula & Fit Model
# ----------------------
noCollinear_formula2 <- as.formula(
  paste("NOBO ~", paste(noCollinear_vars2, collapse = " + "))
)

set.seed(541)
rf_model_noCollinear2 <- randomForest(
  formula = noCollinear_formula2,
  data = trainData,
  ntree = 1000,
  importance = TRUE
)

# =====================================================
# PERFORMANCE: OOB ERROR
# =====================================================

# --- OOB Error Rate ---
(oob_error <- rf_model_noCollinear2$err.rate[
  nrow(rf_model_noCollinear2$err.rate), "OOB"
])

cat("OOB Error Rate:", round(oob_error, 4), "\n")

# =====================================================
# VARIABLE IMPORTANCE
# =====================================================

varImpPlot(
  rf_model_noCollinear2,
  sort = TRUE,
  n.var = min(30, nrow(importance(rf_model_noCollinear2))),
  main = "Random Forest Variable Importance (No Collinearity Model 2)"
)

importance(rf_model_noCollinear2)

# =====================================================
# MODEL EVALUATION ON TEST DATA
# =====================================================

test_probs <- predict(rf_model_noCollinear2, testData, type = "prob")[, 2]
resp_test_num <- as.numeric(testData$NOBO) - 1

# ROC & AUC
roc_test <- roc(resp_test_num, test_probs)
auc_test <- auc(roc_test)

# Optimal threshold (Youden’s J)
opt_coords <- coords(
  roc_test, "best",
  ret = c("threshold", "specificity", "sensitivity"),
  best.method = "youden"
)
opt_thresh <- opt_coords$threshold[1]

# Class predictions
test_pred_class <- ifelse(test_probs >= opt_thresh, 1, 0)

conf_matrix <- confusionMatrix(
  factor(test_pred_class),
  factor(resp_test_num),
  positive = "1"
)

print(conf_matrix)

# =====================================================
# REPORT RESULTS
# =====================================================

cat("===== No-Collinearity Model Results =====\n")
cat("AUC:", round(auc_test, 3), "\n")
cat("Optimal threshold:", round(opt_thresh, 3), "\n")
cat("Sensitivity:", round(conf_matrix$byClass["Sensitivity"] * 100, 1), "%\n")
cat("Specificity:", round(conf_matrix$byClass["Specificity"] * 100, 1), "%\n")
cat("Accuracy:", round(conf_matrix$overall["Accuracy"] * 100, 1), "%\n")
cat("Kappa:", round(conf_matrix$overall["Kappa"], 3), "\n")

# The final section summarizes temporal change in selected predictor rasters
# (e.g., shrub, tree cover, deciduous cover, burn history) within each WMA.
# These summaries can be compared qualitatively with the suitability-change
# summaries above.

titles <- c(
  "Lauderdale WMA", "Freedom Hills WMA", "Skyline WMA", "Autauga WMA", "Coosa WMA",
  "Barbour WMA", "Red Hills WMA", "Fred T. Stimpson SOA", "Upper State SOA",
  "Perdido River WMA", "Blackwater SOA"
)

# Each list entry contains paired historic and contemporary rasters for one focal
# predictor summarized in the manuscript.

raster_pairs <- list(
  shrub900 = list(r2008 = nlcd2008_shrub_prop900, r2024 = nlcd2024_shrub_prop900),
  shrub450 = list(r2008 = nlcd2008_shrub_prop450, r2024 = nlcd2024_shrub_prop450),
  
  tree = list(r2008 = tree2008, r2024 = tree2023),
  
  decid3600 = list(r2008 = nlcd2008_decid_prop3600, r2024 = nlcd2024_decid_prop3600),
  decid1800 = list(r2008 = nlcd2008_decid_prop1800, r2024 = nlcd2024_decid_prop1800),
  
  burns3600 = list(r2008 = burns0608_prop3600, r2024 = burns2224_prop3600)
)

# analyze_wma_pair() prints quick summaries for a single WMA / predictor pair.

analyze_wma_pair <- function(code, title, ext, r2008, r2024, pair_name) {
  # Crop rasters
  r2008_crop <- crop(r2008, ext)
  r2024_crop <- crop(r2024, ext)
  
  # Change raster
  change <- r2024_crop - r2008_crop
  
  # Summaries
  cat("\n---", title, "(", code, ") --- Pair:", pair_name, "\n")
  print(summary(r2008_crop))
  print(summary(r2024_crop))
  print(summary(change))
}

# summarize_wma() returns a one-row data frame of quantiles and means for the
# historic raster, contemporary raster, and their difference within a single WMA.

summarize_wma <- function(code, title, ext, r2008, r2024, pair_name) {
  # Crop rasters
  r2008_crop <- crop(r2008, ext)
  r2024_crop <- crop(r2024, ext)
  change <- r2024_crop - r2008_crop
  
  # Extract values
  vals2008 <- values(r2008_crop, na.rm=TRUE)
  vals2024 <- values(r2024_crop, na.rm=TRUE)
  valsChange <- values(change, na.rm=TRUE)
  
  # Compute summary stats
  s2008 <- quantile(vals2008, probs=c(0,0.25,0.5,0.75,1), na.rm=TRUE)
  s2024 <- quantile(vals2024, probs=c(0,0.25,0.5,0.75,1), na.rm=TRUE)
  sChange <- quantile(valsChange, probs=c(0,0.25,0.5,0.75,1), na.rm=TRUE)
  
  m2008 <- mean(vals2008, na.rm=TRUE)
  m2024 <- mean(vals2024, na.rm=TRUE)
  mChange <- mean(valsChange, na.rm=TRUE)
  
  # Return as data frame row
  data.frame(
    WMA = title,
    Pair = pair_name,
    Min_2008 = s2008[1], Q1_2008 = s2008[2], Median_2008 = s2008[3],
    Mean_2008 = m2008, Q3_2008 = s2008[4], Max_2008 = s2008[5],
    Min_2024 = s2024[1], Q1_2024 = s2024[2], Median_2024 = s2024[3],
    Mean_2024 = m2024, Q3_2024 = s2024[4], Max_2024 = s2024[5],
    Min_Change = sChange[1], Q1_Change = sChange[2], Median_Change = sChange[3],
    Mean_Change = mChange, Q3_Change = sChange[4], Max_Change = sChange[5]
  )
}

results <- data.frame()

# Loop across all WMAs and selected predictor pairs to build a summary table of
# predictor change through time at the property level.

for (i in seq_along(wma_extents)) {
  code <- names(wma_extents)[i]
  title <- titles[i]
  
  for (pair_name in names(raster_pairs)) {
    r2008 <- raster_pairs[[pair_name]]$r2008
    r2024 <- raster_pairs[[pair_name]]$r2024
    
    row <- summarize_wma(code, title, wma_extents[[i]], r2008, r2024, pair_name)
    results <- rbind(results, row)
  }
}

# 'results' contains the compiled WMA-level summaries for all selected predictor
# pairs. The first few rows are printed here as a quick check.
head(results)




# =============================================================================
# PART II. NORTHERN BOBWHITE ABUNDANCE MODELING
# =============================================================================
#
# This section uses the analysis-ready visit-level Northern Bobwhite dataset.
# Each row represents one 12-minute point-count visit and contains three
# consecutive 4-minute counts, survey covariates, point identifiers, and
# period-specific habitat-suitability values.
#
# Primary analysis:
#   Historic (2008-2010) vs contemporary (2024-2026)
#
# Sensitivity analysis:
#   Historic (2008-2010) vs independent contemporary surveys from 2026
#
# Detection model:
#   p ~ time of day + day of year + survey year
#
# Abundance model:
#   lambda ~ local habitat suitability within 450 m * period +
#            random point effect
#       
#  NOTE: Goodness-of-fit testing is computationally intensive. This script
#         uses 2 parametric-bootstrap simulations to reduce run time. Change 
#         GOFNSim to 100 to reproduce the manuscript goodness-of-fit results.
# =============================================================================


# =============================================================================
# 1. LOAD ANALYSIS-READY BOBWHITE DATA
# =============================================================================

# Read the processed visit-level dataset and restore variable classes that are
# not retained automatically when a CSV is imported.
bobwhiteVisitData <- readr::read_csv(
  "data/bobwhiteAbundanceAnalysisData.csv",
  show_col_types = FALSE
) %>%
  mutate(
    surveyYear = as.integer(surveyYear),
    date = as.Date(date),
    
    period = factor(
      period,
      levels = c(
        "Historic",
        "Contemporary"
      )
    )
  )



# =============================================================================
# 2. CALCULATE 450-M HABITAT-SUITABILITY REFERENCE VALUES
# =============================================================================
#
# The abundance model uses standardized 450-m habitat suitability values that
# are included in the analysis-ready dataset. Here, we calculate the
# corresponding mean and standard deviation on the original suitability scale
# for use later when interpreting and reporting model results.
#
# Values are calculated using one observation per physical point and survey
# period so that points with repeated visits are not weighted more heavily.
# =============================================================================

# Retain one 450-m suitability value per physical point and survey period.
localSuitability450ScalingData <- bobwhiteVisitData %>%
  distinct(
    siteId,
    period,
    localSuitability450
  )

# Calculate the overall mean 450-m habitat suitability.
localSuitability450Mean <- mean(
  localSuitability450ScalingData$localSuitability450,
  na.rm = TRUE
)

# Calculate the overall standard deviation of 450-m habitat suitability.
localSuitability450SD <- sd(
  localSuitability450ScalingData$localSuitability450,
  na.rm = TRUE
)


# =============================================================================
# 3. BUILD unmarkedFramePCount OBJECTS
# =============================================================================
#
# Convert the visit-level dataset into the format required by unmarked::pcount.
# The three 4-minute counts form the repeated-count response matrix. Site-level
# covariates contain habitat suitability, period, detection covariates, the
# physical-point random-effect grouping variable, survey year, and WMA.
#
# Visits lacking any standardized model covariate are removed here. In
# particular, points without a complete 450-m suitability neighborhood have
# missing localSuitability450_z and are therefore excluded from model fitting.
# =============================================================================


buildPcountFrame <- function(
    inputData,
    includedYears
) {
  
  # Restrict the dataset to the requested survey years and retain only visits
  # with complete values for all covariates required by the abundance and
  # detection models.
  filteredData <- inputData %>%
    filter(
      surveyYear %in% includedYears,
      !is.na(suitability_z),
      !is.na(localSuitability450_z),
      !is.na(start_z),
      !is.na(day_z)
    ) %>%
    # Keep visits in a consistent order before constructing the model objects.
    arrange(
      surveyYear,
      siteId,
      date,
      startMinutes
    ) %>%
    # Convert grouping and categorical variables to factors for model fitting.
    mutate(
      # Physical survey point used as the grouping variable for the random
      # intercept accounting for repeated visits to the same location.
      physicalPoint = droplevels(
        factor(siteId)
      ),
      # Survey year is included as a categorical detection covariate.
      surveyYearFactor = droplevels(
        factor(surveyYear)
      ),
      # Ensure the historic period is the reference level for temporal
      # comparisons in the abundance model.
      period = droplevels(
        factor(
          period,
          levels = c(
            "Historic",
            "Contemporary"
          )
        )
      ),
      # Retain WMA as a categorical site attribute for later optional summaries
      wma = droplevels(
        factor(wma)
      )
    )
  
  # Create the repeated-count response matrix expected by pcount().
  # Each row represents one 12-minute survey visit, and the three columns
  # contain bobwhite counts from consecutive 4-minute intervals.
  countMatrix <- as.matrix(
    filteredData %>%
      dplyr::select(
        count_1,
        count_2,
        count_3
      )
  )
  # Label response-matrix rows with the unique survey-visit identifier.
  rownames(countMatrix) <- filteredData$visitId
  
  # Select the covariates used in the abundance and detection components of
  # the N-mixture model.
  siteCovariates <- filteredData %>%
    dplyr::select(
      suitability_z,
      localSuitability450_z,
      period,
      start_z,
      day_z,
      physicalPoint,
      surveyYearFactor,
      wma
    )
  
  # Combine the repeated counts and covariates into the data structure required
  # by unmarked::pcount().
  pcountFrame <- unmarkedFramePCount(
    y = countMatrix,
    siteCovs = siteCovariates
  )
  
  # Return the model frame along with the filtered visit-level data and count
  # matrix so they remain available for summaries and diagnostics.
  list(
    pcountFrame = pcountFrame,
    visitData = filteredData,
    countMatrix = countMatrix
  )
}



# =============================================================================
# 4. BUILD PRIMARY AND SENSITIVITY MODEL DATASETS
# =============================================================================
#
# The expanded dataset includes all six survey years and is used for the
# primary analysis. The independent-2026 dataset excludes 2024-2025 so the
# contemporary observations used to train the habitat-suitability model are
# not used in the sensitivity abundance analysis.
# =============================================================================


pcountDataExpanded <- buildPcountFrame(
  bobwhiteVisitData,
  includedYears = c(
    2008, 2009, 2010,
    2024, 2025, 2026
  )
)

pcountDataIndependent2026 <- buildPcountFrame(
  bobwhiteVisitData,
  includedYears = c(
    2008, 2009, 2010,
    2026
  )
)


# =============================================================================
# 5. MODEL SETUP
# =============================================================================
#
# Detection model:
#   p ~ start_z + day_z + surveyYearFactor
#
# Abundance model:
#   lambda ~ localSuitability450_z * period + (1 | physicalPoint)
#
# The habitat-by-period interaction allows the association between local
# suitability and abundance to differ between historic and contemporary
# periods. The physical-point random intercept accounts for repeated visits to
# the same survey location.
#
# Each dataset is fit using both Poisson and Negative Binomial abundance
# distributions for subsequent comparison using AIC.
# =============================================================================

# Set the upper bound for latent abundance considered by the N-mixture model.
# This is well above any observed bobwhite count
finalK <- 150L

# IMPORTANT: use GOFNSim <- 100L for the final reproducible goodness-of-fit
# analysis. The smaller value below is retained only to reduce run time
GOFNSim <- 2L # CHANGE THIS TO 100L FOR REPRODUCIBLE GOF RESULTS. 2 is written here to save run time

# Specify the N-mixture model formula. Variables before the second "~" describe
# detection probability, while variables after it describe latent abundance.
habitatFormula <-
  ~ start_z + day_z + surveyYearFactor ~
  localSuitability450_z * period + (1 | physicalPoint)

# Store the model frames for the independent-2026 sensitivity analysis and the
# expanded primary analysis so the same model-fitting workflow can be applied
# to both datasets.
frames <- list(
  Independent = pcountDataIndependent2026$pcountFrame,
  Expanded = pcountDataExpanded$pcountFrame
)

# Store the model formula in a named list for use in the candidate-model grid.
formulas <- list(
  Habitat = habitatFormula
)

# Define a reusable function for fitting N-mixture models. The function accepts
# a model frame, formula, and abundance distribution while keeping the remaining
# fitting settings consistent across candidate models.
fitModel <- function(
    frame,              # unmarkedFramePCount object containing counts and covariates
    formula,            # N-mixture model formula specifying detection and abundance
    mixture,            # latent abundance distribution: "P" or "NB"
    K = finalK,         # upper bound used when integrating over latent abundance
    se = TRUE           # calculate standard errors for model parameters
) {
  pcount(
    formula,            # model structure to fit
    data = frame,       # repeated counts and associated covariates
    mixture = mixture,  # Poisson or Negative Binomial abundance distribution
    K = K,              # maximum latent abundance considered by the model
    engine = "TMB",     # use Template Model Builder for model optimization
    se = se,            # calculate parameter uncertainty when TRUE
    control = list(
      maxit = 5000      # allow up to 5,000 optimizer iterations for convergence
    )
  )
}


# Extract the Negative Binomial dispersion parameter on its natural scale.
# Poisson models do not estimate this parameter, so NA is returned for them.
getAlpha <- function(model) {
  
  # Check whether the fitted model uses a Negative Binomial mixture.
  if (model@mixture == "NB") {
    
    exp(                # convert the estimated parameter from the log scale
      as.numeric(       # return the coefficient as a single numeric value
        coef(
          model["alpha"] # extract the Negative Binomial dispersion parameter
        )
      )
    )
    
  } else {
    
    # Alpha is not estimated for Poisson abundance models.
    NA_real_
  }
}



# =============================================================================
# 6. FIT CANDIDATE ABUNDANCE MODELS
# =============================================================================
#
# Fit the same habitat model to both analysis datasets under Poisson and
# Negative Binomial abundance distributions. This produces four candidate
# models:
#
#   1. Independent-2026 dataset + Poisson
#   2. Independent-2026 dataset + Negative Binomial
#   3. Expanded dataset + Poisson
#   4. Expanded dataset + Negative Binomial
#
# The fitted models are stored in modelGrid for later comparison using AIC.
# =============================================================================

# Create a table containing every combination of analysis dataset and
# abundance distribution to be fit.
modelGrid <- tidyr::expand_grid(
  Analysis = c(
    "Independent",      # historic years + independent contemporary year 2026
    "Expanded"          # historic years + all contemporary years
  ),
  Structure = "Habitat", # same habitat model structure for all candidates
  Mixture = c(
    "P",                # Poisson latent abundance distribution
    "NB"                # Negative Binomial latent abundance distribution
  )
)

# Fit one model for each row of the candidate-model table and store the fitted
# model object in a new Model column.
modelGrid$Model <- lapply(
  seq_len(nrow(modelGrid)),
  function(i) {
    
    # Print the model currently being fit so progress can be followed in the
    # console.
    cat(
      "Fitting:",
      modelGrid$Analysis[i],
      modelGrid$Structure[i],
      modelGrid$Mixture[i],
      "\n"
    )
    
    # Fit the candidate model using the dataset, formula, and abundance
    # distribution specified by the current row of modelGrid.
    fitModel(
      frame = frames[[modelGrid$Analysis[i]]],
      formula = formulas[[modelGrid$Structure[i]]],
      mixture = modelGrid$Mixture[i]
    )
  }
)

# Print a full summary of each fitted candidate model for inspection.
for (i in seq_len(nrow(modelGrid))) {
  cat(
    "\n\n============================================================\n",
    modelGrid$Analysis[i], " | ",
    modelGrid$Structure[i], " | ",
    modelGrid$Mixture[i],
    "\n============================================================\n",
    sep = ""
  )
  
  # Print parameter estimates, standard errors, and other model information.
  print(
    summary(
      modelGrid$Model[[i]]
    )
  )
}



# =============================================================================
# 7. AIC COMPARISON AND FINAL MODEL ASSIGNMENT
# =============================================================================
#
# Compare Poisson and Negative Binomial versions of the primary and sensitivity
# analyses using Akaike's Information Criterion (AIC). Also verify that each
# model converged successfully, then assign descriptive names to the fitted
# models for use in later diagnostics and inference.
# =============================================================================


# Summarize AIC and optimizer convergence for each candidate abundance distribution
modelTable <- modelGrid %>%
  transmute(
    Analysis,
    Mixture,
    # Extract the AIC value from each fitted model.
    AIC = vapply(
      Model,
      function(x) x@AIC,
      numeric(1)
    ),
    # Extract the optimizer convergence code.
    # A value of 0 indicates successful convergence.
    Convergence = vapply(
      Model,
      function(x) x@opt$convergence,
      numeric(1)
    )
  ) %>%
  # Compare Poisson and Negative Binomial models within each analysis.
  group_by(Analysis) %>%
  mutate(
    # Difference in AIC from the lowest-AIC model for that analysis.
    Delta_AIC = AIC - min(AIC)
  ) %>%
  ungroup() %>%
  # List the better-supported model first within each analysis.
  arrange(
    Analysis,
    Delta_AIC
  )

# Print the candidate-model comparison.
print(
  modelTable,
  n = Inf
)

# Assign descriptive names to each fitted model so they can be referenced
# directly in later diagnostics, effect-size calculations, and contrasts.
#
# modelGrid ordering is fixed by expand_grid() above:
# 1 = Independent Poisson
# 2 = Independent Negative Binomial
# 3 = Expanded Poisson
# 4 = Expanded Negative Binomial
independentHabitatP <- modelGrid$Model[[1]]
independentHabitatNB <- modelGrid$Model[[2]]
expandedHabitatP <- modelGrid$Model[[3]]
expandedHabitatNB <- modelGrid$Model[[4]]



# =============================================================================
# 8. GOODNESS-OF-FIT SIMULATIONS
# =============================================================================
#
# Evaluate goodness-of-fit for the retained N-mixture models using a parametric
# bootstrap. For each simulation:
#
#   1. expected abundance and detection probabilities are obtained from the
#      fitted model,
#   2. point-level random effects and latent abundances are simulated,
#   3. three repeated counts are simulated from those latent abundances,
#   4. the same N-mixture model is refit to the simulated dataset, and
#   5. a Pearson chi-square statistic is calculated.
#
# The observed chi-square statistic from the fitted model is then compared with
# the distribution of chi-square statistics from the simulated datasets.
#
# The final manuscript analysis uses 100 simulations.
# =============================================================================


# Define a reusable function for performing the parametric-bootstrap GOF test.
runPcountGOF <- function(
    fitMod,             # fitted N-mixture model to evaluate
    nsim = GOFNSim,     # number of bootstrap simulations
    seed = 541,         # random seed for reproducibility
    modelName           # label used in the output summary
) {
  
  # Set the random seed so simulated results can be reproduced.
  set.seed(seed)
  
  # Create objects to store the simulated chi-square statistics and any
  # iterations in which the model fails to refit.
  simChisq <- numeric(nsim)
  failedIterations <- integer(0)
  
  # Repeat the simulation-refitting procedure nsim times.
  for (i in seq_len(nsim)) {
    
    # Begin a simulation dataset with the physical-point identifier for each
    # observation in the fitted model.
    simFrame <- data.frame(
      point = as.character(
        siteCovs(fitMod@data)$physicalPoint
      )
    )
    
    # Obtain expected latent abundance from the fixed effects of the fitted
    # state model. Random point effects are excluded here because new random
    # effects are simulated below.
    tmp <- as.numeric(
      predict(
        fitMod,
        type = "state",
        level = NULL,
        na.rm = FALSE,
        re.form = NA
      )$Predicted
    )
    
    # Store the fixed-effect component of expected abundance.
    simFrame <- simFrame %>%
      mutate(
        fixedLambda = tmp
      )
    
    # Extract fitted detection probabilities for each of the three repeated
    # 4-minute count intervals.
    tmp <- getP(
      fitMod,
      na.rm = FALSE
    )
    
    simFrame <- simFrame %>%
      mutate(
        p1 = tmp[, 1],
        p2 = tmp[, 2],
        p3 = tmp[, 3]
      )
    
    # Extract the estimated standard deviation of the physical-point random
    # intercept from the abundance model.
    pointSigma <- as.numeric(
      sigma(
        fitMod,
        type = "state"
      )$sigma
    )
    
    # Identify the unique physical survey points represented in the model.
    points <- unique(
      simFrame$point
    )
    
    # Simulate one new random intercept for each physical survey point.
    tmp <- data.frame(
      randSite = rnorm(
        length(points),
        mean = 0,
        sd = pointSigma
      ),
      point = points
    )
    
    # Join the simulated point effects back to each observation and combine
    # them with the fixed effects to obtain expected latent abundance.
    simFrame <- simFrame %>%
      full_join(
        tmp,
        by = "point"
      ) %>%
      mutate(
        lambda =
          fixedLambda *
          exp(randSite)
      )
    
    # Identify whether the fitted model uses a Poisson or Negative Binomial
    # latent abundance distribution.
    mixture <- fitMod@mixture
    
    # For Negative Binomial models, extract the dispersion parameter and
    # transform it from the fitted log scale to its natural scale.
    alpha <- if (mixture == "NB") {
      exp(
        as.numeric(
          coef(
            fitMod["alpha"]
          )
        )
      )
    } else {
      NA_real_
    }
    
    # Simulate latent abundance for each observation using the same abundance
    # distribution as the fitted model.
    simFrame$simN <- if (mixture == "P") {
      rpois(
        nrow(simFrame),
        simFrame$lambda
      )
    } else {
      rnbinom(
        nrow(simFrame),
        mu = simFrame$lambda,
        size = alpha
      )
    }
    
    # Simulate the observed count in each 4-minute interval conditional on the
    # simulated latent abundance and fitted detection probability.
    simFrame$simY1 <- rbinom(
      nrow(simFrame),
      size = simFrame$simN,
      prob = simFrame$p1
    )
    
    simFrame$simY2 <- rbinom(
      nrow(simFrame),
      size = simFrame$simN,
      prob = simFrame$p2
    )
    
    simFrame$simY3 <- rbinom(
      nrow(simFrame),
      size = simFrame$simN,
      prob = simFrame$p3
    )
    
    # Copy the original unmarked data object and replace its observed counts
    # with the newly simulated repeated counts.
    simUnmarkedFrame <- fitMod@data
    simUnmarkedFrame@y <- simFrame %>%
      dplyr::select(
        simY1,
        simY2,
        simY3
      ) %>%
      as.matrix()
    
    # Use parameter estimates from the original fitted model as starting values
    # when refitting the model to each simulated dataset.
    modelStarts <- c(
      coef(
        fitMod,
        type = "det",
        fixedOnly = TRUE
      ),
      coef(
        fitMod,
        type = "state",
        fixedOnly = TRUE
      ),
      log(
        as.numeric(
          sigma(
            fitMod,
            type = "state"
          )$sigma
        )
      )
    )
    
    # Add the Negative Binomial dispersion parameter to the starting values
    # when required.
    if (mixture == "NB") {
      modelStarts <- c(
        modelStarts,
        as.numeric(
          coef(
            fitMod["alpha"]
          )
        )
      )
    }
    
    # Refit the original model structure to the simulated dataset. try()
    # prevents a failed refit from stopping the entire bootstrap procedure.
    newModel <- try(
      pcount(
        fitMod@formula,
        data = simUnmarkedFrame,
        mixture = mixture,
        K = fitMod@K,
        engine = "TMB",
        se = FALSE,
        starts = modelStarts
      ),
      silent = TRUE
    )
    
    # Record failed model fits and continue to the next simulation.
    if (inherits(newModel, "try-error")) {
      simChisq[i] <- NA
      
      failedIterations <- c(
        failedIterations,
        i
      )
      
      message(
        "Simulation ",
        i,
        " of ",
        nsim,
        " | FAILED"
      )
      
      next
    }
    
    # Extract the simulated observed counts and their fitted expected values
    # from the refitted model.
    observed <- getY(
      newModel@data
    )
    
    expected <- fitted(
      newModel
    )
    
    # Calculate the Pearson chi-square statistic for the simulated dataset.
    chisq <- sum(
      (observed - expected)^2 /
        expected
    )
    
    # Store the simulated chi-square statistic.
    simChisq[i] <- chisq
    
    # Report simulation progress in the console.
    message(
      "Simulation ",
      i,
      " of ",
      nsim,
      " | Chi-square = ",
      round(chisq, 3)
    )
  }
  
  # Calculate the Pearson chi-square statistic for the original fitted model.
  observed <- getY(
    fitMod@data
  )
  
  expected <- fitted(
    fitMod
  )
  
  originalChisq <- sum(
    (observed - expected)^2 /
      expected
  )
  
  # Summarize the observed statistic relative to the bootstrap distribution.
  # The final column is the proportion of successful simulations with a
  # chi-square statistic at least as large as the observed value.
  comparison <- data.frame(
    model = modelName,
    original_chisq = originalChisq,
    mean_simulated_chisq = mean(simChisq, na.rm = TRUE),
    min_simulated_chisq = min(simChisq, na.rm = TRUE),
    max_simulated_chisq = max(simChisq, na.rm = TRUE),
    successful_simulations = sum(!is.na(simChisq)),
    failed_simulations = sum(is.na(simChisq)),
    simulations_greater_than_original = sum(
      simChisq >= originalChisq,
      na.rm = TRUE
    ),
    proportion_greater_than_original = mean(
      simChisq >= originalChisq,
      na.rm = TRUE
    )
  )
  
  # Return the complete bootstrap results for later inspection and reporting.
  list(
    simulated_chisq = simChisq,
    original_chisq = originalChisq,
    failed_iterations = failedIterations,
    comparison = comparison
  )
}


# Run the GOF simulation for the retained Poisson model from the independent
# 2026 sensitivity analysis.
independentHabitatP_GOF <- runPcountGOF(
  fitMod = independentHabitatP,
  nsim = GOFNSim,
  seed = 541,
  modelName = "independentHabitatP"
)

# Save individual components of the sensitivity-model GOF output.
independentHabitatP_simChisq <-
  independentHabitatP_GOF$simulated_chisq

independentHabitatP_originalChisq <-
  independentHabitatP_GOF$original_chisq

independentHabitatP_failedIterations <-
  independentHabitatP_GOF$failed_iterations

independentHabitatP_chisqComparison <-
  independentHabitatP_GOF$comparison


# Run the GOF simulation for the retained Negative Binomial model from the
# expanded primary analysis.
expandedHabitatNB_GOF <- runPcountGOF(
  fitMod = expandedHabitatNB,
  nsim = GOFNSim,
  seed = 541,
  modelName = "expandedHabitatNB"
)

# Save individual components of the primary-model GOF output.
expandedHabitatNB_simChisq <-
  expandedHabitatNB_GOF$simulated_chisq

expandedHabitatNB_originalChisq <-
  expandedHabitatNB_GOF$original_chisq

expandedHabitatNB_failedIterations <-
  expandedHabitatNB_GOF$failed_iterations

expandedHabitatNB_chisqComparison <-
  expandedHabitatNB_GOF$comparison


# Print the GOF summaries for the sensitivity and primary models.
print(
  independentHabitatP_chisqComparison
)

print(
  expandedHabitatNB_chisqComparison
)


# =============================================================================
# 9. ABUNDANCE-MODEL EFFECT SIZES
# =============================================================================
#
# Translate the abundance-model coefficients from the log scale into quantities
# that are easier to interpret biologically.
#
# Specifically, this section estimates:
#   1. the multiplicative change in expected abundance associated with a
#      1-SD increase in 450-m habitat suitability during the historic period,
#   2. the corresponding habitat effect during the contemporary period, and
#   3. the ratio of the contemporary habitat effect to the historic effect.
#
# Wald 95% confidence intervals and two-sided P-values are also calculated.
# =============================================================================


# Define a function that extracts and summarizes habitat-effect estimates from
# a fitted abundance model.
getAbundanceEffectSummary <- function(
    model,
    analysisLabel
) {
  # Extract the four fixed-effect coefficients from the state (abundance)
  # component of the N-mixture model.
  #
  # Coefficient order:
  #   1 = intercept
  #   2 = 450-m habitat suitability
  #   3 = contemporary-period effect
  #   4 = habitat-suitability × period interaction
  b <- coef(
    model,
    type = "state",
    fixedOnly = TRUE
  )
  # Extract the variance-covariance matrix for the abundance-model fixed
  # effects. This is used to calculate standard errors for individual
  # coefficients and combinations of coefficients.
  V <- vcov(
    model,
    type = "state",
    fixedOnly = TRUE
  )
  # Confirm that the fitted model contains the expected four abundance-model
  # fixed effects before calculating contrasts.
  if (
    length(b) != 4 ||
    nrow(V) != 4 ||
    ncol(V) != 4
  ) {
    stop(
      "Expected four state-model fixed effects."
    )
  }
  # Historic habitat effect: coefficient for a 1-SD increase in 450-m habitat
  # suitability when Historic is the reference period.
  historicLogEffect <- b[2]
  historicSE <- sqrt(V[2, 2])
  
  # Contemporary habitat effect: historic habitat coefficient plus the
  # habitat-by-period interaction.
  contemporaryLogEffect <-
    b[2] +
    b[4]
  
  # Standard error for the contemporary habitat effect, accounting for the
  # covariance between the habitat coefficient and interaction term.
  contemporarySE <- sqrt(
    V[2, 2] +
      V[4, 4] +
      2 * V[2, 4]
  )
  
  # The interaction coefficient describes how the habitat effect differs
  # between the contemporary and historic periods.
  interactionLogEffect <- b[4]
  interactionSE <- sqrt(V[4, 4])
  
  # Convert the log-scale habitat effects to multiplicative abundance effects
  # and calculate Wald 95% confidence intervals and two-sided P-values.
  tibble(
    Analysis = analysisLabel,
    
    # Historic fold change:
    # exponentiate the log-scale habitat coefficient.
    Historic_fold_change =
      exp(
        historicLogEffect
      ),
    
    # Historic lower 95% CI:
    # subtract 1.96 standard errors on the log scale, then exponentiate.
    Historic_lower95 =
      exp(
        historicLogEffect -
          1.96 * historicSE
      ),
    
    # Historic upper 95% CI:
    # add 1.96 standard errors on the log scale, then exponentiate.
    Historic_upper95 =
      exp(
        historicLogEffect +
          1.96 * historicSE
      ),
    
    # Historic two-sided Wald P-value.
    Historic_P =
      2 * pnorm(
        -abs(
          # Wald z-statistic = estimate / standard error.
          historicLogEffect /
            historicSE
        )
      ),
    
    
    # Contemporary fold change:
    # exponentiate the combined contemporary habitat effect.
    Contemporary_fold_change =
      exp(
        contemporaryLogEffect
      ),
    
    # Contemporary lower 95% CI:
    # subtract 1.96 standard errors on the log scale, then exponentiate.
    Contemporary_lower95 =
      exp(
        contemporaryLogEffect -
          1.96 * contemporarySE
      ),
    
    # Contemporary upper 95% CI:
    # add 1.96 standard errors on the log scale, then exponentiate.
    Contemporary_upper95 =
      exp(
        contemporaryLogEffect +
          1.96 * contemporarySE
      ),
    
    # Contemporary two-sided Wald P-value.
    Contemporary_P =
      2 * pnorm(
        -abs(
          # Wald z-statistic = estimate / standard error.
          contemporaryLogEffect /
            contemporarySE
        )
      ),
    
    
    # Interaction ratio:
    # exponentiating the interaction coefficient gives the ratio of the
    # contemporary habitat fold change to the historic habitat fold change.
    Interaction_ratio =
      exp(
        interactionLogEffect
      ),
    
    # Interaction lower 95% CI:
    # subtract 1.96 standard errors on the log scale, then exponentiate.
    Interaction_lower95 =
      exp(
        interactionLogEffect -
          1.96 * interactionSE
      ),
    
    # Interaction upper 95% CI:
    # add 1.96 standard errors on the log scale, then exponentiate.
    Interaction_upper95 =
      exp(
        interactionLogEffect +
          1.96 * interactionSE
      ),
    
    # Two-sided Wald P-value for the habitat-by-period interaction.
    Interaction_P =
      2 * pnorm(
        -abs(
          # Wald z-statistic = interaction estimate / standard error.
          interactionLogEffect /
            interactionSE
        )
      )
  )
}

# Apply the effect-size summary function to the retained primary and sensitivity
# models, then combine both sets of results into a single table.
abundanceEffectSummary <- bind_rows(
  # Primary analysis: historic surveys compared with all contemporary surveys
  # using the retained Negative Binomial model.
  getAbundanceEffectSummary(
    expandedHabitatNB,
    "Primary: 2008-2010 vs 2024-2026"
  ),
  # Sensitivity analysis: historic surveys compared only with independent
  # contemporary surveys from 2026 using the retained Poisson model.
  getAbundanceEffectSummary(
    independentHabitatP,
    "Sensitivity: 2008-2010 vs 2026"
  )
)

# Print all effect-size estimates, confidence intervals, and P-values for both
# analyses 
print(
  abundanceEffectSummary,
  width = Inf
)


# =============================================================================
# 10. HISTORIC HABITAT-SUITABILITY REFERENCE
# =============================================================================
#
# Calculate mean historic 450-m habitat suitability and express it on the
# standardized scale used by the abundance model. These values define the
# historic reference condition used in the temporal contrasts below.
# =============================================================================


# Calculate mean historic 450-m habitat suitability on the original scale.
historicMeanSuitability450 <- localSuitability450ScalingData %>%
  filter(
    period == "Historic"
  ) %>%
  summarise(
    meanSuitability =
      mean(
        localSuitability450,
        na.rm = TRUE
      )
  ) %>%
  pull(meanSuitability)


# Express the historic mean on the pooled z-scale used by the abundance model:
# z = (historic mean - pooled mean) / pooled SD.
historicMeanSuitability450_z <-
  (
    historicMeanSuitability450 -
      localSuitability450Mean
  ) /
  localSuitability450SD



# =============================================================================
# 11. PRIMARY TEMPORAL AND BREAK-EVEN CONTRASTS
# =============================================================================
#
# Evaluate predicted temporal change in abundance and the habitat improvement
# required to offset that change at three historic starting conditions:
#
#   1 model SD below the historic mean
#   historic mean
#   1 model SD above the historic mean
#
# The SD corresponds to the pooled standard deviation used to standardize
# 450-m habitat suitability in the fitted abundance model. Confidence intervals
# and P-values for the no-change temporal contrast are calculated from the model
# covariance matrix. Uncertainty in the break-even habitat change is
# approximated using the delta method.
# =============================================================================


# Extract fixed-effect coefficients from the abundance component of the
# retained primary model.
primaryBetaForInference <- coef(
  expandedHabitatNB,
  type = "state",
  fixedOnly = TRUE
)


# Extract the corresponding variance-covariance matrix for calculating
# uncertainty in contrasts and derived quantities.
primaryVForInference <- vcov(
  expandedHabitatNB,
  type = "state",
  fixedOnly = TRUE
)


# Define the three historic habitat conditions at which temporal change will
# be evaluated. Conditions are stored on both the model z-scale and the
# original habitat-suitability scale.
primaryStartingConditions <- tibble(
  startingPoint = c(
    "1 SD below mean",
    "Mean",
    "1 SD above mean"
  ),
  
  startZ = c(
    historicMeanSuitability450_z - 1,
    historicMeanSuitability450_z,
    historicMeanSuitability450_z + 1
  ),
  
  startRaw = c(
    historicMeanSuitability450 -
      localSuitability450SD,
    
    historicMeanSuitability450,
    
    historicMeanSuitability450 +
      localSuitability450SD
  )
)


# Define a function that calculates temporal abundance change and the
# corresponding break-even habitat improvement at a specified historic
# starting condition.
getStartingConditionInference <- function(
    startZ,
    startRaw,
    label,
    beta,
    V
) {
  
  # ---------------------------------------------------------------------------
  # Temporal contrast when habitat suitability remains unchanged
  # ---------------------------------------------------------------------------
  
  # Define the linear contrast comparing contemporary with historic abundance
  # at the specified starting habitat condition.
  L_noChange <- c(
    0,
    0,
    1,
    startZ
  )
  
  # Calculate the contemporary-to-historic abundance ratio on the log scale.
  logRatio <- sum(
    L_noChange *
      beta
  )
  
  # Calculate the standard error of the log-scale temporal contrast using the
  # model variance-covariance matrix.
  logRatioSE <- sqrt(
    as.numeric(
      t(L_noChange) %*%
        V %*%
        L_noChange
    )
  )
  
  # Wald 95% confidence limits on the log scale.
  logRatioLower <-
    logRatio -
    1.96 *
    logRatioSE
  
  logRatioUpper <-
    logRatio +
    1.96 *
    logRatioSE
  
  # Wald z-statistic for the temporal contrast.
  z_noChange <-
    logRatio /
    logRatioSE
  
  # Two-sided P-value testing whether predicted abundance differs between
  # periods when habitat suitability remains unchanged.
  p_noChange <-
    2 *
    pnorm(
      -abs(z_noChange)
    )
  
  # Convert the log abundance ratio to percent change in abundance.
  abundanceChangePercent <-
    100 *
    (
      exp(logRatio) -
        1
    )
  
  # Convert the lower confidence limit to percent abundance change.
  abundanceChangeLower <-
    100 *
    (
      exp(logRatioLower) -
        1
    )
  
  # Convert the upper confidence limit to percent abundance change.
  abundanceChangeUpper <-
    100 *
    (
      exp(logRatioUpper) -
        1
    )
  
  # Express negative abundance change as a positive percent decline.
  declinePercent <-
    -abundanceChangePercent
  
  # Reverse the confidence-limit order when converting from change to decline.
  declineLower <-
    -abundanceChangeUpper
  
  declineUpper <-
    -abundanceChangeLower
  
  
  # ---------------------------------------------------------------------------
  # Break-even change in habitat suitability
  # ---------------------------------------------------------------------------
  
  # Extract the habitat, period, and habitat-by-period coefficients.
  betaHabitat <- beta[2]
  betaPeriod <- beta[3]
  betaInteraction <- beta[4]
  
  # Numerator describing the modeled temporal difference in abundance at the
  # specified historic starting condition.
  A <-
    betaPeriod +
    betaInteraction *
    startZ
  
  # Contemporary habitat slope: historic habitat coefficient plus the
  # habitat-by-period interaction.
  B <-
    betaHabitat +
    betaInteraction
  
  # Solve for the increase in habitat suitability, in model SD units, required
  # for predicted contemporary abundance to equal predicted historic abundance.
  breakEvenSD <-
    -A /
    B
  
  # Convert the required habitat increase back to the original suitability
  # scale.
  breakEvenRaw <-
    breakEvenSD *
    localSuitability450SD
  
  
  # ---------------------------------------------------------------------------
  # Uncertainty in the break-even estimate
  # ---------------------------------------------------------------------------
  
  # Gradient of the break-even function with respect to the model coefficients,
  # used to approximate uncertainty with the delta method.
  gradient <- c(
    0,
    A / (B^2),
    -1 / B,
    (A - startZ * B) / (B^2)
  )
  
  # Delta-method standard error for the break-even habitat change.
  breakEvenSE <- sqrt(
    as.numeric(
      t(gradient) %*%
        V %*%
        gradient
    )
  )
  
  # Wald 95% confidence limits for the break-even change in SD units.
  breakEvenLower <-
    breakEvenSD -
    1.96 *
    breakEvenSE
  
  breakEvenUpper <-
    breakEvenSD +
    1.96 *
    breakEvenSE
  
  # Wald z-statistic for the break-even habitat-change estimate.
  breakEvenZ <-
    breakEvenSD /
    breakEvenSE
  
  # Two-sided P-value testing whether the required break-even habitat change
  # differs from zero.
  breakEvenP <-
    2 *
    pnorm(
      -abs(breakEvenZ)
    )
  
  # Convert break-even confidence limits from SD units to the original
  # habitat-suitability scale.
  breakEvenRawLower <-
    breakEvenLower *
    localSuitability450SD
  
  breakEvenRawUpper <-
    breakEvenUpper *
    localSuitability450SD
  
  
  # Return all estimates for the specified starting habitat condition.
  tibble(
    startingPoint = label,
    startingSuitabilityRaw = startRaw,
    startingSuitabilityZ = startZ,
    
    declinePercent = declinePercent,
    declineLower95 = declineLower,
    declineUpper95 = declineUpper,
    declineP = p_noChange,
    
    breakEvenSD = breakEvenSD,
    breakEvenSDLower95 = breakEvenLower,
    breakEvenSDUpper95 = breakEvenUpper,
    breakEvenP = breakEvenP,
    
    breakEvenRaw = breakEvenRaw,
    breakEvenRawLower95 = breakEvenRawLower,
    breakEvenRawUpper95 = breakEvenRawUpper
  )
}


# Calculate the primary temporal and break-even contrasts for all three historic
# starting habitat conditions while retaining full numerical precision.
primaryStartingConditionInference <- bind_rows(
  lapply(
    seq_len(nrow(primaryStartingConditions)),
    function(i) {
      getStartingConditionInference(
        startZ =
          primaryStartingConditions$startZ[i],
        
        startRaw =
          primaryStartingConditions$startRaw[i],
        
        label =
          primaryStartingConditions$startingPoint[i],
        
        beta = primaryBetaForInference,
        V = primaryVForInference
      )
    }
  )
)


# Create a rounded version of the primary results for manuscript reporting.
primaryStartingConditionInferenceReported <-
  primaryStartingConditionInference %>%
  mutate(
    startingSuitabilityRaw =
      round(startingSuitabilityRaw, 3),
    
    declinePercent =
      round(declinePercent, 1),
    
    declineLower95 =
      round(declineLower95, 1),
    
    declineUpper95 =
      round(declineUpper95, 1),
    
    declineP =
      ifelse(
        declineP < 0.001,
        "<0.001",
        sprintf("%.3f", declineP)
      ),
    
    breakEvenSD =
      round(breakEvenSD, 2),
    
    breakEvenSDLower95 =
      round(breakEvenSDLower95, 2),
    
    breakEvenSDUpper95 =
      round(breakEvenSDUpper95, 2),
    
    breakEvenP =
      ifelse(
        breakEvenP < 0.001,
        "<0.001",
        sprintf("%.3f", breakEvenP)
      ),
    
    breakEvenRaw =
      round(breakEvenRaw, 3),
    
    breakEvenRawLower95 =
      round(breakEvenRawLower95, 3),
    
    breakEvenRawUpper95 =
      round(breakEvenRawUpper95, 3)
  )


# Print the full-precision results.
print(
  primaryStartingConditionInference,
  width = Inf
)


# Print the rounded, manuscript-ready results.
print(
  primaryStartingConditionInferenceReported,
  width = Inf
)



# =============================================================================
# 12. INDEPENDENT-2026 SENSITIVITY CONTRAST
# =============================================================================
#
# Repeat the temporal and break-even contrast at the historic mean using the
# independent-2026 sensitivity model. Because 2026 observations were withheld
# from development of the habitat-suitability model, this analysis evaluates
# whether the primary inference is supported by an independent contemporary
# dataset.
# =============================================================================


# Extract abundance-model fixed effects from the retained sensitivity model.
independentBetaForInference <- coef(
  independentHabitatP,
  type = "state",
  fixedOnly = TRUE
)


# Extract the corresponding variance-covariance matrix.
independentVForInference <- vcov(
  independentHabitatP,
  type = "state",
  fixedOnly = TRUE
)


# Calculate the temporal and break-even contrast at mean historic habitat
# suitability using the independent-2026 sensitivity model.
independentHistoricMeanInference <- getStartingConditionInference(
  startZ =
    historicMeanSuitability450_z,
  
  startRaw =
    historicMeanSuitability450,
  
  label =
    "Historic mean",
  
  beta =
    independentBetaForInference,
  
  V =
    independentVForInference
)


# Print the independent-2026 sensitivity results.
print(
  independentHistoricMeanInference,
  width = Inf
)