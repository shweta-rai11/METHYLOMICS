#!/usr/bin/env Rscript
# 04_feature_selection_noMHC.R -- MHC-free sensitivity panels: identical
# LASSO / RF / SVM-RFE design as 01_feature_selection.R, run on
# FS_input_{sex}_noMHC.csv (extended-MHC CpGs removed before selection) with
# the SAME saved train/internal-test split. Outputs carry a _noMHC suffix.
VARIANT <- "noMHC"
source(file.path(Sys.getenv("METH_ROOT", getwd()), "09a_FEATURE_SELECTION_LASSO_RF_SVMRFE", "SCRIPT", "01_feature_selection.R"))
