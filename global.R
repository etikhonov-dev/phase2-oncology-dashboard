# Global setup for Phase 2 Oncology Trial Application
# Load libraries and generate simulated data

# Core Shiny libraries
library(shiny)
library(bslib)

# Data manipulation
library(dplyr)
library(tibble)
library(tidyr)

# Visualization
library(ggplot2)
library(plotly)

# Survival analysis
library(survival)
library(survminer)

# Statistics
library(binom)

# Load utility functions
source("utils/oncology_data_sim.R")
source("utils/stats_utils.R")

# Load modules
source("modules/waterfall_module.R")
source("modules/kaplan_meier_module.R")
source("modules/forest_plot_module.R")
source("modules/sample_size_module.R")

# Generate simulated oncology trial data
set.seed(42)
oncology_data <- generate_oncology_data(n_patients = 80)

# Print data summary for verification
cat("Phase 2 Oncology Data Loaded\n")
cat(sprintf("N = %d patients\n", nrow(oncology_data)))
cat(sprintf("ORR = %.1f%%\n",
            sum(oncology_data$RESPONSE %in% c("CR", "PR")) / nrow(oncology_data) * 100))
cat(sprintf("DCR = %.1f%%\n",
            sum(oncology_data$RESPONSE %in% c("CR", "PR", "SD")) / nrow(oncology_data) * 100))
cat(sprintf("Median PFS = %.1f months\n", median(oncology_data$PFS_MONTHS)))
cat(sprintf("Median OS = %.1f months\n", median(oncology_data$OS_MONTHS)))
