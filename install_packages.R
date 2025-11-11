# Installation script for Phase 2 Oncology Response Analyzer
# Run this script before launching the application for the first time

cat("Installing required R packages for Oncology Response Analyzer...\n\n")

# List of required packages
required_packages <- c(
  "shiny",        # Web application framework
  "bslib",        # Bootstrap 5 themes
  "dplyr",        # Data manipulation
  "tibble",       # Modern data frames
  "tidyr",        # Data tidying
  "ggplot2",      # Static plots
  "plotly",       # Interactive plots
  "survival",     # Survival analysis
  "survminer",    # Enhanced survival plots
  "binom"         # Binomial confidence intervals
)

# Check which packages are already installed
installed <- installed.packages()[, "Package"]
to_install <- required_packages[!required_packages %in% installed]

# Install missing packages
if (length(to_install) > 0) {
  cat("Installing missing packages:", paste(to_install, collapse = ", "), "\n\n")
  install.packages(to_install, dependencies = TRUE)
} else {
  cat("All required packages are already installed!\n\n")
}

# Verify installation
cat("\nVerifying installation...\n")
success <- TRUE
for (pkg in required_packages) {
  if (require(pkg, character.only = TRUE, quietly = TRUE)) {
    cat("✓", pkg, "\n")
  } else {
    cat("✗", pkg, "- FAILED TO LOAD\n")
    success <- FALSE
  }
}

if (success) {
  cat("\n✓ All packages installed and loaded successfully!\n")
  cat("You can now run the application with: shiny::runApp()\n")
} else {
  cat("\n✗ Some packages failed to load. Please check error messages above.\n")
}
