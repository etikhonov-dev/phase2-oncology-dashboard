# Phase 2 Oncology Trial Response Analysis Application
# Interactive visualization and decision tool for single-arm oncology trials

# Load global setup
source("global.R")

# UI
ui <- page_navbar(
  title = "Phase 2 Oncology Response Analyzer",
  id = "main_navbar",
  theme = bs_theme(
    version = 5,
    bootswatch = "flatly",
    primary = "#2C3E50",
    success = "#27ae60",
    danger = "#e74c3c",
    info = "#3498db"
  ),
  bg = "#2C3E50",
  inverse = TRUE,

  # Include custom CSS
  tags$head(
    tags$link(rel = "stylesheet", type = "text/css", href = "oncology.css")
  ),

  # Overview Dashboard
  nav_panel(
    title = "Dashboard",
    icon = icon("th-large"),
    value = "dashboard",

    # Summary cards
    layout_columns(
      col_widths = c(3, 3, 3, 3),
      value_box(
        title = "Total Patients",
        value = nrow(oncology_data),
        showcase = icon("users"),
        theme = "primary"
      ),
      value_box(
        title = "Overall Response Rate",
        value = paste0(
          round(sum(oncology_data$RESPONSE %in% c("CR", "PR")) / nrow(oncology_data) * 100, 1),
          "%"
        ),
        showcase = icon("chart-line"),
        theme = "success"
      ),
      value_box(
        title = "Disease Control Rate",
        value = paste0(
          round(sum(oncology_data$RESPONSE %in% c("CR", "PR", "SD")) / nrow(oncology_data) * 100, 1),
          "%"
        ),
        showcase = icon("shield-alt"),
        theme = "info"
      ),
      value_box(
        title = "Median PFS",
        value = paste0(round(median(oncology_data$PFS_MONTHS), 1), " mo"),
        showcase = icon("clock"),
        theme = "warning"
      )
    ),

    br(),

    # Tabbed interface for main visualizations
    navset_card_tab(
      id = "dashboard_tabs",
      height = "800px",

      nav_panel(
        title = "Waterfall Plot",
        icon = icon("chart-bar"),
        waterfallUI("waterfall")
      ),

      nav_panel(
        title = "Kaplan-Meier",
        icon = icon("heartbeat"),
        kaplanMeierUI("km")
      ),

      nav_panel(
        title = "Forest Plot",
        icon = icon("sitemap"),
        forestPlotUI("forest")
      ),

      nav_panel(
        title = "Sample Size Calculator",
        icon = icon("calculator"),
        sampleSizeUI("sample_size_dash")
      )
    )
  ),

  # Waterfall Plot Tab
  nav_panel(
    title = "Waterfall Plot",
    icon = icon("chart-bar"),
    value = "waterfall",

    div(
      class = "container-fluid",
      style = "padding: 20px;",
      waterfallUI("waterfall_full")
    )
  ),

  # Survival Analysis Tab
  nav_panel(
    title = "Survival Analysis",
    icon = icon("heartbeat"),
    value = "survival",

    div(
      class = "container-fluid",
      style = "padding: 20px;",
      kaplanMeierUI("km_full")
    )
  ),

  # Forest Plot Tab
  nav_panel(
    title = "Subgroup Analysis",
    icon = icon("sitemap"),
    value = "forest",

    div(
      class = "container-fluid",
      style = "padding: 20px;",
      forestPlotUI("forest_full")
    )
  ),

  # Sample Size Calculator Tab
  nav_panel(
    title = "Sample Size & Decision",
    icon = icon("calculator"),
    value = "calculator",

    div(
      class = "container-fluid",
      style = "padding: 20px; max-width: 1200px;",
      card(
        card_header(
          h3(icon("calculator"), " Phase 2 Trial Planning & Decision Tool")
        ),
        card_body(
          sampleSizeUI("sample_size")
        )
      )
    )
  ),

  # About Tab
  nav_panel(
    title = "About",
    icon = icon("info-circle"),
    value = "about",

    div(
      class = "container-fluid",
      style = "padding: 40px; max-width: 900px;",
      card(
        card_header(h3("About This Application")),
        card_body(
          h4("Phase 2 Oncology Response Analyzer"),
          p("Version 1.0.0"),
          hr(),

          h5("Purpose"),
          p("This application demonstrates advanced visualization and statistical decision-making tools for Phase 2 single-arm oncology trials. It is designed to support:"),
          tags$ul(
            tags$li(strong("Tumor response assessment:"), "Waterfall plots following RECIST 1.1 criteria"),
            tags$li(strong("Survival analysis:"), "Kaplan-Meier curves for PFS and OS with subgroup stratification"),
            tags$li(strong("Subgroup exploration:"), "Forest plots for ORR/DCR by patient characteristics"),
            tags$li(strong("Trial planning:"), "Sample size calculations using exact binomial tests"),
            tags$li(strong("Go/No-Go decisions:"), "Interactive tool for Phase 2 to Phase 3 transition decisions")
          ),

          hr(),

          h5("Statistical Methods"),
          tags$ul(
            tags$li(strong("Response Rate CI:"), "Wilson score confidence intervals"),
            tags$li(strong("Hypothesis Testing:"), "Exact binomial test for single proportion"),
            tags$li(strong("Sample Size:"), "Exact binomial-based calculations with specified α and power"),
            tags$li(strong("Survival Analysis:"), "Kaplan-Meier estimator with log-rank tests"),
            tags$li(strong("Optional:"), "Simon's two-stage design for early futility stopping")
          ),

          hr(),

          h5("Technology Stack"),
          p("Built with R Shiny, survival, survminer, binom, ggplot2, plotly, and Bootstrap 5."),

          hr(),

          h5("Data"),
          p("The application uses simulated data for demonstration purposes. Data mimics realistic Phase 2 oncology trials with:"),
          tags$ul(
            tags$li("RECIST 1.1 response categories (CR, PR, SD, PD)"),
            tags$li("Patient demographics and baseline characteristics"),
            tags$li("Biomarker status (positive/negative)"),
            tags$li("Progression-free survival (PFS) and overall survival (OS) times"),
            tags$li("Treatment duration and ongoing treatment indicators")
          ),

          hr(),

          h5("Use Cases for Interviews"),
          p("This application showcases:"),
          tags$ul(
            tags$li("Domain expertise in oncology clinical trials and RECIST criteria"),
            tags$li("Statistical rigor in trial design and hypothesis testing"),
            tags$li("Interactive decision support tools for real-world trial management"),
            tags$li("Production-ready modular Shiny architecture"),
            tags$li("Professional-quality data visualization for regulatory submissions")
          )
        )
      )
    )
  )
)

# Server
server <- function(input, output, session) {

  # Dashboard modules
  waterfallServer("waterfall", oncology_data)
  kaplanMeierServer("km", oncology_data)
  forestPlotServer("forest", oncology_data)
  sampleSizeServer("sample_size_dash", oncology_data)

  # Full-page modules
  waterfallServer("waterfall_full", oncology_data)
  kaplanMeierServer("km_full", oncology_data)
  forestPlotServer("forest_full", oncology_data)
  sampleSizeServer("sample_size", oncology_data)
}

# Run the application
shinyApp(ui = ui, server = server)
