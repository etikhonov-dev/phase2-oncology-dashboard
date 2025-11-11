# Waterfall Plot Module
# Displays best % change from baseline in tumor size (RECIST criteria)

library(shiny)
library(ggplot2)
library(plotly)
library(dplyr)

waterfallUI <- function(id) {
  ns <- NS(id)

  tagList(
    fluidRow(
      column(
        width = 12,
        h4("Tumor Response Waterfall Plot"),
        p(class = "text-muted", "Best % change from baseline in target lesion measurements (RECIST 1.1)")
      )
    ),
    fluidRow(
      column(
        width = 3,
        selectInput(
          ns("sort_by"),
          "Sort By",
          choices = c(
            "% Change" = "change",
            "Treatment Duration" = "duration",
            "Biomarker Status" = "biomarker"
          ),
          selected = "change"
        )
      ),
      column(
        width = 3,
        checkboxGroupInput(
          ns("show_markers"),
          "Show Markers",
          choices = c(
            "Ongoing Treatment" = "ongoing",
            "Biomarker Status" = "biomarker"
          ),
          selected = c("ongoing", "biomarker")
        )
      ),
      column(
        width = 3,
        selectInput(
          ns("color_by"),
          "Color By",
          choices = c(
            "Response Category" = "response",
            "Biomarker Status" = "biomarker"
          ),
          selected = "response"
        )
      ),
      column(
        width = 3,
        div(
          style = "margin-top: 25px;",
          actionButton(ns("export_plot"), "Export Plot", class = "btn-sm btn-outline-primary")
        )
      )
    ),
    br(),
    fluidRow(
      column(
        width = 12,
        plotly::plotlyOutput(ns("waterfall_plot"), height = "600px")
      )
    ),
    br(),
    fluidRow(
      column(
        width = 12,
        div(
          class = "alert alert-info",
          strong("Legend:"),
          tags$ul(
            tags$li(strong("PR threshold:"), "≥30% decrease (blue dashed line)"),
            tags$li(strong("PD threshold:"), "≥20% increase (red dashed line)"),
            tags$li(strong("Response Categories:"), "CR=Complete Response, PR=Partial Response, SD=Stable Disease, PD=Progressive Disease"),
            tags$li(strong("Arrow symbol (↑):"), "Patient still on treatment (ongoing)")
          )
        )
      )
    )
  )
}

waterfallServer <- function(id, oncology_data) {
  moduleServer(id, function(input, output, session) {

    # Prepare waterfall plot data
    plot_data <- reactive({
      data <- oncology_data %>%
        mutate(
          patient_display = paste0("PT-", row_number()),
          ongoing_label = ifelse(ONGOING, " ↑", ""),
          biomarker_shape = ifelse(BIOMARKER == "Positive", "●", "○"),
          tooltip_text = paste0(
            "Patient: ", USUBJID, "\n",
            "Best % Change: ", round(BEST_CHANGE_PCT, 1), "%\n",
            "Response: ", RESPONSE, "\n",
            "Duration: ", TREATMENT_DURATION, " weeks\n",
            "Biomarker: ", BIOMARKER, "\n",
            "Ongoing: ", ifelse(ONGOING, "Yes", "No")
          )
        )

      # Sort based on user selection
      if (input$sort_by == "change") {
        data <- data %>% arrange(BEST_CHANGE_PCT)
      } else if (input$sort_by == "duration") {
        data <- data %>% arrange(desc(TREATMENT_DURATION))
      } else if (input$sort_by == "biomarker") {
        data <- data %>% arrange(BIOMARKER, BEST_CHANGE_PCT)
      }

      # Add position for x-axis
      data <- data %>% mutate(position = row_number())

      return(data)
    })

    # Generate waterfall plot
    output$waterfall_plot <- plotly::renderPlotly({
      data <- plot_data()

      # Color palette based on selection
      if (input$color_by == "response") {
        data <- data %>%
          mutate(color_var = RESPONSE)
        color_palette <- c(
          "CR" = "#08519c",   # Dark blue
          "PR" = "#6baed6",   # Light blue
          "SD" = "#bdbdbd",   # Gray
          "PD" = "#d62728"    # Red
        )
        legend_title <- "Response"
      } else {
        data <- data %>%
          mutate(color_var = BIOMARKER)
        color_palette <- c(
          "Positive" = "#2ca02c",  # Green
          "Negative" = "#ff7f0e"   # Orange
        )
        legend_title <- "Biomarker"
      }

      # Base plot
      p <- ggplot(data, aes(
        x = position,
        y = BEST_CHANGE_PCT,
        fill = color_var,
        text = tooltip_text
      )) +
        geom_bar(stat = "identity", width = 0.8, alpha = 0.9) +
        scale_fill_manual(values = color_palette, name = legend_title) +
        geom_hline(yintercept = -30, linetype = "dashed", color = "#08519c", size = 1) +
        geom_hline(yintercept = 20, linetype = "dashed", color = "#d62728", size = 1) +
        geom_hline(yintercept = 0, color = "black", size = 0.5) +
        annotate("text", x = 5, y = -35, label = "PR threshold (-30%)",
                 hjust = 0, size = 3.5, color = "#08519c", fontface = "bold") +
        annotate("text", x = 5, y = 25, label = "PD threshold (+20%)",
                 hjust = 0, size = 3.5, color = "#d62728", fontface = "bold") +
        labs(
          title = "Tumor Response Waterfall Plot",
          subtitle = paste0("N = ", nrow(data), " patients | ORR = ",
                           round(sum(data$RESPONSE %in% c("CR", "PR")) / nrow(data) * 100, 1), "%"),
          x = "Patient (sorted by % change)",
          y = "Best % Change from Baseline"
        ) +
        theme_minimal() +
        theme(
          plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
          plot.subtitle = element_text(hjust = 0.5, size = 11),
          axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          panel.grid.major.x = element_blank(),
          panel.grid.minor.x = element_blank(),
          legend.position = "right"
        )

      # Convert to plotly for interactivity
      ggplotly(p, tooltip = "text") %>%
        layout(
          hovermode = "closest",
          margin = list(t = 80)
        )
    })

    # Export functionality
    observeEvent(input$export_plot, {
      showNotification("Waterfall plot would be exported as PNG/PDF", type = "message", duration = 3)
    })
  })
}
