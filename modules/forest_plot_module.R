# Forest Plot Module
# Subgroup analysis for ORR or hazard ratios

library(shiny)
library(ggplot2)
library(dplyr)
library(binom)
library(survival)

forestPlotUI <- function(id) {
  ns <- NS(id)

  tagList(
    fluidRow(
      column(
        width = 12,
        h4("Forest Plot - Subgroup Analysis"),
        p(class = "text-muted", "Overall Response Rate (ORR) by patient subgroups with 95% confidence intervals")
      )
    ),
    fluidRow(
      column(
        width = 4,
        selectInput(
          ns("outcome_type"),
          "Outcome Measure",
          choices = c(
            "Overall Response Rate (ORR)" = "ORR",
            "Disease Control Rate (DCR)" = "DCR"
          ),
          selected = "ORR"
        )
      ),
      column(
        width = 4,
        checkboxGroupInput(
          ns("subgroups"),
          "Include Subgroups",
          choices = c(
            "Age" = "AGE_GROUP",
            "Sex" = "SEX",
            "Biomarker" = "BIOMARKER",
            "Baseline Tumor Burden" = "BASELINE_TUMOR_GROUP",
            "ECOG Status" = "ECOG"
          ),
          selected = c("BIOMARKER", "SEX")
        )
      ),
      column(
        width = 4,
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
        uiOutput(ns("forest_plot_container"))
      )
    )
  )
}

forestPlotServer <- function(id, oncology_data) {
  moduleServer(id, function(input, output, session) {

    # Dynamic height for forest plot
    output$forest_plot_container <- renderUI({
      forest_data <- calculate_outcome_by_subgroup(oncology_data, input$outcome_type)
      n_rows <- nrow(forest_data)
      plot_height <- max(400, min(800, n_rows * 50 + 150))  # 50px per row, min 400, max 800

      plotOutput(session$ns("forest_plot"), height = paste0(plot_height, "px"))
    })

    # Calculate ORR or DCR for each subgroup
    calculate_outcome_by_subgroup <- function(data, outcome_type) {
      # Define responders based on outcome type
      if (outcome_type == "ORR") {
        data <- data %>%
          mutate(is_responder = RESPONSE %in% c("CR", "PR"))
        outcome_label <- "ORR"
      } else {
        data <- data %>%
          mutate(is_responder = RESPONSE %in% c("CR", "PR", "SD"))
        outcome_label <- "DCR"
      }

      # Overall rate
      overall <- data %>%
        summarise(
          subgroup = "Overall",
          category = "",
          n = n(),
          responders = sum(is_responder),
          rate = responders / n
        ) %>%
        mutate(
          ci = list(binom.confint(responders, n, method = "wilson")),
          lower = sapply(ci, function(x) x$lower),
          upper = sapply(ci, function(x) x$upper)
        ) %>%
        select(-ci)

      # Subgroup-specific rates
      subgroup_results <- list()

      if ("AGE_GROUP" %in% input$subgroups) {
        age_results <- data %>%
          group_by(AGE_GROUP) %>%
          summarise(
            subgroup = "Age",
            category = AGE_GROUP,
            n = n(),
            responders = sum(is_responder),
            rate = responders / n,
            .groups = "drop"
          ) %>%
          rowwise() %>%
          mutate(
            ci = list(binom.confint(responders, n, method = "wilson")),
            lower = ci$lower,
            upper = ci$upper
          ) %>%
          select(-ci)
        subgroup_results <- c(subgroup_results, list(age_results))
      }

      if ("SEX" %in% input$subgroups) {
        sex_results <- data %>%
          group_by(SEX) %>%
          summarise(
            subgroup = "Sex",
            category = SEX,
            n = n(),
            responders = sum(is_responder),
            rate = responders / n,
            .groups = "drop"
          ) %>%
          rowwise() %>%
          mutate(
            ci = list(binom.confint(responders, n, method = "wilson")),
            lower = ci$lower,
            upper = ci$upper
          ) %>%
          select(-ci)
        subgroup_results <- c(subgroup_results, list(sex_results))
      }

      if ("BIOMARKER" %in% input$subgroups) {
        biomarker_results <- data %>%
          group_by(BIOMARKER) %>%
          summarise(
            subgroup = "Biomarker",
            category = BIOMARKER,
            n = n(),
            responders = sum(is_responder),
            rate = responders / n,
            .groups = "drop"
          ) %>%
          rowwise() %>%
          mutate(
            ci = list(binom.confint(responders, n, method = "wilson")),
            lower = ci$lower,
            upper = ci$upper
          ) %>%
          select(-ci)
        subgroup_results <- c(subgroup_results, list(biomarker_results))
      }

      if ("BASELINE_TUMOR_GROUP" %in% input$subgroups) {
        tumor_results <- data %>%
          group_by(BASELINE_TUMOR_GROUP) %>%
          summarise(
            subgroup = "Baseline Tumor",
            category = BASELINE_TUMOR_GROUP,
            n = n(),
            responders = sum(is_responder),
            rate = responders / n,
            .groups = "drop"
          ) %>%
          rowwise() %>%
          mutate(
            ci = list(binom.confint(responders, n, method = "wilson")),
            lower = ci$lower,
            upper = ci$upper
          ) %>%
          select(-ci)
        subgroup_results <- c(subgroup_results, list(tumor_results))
      }

      if ("ECOG" %in% input$subgroups) {
        ecog_results <- data %>%
          group_by(ECOG) %>%
          summarise(
            subgroup = "ECOG Status",
            category = as.character(ECOG),
            n = n(),
            responders = sum(is_responder),
            rate = responders / n,
            .groups = "drop"
          ) %>%
          rowwise() %>%
          mutate(
            ci = list(binom.confint(responders, n, method = "wilson")),
            lower = ci$lower,
            upper = ci$upper
          ) %>%
          select(-ci)
        subgroup_results <- c(subgroup_results, list(ecog_results))
      }

      # Combine all results
      if (length(subgroup_results) > 0) {
        all_subgroups <- bind_rows(subgroup_results)
        combined <- bind_rows(overall, all_subgroups)
      } else {
        combined <- overall
      }

      # Add display label
      combined <- combined %>%
        mutate(
          display_label = ifelse(
            subgroup == "Overall",
            "Overall",
            paste0("  ", category)
          ),
          position = rev(row_number())  # Reverse for plotting
        )

      return(combined)
    }

    # Generate forest plot
    output$forest_plot <- renderPlot({
      forest_data <- calculate_outcome_by_subgroup(oncology_data, input$outcome_type)

      outcome_label <- ifelse(input$outcome_type == "ORR",
                              "Overall Response Rate",
                              "Disease Control Rate")

      # Calculate dynamic height based on number of rows
      n_rows <- nrow(forest_data)
      row_height <- 40  # pixels per row

      # Create forest plot with improved spacing
      p <- ggplot(forest_data, aes(y = position, x = rate)) +
        # Point estimates (squares sized by n)
        geom_point(aes(size = n), shape = 15, color = "#2C3E50") +
        # Confidence intervals
        geom_errorbarh(
          aes(xmin = lower, xmax = upper),
          height = 0.4,
          color = "#2C3E50",
          size = 1
        ) +
        # Vertical line at overall rate for reference
        geom_vline(
          xintercept = forest_data$rate[forest_data$subgroup == "Overall"],
          linetype = "dashed",
          color = "#e74c3c",
          size = 1
        ) +
        # Y-axis labels with better spacing
        scale_y_continuous(
          breaks = forest_data$position,
          labels = forest_data$display_label,
          expand = c(0.05, 0.05)
        ) +
        scale_x_continuous(
          labels = scales::percent_format(),
          limits = c(0, 1),
          expand = c(0.05, 0.05)
        ) +
        scale_size_continuous(range = c(5, 12), guide = "none") +
        labs(
          title = paste("Forest Plot:", outcome_label, "by Subgroup"),
          subtitle = "Point estimates with 95% Wilson confidence intervals",
          x = paste(outcome_label, "(%)"),
          y = ""
        ) +
        theme_minimal() +
        theme(
          plot.title = element_text(hjust = 0.5, face = "bold", size = 15),
          plot.subtitle = element_text(hjust = 0.5, size = 11, color = "gray40"),
          axis.text.y = element_text(size = 12, hjust = 0, face = "bold"),
          axis.text.x = element_text(size = 11),
          panel.grid.major.y = element_blank(),
          panel.grid.minor = element_blank(),
          panel.grid.major.x = element_line(color = "gray90"),
          axis.ticks.y = element_blank(),
          plot.margin = margin(10, 10, 10, 10)
        ) +
        # Add annotations for n and rate with better positioning
        geom_text(
          aes(
            x = 0.98,
            label = sprintf("n=%d  %.1f%% (%.1f-%.1f)",
                           n, rate * 100, lower * 100, upper * 100)
          ),
          hjust = 1,
          size = 3.8,
          fontface = "plain",
          color = "gray30"
        )

      # Highlight overall row
      p <- p + annotate(
        "rect",
        xmin = -Inf, xmax = Inf,
        ymin = max(forest_data$position) - 0.5,
        ymax = max(forest_data$position) + 0.5,
        alpha = 0.1,
        fill = "#3498db"
      )

      return(p)
    })

    # Export functionality
    observeEvent(input$export_plot, {
      showNotification("Forest plot would be exported as PNG/PDF", type = "message", duration = 3)
    })
  })
}
