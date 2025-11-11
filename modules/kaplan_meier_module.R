# Kaplan-Meier Survival Plot Module
# Displays PFS and OS curves with risk tables

library(shiny)
library(survival)
library(ggplot2)
library(dplyr)
library(gridExtra)
library(RColorBrewer)

kaplanMeierUI <- function(id) {
  ns <- NS(id)

  tagList(
    fluidRow(
      column(
        width = 12,
        h4("Kaplan-Meier Survival Analysis"),
        p(class = "text-muted", "Time-to-event analysis for progression-free and overall survival")
      )
    ),
    fluidRow(
      column(
        width = 3,
        selectInput(
          ns("endpoint"),
          "Endpoint",
          choices = c(
            "Progression-Free Survival (PFS)" = "PFS",
            "Overall Survival (OS)" = "OS",
            "Both (Side-by-Side)" = "BOTH"
          ),
          selected = "PFS"
        )
      ),
      column(
        width = 3,
        selectInput(
          ns("stratify_by"),
          "Stratify By",
          choices = c(
            "None" = "none",
            "Response Category" = "RESPONSE",
            "Biomarker Status" = "BIOMARKER",
            "Age Group" = "AGE_GROUP",
            "Sex" = "SEX"
          ),
          selected = "RESPONSE"
        )
      ),
      column(
        width = 3,
        checkboxInput(
          ns("show_risk_table"),
          "Show Risk Table",
          value = TRUE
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
        conditionalPanel(
          condition = "input.endpoint != 'BOTH'",
          ns = ns,
          plotOutput(ns("km_plot_single"), height = "600px")
        ),
        conditionalPanel(
          condition = "input.endpoint == 'BOTH'",
          ns = ns,
          fluidRow(
            column(
              width = 6,
              plotOutput(ns("km_plot_pfs"), height = "600px")
            ),
            column(
              width = 6,
              plotOutput(ns("km_plot_os"), height = "600px")
            )
          )
        )
      )
    ),
    br(),
    fluidRow(
      column(
        width = 12,
        div(
          class = "alert alert-info",
          h5("Summary Statistics"),
          tableOutput(ns("survival_summary"))
        )
      )
    )
  )
}

kaplanMeierServer <- function(id, oncology_data) {
  moduleServer(id, function(input, output, session) {

    # Generate KM plot using ggplot2 directly
    generate_km_plot <- function(input_data, endpoint_type, stratify, show_risk) {
      # Select time and event columns
      if (endpoint_type == "PFS") {
        time_var <- "PFS_MONTHS"
        event_var <- "PFS_EVENT"
        title <- "Progression-Free Survival"
        ylab <- "PFS Probability"
      } else {
        time_var <- "OS_MONTHS"
        event_var <- "OS_EVENT"
        title <- "Overall Survival"
        ylab <- "OS Probability"
      }

      # Create survival object
      if (stratify == "none") {
        surv_formula <- as.formula(paste0("Surv(", time_var, ", ", event_var, ") ~ 1"))
        fit <- survfit(surv_formula, data = input_data)
        show_strata <- FALSE
      } else {
        surv_formula <- as.formula(paste0("Surv(", time_var, ", ", event_var, ") ~ ", stratify))
        fit <- survfit(surv_formula, data = input_data)
        show_strata <- TRUE
      }

      # Determine palette
      if (stratify == "RESPONSE") {
        plot_colors <- c("CR" = "#08519c", "PR" = "#6baed6", "SD" = "#bdbdbd", "PD" = "#d62728")
      } else if (stratify == "BIOMARKER") {
        plot_colors <- c("Positive" = "#2ca02c", "Negative" = "#ff7f0e")
      } else {
        plot_colors <- RColorBrewer::brewer.pal(8, "Dark2")
      }

      # Extract survival data for plotting
      surv_summary <- summary(fit, times = seq(0, max(fit$time), by = 0.5))

      if (show_strata) {
        # Multiple strata
        plot_data <- data.frame(
          time = surv_summary$time,
          surv = surv_summary$surv,
          lower = surv_summary$lower,
          upper = surv_summary$upper,
          strata = surv_summary$strata
        )
        # Clean strata names
        plot_data$strata <- gsub(paste0(stratify, "="), "", plot_data$strata)

        # Calculate p-value for log-rank test
        logrank_test <- survdiff(surv_formula, data = input_data)
        pval <- 1 - pchisq(logrank_test$chisq, length(logrank_test$n) - 1)
        pval_text <- sprintf("Log-rank p = %.4f", pval)

      } else {
        # Single strata
        plot_data <- data.frame(
          time = surv_summary$time,
          surv = surv_summary$surv,
          lower = surv_summary$lower,
          upper = surv_summary$upper,
          strata = "All"
        )
      }

      # Create the main survival plot
      p <- ggplot(plot_data, aes(x = time, y = surv, color = strata, fill = strata)) +
        geom_step(size = 1) +
        scale_y_continuous(limits = c(0, 1), labels = scales::percent_format()) +
        scale_x_continuous(expand = c(0.02, 0)) +
        labs(
          title = title,
          x = "Time (Months)",
          y = ylab,
          color = if (show_strata) stratify else NULL,
          fill = if (show_strata) stratify else NULL
        ) +
        theme_minimal() +
        theme(
          plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
          axis.title = element_text(size = 12),
          axis.text = element_text(size = 10),
          legend.position = "bottom",
          panel.grid.minor = element_blank()
        )

      # Add confidence intervals for unstratified
      if (!show_strata) {
        p <- p + geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, color = NA)
      }

      # Add p-value annotation for stratified
      if (show_strata) {
        p <- p + annotate("text", x = max(plot_data$time) * 0.7, y = 0.1,
                         label = pval_text, size = 4, hjust = 0)
      }

      # Apply color palette
      if (show_strata) {
        p <- p + scale_color_manual(values = plot_colors) +
                 scale_fill_manual(values = plot_colors)
      } else {
        p <- p + scale_color_manual(values = "#2C3E50") +
                 scale_fill_manual(values = "#2C3E50")
      }

      # Add risk table if requested
      if (show_risk) {
        # Create risk table data
        risk_times <- seq(0, max(fit$time), by = 6)
        risk_summary <- summary(fit, times = risk_times, extend = TRUE)

        if (show_strata) {
          risk_data <- data.frame(
            time = risk_summary$time,
            n.risk = risk_summary$n.risk,
            strata = risk_summary$strata
          )
          risk_data$strata <- gsub(paste0(stratify, "="), "", risk_data$strata)

          # Create risk table plot
          risk_plot <- ggplot(risk_data, aes(x = time, y = strata, label = n.risk)) +
            geom_text(size = 3.5) +
            scale_x_continuous(limits = c(0, max(plot_data$time)), expand = c(0.02, 0)) +
            labs(x = NULL, y = NULL) +
            theme_minimal() +
            theme(
              axis.text.x = element_blank(),
              axis.ticks = element_blank(),
              panel.grid = element_blank(),
              plot.margin = margin(0, 0, 0, 0)
            )
        } else {
          risk_data <- data.frame(
            time = risk_summary$time,
            n.risk = risk_summary$n.risk,
            strata = "All"
          )

          risk_plot <- ggplot(risk_data, aes(x = time, y = strata, label = n.risk)) +
            geom_text(size = 3.5) +
            scale_x_continuous(limits = c(0, max(plot_data$time)), expand = c(0.02, 0)) +
            labs(x = NULL, y = NULL) +
            theme_minimal() +
            theme(
              axis.text.x = element_blank(),
              axis.ticks = element_blank(),
              panel.grid = element_blank(),
              plot.margin = margin(0, 0, 0, 0)
            )
        }

        # Combine plots using gridExtra
        combined_plot <- gridExtra::grid.arrange(
          p, risk_plot,
          ncol = 1,
          heights = c(3, 0.75)
        )

        return(combined_plot)
      } else {
        return(p)
      }
    }

    # Render single KM plot
    output$km_plot_single <- renderPlot({
      req(input$endpoint, input$stratify_by, input$show_risk_table)
      generate_km_plot(oncology_data, input$endpoint, input$stratify_by, input$show_risk_table)
    })

    # Render PFS plot for side-by-side view
    output$km_plot_pfs <- renderPlot({
      req(input$stratify_by, input$show_risk_table)
      generate_km_plot(oncology_data, "PFS", input$stratify_by, input$show_risk_table)
    })

    # Render OS plot for side-by-side view
    output$km_plot_os <- renderPlot({
      req(input$stratify_by, input$show_risk_table)
      generate_km_plot(oncology_data, "OS", input$stratify_by, input$show_risk_table)
    })

    # Summary statistics table
    output$survival_summary <- renderTable({
      endpoint_time <- if (input$endpoint %in% c("PFS", "BOTH")) "PFS_MONTHS" else "OS_MONTHS"
      endpoint_event <- if (input$endpoint %in% c("PFS", "BOTH")) "PFS_EVENT" else "OS_EVENT"
      endpoint_label <- if (input$endpoint %in% c("PFS", "BOTH")) "PFS" else "OS"

      if (input$stratify_by == "none") {
        surv_formula <- as.formula(paste0("Surv(", endpoint_time, ", ", endpoint_event, ") ~ 1"))
        fit <- survfit(surv_formula, data = oncology_data)

        summary_df <- data.frame(
          Endpoint = endpoint_label,
          Strata = "All Patients",
          N = fit$n,
          Events = fit$n - sum(fit$n.censor),
          `Median (95% CI)` = sprintf(
            "%.1f (%.1f - %.1f)",
            summary(fit)$table["median"],
            summary(fit)$table["0.95LCL"],
            summary(fit)$table["0.95UCL"]
          ),
          check.names = FALSE
        )
      } else {
        surv_formula <- as.formula(paste0("Surv(", endpoint_time, ", ", endpoint_event, ") ~ ", input$stratify_by))
        fit <- survfit(surv_formula, data = oncology_data)

        strata_names <- gsub(paste0(input$stratify_by, "="), "", names(fit$strata))
        summary_df <- data.frame(
          Endpoint = endpoint_label,
          Strata = strata_names,
          N = fit$n,
          Events = sapply(1:length(fit$strata), function(i) {
            fit$n[i] - sum(fit$n.censor[names(fit$n.censor) == names(fit$strata)[i]])
          }),
          `Median (95% CI)` = sapply(1:length(fit$strata), function(i) {
            med <- summary(fit)$table[i, "median"]
            lcl <- summary(fit)$table[i, "0.95LCL"]
            ucl <- summary(fit)$table[i, "0.95UCL"]
            sprintf("%.1f (%.1f - %.1f)", med, lcl, ucl)
          }),
          check.names = FALSE
        )

        # Add log-rank test p-value
        logrank_test <- survdiff(surv_formula, data = oncology_data)
        p_value <- 1 - pchisq(logrank_test$chisq, length(logrank_test$n) - 1)

        summary_df <- rbind(
          summary_df,
          data.frame(
            Endpoint = "",
            Strata = sprintf("Log-rank p-value: %.4f", p_value),
            N = "",
            Events = "",
            `Median (95% CI)` = "",
            check.names = FALSE
          )
        )
      }

      return(summary_df)
    }, striped = TRUE, hover = TRUE, bordered = TRUE)

    # Export functionality
    observeEvent(input$export_plot, {
      showNotification("Kaplan-Meier plot would be exported as PNG/PDF", type = "message", duration = 3)
    })
  })
}
