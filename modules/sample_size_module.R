# Sample Size Calculator Module
# Interactive tool for Phase 2 trial planning and go/no-go decisions

library(shiny)
library(ggplot2)
library(dplyr)
library(bslib)

sampleSizeUI <- function(id) {
  ns <- NS(id)

  tagList(
    h4("Sample Size & Decision Tool"),
    p(class = "text-muted", "Calculate required sample size and evaluate go/no-go decisions for Phase 2 trials"),

    hr(),

    # Sample size calculation section
    h5(icon("calculator"), " Sample Size Calculation"),
    fluidRow(
      column(
        width = 6,
        sliderInput(
          ns("p0"),
          "Null Hypothesis Response Rate (p0) - Uninteresting",
          min = 0.05,
          max = 0.50,
          value = 0.20,
          step = 0.01,
          post = "%"
        )
      ),
      column(
        width = 6,
        sliderInput(
          ns("p1"),
          "Alternative Response Rate (p1) - Target",
          min = 0.15,
          max = 0.80,
          value = 0.40,
          step = 0.01,
          post = "%"
        )
      )
    ),
    fluidRow(
      column(
        width = 6,
        sliderInput(
          ns("alpha"),
          "Significance Level (α, one-sided)",
          min = 0.01,
          max = 0.20,
          value = 0.05,
          step = 0.01
        )
      ),
      column(
        width = 6,
        sliderInput(
          ns("power"),
          "Power (1 - β)",
          min = 0.70,
          max = 0.95,
          value = 0.80,
          step = 0.05
        )
      )
    ),

    # Sample size results
    div(
      class = "alert alert-success",
      h5(icon("users"), " Required Sample Size"),
      uiOutput(ns("sample_size_result"))
    ),

    hr(),

    # Go/No-Go decision section
    h5(icon("balance-scale"), " Go/No-Go Decision Analysis"),
    p(class = "text-muted", "Based on observed data, should we proceed to Phase 3?"),

    fluidRow(
      column(
        width = 6,
        numericInput(
          ns("enrolled_n"),
          "Number of Patients Enrolled",
          value = 80,
          min = 10,
          max = 200,
          step = 1
        )
      ),
      column(
        width = 6,
        numericInput(
          ns("observed_responders"),
          "Number of Responders Observed",
          value = 30,
          min = 0,
          max = 200,
          step = 1
        )
      )
    ),

    # Decision result
    uiOutput(ns("decision_box")),

    br(),

    # Visualization of decision boundary
    h5("Decision Boundary Visualization"),
    plotOutput(ns("decision_plot"), height = "400px"),

    br(),

    # Simon's two-stage design (optional)
    actionButton(ns("show_simon"), "Show Simon's Two-Stage Design", class = "btn-outline-info"),
    uiOutput(ns("simon_design_output"))
  )
}

sampleSizeServer <- function(id, oncology_data) {
  moduleServer(id, function(input, output, session) {

    # Source stats utilities
    source("utils/stats_utils.R", local = TRUE)

    # Calculate required sample size
    sample_size_calc <- reactive({
      req(input$p0, input$p1, input$alpha, input$power)

      # Ensure p1 > p0
      if (input$p1 <= input$p0) {
        return(list(
          error = TRUE,
          message = "Alternative response rate (p1) must be greater than null rate (p0)"
        ))
      }

      result <- calculate_sample_size(
        p0 = input$p0,
        p1 = input$p1,
        alpha = input$alpha,
        power = input$power
      )

      return(result)
    })

    # Display sample size results
    output$sample_size_result <- renderUI({
      calc <- sample_size_calc()

      if (!is.null(calc$error) && calc$error) {
        return(div(class = "text-danger", calc$message))
      }

      tagList(
        p(
          strong("Required Sample Size: "), span(class = "text-primary", style = "font-size: 20px;", calc$n), " patients"
        ),
        p(
          strong("Decision Rule: "), sprintf(
            "Proceed to Phase 3 if ≥%d out of %d patients respond",
            calc$critical_value, calc$n
          )
        ),
        p(
          class = "text-muted small",
          sprintf(
            "Actual α = %.4f | Actual Power = %.2f%%",
            calc$actual_alpha, calc$actual_power * 100
          )
        ),
        p(
          class = "text-muted small",
          sprintf(
            "Interpretation: With %d patients, if the true response rate is %.1f%% (uninteresting), there is a %.1f%% chance of incorrectly proceeding. If the true rate is %.1f%% (target), there is a %.1f%% chance of correctly proceeding.",
            calc$n,
            input$p0 * 100, calc$actual_alpha * 100,
            input$p1 * 100, calc$actual_power * 100
          )
        )
      )
    })

    # Perform go/no-go decision test
    decision_test <- reactive({
      req(input$enrolled_n, input$observed_responders, input$p0)

      # Validate inputs
      if (input$observed_responders > input$enrolled_n) {
        return(list(
          error = TRUE,
          message = "Number of responders cannot exceed enrolled patients"
        ))
      }

      result <- exact_binomial_test(
        n_responders = input$observed_responders,
        n_total = input$enrolled_n,
        p0 = input$p0,
        alternative = "greater"
      )

      return(result)
    })

    # Display decision result
    output$decision_box <- renderUI({
      test <- decision_test()

      if (!is.null(test$error) && test$error) {
        return(div(class = "alert alert-danger", test$message))
      }

      # Determine decision and color
      if (test$p_value < input$alpha) {
        decision_class <- "alert-success"
        decision_icon <- icon("check-circle")
        decision_text <- "GO TO PHASE 3"
        decision_detail <- "The observed response rate is significantly higher than the null hypothesis. Consider proceeding to Phase 3."
      } else {
        decision_class <- "alert-danger"
        decision_icon <- icon("times-circle")
        decision_text <- "DO NOT PROCEED / REDESIGN"
        decision_detail <- "The observed response rate is not sufficiently promising. Consider terminating the program or redesigning the trial."
      }

      div(
        class = paste("alert", decision_class),
        h4(decision_icon, decision_text),
        hr(),
        p(
          strong("Observed Response Rate: "),
          sprintf("%.1f%% (%d/%d patients)",
                  test$observed_rate * 100,
                  input$observed_responders,
                  input$enrolled_n)
        ),
        p(
          strong("95% Confidence Interval: "),
          sprintf("%.1f%% - %.1f%%",
                  test$ci_lower * 100,
                  test$ci_upper * 100)
        ),
        p(
          strong("Exact Binomial Test p-value: "),
          sprintf("%.4f", test$p_value),
          ifelse(test$p_value < input$alpha, " (significant)", " (not significant)")
        ),
        hr(),
        p(class = "text-muted", decision_detail)
      )
    })

    # Plot decision boundary
    output$decision_plot <- renderPlot({
      req(input$enrolled_n, input$p0, input$alpha)

      # Generate decision boundary data
      boundary_data <- generate_decision_boundary(
        n = input$enrolled_n,
        p0 = input$p0,
        alpha = input$alpha
      )

      # Add current observation
      current_point <- data.frame(
        responders = input$observed_responders,
        rate = input$observed_responders / input$enrolled_n,
        decision = boundary_data$decision[boundary_data$responders == input$observed_responders]
      )

      # Create plot
      ggplot(boundary_data, aes(x = responders, y = rate, fill = decision)) +
        geom_bar(stat = "identity", alpha = 0.7) +
        geom_vline(
          xintercept = input$observed_responders,
          color = "black",
          linetype = "dashed",
          size = 1.2
        ) +
        geom_hline(
          yintercept = input$p0,
          color = "#e74c3c",
          linetype = "dashed",
          size = 1
        ) +
        scale_fill_manual(
          values = c("Promising" = "#27ae60", "Not Promising" = "#e74c3c"),
          name = "Decision"
        ) +
        annotate(
          "text",
          x = input$observed_responders,
          y = max(boundary_data$rate) * 0.95,
          label = sprintf("Current:\n%d responders", input$observed_responders),
          hjust = -0.1,
          size = 4,
          fontface = "bold"
        ) +
        annotate(
          "text",
          x = 0,
          y = input$p0,
          label = sprintf("Null rate (p0 = %.1f%%)", input$p0 * 100),
          hjust = 0,
          vjust = -0.5,
          size = 3.5,
          color = "#e74c3c",
          fontface = "bold"
        ) +
        labs(
          title = "Decision Boundary: Number of Responders vs. Decision",
          subtitle = sprintf("Based on n=%d patients, α=%.2f (one-sided)", input$enrolled_n, input$alpha),
          x = "Number of Responders",
          y = "Observed Response Rate"
        ) +
        scale_y_continuous(labels = scales::percent_format()) +
        theme_minimal() +
        theme(
          plot.title = element_text(hjust = 0.5, face = "bold", size = 13),
          plot.subtitle = element_text(hjust = 0.5, size = 10),
          legend.position = "top"
        )
    })

    # Simon's two-stage design
    simon_design <- eventReactive(input$show_simon, {
      simon_two_stage(
        p0 = input$p0,
        p1 = input$p1,
        alpha = input$alpha,
        beta = 1 - input$power,
        type = "optimal"
      )
    })

    output$simon_design_output <- renderUI({
      req(input$show_simon)

      design <- simon_design()

      div(
        class = "alert alert-info",
        style = "margin-top: 15px;",
        h5(icon("layer-group"), " Simon's Two-Stage Design (Optimal)"),
        p(
          strong("Purpose: "), "Reduce expected sample size by stopping early for futility"
        ),
        pre(design$interpretation),
        p(
          class = "text-muted small",
          "This is a simplified approximation. For production trials, use dedicated software (e.g., PASS, East) for exact Simon designs."
        )
      )
    })
  })
}
