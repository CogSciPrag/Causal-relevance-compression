library(shiny)
library(ggplot2)

# Define the UI
ui <- fluidPage(
  titlePanel("Causal Strength Function Visualizer"),
  sidebarLayout(
    sidebarPanel(
      sliderInput("s", "Select s", min = 0, max = 1, value = 0.1),
      sliderInput("p1", "Select p1", min = 0, max = 1, value = 0.2),
      sliderInput("p2", "Select p2", min = 0, max = 1, value = 0.8),
      radioButtons("case", "Select Case", choices = c("Conjunctive" = "conj", "Disjunctive" = "disj"))
    ),
    mainPanel(
      HTML("<h3>Fixed Text Panel</h3><p>This is some fixed text to provide context or instructions.</p>"),
      textOutput("dynamicText"),
      fluidRow(
      column(4, plotOutput("plotP1", width = 300, height = 300)),
      column(4, plotOutput("plotP2", width = 300, height = 300)),
      column(4, plotOutput("plotS", width = 300, height = 300))
      )
    )
  )
)

# Define the server logic
server <- function(input, output) {
  
  # calculate and show CauStr for current input
  output$dynamicText <- renderText({
    # Assuming 'calculateC' is your function to calculate the value
    C_value <- calculateC(input$s, input$p1, input$p2, input$case)
    paste("Causal strength for variable X1 is:", C_value)
  })
  
  correlation <- function(p, q, p11) {
    return((p11 - p*q) / sqrt((p-p^2) * (q-q^2)))
  }
  
  # Calculate C(s, p1, p2) based on the selected case
  calculateC <- function(s, p1, p2, caseType) {
    if (caseType == "conj") {
      p   = s + (1-s)*p1
      q   = (s + (1-s)*p1) * (s + (1-s)*p2)
      p11 = q
      return(correlation(p, q, p11))
    } else {
      p   = s + (1-s)*p1
      q   = (s + (1-s)*p1) * (s + (1-s)*p2)
      p11 = p
      return(correlation(p, q, p11))
    }
  }
  
  # calculateC <- function(s, p1, p2, caseType) {
  #   if (caseType == "conj") {
  #     return((s + (1 - s) * p1) * (s + (1 - s) * p2) + ((1 - s) * (1 - p1)))
  #   } else {
  #     return(s + (1 - s) * (p1 + (1 - s) * (1 - p1) * (1 - p2)))
  #   }
  # }
  
  # Plot 1: C(s, p1, p2) as a function of s
  output$plotS <- renderPlot({
    s <- seq(0, 1-1e-6, length.out = 100)
    C <- sapply(s, function(s_val) calculateC(s_val, input$p1, input$p2, input$case))
    
    ggplot(data.frame(s, C), aes(x = s, y = C)) +
      geom_line() +
      geom_vline(xintercept = input$s, linetype = "dashed", color = "red") +
      xlab("Stability parameter") + 
      labs(title = "CauStr of X1 as fct of stability") + 
      ylim(c(-1,1))
  })
  
  # Plot 2: C(s, p1, p2) as a function of p1
  output$plotP1 <- renderPlot({
    p1 <- seq(0, 1-1e-6, length.out = 100)
    C <- sapply(p1, function(p1_val) calculateC(input$s, p1_val, input$p2, input$case))
    
    ggplot(data.frame(p1, C), aes(x = p1, y = C)) +
      geom_line() +
      geom_vline(xintercept = input$p1, linetype = "dashed", color = "blue") +
      labs(title = "CauStr of X1 as fct of probability of X1") + 
      xlab("Probability of X1") + 
      ylim(c(-1,1))
  })
  
  # Plot 3: C(s, p1, p2) as a function of p2
  output$plotP2 <- renderPlot({
    p2 <- seq(0, 1-1e-6, length.out = 100)
    C <- sapply(p2, function(p2_val) calculateC(input$s, input$p1, p2_val, input$case))
    
    ggplot(data.frame(p2, C), aes(x = p2, y = C)) +
      geom_line() +
      geom_vline(xintercept = input$p2, linetype = "dashed", color = "green") +
      labs(title = "CauStr of X1 as fct of probability of X2") + 
      xlab("Probability of X2") + 
      ylim(c(-1,1))
  })
}

# Run the application
shinyApp(ui = ui, server = server)

