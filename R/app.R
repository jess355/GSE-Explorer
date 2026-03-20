#' Launch GSEExplorer Shiny Application
#'
#' @description
#' This function launches the GSEExplorer Shiny application for exploring
#' gene expression datasets from GEO and performing differential expression analysis.
#'
#' @return A Shiny app object
#' @export
#' @importFrom shiny fluidPage titlePanel sidebarLayout sidebarPanel mainPanel
#' @importFrom shiny textInput actionButton conditionalPanel hr h4 h5 uiOutput
#' @importFrom shiny sliderInput tabsetPanel tabPanel verbatimTextOutput plotOutput
#' @importFrom shiny downloadButton tags renderUI renderPrint renderPlot observeEvent
#' @importFrom shiny reactive req validate need withProgress incProgress showNotification
#' @importFrom shiny reactiveValues outputOptions downloadHandler shinyApp
#' @importFrom GEOquery getGEO
#' @importFrom limma lmFit makeContrasts contrasts.fit eBayes topTable
#' @importFrom pheatmap pheatmap
#' @importFrom Biobase exprs pData annotation experimentData
#' @importFrom DT dataTableOutput renderDataTable datatable
#' @importFrom openxlsx createWorkbook addWorksheet writeData createStyle addStyle
#' @importFrom openxlsx setColWidths addFilter saveWorkbook
#' 
#' @examples
#' \dontrun{
#'   launch_app()
#' }
launch_app <- function() {

# 2. Define UI
ui <- fluidPage(
  titlePanel("GSE Explorer - Gene Set Enrichment Analysis"),

  sidebarLayout(
    sidebarPanel(
      h4("1. Enter GEO Accession ID"),
      textInput("geo_accession", "GEO ID (e.g., GSE19188):", "GSE19188"),
      actionButton("fetch_data", "Fetch and Analyze"),

      hr(),

      # Conditional panel to show options only after data is loaded
      conditionalPanel(
        condition = "output.data_loaded == true",

        h4("2. Analysis Options"),
        # Group selection for differential expression
        uiOutput("group_selection_ui"),

        h5("Differential Expression"),
        actionButton("run_limma", "Run Limma"),

        hr(),

        h4("3. Filtering Options"),
        sliderInput("pval_threshold", "P-value threshold:",
                    min = 0, max = 1, value = 0.05, step = 0.01),
        sliderInput("fdr_threshold", "Adjusted p-value (FDR):",
                    min = 0, max = 1, value = 0.1, step = 0.01)
      )
    ),

    mainPanel(
      tabsetPanel(
        tabPanel("Dataset Summary", verbatimTextOutput("summary")),
        tabPanel("Expression Heatmap", plotOutput("heatmap_plot")),
        tabPanel("Volcano Plot", plotOutput("volcano_plot")),
        tabPanel("Limma Results", 
                 downloadButton("download_limma", "Download Results (Excel)"),
                 br(), br(),
                 DT::dataTableOutput("limma_table"))
      ),
      # Data loaded flag for conditional panel
      tags$script("Shiny.setInputValue('data_loaded', false);"),
      uiOutput("data_loaded_flag")

    )
  )
)

# 3. Define Server
server <- function(input, output, session) {

  # Reactive values to store data and results
  data <- reactiveValues(gse = NULL, expr_data = NULL, design = NULL, fit = NULL, limma_results = NULL)

  # Output for the data loaded flag
  output$data_loaded <- reactive({
    !is.null(data$gse)
  })
  outputOptions(output, "data_loaded", suspendWhenHidden = FALSE)


  # Fetch data from GEO
  observeEvent(input$fetch_data, {
    req(input$geo_accession)

    withProgress(message = "Fetching data from GEO...", value = 0, {
      tryCatch({
        incProgress(0.2)

        gse_obj <- GEOquery::getGEO(
          input$geo_accession,
          GSEMatrix = TRUE,
          getGPL = FALSE
        )

        incProgress(0.6)

        # getGEO often returns a list (multiple platforms)
        if (is.list(gse_obj)) {
          if (length(gse_obj) == 0) stop("GEO returned an empty list.")
          data$gse <- gse_obj[[1]]
        } else {
          data$gse <- gse_obj
        }

        data$expr_data <- Biobase::exprs(data$gse)
        
        # Validate expression data
        if (nrow(data$expr_data) == 0) {
          stop("No expression data found in this GEO dataset.")
        }

        incProgress(0.9)
        
        # Let shiny know that data is loaded
        output$data_loaded_flag <- renderUI({
          tags$script("Shiny.setInputValue('data_loaded', true);")
        })

        # Update grouping dropdown
        output$group_selection_ui <- renderUI({
          pheno_data <- Biobase::pData(data$gse)
          selectInput(
            "group_column",
            "Select Grouping Column:",
            choices = colnames(pheno_data)
          )
        })

        incProgress(1)

      }, error = function(e) {
        showNotification(
          paste("Error fetching data:", conditionMessage(e)),
          type = "error",
          duration = 8
        )
        data$gse <- NULL
        data$expr_data <- NULL
      })
    })
  })
  # Display dataset summary
  output$summary <- renderPrint({
    if (!is.null(data$gse)) {
      cat("=" , rep("=", 70), "=\n", sep = "")
      cat("  DATASET SUMMARY\n")
      cat("=" , rep("=", 70), "=\n\n", sep = "")
      
      # Basic info
      cat("GEO Accession:  ", annotation(data$gse)["GEO"], "\n", sep = "")
      cat("Title:          ", experimentData(data$gse)@title, "\n\n", sep = "")
      
      # Dimensions
      cat("DIMENSIONS\n")
      cat("-----------\n")
      cat("Features:       ", nrow(data$expr_data), " genes/probes\n", sep = "")
      cat("Samples:        ", ncol(data$expr_data), "\n\n", sep = "")
      
      # Sample information
      pheno <- pData(data$gse)
      cat("SAMPLE GROUPS\n")
      cat("-------------\n")
      
      # Show key phenotype columns with group counts
      key_cols <- c("characteristics_ch1", "source_name_ch1", "title")
      shown <- FALSE
      
      for (col in key_cols) {
        if (col %in% colnames(pheno)) {
          vals <- as.character(pheno[[col]])
          tbl <- table(vals)
          
          if (length(tbl) <= 10 && length(tbl) >= 2) {
            cat("\n", col, ":\n", sep = "")
            for (i in seq_along(tbl)) {
              cat("  • ", names(tbl)[i], ": ", tbl[i], " samples\n", sep = "")
            }
            shown <- TRUE
            break
          }
        }
      }
      
      if (!shown) {
        cat("  ", ncol(pheno), " phenotype variables available\n", sep = "")
      }
      
      # Expression data summary
      cat("\nEXPRESSION DATA\n")
      cat("---------------\n")
      cat("Data range:     ", round(min(data$expr_data, na.rm = TRUE), 2), 
          " to ", round(max(data$expr_data, na.rm = TRUE), 2), "\n", sep = "")
      cat("Median value:   ", round(median(data$expr_data, na.rm = TRUE), 2), "\n", sep = "")
      cat("Missing values: ", sum(is.na(data$expr_data)), 
          " (", round(100 * sum(is.na(data$expr_data)) / length(data$expr_data), 2), "%)\n\n", sep = "")
      
      cat("=" , rep("=", 70), "=\n", sep = "")
      cat("Ready for analysis! Select a grouping variable and click 'Run Limma'.\n")
      cat("=" , rep("=", 70), "=\n", sep = "")
      
    } else {
      cat("\n")
      cat("  ┌", rep("─", 68), "┐\n", sep = "")
      cat("  │", rep(" ", 68), "│\n", sep = "")
      cat("  │", rep(" ", 22), "NO DATA LOADED", rep(" ", 32), "│\n", sep = "")
      cat("  │", rep(" ", 68), "│\n", sep = "")
      cat("  │  Enter a GEO accession ID above and click 'Fetch and Analyze'   │\n", sep = "")
      cat("  │", rep(" ", 68), "│\n", sep = "")
      cat("  └", rep("─", 68), "┘\n", sep = "")
    }
  })

  # Generate heatmap
  output$heatmap_plot <- renderPlot({
    req(data$expr_data)
    
    expr <- data$expr_data
    
    # Clean data
    expr <- expr[complete.cases(expr), ]
    expr <- expr[apply(expr, 1, function(x) all(is.finite(x))), ]
    expr <- expr[apply(expr, 1, var) > 0, ]
    
    validate(
      need(nrow(expr) > 10, "Not enough valid genes for heatmap")
    )
    
    # Select top 50 most variable genes for visualization
    gene_vars <- apply(expr, 1, var)
    top_genes <- order(gene_vars, decreasing = TRUE)[1:min(50, nrow(expr))]
    expr_subset <- expr[top_genes, ]
    
    pheatmap::pheatmap(
      expr_subset, 
      scale = "row",
      main = "Top 50 Most Variable Genes",
      show_rownames = FALSE,
      fontsize = 10
    )
  })

  # Run Limma for differential expression
  observeEvent(input$run_limma, {
    req(data$gse, input$group_column)

    tryCatch({
      pheno_data <- pData(data$gse)
      group <- factor(pheno_data[[input$group_column]])
      
      # Validate group has at least 2 levels with multiple samples each
      group_table <- table(group)
      
      if (nlevels(group) < 2) {
        showNotification("Need at least two groups to run differential expression.", type = "warning")
        return()
      }
      
      if (min(group_table) < 2) {
        showNotification(
          paste("Some groups have fewer than 2 samples. Please select a different grouping column.",
                "\nGroup sizes:", paste(names(group_table), "=", group_table, collapse = ", ")),
          type = "warning",
          duration = 10
        )
        return()
      }

      # Create design matrix
      data$design <- model.matrix(~0 + group)
      colnames(data$design) <- make.names(levels(group))

      # Fit the model
      fit <- lmFit(data$expr_data, data$design)

      # Create contrast matrix (simple case: group1 vs group2)
      contrast_levels <- make.names(head(levels(group), 2))
      contrast_formula <- makeContrasts(
        contrasts = paste(contrast_levels[1], contrast_levels[2], sep = "-"), 
        levels = data$design
      )

      # Run contrasts and eBayes
      fit2 <- contrasts.fit(fit, contrast_formula)
      fit2 <- eBayes(fit2)

      data$fit <- fit2
      data$limma_results <- topTable(fit2, number = Inf, adjust.method = "BH")
      
      # Show informative notification
      n_sig_p <- sum(data$limma_results$P.Value < 0.05, na.rm = TRUE)
      n_sig_fdr <- sum(data$limma_results$adj.P.Val < 0.1, na.rm = TRUE)
      
      showNotification(
        paste0("Differential expression analysis completed! ",
               n_sig_p, " genes with p < 0.05, ",
               n_sig_fdr, " genes with FDR < 0.1"),
        type = "message",
        duration = 5
      )
      
    }, error = function(e) {
      showNotification(
        paste("Error running Limma:", conditionMessage(e)),
        type = "error",
        duration = 10
      )
    })
  })

  # Display volcano plot
  output$volcano_plot <- renderPlot({
    req(data$limma_results)
    
    validate(
      need(!is.null(data$limma_results), "No Limma results available. Please run Limma analysis first."),
      need(nrow(data$limma_results) > 0, "Limma results are empty.")
    )

    # Use ALL results for volcano plot, not filtered
    results <- data$limma_results
    
    # Validate required columns exist
    validate(
      need("logFC" %in% colnames(results), "Missing logFC column"),
      need("P.Value" %in% colnames(results), "Missing P.Value column"),
      need("adj.P.Val" %in% colnames(results), "Missing adj.P.Val column")
    )
    
    # Calculate -log10 p-values
    log_pval <- -log10(results$P.Value)
    
    # Handle infinite values (from p-values of 0)
    max_finite <- max(log_pval[is.finite(log_pval)], na.rm = TRUE)
    if (is.finite(max_finite) && max_finite > 0) {
      log_pval[is.infinite(log_pval)] <- max_finite + 1
    } else {
      log_pval[is.infinite(log_pval)] <- 10
    }
    
    # Color genes based on significance
    colors <- ifelse(results$P.Value < input$pval_threshold & 
                     results$adj.P.Val < input$fdr_threshold,
                     "red", "gray50")
    
    # Create plot
    plot(results$logFC, log_pval,
         main = "Volcano Plot - Differential Expression",
         xlab = "Log2 Fold Change",
         ylab = "-log10(p-value)",
         pch = 20,
         col = colors,
         cex = 0.6)
    
    # Add threshold line
    if (input$pval_threshold > 0 && input$pval_threshold < 1) {
      abline(h = -log10(input$pval_threshold), col = "blue", lty = 2, lwd = 2)
    }
    
    # Add vertical lines at fold change thresholds
    abline(v = c(-1, 1), col = "blue", lty = 3)
    
    # Add legend
    n_sig <- sum(results$P.Value < input$pval_threshold & 
                 results$adj.P.Val < input$fdr_threshold, na.rm = TRUE)
    
    legend("topright", 
           legend = c(paste0("Significant (", n_sig, ")"), 
                      paste0("Not Significant (", nrow(results) - n_sig, ")")),
           col = c("red", "gray50"),
           pch = 20,
           cex = 0.8,
           bg = "white")
  }, height = 600, width = 800)
  # Display Limma results table
  output$limma_table <- DT::renderDataTable({
    req(data$limma_results)
    
    DT::datatable(
      data$limma_results,
      options = list(pageLength = 25, scrollX = TRUE),
      rownames = TRUE
    )
  })
  
  # Download handler for Excel export
  output$download_limma <- downloadHandler(
    filename = function() {
      paste0("limma_results_", input$geo_accession, "_", Sys.Date(), ".xlsx")
    },
    content = function(file) {
      req(data$limma_results)
      
      # Create workbook
      wb <- createWorkbook()
      
      # Add worksheet with results
      addWorksheet(wb, "LIMMA Results")
      
      # Prepare data with row names as a column
      results_df <- data$limma_results
      results_df <- cbind(Gene = rownames(results_df), results_df)
      rownames(results_df) <- NULL
      
      # Write data
      writeData(wb, "LIMMA Results", results_df)
      
      # Format header
      headerStyle <- createStyle(
        fontSize = 12,
        fontColour = "white",
        halign = "center",
        fgFill = "#4F81BD",
        border = "TopBottom",
        borderColour = "#4F81BD",
        textDecoration = "bold"
      )
      addStyle(wb, "LIMMA Results", headerStyle, rows = 1, cols = 1:ncol(results_df), gridExpand = TRUE)
      
      # Auto-size columns
      setColWidths(wb, "LIMMA Results", cols = 1:ncol(results_df), widths = "auto")
      
      # Add filter
      addFilter(wb, "LIMMA Results", row = 1, cols = 1:ncol(results_df))
      
      # Save workbook
      saveWorkbook(wb, file, overwrite = TRUE)
    }
  )
}

# 4. Run the app when called directly
shiny::shinyApp(ui = ui, server = server)
}
