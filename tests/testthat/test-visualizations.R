# Tests for visualization outputs

library(testthat)
library(shiny)
library(Biobase)

# Load app
source("../../app.R", local = TRUE)

test_that("Volcano plot handles empty results", {
  testServer(server, {
    # Create mock limma results with no significant genes
    data$limma_results <- data.frame(
      logFC = c(0.1, -0.1, 0.2),
      P.Value = c(0.9, 0.8, 0.7),
      adj.P.Val = c(0.95, 0.85, 0.75)
    )
    
    # Set very strict thresholds
    session$setInputs(pval_threshold = 0.001, fdr_threshold = 0.001)
    session$flushReact()
    
    # Should not crash even with no data to plot
    expect_silent(output$volcano_plot)
  })
})

test_that("Volcano plot handles infinite values", {
  testServer(server, {
    # Create results with p-values of 0 (which give -log10 = Inf)
    data$limma_results <- data.frame(
      logFC = c(2.5, -3.0, 1.5),
      P.Value = c(0, 0.001, 0.01),
      adj.P.Val = c(0, 0.01, 0.05)
    )
    
    session$setInputs(pval_threshold = 1, fdr_threshold = 1)
    session$flushReact()
    
    # Should handle infinite values without error
    expect_silent(output$volcano_plot)
  })
})

test_that("Heatmap handles datasets with valid expression data", {
  testServer(server, {
    session$setInputs(geo_accession = "GSE48558", fetch_data = 1)
    session$flushReact()
    
    # Should generate heatmap without error
    expect_silent(output$heatmap_plot)
  })
})

test_that("Heatmap fails gracefully with no data", {
  testServer(server, {
    # No data loaded
    expect_silent(output$heatmap_plot)
  })
})

test_that("Heatmap handles data with zero variance genes", {
  testServer(server, {
    session$setInputs(geo_accession = "GSE48558", fetch_data = 1)
    session$flushReact()
    
    # Add genes with zero variance
    test_expr <- data$expr_data
    if (nrow(test_expr) > 0) {
      test_expr[1:5, ] <- 1.0  # Same value across all samples
      data$expr_data <- test_expr
      
      # Should filter these out
      expect_silent(output$heatmap_plot)
    }
  })
})

test_that("Limma table renders with valid results", {
  testServer(server, {
    # Create mock results
    data$limma_results <- data.frame(
      logFC = c(2.5, -1.3, 0.8),
      P.Value = c(0.001, 0.01, 0.05),
      adj.P.Val = c(0.01, 0.05, 0.1),
      AveExpr = c(5.2, 6.1, 4.8),
      t = c(3.2, -2.1, 1.5),
      B = c(1.2, 0.5, -0.3)
    )
    
    # Should render table
    expect_silent(output$limma_table)
  })
})

test_that("Limma table handles NULL results", {
  testServer(server, {
    data$limma_results <- NULL
    
    # Should not crash with NULL
    expect_silent(output$limma_table)
  })
})

test_that("Summary shows correct message when no data loaded", {
  testServer(server, {
    expect_equal(output$summary, "No data loaded.")
  })
})

test_that("Summary displays data after loading", {
  testServer(server, {
    session$setInputs(geo_accession = "GSE48558", fetch_data = 1)
    session$flushReact()
    
    # Should display ExpressionSet info
    expect_true(!is.null(output$summary))
  })
})
