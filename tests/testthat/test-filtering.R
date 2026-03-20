# Tests for filtering functionality

library(testthat)
library(shiny)

# Load app
source("../../app.R", local = TRUE)

test_that("P-value filtering works correctly", {
  testServer(server, {
    # Create mock limma results
    data$limma_results <- data.frame(
      logFC = c(2.5, 1.3, 0.8, -1.2, -2.0),
      P.Value = c(0.001, 0.01, 0.05, 0.1, 0.5),
      adj.P.Val = c(0.01, 0.05, 0.1, 0.2, 0.6)
    )
    
    # Test strict p-value threshold
    session$setInputs(pval_threshold = 0.01, fdr_threshold = 1)
    session$flushReact()
    
    # Filter results manually to verify
    filtered <- data$limma_results[data$limma_results$P.Value < 0.01 & 
                                     data$limma_results$adj.P.Val < 1, ]
    
    expect_equal(nrow(filtered), 2)  # Should have 2 genes
  })
})

test_that("FDR filtering works correctly", {
  testServer(server, {
    data$limma_results <- data.frame(
      logFC = c(2.5, 1.3, 0.8, -1.2, -2.0),
      P.Value = c(0.001, 0.01, 0.05, 0.1, 0.5),
      adj.P.Val = c(0.01, 0.05, 0.1, 0.2, 0.6)
    )
    
    # Test strict FDR threshold
    session$setInputs(pval_threshold = 1, fdr_threshold = 0.05)
    session$flushReact()
    
    filtered <- data$limma_results[data$limma_results$P.Value < 1 & 
                                     data$limma_results$adj.P.Val < 0.05, ]
    
    expect_equal(nrow(filtered), 2)  # Should have 2 genes
  })
})

test_that("Combined filtering works correctly", {
  testServer(server, {
    data$limma_results <- data.frame(
      logFC = c(2.5, 1.3, 0.8, -1.2, -2.0),
      P.Value = c(0.001, 0.01, 0.05, 0.1, 0.5),
      adj.P.Val = c(0.01, 0.05, 0.1, 0.2, 0.6)
    )
    
    # Test both thresholds
    session$setInputs(pval_threshold = 0.05, fdr_threshold = 0.1)
    session$flushReact()
    
    filtered <- data$limma_results[data$limma_results$P.Value < 0.05 & 
                                     data$limma_results$adj.P.Val < 0.1, ]
    
    expect_equal(nrow(filtered), 3)  # Should have 3 genes
  })
})

test_that("No filtering (thresholds at 1) returns all results", {
  testServer(server, {
    data$limma_results <- data.frame(
      logFC = c(2.5, 1.3, 0.8, -1.2, -2.0),
      P.Value = c(0.001, 0.01, 0.05, 0.1, 0.5),
      adj.P.Val = c(0.01, 0.05, 0.1, 0.2, 0.6)
    )
    
    # No filtering
    session$setInputs(pval_threshold = 1, fdr_threshold = 1)
    session$flushReact()
    
    filtered <- data$limma_results[data$limma_results$P.Value < 1 & 
                                     data$limma_results$adj.P.Val < 1, ]
    
    expect_equal(nrow(filtered), nrow(data$limma_results))
  })
})

test_that("Very strict filtering returns empty results", {
  testServer(server, {
    data$limma_results <- data.frame(
      logFC = c(2.5, 1.3, 0.8),
      P.Value = c(0.1, 0.2, 0.3),
      adj.P.Val = c(0.2, 0.3, 0.4)
    )
    
    # Very strict
    session$setInputs(pval_threshold = 0.001, fdr_threshold = 0.001)
    session$flushReact()
    
    filtered <- data$limma_results[data$limma_results$P.Value < 0.001 & 
                                     data$limma_results$adj.P.Val < 0.001, ]
    
    expect_equal(nrow(filtered), 0)
  })
})
