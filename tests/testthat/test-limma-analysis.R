# Tests for Limma differential expression analysis

library(testthat)
library(shiny)
library(limma)
library(Biobase)

# Load app
source("../../app.R", local = TRUE)

test_that("Limma runs with valid two-group data", {
  testServer(server, {
    # Fetch data
    session$setInputs(geo_accession = "GSE48558", fetch_data = 1)
    session$flushReact()
    
    # Find a column with at least 2 groups
    pdata <- pData(data$gse)
    group_col <- NULL
    for (col in colnames(pdata)) {
      if (length(unique(pdata[[col]])) >= 2) {
        group_col <- col
        break
      }
    }
    
    skip_if(is.null(group_col), "No suitable grouping column found")
    
    session$setInputs(group_column = group_col, run_limma = 1)
    session$flushReact()
    
    # Check results
    expect_true(!is.null(data$fit))
    expect_true(!is.null(data$limma_results))
    expect_s3_class(data$limma_results, "data.frame")
    expect_true(nrow(data$limma_results) > 0)
    
    # Check expected columns
    expect_true("logFC" %in% colnames(data$limma_results))
    expect_true("P.Value" %in% colnames(data$limma_results))
    expect_true("adj.P.Val" %in% colnames(data$limma_results))
  })
})

test_that("Limma fails gracefully with single-group data", {
  testServer(server, {
    # Fetch data first
    session$setInputs(geo_accession = "GSE48558", fetch_data = 1)
    session$flushReact()
    
    # Find a column with only 1 unique value
    pdata <- pData(data$gse)
    single_group_col <- NULL
    for (col in colnames(pdata)) {
      if (length(unique(pdata[[col]])) == 1) {
        single_group_col <- col
        break
      }
    }
    
    skip_if(is.null(single_group_col), "No single-group column found")
    
    session$setInputs(group_column = single_group_col, run_limma = 1)
    session$flushReact()
    
    # Should not create results with single group
    expect_true(is.null(data$limma_results))
  })
})

test_that("Limma handles missing values appropriately", {
  testServer(server, {
    session$setInputs(geo_accession = "GSE48558", fetch_data = 1)
    session$flushReact()
    
    # Introduce NAs into expression data
    test_expr <- data$expr_data
    test_expr[1:10, 1:5] <- NA
    data$expr_data <- test_expr
    
    pdata <- pData(data$gse)
    group_col <- colnames(pdata)[1]
    
    session$setInputs(group_column = group_col, run_limma = 1)
    session$flushReact()
    
    # Limma should handle NAs (they get filtered or handled)
    # Results should still be generated
    expect_true(!is.null(data$limma_results) || !is.null(data$fit))
  })
})

test_that("Limma without fetching data first fails gracefully", {
  testServer(server, {
    # Try to run Limma without fetching data
    session$setInputs(run_limma = 1)
    session$flushReact()
    
    # Should not crash, results should be NULL
    expect_true(is.null(data$limma_results))
  })
})
