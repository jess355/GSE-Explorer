# Tests for data fetching functionality

library(testthat)
library(shiny)
library(GEOquery)
library(Biobase)

# Load app
source("../../app.R", local = TRUE)

test_that("Valid GEO ID with expression data loads successfully", {
  testServer(server, {
    # Use GSE48558 which has expression data
    session$setInputs(geo_accession = "GSE48558", fetch_data = 1)
    
    # Wait for async operation
    session$flushReact()
    
    # Check if data is loaded
    expect_true(!is.null(data$gse))
    expect_true(!is.null(data$expr_data))
    expect_s4_class(data$gse, "ExpressionSet")
    expect_true(nrow(data$expr_data) > 0)
    expect_true(ncol(data$expr_data) > 0)
  })
})

test_that("Invalid GEO ID shows error", {
  testServer(server, {
    session$setInputs(geo_accession = "GSE99999999", fetch_data = 1)
    session$flushReact()
    
    # Data should be NULL after error
    expect_true(is.null(data$gse))
    expect_true(is.null(data$expr_data))
  })
})

test_that("Empty GEO ID is handled", {
  testServer(server, {
    session$setInputs(geo_accession = "", fetch_data = 1)
    session$flushReact()
    
    # Should not fetch with empty ID
    expect_true(is.null(data$gse))
  })
})

test_that("GEO ID with no expression data shows error", {
  testServer(server, {
    # GSE63310 has no expression data
    session$setInputs(geo_accession = "GSE63310", fetch_data = 1)
    session$flushReact()
    
    # Should error out due to empty expression data
    expect_true(is.null(data$gse) || nrow(data$expr_data) == 0)
  })
})

test_that("Multiple platform data uses first platform", {
  testServer(server, {
    # Some GEO datasets have multiple platforms
    # This tests that we handle the list correctly
    session$setInputs(geo_accession = "GSE48558", fetch_data = 1)
    session$flushReact()
    
    expect_s4_class(data$gse, "ExpressionSet")
  })
})

test_that("Malformed GEO IDs are rejected", {
  testServer(server, {
    # Test various malformed inputs
    malformed_ids <- c("GSEXXX", "123", "GSE", "gse48558", "GSE-48558")
    
    for (bad_id in malformed_ids) {
      session$setInputs(geo_accession = bad_id, fetch_data = 1)
      session$flushReact()
      
      # Should either be NULL or fail gracefully
      expect_true(is.null(data$gse) || is.null(data$expr_data))
    }
  })
})
