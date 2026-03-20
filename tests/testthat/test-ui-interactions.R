# Tests for UI interactions and conditional panels

library(testthat)
library(shiny)

# Load app
source("../../app.R", local = TRUE)

test_that("Group selection UI appears after data load", {
  testServer(server, {
    # Initially, no group selection
    expect_true(is.null(output$group_selection_ui) || 
                !isTruthy(output$group_selection_ui))
    
    # Load data
    session$setInputs(geo_accession = "GSE48558", fetch_data = 1)
    session$flushReact()
    
    # Group selection should now be available
    expect_true(!is.null(output$group_selection_ui))
  })
})

test_that("Data loaded flag toggles correctly", {
  testServer(server, {
    # Initially false
    expect_false(output$data_loaded)
    
    # After loading
    session$setInputs(geo_accession = "GSE48558", fetch_data = 1)
    session$flushReact()
    
    # Should be true
    expect_true(output$data_loaded)
  })
})

test_that("Group selection has valid choices", {
  testServer(server, {
    session$setInputs(geo_accession = "GSE48558", fetch_data = 1)
    session$flushReact()
    
    # The UI should have choices from phenotype data
    expect_true(!is.null(output$group_selection_ui))
  })
})

test_that("Multiple fetch operations handle state correctly", {
  testServer(server, {
    # First fetch
    session$setInputs(geo_accession = "GSE48558", fetch_data = 1)
    session$flushReact()
    
    first_data <- data$gse
    
    # Second fetch (same data)
    session$setInputs(geo_accession = "GSE48558", fetch_data = 2)
    session$flushReact()
    
    # Data should be updated
    expect_true(!is.null(data$gse))
  })
})

test_that("Failed fetch clears previous data", {
  testServer(server, {
    # First successful fetch
    session$setInputs(geo_accession = "GSE48558", fetch_data = 1)
    session$flushReact()
    
    expect_true(!is.null(data$gse))
    
    # Now fail with invalid ID
    session$setInputs(geo_accession = "INVALID", fetch_data = 2)
    session$flushReact()
    
    # Data should be cleared
    expect_true(is.null(data$gse))
  })
})
