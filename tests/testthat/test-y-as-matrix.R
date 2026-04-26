# Checks to make sure that y (and predictions) are always matrices

test_that("esn with one response", {
  
  # Create data
  x = matrix(rnorm(40,0,1), ncol = 4)
  y1 = matrix(rnorm(10,0,1), ncol = 1)
  
  # Assign column names
  colnames(x) = c("x11", "x12", "x21", "x22")
  colnames(y1) = c("y1")
  
  # Times
  t = paste0("t", 1:10)
  
  # Fit an ESN model
  esn_y1 <- 
    fit_esn(
      x = x, 
      y = y1, 
      t = t, 
      tau = 2, 
      m = 1, 
      tau_emb = 1, 
      nh = 10, 
      seed = 1020349858
    )
  
  # Check that input y is a matrix
  testthat::expect_true(is.matrix(esn_y1$data_input$y))
  
  # Check that y prepared for training is a matrix
  testthat::expect_true(is.matrix(esn_y1$data_train$y_train))
  
  # Check that training data predictions are matrices
  testthat::expect_true(is.matrix(predict_esn(esn_y1)$preds_ins))
  
  # Check that the number of columns in y prepared for training matches input y
  testthat::expect_identical(
    ncol(esn_y1$data_input$y), 
    ncol(esn_y1$data_train$y_train)
  )
  
  # Check that the number of columns in training data predictions 
  # matches input y
  testthat::expect_identical(
    ncol(esn_y1$data_input$y), 
    ncol(predict_esn(esn_y1)$preds_ins)
  )
  
})

test_that("esn with two responses", {
  
  # Create data
  x = matrix(rnorm(40,0,1), ncol = 4)
  y2 = matrix(rnorm(20,0,1), ncol = 2)
  
  # Assign column names
  colnames(x) = c("x11", "x12", "x21", "x22")
  colnames(y2) = c("y1", "y2")
  
  # Times
  t = paste0("t", 1:10)
  
  # Fit an ESN model
  esn_y2 <- 
    fit_esn(
      x = x, 
      y = y2, 
      t = t, 
      tau = 2, 
      m = 1, 
      tau_emb = 1, 
      nh = 10, 
      seed = 1020349858
    )
  
  # Check that input y is a matrix
  testthat::expect_true(is.matrix(esn_y2$data_input$y))
  
  # Check that y prepared for training is a matrix
  testthat::expect_true(is.matrix(esn_y2$data_train$y_train))
  
  # Check that training data predictions are matrices
  testthat::expect_true(is.matrix(predict_esn(esn_y2)$preds_ins))
  
  # Check that the number of columns in y prepared for training matches input y
  testthat::expect_identical(
    ncol(esn_y2$data_input$y), 
    ncol(esn_y2$data_train$y_train)
  )
  
  # Check that the number of columns in training data predictions 
  # matches input y
  testthat::expect_identical(
    ncol(esn_y2$data_input$y), 
    ncol(predict_esn(esn_y2)$preds_ins)
  )

})

test_that("eesn with one response", {
  
  # Create data
  x = matrix(rnorm(40,0,1), ncol = 4)
  y1 = matrix(rnorm(10,0,1), ncol = 1)
  
  # Assign column names
  colnames(x) = c("x11", "x12", "x21", "x22")
  colnames(y1) = c("y1")
  
  # Times
  t = paste0("t", 1:10)
  
  # Fit an EESN
  eesn_y1 <- 
    fit_Eesn(
      x = x, 
      y = y1, 
      t = t, 
      tau = 2, 
      m = 1, 
      tau_emb = 1, 
      nh = 50, 
      seed = 102034985,
      n_ensembles = 10
    )
  
  # Check that input y is a matrix
  testthat::expect_true(is.matrix(eesn_y1[[1]]$data_input$y))
  
  # Check that y prepared for training is a matrix
  testthat::expect_true(is.matrix(eesn_y1[[1]]$data_train$y_train))
  
  # Check that training data predictions are matrices
  testthat::expect_true(is.matrix(predict_Eesn(eesn_y1)))
  
  # Check that the number of columns in y prepared for training matches input y
  testthat::expect_identical(
    ncol(eesn_y1[[1]]$data_input$y), 
    ncol(eesn_y1[[1]]$data_train$y_train)
  )
  
  # Check that the number of columns in training data predictions 
  # matches input y
  testthat::expect_identical(
    ncol(eesn_y1[[1]]$data_input$y), 
    ncol(predict_Eesn(eesn_y1))
  )
  
})

test_that("eesn with two responses", {
  
  # Create data
  x = matrix(rnorm(40,0,1), ncol = 4)
  y2 = matrix(rnorm(20,0,1), ncol = 2)
  
  # Assign column names
  colnames(x) = c("x11", "x12", "x21", "x22")
  colnames(y2) = c("y1", "y2")
  
  # Times
  t = paste0("t", 1:10)
  
  # Fit an EESN
  eesn_y2 <- 
    fit_Eesn(
      x = x, 
      y = y2, 
      t = t, 
      tau = 2, 
      m = 1, 
      tau_emb = 1, 
      nh = 50, 
      seed = 102034985,
      n_ensembles = 10
    )
  
  # Check that input y is a matrix
  testthat::expect_true(is.matrix(eesn_y2[[1]]$data_input$y))
  
  # Check that y prepared for training is a matrix
  testthat::expect_true(is.matrix(eesn_y2[[1]]$data_train$y_train))
  
  # Check that training data predictions are matrices
  testthat::expect_true(is.matrix(predict_esn(eesn_y2[[1]])$preds_ins))
  
  # Check that the number of columns in y prepared for training matches input y
  testthat::expect_identical(
    ncol(eesn_y2[[1]]$data_input$y), 
    ncol(eesn_y2[[1]]$data_train$y_train)
  )
  
  # Check that the number of columns in training data predictions 
  # matches input y
  testthat::expect_identical(
    ncol(eesn_y2[[1]]$data_input$y), 
    ncol(predict_esn(eesn_y2[[1]])$preds_ins)
  )

})
