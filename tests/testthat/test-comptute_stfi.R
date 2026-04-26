
##### Check on seed

test_that("fi seed works", {
  
  # Create data
  x = matrix(rnorm(40,0,1), ncol = 4)
  y = matrix(rnorm(20,0,1), ncol = 2)
  colnames(x) = c("x11", "x12", "x21", "x22")
  colnames(y) = c("y1", "y2")
  t = paste0("t", 1:10)
  
  # Fit an ESN model
  esn <- 
    fit_esn(
      x = x, 
      y = y, 
      t = t, 
      tau = 2, 
      m = 1, 
      tau_emb = 1, 
      nh = 10, 
      seed = 1020349858
    )
  
  # Compute ZFI twice using same seed
  zfi1 <- 
    compute_stfi(
      model = esn, 
      type = "zfi",
      var_groups = list(1:2, 3:4), 
      seed = 10208,
      blockSize = 1
    )
  zfi2 <- 
    compute_stfi(
      model = esn, 
      type = "zfi",
      var_groups = list(1:2, 3:4), 
      seed = 10208,
      blockSize = 1
    )
  testthat::expect_identical(zfi1,zfi2)
  
  # Compute PFI twice using same seed
  pfi1 <- 
    compute_stfi(
      model = esn, 
      type = "pfi",
      nreps = 1,
      var_groups = list(1:2, 3:4), 
      seed = 10203498,
      blockSize = 1
    )
  pfi2 <- 
    compute_stfi(
      model = esn, 
      type = "pfi",
      nreps = 1,
      var_groups = list(1:2, 3:4), 
      seed = 10203498,
      blockSize = 1
    )
  testthat::expect_identical(pfi1,pfi2)
  
})

##### Check that ZFI can be computed (under various cases)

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

  ## ZFI
  
  # Block size 1 (no retraining)
  zfi_y1_b1 <- 
    compute_stfi(
      model = esn_y1, 
      type = "zfi",
      var_groups = list(1:2, 3:4), 
      seed = 10203498,
      blockSize = 1
    )
  
  # Block size 1 (retraining)
  zfi_y1_b1_retraining <- 
    compute_stfi(
      model = esn_y1, 
      type = "zfi",
      var_groups = list(1:2, 3:4), 
      seed = 10203498,
      blockSize = 1, 
      nretrains = 1
    )
  
  # Block size 2 (no retraining)
  zfi_y1_b2 <- 
    compute_stfi(
      model = esn_y1, 
      type = "zfi",
      var_groups = list(1:2, 3:4), 
      seed = 10203498,
      blockSize = 2
    )
  
  # Block size 2 (retraining)
  zfi_y1_b2_retraining <- 
    compute_stfi(
      model = esn_y1, 
      type = "zfi",
      var_groups = list(1:2, 3:4), 
      seed = 10203498,
      blockSize = 2,
      nretrains = 1
    )
  
  ## PFI
  
  # Block size 1 (no retraining)
  pfi_y1_b1 <- 
    compute_stfi(
      model = esn_y1, 
      type = "pfi",
      var_groups = list(1:2, 3:4), 
      seed = 10203498,
      blockSize = 1,
      nreps = 2
    )
  
  # Block size 1 (retraining)
  pfi_y1_b1_retraining <- 
    compute_stfi(
      model = esn_y1, 
      type = "pfi",
      var_groups = list(1:2, 3:4), 
      seed = 10203498,
      blockSize = 1, 
      nretrains = 1,
      nreps = 2
    )
  
  # Block size 2 (no retraining)
  pfi_y1_b2 <- 
    compute_stfi(
      model = esn_y1, 
      type = "pfi",
      var_groups = list(1:2, 3:4), 
      seed = 10203498,
      blockSize = 2,
      nreps = 2
    )
  
  # Block size 2 (retraining)
  pfi_y1_b2_retraining <- 
    compute_stfi(
      model = esn_y1, 
      type = "pfi",
      var_groups = list(1:2, 3:4), 
      seed = 10203498,
      blockSize = 2,
      nretrains = 1,
      nreps = 2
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
  
  ## ZFI 
  
  # Block size 1 (no retraining)
  zfi_y2_b1 <- 
    compute_stfi(
      model = esn_y2, 
      type = "zfi",
      var_groups = list(1:2, 3:4), 
      seed = 10203498,
      blockSize = 1
    )
  
  # Block size 1 (retraining)
  zfi_y2_b1_retraining <- 
    compute_stfi(
      model = esn_y2, 
      type = "zfi",
      var_groups = list(1:2, 3:4), 
      seed = 10203498,
      blockSize = 1,
      nretrains = 1
    )
  
  # Block size 2 (no retraining)
  zfi_y2_b2 <- 
    compute_stfi(
      model = esn_y2, 
      type = "zfi",
      var_groups = list(1:2, 3:4), 
      seed = 10203498,
      blockSize = 2
    )
  
  # Block size 1 (retraining)
  zfi_y2_b2_retraining <- 
    compute_stfi(
      model = esn_y2, 
      type = "zfi",
      var_groups = list(1:2, 3:4), 
      seed = 10203498,
      blockSize = 2,
      nretrains = 1
    )
  
  ## PFI
  
  # Block size 1 (no retraining)
  pfi_y2_b1 <- 
    compute_stfi(
      model = esn_y2, 
      type = "pfi",
      var_groups = list(1:2, 3:4), 
      seed = 10203498,
      blockSize = 1, 
      nreps = 2
    )
  
  # Block size 1 (retraining)
  pfi_y2_b1_retraining <- 
    compute_stfi(
      model = esn_y2, 
      type = "pfi",
      var_groups = list(1:2, 3:4), 
      seed = 10203498,
      blockSize = 1,
      nretrains = 1,
      nreps = 2
    )
  
  # Block size 2 (no retraining)
  pfi_y2_b2 <- 
    compute_stfi(
      model = esn_y2, 
      type = "pfi",
      var_groups = list(1:2, 3:4), 
      seed = 10203498,
      blockSize = 2,
      nreps = 2
    )
  
  # Block size 1 (retraining)
  pfi_y2_b2_retraining <- 
    compute_stfi(
      model = esn_y2, 
      type = "pfi",
      var_groups = list(1:2, 3:4), 
      seed = 10203498,
      blockSize = 2,
      nretrains = 1,
      nreps = 2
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
  
  ## ZFI 
  
  # Block size 1 (no retraining)
  testthat::expect_no_error(
    compute_stfi(
      model = eesn_y1, 
      type = "zfi",
      var_groups = list(1:2, 3:4), 
      seed = 10203498,
      blockSize = 1
    )
  )
  
  # Block size 1 (retraining)
  testthat::expect_no_error(
    compute_stfi(
      model = eesn_y1, 
      type = "zfi",
      var_groups = list(1:2, 3:4), 
      seed = 10203498,
      blockSize = 1,
      nretrains = 1
    )
  )
  
  # Block size 2 (no retraining)
  testthat::expect_no_error(
    compute_stfi(
      model = eesn_y1, 
      type = "zfi",
      var_groups = list(1:2, 3:4), 
      seed = 10203498,
      blockSize = 2
    )
  )
  
  # Block size 1 (retraining)
  testthat::expect_no_error( 
    compute_stfi(
      model = eesn_y1, 
      type = "zfi",
      var_groups = list(1:2, 3:4), 
      seed = 10203498,
      blockSize = 2,
      nretrains = 1
    )
  )
  
  ## PFI
  
  # Block size 1 (no retraining)
  testthat::expect_no_error(
    compute_stfi(
      model = eesn_y1, 
      type = "pfi",
      var_groups = list(1:2, 3:4), 
      seed = 10203498,
      blockSize = 1, 
      nreps = 2
    )
  )
  
  # Block size 1 (retraining)
  testthat::expect_no_error(
    compute_stfi(
      model = eesn_y1, 
      type = "pfi",
      var_groups = list(1:2, 3:4), 
      seed = 10203498,
      blockSize = 1,
      nretrains = 1,
      nreps = 2
    )
  )
  
  # Block size 2 (no retraining)
  testthat::expect_no_error(
    compute_stfi(
      model = eesn_y1, 
      type = "pfi",
      var_groups = list(1:2, 3:4), 
      seed = 10203498,
      blockSize = 2,
      nreps = 2
    )
  )
  
  # Block size 1 (retraining)
  testthat::expect_no_error(
    compute_stfi(
      model = eesn_y1, 
      type = "pfi",
      var_groups = list(1:2, 3:4), 
      seed = 10203498,
      blockSize = 2,
      nretrains = 1,
      nreps = 2
    )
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
 
  ## ZFI 
  
  # Block size 1 (no retraining)
  testthat::expect_no_error(
    compute_stfi(
      model = eesn_y2, 
      type = "zfi",
      var_groups = list(1:2, 3:4), 
      seed = 10203498,
      blockSize = 1
    )
  )
  
  # Block size 1 (retraining)
  testthat::expect_no_error( 
    compute_stfi(
      model = eesn_y2, 
      type = "zfi",
      var_groups = list(1:2, 3:4), 
      seed = 10203498,
      blockSize = 1,
      nretrains = 1
    )
  )
  
  # Block size 2 (no retraining)
  testthat::expect_no_error(
    compute_stfi(
      model = eesn_y2, 
      type = "zfi",
      var_groups = list(1:2, 3:4), 
      seed = 10203498,
      blockSize = 2
    )
  )
  
  # Block size 1 (retraining)
  testthat::expect_no_error(
    compute_stfi(
      model = eesn_y2, 
      type = "zfi",
      var_groups = list(1:2, 3:4), 
      seed = 10203498,
      blockSize = 2,
      nretrains = 1
    )
  )
  
  ## PFI
  
  # Block size 1 (no retraining)
  testthat::expect_no_error(
    compute_stfi(
      model = eesn_y2, 
      type = "pfi",
      var_groups = list(1:2, 3:4), 
      seed = 10203498,
      blockSize = 1, 
      nreps = 2
    )
  )
  
  # Block size 1 (retraining)
  testthat::expect_no_error(
    compute_stfi(
      model = eesn_y2, 
      type = "pfi",
      var_groups = list(1:2, 3:4), 
      seed = 10203498,
      blockSize = 1,
      nretrains = 1,
      nreps = 2
    )
  )
  
  # Block size 2 (no retraining)
  testthat::expect_no_error(
    compute_stfi(
      model = eesn_y2, 
      type = "pfi",
      var_groups = list(1:2, 3:4), 
      seed = 10203498,
      blockSize = 2,
      nreps = 2
    )
  )
  
  # Block size 1 (retraining)
  testthat::expect_no_error(
    compute_stfi(
      model = eesn_y2, 
      type = "pfi",
      var_groups = list(1:2, 3:4), 
      seed = 10203498,
      blockSize = 2,
      nretrains = 1,
      nreps = 2
    )
  )
  
})
