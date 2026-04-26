#' Function for computing feature importance with ESN
#'
#' Computes feature importance using the training data specified in fit_esn
#' 
#' @param model Object output from fit_Eesn function (currently, only works 
#' with fit_Eesn!)
#' @param nreps Number of times to run PFI
#' @param ncores Number of cores to use for parallel processing
#' 
#' @export compute_fi
#' 
#' @examples 
#' # Create data
#' x = matrix(c(rnorm(12,10,1), rnorm(12,0,1)), ncol = 2, byrow = FALSE)
#' y = matrix(x[,1], ncol = 1)
#' 
#' # Assign column names to data
#' colnames(x) = c("X1", "X2")
#' colnames(y) = "X1"
#' 
#' # Create a vector of times
#' t = c("Jan", "Feb", "Mar", "Apr", "May", "Jun", 
#'       "Jul", "Aug", "Sep", "Oct", "Nov", "Dec")
#' t = paste0(t, "2021")
#' 
#' # Fit an ESN model to training data
#' esn <- 
#'   fit_Eesn(
#'     x = x, 
#'     y = y, 
#'     t = t, 
#'     tau = 2, 
#'     m = 1, 
#'     tau_emb = 1, 
#'     nh = 50, 
#'     n_ensembles = 5,
#'     seed = 10203498
#'    )
#'    
#' # Compute FI
#' compute_fi(esn, 2)

# model = esn_deep
# nreps = 2
# ncores = NULL

compute_fi <- function(model, nreps, ncores = NULL) {
  
  #### CHECKS ####
  
  # Make code compatible with output from fit_esn too
  if(!is.null(names(model))){
    model <- list(model)
  }
  
  #### COMPUTE PFI ####
  
  # Compute observed data RMSE
  obs = model[[1]]$data_train$y_train
  preds = predict_Eesn(model)
  rmse = sqrt(mean((obs - preds)^2))
  
  # Extract model inputs
  x = model[[1]]$data_input$x
  
  # Specify number of cores (if null)
  if (is.null(ncores)) {
    ncores = 1
  }
  
  # Defining 'i' to get R check note of "no visible binding for 
  # global variable ‘i’" to go away
  i <- NULL

  # Compute feature importance
  cl <- parallel::makeCluster(ncores)
  doParallel::registerDoParallel(cl)
  fiList <- foreach::foreach(i=1:dim(x)[2],.packages="listenr") %dopar% {
    x_perm = x
    rmse_perm = rep(NA, nreps)
    for (k in 1:nreps) {
      x_perm[,i] = sample(x[,i], size = dim(x)[1], replace = FALSE)
      preds_perm = predict_Eesn(model = model, x_ood = x_perm)
      rmse_perm[k] = sqrt(mean((obs - preds_perm)^2))
    }
    rmse - mean(rmse_perm)
  }
  parallel::stopCluster(cl)
  
  # Return feature importance
  return(unlist(fiList))
  
}
