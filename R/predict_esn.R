#' Obtain predictions/forecasts with ESN model
#'
#' This function computes predictions for a model trained using `fit_esn`. Both
#' predictions on the training data and out-of-sample forecasts on new data can
#' be computed. New data must sequentially follow training data (no gaps in
#' time).
#'
#' @param model Object output from fit_esn function
#' @param x_ood Out of distribution data inputs (must be the same size matrix
#'        as training data x and occur at the same times as x)
#' @param x_new Data input matrix occurring after the times in the training
#'        data x
#' @param t_new Vector of times associated with x_new matrix
#' @param phi Matrix object phi output from compute_eofs when applied to 
#'        Ztrain. If specified, predictions will be returned on spatial scale.
#'        Default is NULL.
#' 
#' @returns List. (See details for more information.)
#' 
#' @details
#' Objects output from `predict_esn` when no new `x` values are input:
#' \itemize{
#'   \item \code{preds_ins}: Predictions computed using "in-sample" data used to train the model
#'   \item \code{preds_oos}: Forecasts computed using x data input to `fit_esn` but not used to train the model (i.e., "out-of-sample" data)
#'   \item \code{data_oos}: Data object 
#'   created for the out-of-sample observations to obtain `preds_oos`
#'   \item \code{h_oos}: h matrix object created for the out-of-sample observations to obtain `preds_oos`
#' }
#' 
#' Objects output from `predict_esn` when `x_ood` values are input:
#' \itemize{
#'   \item \code{preds_ood}: Forecasts computed using `x_ood` data input to `predict_esn`
#'   \item \code{data_ood}: Data object created for the OOD observations to obtain `preds_ood`
#'   \item \code{h_ood}: h matrix object created for the new observations to obtain `preds_ood`
#' }
#' 
#' Objects output from `predict_esn` when `x_new` values are input:
#' \itemize{
#'   \item \code{preds_new}: Forecasts computed using `x_new` data input to `predict_esn`
#'   \item \code{data_new}: Data object created for the new observations to obtain `preds_new`
#'   \item \code{h_new}: h matrix object created for the new observations to obtain `preds_new`
#' }
#'
#' @export predict_esn
#' 
#' @examples 
#' ## DATA
#' 
#' # Create data
#' x = matrix(c(rnorm(24,10,1), rnorm(24,0,1)), ncol = 2, byrow = FALSE)
#' y = matrix(x[,1], ncol = 1)
#' 
#' # Assign column names to data
#' colnames(x) = c("X1", "X2")
#' colnames(y) = "X1"
#' 
#' # Create a vector of times
#' t = rep(c("Jan", "Feb", "Mar", "Apr", "May", "Jun",
#'           "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"), 2)
#' t = paste0(t, rep(c("2021", "2022"), each = 12))
#' 
#' ## SINGLE LAYER ESN
#' 
#' # Fit an ESN model to training data
#' esn_single <- 
#'   fit_esn(
#'     x = x, 
#'     y = y, 
#'     t = t, 
#'     tau = 2, 
#'     m = 1, 
#'     tau_emb = 1, 
#'     nh = 50, 
#'     seed = 10203
#'   )
#' 
#' # Get predictions on in-sample training data and forecasts on out-of-sample 
#' # training data
#' preds = predict_esn(model = esn_single)
#' 
#' # Get forecasts on new data
#' x_new = matrix(c(rnorm(5,10,1), rnorm(5,0,1)), ncol = 2, byrow = FALSE)
#' t_new = c("Jan", "Feb", "Mar", "Apr", "May")
#' t_new = paste0(t_new, "2023")
#' forecasts = predict_esn(model = esn_single, x_new = x_new, t_new = t_new)
#' 
#' # Get predictions on new (OOD) data
#' x_ood = matrix(c(rcauchy(24, 7, 1), rcauchy(24, 2, 1)), ncol = 2, byrow = FALSE)
#' new_preds = predict_esn(model = esn_single, x_ood = x_ood)
#' 
#' ## DEEP ESN
#' 
#' # Fit an ESN model with more than one layer
#' esn_deep <- 
#'   fit_esn(
#'     x = x, 
#'     y = y, 
#'     t = t, 
#'     tau = 2, 
#'     m = 1, 
#'     tau_emb = 1, 
#'     n_layers = 3,
#'     nh = c(7,8,10), 
#'     seed = 10203
#'   )
#' 
#' # Get predictions on in-sample training data and forecasts on out-of-sample 
#' # training data
#' preds_deep = predict_esn(model = esn_deep)
#' 
#' # Get forecasts on new data
#' forecasts_deep = predict_esn(model = esn_deep, x_new = x_new, t_new = t_new)
#' 
#' # Get predictions on new (OOD) data
#' new_preds_deep = predict_esn(model = esn_deep, x_ood = x_ood)

# model = esn_single
# x_new = NULL
# t_new = NULL
# x_ood = NULL
# phi = NULL

predict_esn <- function(
    model,
    x_new = NULL,
    t_new = NULL,
    x_ood = NULL,
    phi = NULL
  ) {
  
  # Obtain predictions based on number of layers
  if (model$n_layers == 1) {
    res <-
      get_single_layer_esn_preds(
        model,
        x_new,
        t_new,
        x_ood,
        phi
      )
  } else {
    res <-
      get_deep_esn_preds(
        model,
        x_new,
        t_new,
        x_ood,
        phi
      )
  }
  
  # Return the predictions/forecasts
  return(res)
  
}

get_single_layer_esn_preds <- function(
    model,
    x_new = NULL,
    t_new = NULL,
    x_ood = NULL,
    phi = NULL
  ) {
  
  # Extract training data mean/sd for unscaling of predictions (if needed)
  if (model$internal_scaling == "joint") {
    y_train_scaled = model$data_train$y_train_scaled
    y_train_mean = model$data_train$y_train_mean
    y_train_sd = model$data_train$y_train_sd 
  }
  
  # If tau > 0, prepare oos objects
  if (model$params_tuning$tau > 0) {
    
    # Create out-of-sample data object
    data_obj_oos = create_data_obj_oos(model)
    
    # Obtain out-of-sample h matrix
    h_obj_oos <-
      compute_h(
        U_and_W = model$param_est$U_and_W,
        x_tilde = t(data_obj_oos$design_matrix),
        add_quad = model$add_quad,
        nh = model$params_tuning$nh,
        h_start = model$h$h_end
      )
    
  }
  
  # TRAINING DATA
  # If no new x values are supplied, compute predictions on in-sample 
  # training data and forecasts on out-out-sample training data
  if (is.null(x_new) & is.null(t_new) & is.null(x_ood)) {
    
    # Compute in-sample scaled predictions)
    preds_ins = t(model$param_est$V %*% model$h$h)
    
    # Remove scaling (if previously applied)
    if (model$internal_scaling == "joint") {
      preds_ins = (preds_ins * y_train_sd) + y_train_mean
    }
    
    # Add times to predictions
    rownames(preds_ins) = model$data_train$y_train_times
    
    # Convert back to spatial scale is requested
    if (!is.null(phi)) {
      preds_ins = preds_ins %*% t(phi)
    }
    
    # Put results in an object to be returns
    res <- 
      list(
        preds_ins = preds_ins
      )
    
    # If forecast lag is greater than 0, implement same steps above on 
    # out-of-sample observations and add to output object
    if (model$params_tuning$tau > 0) {
      preds_oos = t(model$param_est$V %*% h_obj_oos$h)
      if (model$internal_scaling == "joint") {
        preds_oos = (preds_oos * y_train_sd) + y_train_mean
      }
      x_oos_times = data_obj_oos$x_oos_times
      y_oos_times = paste(x_oos_times, "+", model$params_tuning$tau)
      rownames(preds_oos) = y_oos_times
      if (!is.null(phi)) {
        preds_oos = preds_oos %*% t(phi)
      }
      res$preds_oos = preds_oos
      res$data_oos = data_obj_oos
      res$h_oos = h_obj_oos
    }
    
    # OUT-OF-DISTRIBUTION DATA
    # If new set of x inputs associated with the same times as the training data 
    # are supplied, compute predictions on OOD data
  } else if (!is.null(x_ood)){
    
    # Create a vector of times for OOD data (same times as training)
    t_ood <- model$data_input$t
    
    # Create new data input
    data_obj_ood <-
      create_data_obj_ood(
        x_ood = x_ood,
        t_ood = t_ood,
        model = model
      )
    
    # Obtain (out of distribution) h matrix
    h_obj_ood <-
      compute_h(
        U_and_W = model$param_est$U_and_W,
        x_tilde = t(data_obj_ood$design_matrix),
        add_quad = model$add_quad,
        nh = model$params_tuning$nh,
        h_start = model$h$h_start
      )
    
    # Compute scaled predictions
    preds_ood = t(model$param_est$V %*% h_obj_ood$h)
    
    # Remove scaling (if previously applied)
    if (model$internal_scaling == "joint") {
      preds_ood = (preds_ood * y_train_sd) + y_train_mean
    }
    
    # Add times to predictions
    rownames(preds_ood) = model$data_train$y_train_times
    
    # Convert back to spatial scale is requested
    if (!is.null(phi)) {
      preds_ood = preds_ood %*% t(phi)
    }
    
    # Put results in an object to be returns
    res <-
      list(
        preds_ood = preds_ood,
        data_ood = data_obj_ood,
        h_ood = h_obj_ood
      )
    
    # NEW DATA
    # If new x values at times occurring after the training data are supplied,
    # compute forecasts on new data
  } else {
    
    # Create new data object
    data_obj_new <-
      create_data_obj_new(
        x_new = x_new,
        t_new = t_new,
        model = model
      )
    
    # Specify the starting values for h (based on tau)
    if (model$params_tuning$tau > 0) {
      h_obj_new_start = h_obj_oos$h_end
    } else {
      h_obj_new_start = model$h$h_end
    }
    
    # Obtain (out of sample) h matrix
    h_obj_new <-
      compute_h(
        U_and_W = model$param_est$U_and_W,
        x_tilde = t(data_obj_new$design_matrix),
        add_quad = model$add_quad,
        nh = model$params_tuning$nh,
        h_start = h_obj_new_start
      )
    
    # Compute scaled predictions
    preds_new = t(model$param_est$V %*% h_obj_new$h)
    
    # Remove scaling (if previously applied)
    if (model$internal_scaling == "joint") {
      preds_new = (preds_new * y_train_sd) + y_train_mean
    }
    
    # Add times to predictions
    x_new_times = data_obj_new$x_new_times
    if (model$params_tuning$tau == 0) {
      y_new_times = x_new_times
    } else {
      y_new_times = paste(x_new_times, "+", model$params_tuning$tau)
    }
    rownames(preds_new) = y_new_times
    
    # Convert back to spatial scale is requested
    if (!is.null(phi)) {
      preds_new = preds_new %*% t(phi)
    }
    
    # Put results in an object to be returns
    res <-
      list(
        preds_new = preds_new,
        data_new = data_obj_new,
        h_new = h_obj_new
      )
  }
  
  # Return the predictions/forecasts
  return(res)
  
}

get_deep_esn_preds <- function(
    model,
    x_new = NULL,
    t_new = NULL,
    x_ood = NULL,
    phi = NULL
) {
  
  # Extract training data mean/sd for unscaling of predictions (if needed)
  if (model$internal_scaling == "joint") {
    y_train_scaled = model$data_train$y_train_scaled
    y_train_mean = model$data_train$y_train_mean
    y_train_sd = model$data_train$y_train_sd 
  }
  
  # If tau > 0, prepare oos objects
  if (model$params_tuning$tau > 0) {
    
    # Create out-of-sample data object
    data_obj_oos = create_data_obj_oos(model)
    
    # Create a list to store h objects
    hs_oos = vector("list", length = model$n_layers)
    hs_for_regr_oos = vector("list", length = model$n_layers)
    
    # Create the h matrix for layer L (set starting values at 0)
    nh_L = model$params_tuning$nh[model$n_layers]
    hs_oos[[model$n_layers]] <-
      compute_h(
        U_and_W = model$param_est$U_and_W[[model$n_layers]],
        x_tilde = t(data_obj_oos$design_matrix),
        add_quad = FALSE,
        nh = nh_L,
        h_start = model$h$h_end[[model$n_layers]]
      )
    
    # Compute h's and htilde's for layers less than L
    for (l in (model$n_layers-1):1) {
      
      # Determine the number of hidden units to incorporate in the next layer
      nh_l = model$params_tuning$nh[l]
      
      # Perform SVD dimension reduction on previous layer matrix of hidden units
      # to get h tilde
      h_tilde = t(t(hs_oos[[l+1]]$h) %*% model$h$phis[[l]])
      
      # Apply activation function to h_tildes (>1) for regression later
      hs_for_regr_oos[[l+1]] = tanh(h_tilde)
      
      # Compute h object for current layer
      hs_oos[[l]] <- 
        compute_h(
          U_and_W = model$param_est$U_and_W[[l]],
          x_tilde = h_tilde,
          nh = nh_l,
          h_start = model$h$h_end[[l]],
          add_quad = FALSE
        )
      
    }
    
    # Add h1 to the h objects
    hs_for_regr_oos[[1]] = hs_oos[[1]]$h
    
    # Join hs
    h_obj_oos = list()
    h_obj_oos$h <-
      hs_for_regr_oos |>
      purrr::map(.f = function(x) t(x)) |> 
      purrr::reduce(cbind) |>
      t()
    
  }
  
  # TRAINING DATA
  # If no new x values are supplied, compute predictions on in-sample 
  # training data and forecasts on out-out-sample training data
  if (is.null(x_new) & is.null(t_new) & is.null(x_ood)) {
    
    # Compute in-sample scaled predictions)
    preds_ins = t(model$param_est$V %*% model$h$h)
    
    # Remove scaling (if previously applied)
    if (model$internal_scaling == "joint") {
      preds_ins = (preds_ins * y_train_sd) + y_train_mean
    }
    
    # Add times to predictions
    rownames(preds_ins) = model$data_train$y_train_times
    
    # Convert back to spatial scale is requested
    if (!is.null(phi)) {
      preds_ins = preds_ins %*% t(phi)
    }
    
    # Put results in an object to be returns
    res <- 
      list(
        preds_ins = preds_ins
      )
    
    # If forecast lag is greater than 0, implement same steps above on 
    # out-of-sample observations and add to output object
    if (model$params_tuning$tau > 0) {
      preds_oos = t(model$param_est$V %*% h_obj_oos$h)
      if (model$internal_scaling == "joint") {
        preds_oos = (preds_oos * y_train_sd) + y_train_mean
      }
      x_oos_times = data_obj_oos$x_oos_times
      y_oos_times = paste(x_oos_times, "+", model$params_tuning$tau)
      rownames(preds_oos) = y_oos_times
      if (!is.null(phi)) {
        preds_oos = preds_oos %*% t(phi)
      }
      res$preds_oos = preds_oos
      res$data_oos = data_obj_oos
      res$h_oos = h_obj_oos
    }
    
    # OUT-OF-DISTRIBUTION DATA
    # If new set of x inputs associated with the same times as the training data 
    # are supplied, compute predictions on OOD data
  } else if (!is.null(x_ood)){
    
    # Create a vector of times for OOD data (same times as training)
    t_ood = model$data_input$t
    
    # Create new data input
    data_obj_ood <-
      create_data_obj_ood(
        x_ood = x_ood,
        t_ood = t_ood,
        model = model
      )
    
    # Create a list to store h objects
    hs_ood = vector("list", length = model$n_layers)
    hs_for_regr_ood = vector("list", length = model$n_layers)
    
    # Create the h matrix for layer L (set starting values at 0)
    nh_L = model$params_tuning$nh[model$n_layers]
    hs_ood[[model$n_layers]] <-
      compute_h(
        U_and_W = model$param_est$U_and_W[[model$n_layers]],
        x_tilde = t(data_obj_ood$design_matrix),
        add_quad = FALSE,
        nh = nh_L,
        h_start = model$h$h_end[[model$n_layers]]
      )
    
    # Compute h's and htilde's for layers less than L
    for (l in (model$n_layers-1):1) {
      
      # Determine the number of hidden units to incorporate in the next layer
      nh_l = model$params_tuning$nh[l]
      
      # Perform SVD dimension reduction on previous layer matrix of hidden units
      # to get h tilde
      h_tilde = t(t(hs_ood[[l+1]]$h) %*% model$h$phis[[l]])
      
      # Apply activation function to h_tildes (>1) for regression later
      hs_for_regr_ood[[l+1]] = tanh(h_tilde)
      
      # Compute h object for current layer
      hs_ood[[l]] <- 
        compute_h(
          U_and_W = model$param_est$U_and_W[[l]],
          x_tilde = h_tilde,
          nh = nh_l,
          h_start = model$h$h_end[[l]],
          add_quad = FALSE
        )
      
    }
    
    # Add h1 to the h objects
    hs_for_regr_ood[[1]] = hs_ood[[1]]$h
    
    # Join hs
    h_obj_ood = list()
    h_obj_ood$h <-
      hs_for_regr_ood |> 
      purrr::map(.f = function(x) t(x)) |> 
      purrr::reduce(cbind) |> 
      t()
    
    # Compute scaled predictions
    preds_ood = t(model$param_est$V %*% h_obj_ood$h)
    
    # Remove scaling (if previously applied)
    if (model$internal_scaling == "joint") {
      preds_ood = (preds_ood * y_train_sd) + y_train_mean
    }
    
    # Add times to predictions
    rownames(preds_ood) = model$data_train$y_train_times
    
    # Convert back to spatial scale is requested
    if (!is.null(phi)) {
      preds_ood = preds_ood %*% t(phi)
    }
    
    # Put results in an object to be returns
    res <-
      list(
        preds_ood = preds_ood,
        data_ood = data_obj_ood,
        h_ood = h_obj_ood
      )
    
    # NEW DATA
    # If new x values at times occurring after the training data are supplied,
    # compute forecasts on new data
  } else {
    
    # Create new data object
    data_obj_new <-
      create_data_obj_new(
        x_new = x_new,
        t_new = t_new,
        model = model
      )
    
    # Specify the starting values for h (based on tau)
    if (model$params_tuning$tau > 0) {
      h_obj_new_starts = hs_oos
    } else {
      h_obj_new_starts = model$h_full
    }
    
    # Create a list to store h objects
    hs_new = vector("list", length = model$n_layers)
    hs_for_regr_new = vector("list", length = model$n_layers)
    
    # Create the h matrix for layer L (set starting values at 0)
    nh_L = model$params_tuning$nh[model$n_layers]
    hs_new[[model$n_layers]] <-
      compute_h(
        U_and_W = model$param_est$U_and_W[[model$n_layers]],
        x_tilde = t(data_obj_new$design_matrix),
        add_quad = FALSE,
        nh = nh_L,
        h_start = h_obj_new_starts[[model$n_layers]]$h_end
      )
    
    # Compute h's and htilde's for layers less than L
    for (l in (model$n_layers-1):1) {
      
      # Determine the number of hidden units to incorporate in the next layer
      nh_l = model$params_tuning$nh[l]
      
      # Perform SVD dimension reduction on previous layer matrix of hidden units
      # to get h tilde
      h_tilde = t(t(hs_new[[l+1]]$h) %*% model$h$phis[[l]])
      
      # Apply activation function to h_tildes (>1) for regression later
      hs_for_regr_new[[l+1]] = tanh(h_tilde)
      
      # Compute h object for current layer
      hs_new[[l]] <- 
        compute_h(
          U_and_W = model$param_est$U_and_W[[l]],
          x_tilde = h_tilde,
          nh = nh_l,
          h_start = h_obj_new_starts[[l]]$h_end,
          add_quad = FALSE
        )
      
    }
    
    # Add h1 to the h objects
    hs_for_regr_new[[1]] = hs_new[[1]]$h
    
    # Join hs
    h_obj_new = list()
    h_obj_new$h <- 
      hs_for_regr_new |>
      purrr::map(.f = function(x) t(x)) |>
      purrr::reduce(cbind) |> 
      t()
    
    # Compute scaled predictions
    preds_new = t(model$param_est$V %*% h_obj_new$h)
    
    # Remove scaling (if previously applied)
    if (model$internal_scaling == "joint") {
      preds_new = (preds_new * y_train_sd) + y_train_mean
    }
    
    # Add times to predictions
    x_new_times = data_obj_new$x_new_times
    if (model$params_tuning$tau == 0) {
      y_new_times = x_new_times
    } else {
      y_new_times = paste(x_new_times, "+", model$params_tuning$tau)
    }
    rownames(preds_new) = y_new_times
    
    # Convert back to spatial scale is requested
    if (!is.null(phi)) {
      preds_new = preds_new %*% t(phi)
    }
    
    # Put results in an object to be returns
    res <-
      list(
        preds_new = preds_new,
        data_new = data_obj_new,
        h_new = h_obj_new
      )
    
  }
  
  # Return the predictions/forecasts
  return(res)
  
}