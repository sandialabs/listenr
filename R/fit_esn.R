#' Fit ESN model
#'
#' Function for training an ESN model.
#'
#' @param x Matrix of training data inputs with T rows (number of times) and 
#'        P columns (number of input variables) - Note: rows must be ordered 
#'        top to bottom from earliest to latest observation)
#' @param y Matrix of training data outputs with T rows (number of times) and 
#'        Q columns (number of response variables) - Note: times associated
#'        with the rows must match those in x
#' @param t Vector containing times/dates associated with x and y matrices
#' @param tau Forecast lead time
#' @param m Embedding vector length
#' @param tau_emb Embedding lag
#' @param nh Number of hidden units
#' @param n_layers Number of hidden layers to include in the model. Set to a 
#'        single layer by default.
#' @param h_start Values to use for initializing h (vector of length nh)
#'        (If NULL, will be set to a vector of 0s)
#' @param U_width Uniform distribution sampling range for U ("width" parameter)
#'        (Default is .1)
#' @param W_width Uniform distribution sampling range for W ("width" parameter)
#'        (Default is .1)
#' @param U_pi Probabilities of non-zeros in U (sparseness parameter)
#'        (Default is .1)
#' @param W_pi Probabilities of non-zeros in W (sparseness parameter)
#'        (Default is .1)
#' @param nu Scaling parameter for W-weight matrix) (Default is .35)
#' @param reg_par Output ridge regression parameter (Default is .01)
#' @param add_quad Indicates whether to add a quadratic term to the linear ridge
#'        regression. Default is TRUE. Currently, only works when n_layers < 1.
#' @param internal_scaling Specifies the type of standardization that should be 
#'        applied internally to x and y. This is common in ESN literature.
#'        Options are "joint" (the mean and standard deviation from all values 
#'        in the x/y matrix are computed after appropriate times are removed
#'        and used to center and scale the values in the x/y matrix) and "none"
#'        (no internal scaling is applied). Default is "joint".
#' @param seed Random seed
#'
#' @returns List of lists. (See details for more information.)
#' 
#' @details
#' Objects output from `fit_esn`:
#' \itemize{
#'   \item \code{data_input}: List containing the values of `x`, `y`, and `t` input to `fit_esn`.
#'   \item \code{data_train}: List containing data objects created for the training of the model (using `create_data_obj`) including the embedding vectors and design matrix.
#'   \item \code{params_tuning}: List of tuning parameter values input to `fit_esn`.
#'   \item \code{param_est}: List of ESN parameters computed during model training.
#'   \item \code{h}: List containing the matrix of h vectors (`h`), the values used to initiate the computation of h vectors (`h_start`), and the last h vector computed (`h_end`).
#'   \item \code{h_full}: Only returned if n_layers > 1. Contains information used to generate `h`).
#'   \item \code{phis}: Only returned if n_layers > 1. Contains phis used for dimension reduction when there are more than 1 hidden layers.
#'   \item \code{add_quad}: Indicator for whether a quadratic term was included in the model.
#'   \item \code{internal_scaling}: Indicator for whether internal scaling was applied.
#'   \item \code{seed}: Seed used for model training.
#' }
#' 
#' @export fit_esn
#'
#' @examples 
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

# tau = 2
# m = 1
# tau_emb = 1
# #n_layers = 1
# n_layers = 3
# #nh = 10
# nh = c(7,8,10)
# h_start = NULL
# U_width = .10
# W_width = .10
# U_pi = .10
# W_pi = .10
# nu = .35
# reg_par = .01
# add_quad = FALSE
# internal_scaling = "joint"
# seed = 10203

fit_esn <- function(
    x, 
    y, 
    t, 
    tau,
    m, 
    tau_emb, 
    nh, 
    n_layers = 1,
    h_start = NULL, 
    U_width = .10, 
    W_width = .10, 
    U_pi = .10, 
    W_pi = .10, 
    nu = .35, 
    reg_par = .01,
    add_quad = TRUE,
    internal_scaling = "joint", 
    seed
  ) {
  
  #### CHECKS ####
  
  # Make sure inputs are matrices
  if (!is.matrix(x)) {
    stop("x input must be a matrix of training data inputs with T rows 
         (number of times) and P columns (number of input variables)")
  }
  if (!is.matrix(y)) {
    stop("y input must be a matrix of training data outputs with T rows
         (number of times) and Q columns (number of response variables)")
  }
  
  # Make sure add_quad if FALSE is more than one layers is requested
  if (n_layers > 1) add_quad = FALSE
  
  # If only one value is provided for "layered" tuning parameters, 
  # repeat each for the number of layers
  if (n_layers > 1) {
    if (length(nh) == 1) nh = rep(nh, n_layers)
    if (length(U_width) == 1) U_width = rep(U_width, n_layers)
    if (length(W_width) == 1) W_width = rep(W_width, n_layers)
    if (length(U_pi) == 1) U_pi = rep(U_pi, n_layers)
    if (length(W_pi) == 1) W_pi = rep(W_pi, n_layers)
    if (length(nu) == 1) nu = rep(nu, n_layers)
  }
  
  #### MODEL TRAINING ####

  # Prepare data for model training
  data_obj <- 
    create_data_obj(
      x = x, 
      y = y, 
      t = t, 
      tau = tau, 
      m = m, 
      tau_emb = tau_emb,
      internal_scaling = internal_scaling
    )
  
  # Get ESN objects (params and hidden units)
  if (n_layers == 1) {
    esn_objs <-
      get_single_layer_esn_objs(
        data_obj,
        nh,
        h_start,
        U_width, 
        W_width, 
        U_pi,
        W_pi, 
        nu,
        reg_par, 
        add_quad,
        internal_scaling,
        seed
      )
  } else {
    esn_objs <- 
      get_deep_esn_objs(
        data_obj,
        n_layers,
        nh,
        h_start,
        U_width, 
        W_width, 
        U_pi,
        W_pi, 
        nu,
        reg_par, 
        add_quad,
        internal_scaling,
        seed
      )
  }
  
  # Estimate ridge regression error variance
  yhat = t(esn_objs$V %*% esn_objs$h_obj$h)
  if (internal_scaling == "none") {
    sigma2 = sum((data_obj$y_train - yhat)^2) / length(yhat)
  } else{
    sigma2 = sum((data_obj$y_train_scaled - yhat)^2) / length(yhat)
  }
  
  #### RESULTS ####
  
  # Put all items of interest in a list to return
  out <-
    list(
      data_input = list(x = x, y = y, t = t),
      data_train = data_obj,
      params_tuning = list(
        tau = tau,
        m = m,
        tau_emb = tau_emb,
        nh = nh,
        U_width = U_width,
        W_width = W_width,
        U_pi = U_pi,
        W_pi = W_pi,
        nu = nu,
        reg_par = reg_par
      ),
      param_est = 
        list(
          U_and_W = esn_objs$U_and_W,
          V = esn_objs$V,
          sigma2 = sigma2
        ),
      h = esn_objs$h_obj,
      n_layers = n_layers,
      add_quad = add_quad,
      internal_scaling = internal_scaling,
      seed = seed
    )
  
  # Return all items
  return(out)
  
}

# Internal function for creating objects for single layer ESN
get_single_layer_esn_objs <- function(
    data_obj,
    nh,
    h_start,
    U_width, 
    W_width, 
    U_pi,
    W_pi, 
    nu,
    reg_par, 
    add_quad,
    internal_scaling,
    seed
  ){
  
  # Create U and W matrices
  set.seed(seed)
  U_and_W <-
    compute_U_and_W(
      nh = nh,
      U_ncols = ncol(data_obj$design_matrix),
      U_width = U_width,
      W_width = W_width,
      U_pi = U_pi,
      W_pi = W_pi,
      nu = nu
    )
  
  # Create the h matrix (set starting values at 0)
  if (is.null(h_start)) h_start = rep(0, nh)
  h_obj <-
    compute_h(
      U_and_W = U_and_W,
      x_tilde = t(data_obj$design_matrix),
      add_quad = add_quad,
      nh = nh,
      h_start = h_start
    )
  
  # Estimate ridge regression parameters
  V <- 
    fit_ridge_reg(
      h_obj = h_obj,
      add_quad = add_quad, 
      reg_par = reg_par, 
      nh = nh, 
      data_obj = data_obj,
      internal_scaling = internal_scaling
    )
  
  # Return parameters and hidden units
  return(list(
    U_and_W = U_and_W, 
    h_obj = h_obj, 
    V = V
  ))
  
}

# Internal function for creating objects for an ESN with more than one layer
get_deep_esn_objs <- function(
    data_obj,
    n_layers,
    nh,
    h_start,
    U_width, 
    W_width, 
    U_pi,
    W_pi, 
    nu,
    reg_par, 
    add_quad,
    internal_scaling,
    seed
  ) {
  
  # Create U and W matrices
  U_and_W = list()
  U_ncols = c(nh[1:(n_layers-1)], ncol(data_obj$design_matrix))
  set.seed(seed)
  for (l in 1:n_layers) {
    U_and_W[[l]] <-
      compute_U_and_W(
        nh = nh[l],
        U_ncols = U_ncols[l],
        U_width = U_width[l],
        W_width = W_width[l],
        U_pi = U_pi[l],
        W_pi = W_pi[l],
        nu = nu[l]
      )
  }
  
  # Create a list to store h objects and dimension reduction coefs
  hs = vector("list", length = n_layers)
  h_tildes = vector("list", length = n_layers)
  hs_for_regr = vector("list", length = n_layers)
  h_phis = vector("list", length = n_layers - 1)
  
  # Create the h matrix for layer L (set starting values at 0)
  nh_L = nh[n_layers]
  if (is.null(h_start)) h_start = rep(0, nh_L)
  hs[[n_layers]] <-
    compute_h(
      U_and_W = U_and_W[[n_layers]],
      x_tilde = t(data_obj$design_matrix),
      add_quad = FALSE,
      nh = nh_L,
      h_start = h_start
    )
  
  # Compute h's and htilde's for layers less than L
  for (l in (n_layers-1):1) {
    
    # Determine the number of hidden units to incorporate in the next layer
    nh_l = nh[l]

    # Perform SVD dimension reduction on previous layer matrix of hidden units
    # to get h tilde
    E = svd(t(hs[[l+1]]$h))
    h_phis[[l]] = E$v[,1:nh_l]
    h_tildes[[l+1]] = t(t(hs[[l+1]]$h) %*% h_phis[[l]])
    
    # Apply activation function to h_tildes (>1) to be used in the ridge 
    # regression later
    hs_for_regr[[l+1]] = tanh(h_tildes[[l+1]])
    
    # Compute h object for current layer
    hs[[l]] <- 
      compute_h(
        U_and_W = U_and_W[[l]],
        x_tilde = h_tildes[[l+1]],
        nh = nh_l,
        h_start = rep(0, nh_l),
        add_quad = FALSE
      )
    
  }
  
  # Add h1 to the h objects
  hs_for_regr[[1]] = hs[[1]]$h
  
  # Join hs
  h_obj = list()
  h_obj$h <-
    hs_for_regr |> 
    purrr::map(.f = function(x) t(x)) |>
    purrr::reduce(cbind) |> 
    t()
  h_obj$h_start = h_start
  h_obj$h_end = purrr::map(.x = hs, .f = "h_end")
  h_obj$phis = h_phis
  
  # Estimate ridge regression parameters
  V <- 
    fit_ridge_reg(
      h_obj = h_obj,
      add_quad = FALSE, 
      reg_par = reg_par, 
      nh = dim(h_obj$h)[1],
      data_obj = data_obj,
      internal_scaling = internal_scaling
    )
  
  # Return parameters and hidden units
  return(list(
    U_and_W = U_and_W,
    h_obj = h_obj, 
    V = V
  ))
  
} 
