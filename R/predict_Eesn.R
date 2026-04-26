#' Obtain predictions/forecasts with EESN model
#'
#' This function computes predictions for a model trained using `fit_Eesn`. Both
#' predictions on the training data and out-of-sample forecasts on new data can
#' be computed. New data must sequentially follow training data (no gaps in
#' time).
#'
#' @param model Object output from fit_Eesn function
#' @param x_ood Out of distribution data inputs (must be the same size matrix
#'        as training data x and occur at the same times as x)
#' @param x_new Data input matrix occurring after the times in the training
#'        data x
#' @param t_new Vector of times associated with x_new matrix
#' @param phi Matrix object phi output from compute_eofs when applied to 
#'        Ztrain. If specified, predictions will be returned on spatial scale.
#'        Default is NULL.
#' @param show_var Indicates whether to return the predictions from all ensemble
#'        members (instead of just their average)? Default is FALSE.
#' 
#' @returns List. (See details for more information.)
#' 
#' @details
#' Objects output from `predict_Eesn` when no new `x` values are input:
#' \itemize{
#'   \item \code{preds_ins}: Predictions computed using "in-sample" data used to train the model
#'   \item \code{preds_oos}: Forecasts computed using x data input to `fit_Eesn` but not used to train the model (i.e., "out-of-sample" data)
#'   \item \code{data_oos}: Data object created for the out-of-sample observations to obtain `preds_oos`
#'   \item \code{h_oos}: h matrix object created for the out-of-sample observations to obtain `preds_oos`
#' }
#' 
#' Objects output from `predict_Eesn` when `x_ood` values are input:
#' \itemize{
#'   \item \code{preds_ood}: Forecasts computed using `x_ood` data input to `predict_Eesn`
#'   \item \code{data_ood}: Data object created for the OOD observations to obtain `preds_ood`
#'   \item \code{h_ood}: h matrix object created for the new observations to obtain `preds_ood`
#' }
#' 
#' Objects output from `predict_Eesn` when `x_new` values are input:
#' \itemize{
#'   \item \code{preds_new}: Forecasts computed using `x_new` data input to `predict_Eesn`
#'   \item \code{data_new}: Data object created for the new observations to obtain `preds_new`
#'   \item \code{h_new}: h matrix object created for the new observations to obtain `preds_new`
#' }
#'
#' @export predict_Eesn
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
#' ## SINGLE LAYER EESN
#' 
#' # Fit an ESN model to training data
#' eesn_single <- 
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
#' # Get predictions on in-sample training data and forecasts on out-of-sample 
#' # training data
#' preds = predict_Eesn(model = eesn_single)
#' 
#' # Get forecasts on new data
#' x_new = matrix(c(rnorm(5,10,1), rnorm(5,0,1)), ncol = 2, byrow = FALSE)
#' t_new = c("Jan", "Feb", "Mar", "Apr", "May")
#' t_new = paste0(t_new, "2022")
#' forecasts = predict_Eesn(model = eesn_single, x_new = x_new, t_new = t_new)
#' 
#' # Get predictions on new (OOD) data
#' x_ood = matrix(c(rcauchy(24, 7, 1), rcauchy(24, 2, 1)), ncol = 2, byrow = FALSE)
#' new_pred = predict_Eesn(model = eesn_single, x_ood = x_ood)
#' 
#' ## DEEP EESN
#' 
#' # Fit an ESN model with more than one layer
#' eesn_deep <- 
#'   fit_Eesn(
#'     x = x, 
#'     y = y, 
#'     t = t, 
#'     tau = 2, 
#'     m = 1, 
#'     tau_emb = 1, 
#'     n_layers = 3,
#'     nh = c(7,8,10), 
#'     seed = 13,
#'     n_ensembles = 5,
#'     cores = 1
#'   )
#' 
#' # Get predictions on in-sample training data and forecasts on out-of-sample 
#' # training data
#' preds = predict_Eesn(model = eesn_deep)
#' 
#' # Get forecasts on new data
#' forecasts = predict_Eesn(model = eesn_deep, x_new = x_new, t_new = t_new)
#' 
#' # Get predictions on new (OOD) data
#' new_pred = predict_Eesn(model = eesn_deep, x_ood = x_ood)

# model = eesn_single
# x_new = NULL
# t_new = NULL
# x_ood = NULL
# phi = NULL

predict_Eesn <- function(
    model, 
    x_new = NULL, 
    t_new = NULL, 
    x_ood = NULL, 
    phi = NULL, 
    show_var = FALSE
  ) {
  
  # Compute predictions from each ensemble member
  if (is.null(x_new) & is.null(x_ood)) {
    y_pred_temp <- lapply(1:length(model), function(x)
      predict_esn(
        model = model[[x]],
        phi = phi
      )$preds_ins)
  }
  
  if (!is.null(x_new)) {
    y_pred_temp <- lapply(1:length(model), function(x)
      predict_esn(
        model = model[[x]],
        x_new = x_new,
        t_new = t_new,
        phi = phi
      )$preds_new)
  }
  
  if (!is.null(x_ood)) {
    y_pred_temp <- lapply(1:length(model), function(x)
      predict_esn(
        model = model[[x]],
        x_ood = x_ood,
        phi = phi
      )$preds_ood)
  }
  
  # Compute average prediction over ensemble members
  y_pred = Reduce("+", y_pred_temp) / length(y_pred_temp)
  
  # Return the predictions/forecasts
  if (show_var) {
    
    # Join the predictions into a dataframe
    y_pred_ens <-
      purrr::map(
        .x = y_pred_temp, 
        .f = function(x) {
          data.frame(x) |> 
            tibble::rownames_to_column(var = "date") |> 
            dplyr::rename(pred = x)
        }
      ) |> purrr::list_rbind(names_to = "ens_memb")
    
    # Return
    return(list(preds = y_pred, ens_of_preds = y_pred_ens))
    
  } else {
    
    # Return only the averaged predictions
    return(y_pred)
    
  }
  
}


