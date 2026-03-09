#' Compute Robust Mahalanobis Weights for Minority Class Observations
#'
#' For each minority class observation, computes the robust Mahalanobis
#' distance (MD) to the class center and assigns a weight based on the
#' chosen weighting function. Observations flagged as outliers (MD exceeds
#' the chi-square threshold) receive reduced or zero weight, lowering their
#' probability of being selected as parents in the SMOTE resampling step.
#'
#' @param data A data frame of minority class observations. The last column
#'   must be the class label column named \code{"class"}. All other columns
#'   must be numeric features.
#' @param threshold A numeric value in \code{(0, 1)} representing the
#'   significance level used to compute the chi-square cutoff for outlier
#'   detection. Common values: \code{0.001}, \code{0.01}, \code{0.025}.
#'   Default is \code{0.01}. A smaller value is less aggressive (fewer
#'   observations flagged as outliers).
#' @param weight_func An integer (1, 2, or 3) selecting the weighting
#'   function applied to outlier observations:
#'   \describe{
#'     \item{\code{1}}{Hard exclusion: outliers receive weight 0 (function
#'       \eqn{\omega_A} in the paper). Maximum penalty.}
#'     \item{\code{2}}{Soft inverse: outliers receive weight
#'       \eqn{1 / MD^2} (function \eqn{\omega_B}). Moderate penalty.}
#'     \item{\code{3}}{Scaled inverse: outliers receive weight
#'       \eqn{\tau_{1-\alpha} / MD^2} (function \eqn{\omega_C}).
#'       Minimum penalty.}
#'   }
#' @param cov_method A character string passed to \code{\link{get_robust_cov}}
#'   specifying the robust covariance estimator. One of \code{"mcd"},
#'   \code{"mve"}, \code{"mest"}, \code{"mmest"}, \code{"sde"},
#'   \code{"sest"}, \code{"ogk"}. Default is \code{"mcd"}.
#'
#' @return The input data frame with three additional columns appended:
#' \describe{
#'   \item{\code{MD}}{Squared robust Mahalanobis distance for each
#'     observation.}
#'   \item{\code{weights}}{Raw weight assigned to each observation
#'     (1 for non-outliers, reduced for outliers).}
#'   \item{\code{prob}}{Normalised selection probability derived from
#'     \code{weights}. Sums to 1 across all rows.}
#' }
#'
#' @references
#' Taban, R., Nunes, C. and Oliveira, M.R. (2025). RM-SMOTE: a new robust
#' balancing technique. \emph{Statistical Methods & Applications}.
#' \doi{10.1007/s10260-025-00819-8}
#'
#' @seealso \code{\link{get_robust_cov}}, \code{\link{ROBOS_RM_SMOTE}}
#'
#' @examples
#' # Create a small imbalanced dataset
#' set.seed(42)
#' minority <- data.frame(
#'   x1    = c(rnorm(18), 10, 12),   # last two are outliers
#'   x2    = c(rnorm(18),  9, 11),
#'   class = "positive"
#' )
#'
#' # Weight with hard exclusion (omega_A)
#' result <- weighting(minority, threshold = 0.01, weight_func = 1)
#' table(result$weights)   # outliers get weight 0
#'
#' # Weight with soft inverse (omega_B)
#' result2 <- weighting(minority, threshold = 0.01, weight_func = 2)
#' round(result2$prob, 4)
#'
#' @export
weighting <- function(data, threshold = 0.01, weight_func = 1,
                      cov_method = "mcd") {

  # ── Input validation ──────────────────────────────────────────────────────
  if (!is.data.frame(data)) {
    stop("'data' must be a data frame.")
  }

  if (!"class" %in% colnames(data)) {
    stop("'data' must contain a column named 'class'.")
  }

  num_features <- ncol(data) - 1   # exclude class column

  if (num_features < 1) {
    stop("'data' must have at least one feature column besides 'class'.")
  }

  if (nrow(data) < 2) {
    stop("'data' must have at least 2 rows.")
  }

  if (!is.numeric(threshold) || length(threshold) != 1 ||
      threshold <= 0 || threshold >= 1) {
    stop("'threshold' must be a single numeric value in (0, 1).")
  }

  if (!weight_func %in% c(1L, 2L, 3L)) {
    stop("'weight_func' must be 1, 2, or 3.")
  }

  # ── Chi-square cutoff ─────────────────────────────────────────────────────
  # Degrees of freedom = number of features
  MD_threshold <- stats::qchisq(1 - threshold, df = num_features)

  # ── Robust covariance estimation ──────────────────────────────────────────
  feature_data  <- data[, seq_len(num_features), drop = FALSE]
  robust_est    <- get_robust_cov(feature_data, method = cov_method)
  robust_center <- robust_est$center
  robust_cov    <- robust_est$cov

  # ── Squared Mahalanobis distances ─────────────────────────────────────────
  data$MD <- stats::mahalanobis(feature_data, robust_center, robust_cov)

  # ── Assign weights ────────────────────────────────────────────────────────
  # Default: every observation gets weight 1
  data$weights <- 1

  outlier_idx <- which(data$MD > MD_threshold)

  if (length(outlier_idx) > 0) {
    if (weight_func == 1L) {
      # omega_A: hard exclusion — outliers get weight 0
      data$weights[outlier_idx] <- 0

    } else if (weight_func == 2L) {
      # omega_B: soft inverse — weight proportional to 1 / MD^2
      data$weights[outlier_idx] <- 1 / data$MD[outlier_idx]

    } else if (weight_func == 3L) {
      # omega_C: scaled inverse — weight = threshold / MD^2
      data$weights[outlier_idx] <- MD_threshold / data$MD[outlier_idx]
    }
  }

  # ── Normalise to probability distribution ─────────────────────────────────
  total_weight <- sum(data$weights)

  if (total_weight == 0) {
    stop(paste0(
      "All minority class observations have been flagged as outliers ",
      "and received weight 0. Consider increasing 'threshold' or using ",
      "weight_func = 2 or 3."
    ))
  }

  data$prob <- data$weights / total_weight

  return(data)
}
