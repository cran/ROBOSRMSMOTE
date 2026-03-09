#' RM-SMOTE: Robust Mahalanobis SMOTE for Imbalanced Classification (ROBOSRMSMOTE Framework)
#'
#' Generates synthetic minority class observations using a robust version of
#' SMOTE as part of the ROBOSRMSMOTE (Robust Oversampling with RM-SMOTE) framework. Atypical minority 
#' class observations (outliers) are down-weighted
#' based on their robust Mahalanobis distance so that they have a lower
#' probability of being selected as parents in the resampling step. The
#' k-nearest neighbours of each candidate parent are also found using the
#' robust Mahalanobis distance rather than the standard Euclidean distance.
#'
#' @param dt A data frame containing the full (imbalanced) training set. Must
#'   include a column named \code{"class"} with exactly two distinct factor
#'   levels: \code{"negative"} (majority) and \code{"positive"} (minority).
#'   All other columns must be numeric features.
#' @param target A character string identifying the minority class label in
#'   the \code{"class"} column. Default is \code{"positive"}.
#' @param dup_size A non-negative numeric value. When \code{dup_size > 0},
#'   exactly \code{round(dup_size * n_minority)} synthetic observations are
#'   generated. When \code{dup_size = 0} (default), the \code{eIR} argument
#'   controls the number of synthetic observations instead.
#' @param eIR Expected imbalance ratio after oversampling. Used only when
#'   \code{dup_size = 0}. \code{eIR = 1} produces a perfectly balanced
#'   dataset. \code{eIR > 1} allows some imbalance to remain. Must satisfy
#'   \code{1 <= eIR < IR} where \code{IR} is the original imbalance ratio.
#'   Default is \code{1}.
#' @param k A positive integer specifying the number of nearest neighbours
#'   used in the SMOTE resampling step. Default is \code{5}.
#' @param threshold A numeric value in \code{(0, 1)} passed to
#'   \code{\link{weighting}}. Controls the chi-square cutoff for outlier
#'   detection. Default is \code{0.01}.
#' @param weight_func An integer (1, 2, or 3) passed to
#'   \code{\link{weighting}} selecting the outlier penalisation function.
#'   Default is \code{1} (\eqn{\omega_A}, hard exclusion).
#' @param cov_method A character string passed to \code{\link{get_robust_cov}}
#'   specifying the robust covariance estimator. One of \code{"mcd"},
#'   \code{"mve"}, \code{"mest"}, \code{"mmest"}, \code{"sde"},
#'   \code{"sest"}, \code{"ogk"}. Default is \code{"mcd"}.
#'
#' @details
#' The algorithm proceeds as follows (Algorithm 1 in Taban et al., 2025):
#' \enumerate{
#'   \item Extract minority class observations \eqn{X_1}.
#'   \item Robustly estimate the mean vector \eqn{\hat{\mu}_1} and covariance
#'     matrix \eqn{\hat{\Sigma}_1} using the selected \code{cov_method}.
#'   \item Compute the squared robust Mahalanobis distance for every minority
#'     observation.
#'   \item Apply the selected weighting function to obtain a probability
#'     distribution \eqn{\Pi_l} over \eqn{X_1}.
#'   \item Build the k-nearest neighbour graph over \eqn{X_1} using the
#'     robust Mahalanobis distance.
#'   \item Repeat until the desired number of synthetic observations is
#'     reached:
#'     \enumerate{
#'       \item Sample the first parent \eqn{x_a} according to \eqn{\Pi_l}.
#'       \item Choose the second parent \eqn{x_b} uniformly from the k
#'         neighbours of \eqn{x_a}.
#'       \item Generate \eqn{x_{new} = v \cdot x_a + (1-v) \cdot x_b} where
#'         \eqn{v \sim \text{Uniform}(0,1)}.
#'     }
#' }
#'
#' @return A data frame with the same columns as \code{dt}, containing the
#'   original observations plus the newly generated synthetic minority class
#'   observations. Row names are reset to \code{NULL}.
#'
#' @references
#' Dunder, E., Cengiz, M.A., Hawrami, Z.S.M. and Alharthi, A. (2025). Robust Covariance-Based
#' Oversampling Strategies for Imbalanced Classification.
#' \emph{Manuscript in preparation}.
#'
#' Taban, R., Nunes, C. and Oliveira, M.R. (2025). RM-SMOTE: a new robust
#' balancing technique. \emph{Statistical Methods & Applications}.
#' \doi{10.1007/s10260-025-00819-8}
#'
#' Chawla, N.V., Bowyer, K.W., Hall, L.O. and Kegelmeyer, W.P. (2002).
#' SMOTE: Synthetic Minority Over-sampling Technique.
#' \emph{Journal of Artificial Intelligence Research}, 16, 321-357.
#'
#' @seealso \code{\link{get_robust_cov}}, \code{\link{weighting}}
#'
#' @examples
#' # Load the package example dataset
#' data(haberman)
#'
#' # Basic usage: balance with MCD (default) and hard exclusion
#' balanced <- ROBOS_RM_SMOTE(dt = haberman, target = "positive", eIR = 1)
#' table(balanced$class)
#'
#' # Use MVE estimator and soft weighting (omega_B)
#' balanced_mve <- ROBOS_RM_SMOTE(dt = haberman, target = "positive",
#'                           eIR = 1, cov_method = "mve", weight_func = 2)
#' table(balanced_mve$class)
#'
#' # Control exact number of synthetic samples with dup_size
#' balanced_dup <- ROBOS_RM_SMOTE(dt = haberman, target = "positive",
#'                           dup_size = 2, cov_method = "ogk")
#' table(balanced_dup$class)
#'
#' @importFrom stats weights
#' @export
ROBOS_RM_SMOTE <- function(dt, target = "positive", dup_size = 0, eIR = 1,
                     k = 5, threshold = 0.01, weight_func = 1,
                     cov_method = "mcd") {

  # ── Input validation ──────────────────────────────────────────────────────
  if (!is.data.frame(dt)) {
    stop("'dt' must be a data frame.")
  }

  if (!"class" %in% colnames(dt)) {
    stop("'dt' must contain a column named 'class'.")
  }

  if (!target %in% dt$class) {
    stop(paste0("'target' value '", target,
                "' was not found in the 'class' column."))
  }

  if (!is.numeric(dup_size) || length(dup_size) != 1 || dup_size < 0) {
    stop("'dup_size' must be a single non-negative numeric value.")
  }

  if (!is.numeric(eIR) || length(eIR) != 1 || eIR < 1) {
    stop("'eIR' must be a single numeric value >= 1.")
  }

  if (!is.numeric(k) || length(k) != 1 || k < 1) {
    stop("'k' must be a single positive integer.")
  }
  k <- as.integer(k)

  # ── Subset minority class ─────────────────────────────────────────────────
  rownames(dt) <- NULL
  minority_data <- subset(dt, class == target)

  num_features <- ncol(dt) - 1    # exclude class column
  num_minority  <- nrow(minority_data)
  num_majority  <- nrow(subset(dt, class != target))

  if (num_minority < 2) {
    stop("The minority class must have at least 2 observations.")
  }

  # ── Check imbalance ratio feasibility ────────────────────────────────────
  IR_original <- num_majority / num_minority
  if (dup_size == 0 && eIR >= IR_original) {
    stop(paste0(
      "'eIR' (", eIR, ") must be strictly less than the original ",
      "imbalance ratio IR = ", round(IR_original, 2), "."
    ))
  }

  # ── Compute number of synthetic samples ───────────────────────────────────
  if (dup_size > 0) {
    N_synthetic <- round(dup_size * num_minority)
  } else if (eIR == 1) {
    N_synthetic <- num_majority - num_minority      # perfectly balanced
  } else {
    N_synthetic <- round(num_majority / eIR) - num_minority
  }

  if (N_synthetic <= 0) {
    stop(paste0(
      "The computed number of synthetic observations is <= 0. ",
      "Check 'dup_size' and 'eIR' settings."
    ))
  }

  # ── Apply robust weighting ────────────────────────────────────────────────
  minority_weighted <- weighting(
    data       = minority_data,
    threshold  = threshold,
    weight_func = weight_func,
    cov_method = cov_method
  )
  rownames(minority_weighted) <- NULL

  # Keep only non-zero weight observations for KNN and resampling
  minority_active <- subset(minority_weighted, weights != 0)
  n_active <- nrow(minority_active)

  if (n_active < 2) {
    stop(paste0(
      "After applying the weighting function, fewer than 2 minority ",
      "observations have non-zero weight. Consider increasing 'threshold' ",
      "or using weight_func = 2 or 3."
    ))
  }

  # ── k-nearest neighbours using Mahalanobis distance ──────────────────────
  k_actual <- min(k + 1L, n_active)   # +1 because observation is its own neighbour
  feature_matrix <- as.matrix(minority_active[, seq_len(num_features)])

  knn_result <- meanShiftR::knn_meanShift(
    feature_matrix,
    feature_matrix,
    k = k_actual
  )
  # knn_result$neighbors: rows = observations, columns = neighbour indices
  # column 1 is the observation itself — we use columns 2 onwards
  neighbour_matrix <- knn_result$neighbors[, -1, drop = FALSE]
  k_use <- ncol(neighbour_matrix)   # actual neighbours available (excl. self)

  # ── Resampling step ───────────────────────────────────────────────────────
  # Sample first parents according to the probability distribution
  parent1_idx <- sample(
    seq_len(n_active),
    size    = N_synthetic,
    replace = TRUE,
    prob    = minority_active$prob
  )

  # Pre-allocate synthetic sample matrix for efficiency
  synthetic_matrix <- matrix(NA_real_,
                             nrow = N_synthetic,
                             ncol = num_features)

  for (j in seq_len(N_synthetic)) {

    # First parent
    p1 <- as.numeric(minority_active[parent1_idx[j], seq_len(num_features)])

    # Second parent: choose randomly among k neighbours of first parent
    neighbour_col  <- sample(seq_len(k_use), 1L)
    neighbour_row  <- neighbour_matrix[parent1_idx[j], neighbour_col]
    p2 <- as.numeric(minority_active[neighbour_row, seq_len(num_features)])

    # Convex combination: x_new = v * p1 + (1 - v) * p2
    v <- stats::runif(1)
    synthetic_matrix[j, ] <- v * p1 + (1 - v) * p2
  }

  # ── Assemble output ───────────────────────────────────────────────────────
  synthetic_df        <- as.data.frame(synthetic_matrix)
  colnames(synthetic_df) <- colnames(dt)[seq_len(num_features)]
  synthetic_df$class  <- target

  output <- rbind(dt, synthetic_df)
  rownames(output) <- NULL

  return(output)
}
