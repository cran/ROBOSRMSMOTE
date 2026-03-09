#' Get Robust Center and Covariance Matrix
#'
#' Computes a robust estimate of the center (location) and covariance matrix
#' for a given dataset using one of seven supported robust estimators.
#'
#' @param data A numeric matrix or data frame containing only the feature
#'   columns (no class column). Rows are observations, columns are variables.
#' @param method A character string specifying the robust covariance estimator.
#'   One of \code{"mcd"}, \code{"mve"}, \code{"mest"}, \code{"mmest"},
#'   \code{"sde"}, \code{"sest"}, or \code{"ogk"}. Default is \code{"mcd"}.
#'
#' @details
#' The following estimators are available via the \pkg{rrcov} package:
#' \describe{
#'   \item{\code{mcd}}{Minimum Covariance Determinant (Rousseeuw & Driessen, 1999).
#'     The default and most widely used robust estimator. Suitable for most cases.}
#'   \item{\code{mve}}{Minimum Volume Ellipsoid (Rousseeuw & Van Zomeren, 1990).
#'     An alternative to MCD, generally slower.}
#'   \item{\code{mest}}{M-estimator of location and scatter. Iteratively
#'     re-weighted least squares approach.}
#'   \item{\code{mmest}}{MM-estimator. Combines high breakdown point with
#'     high efficiency.}
#'   \item{\code{sde}}{Stahel-Donoho Estimator. Projection-based robust
#'     estimator, useful for high-dimensional data.}
#'   \item{\code{sest}}{S-estimator. High breakdown point estimator based
#'     on minimizing a robust scale.}
#'   \item{\code{ogk}}{Orthogonalized Gnanadesikan-Kettenring estimator.
#'     Fast and stable for moderate dimensions.}
#' }
#'
#' @return A list with two elements:
#' \describe{
#'   \item{\code{center}}{A numeric vector of length \code{ncol(data)}
#'     representing the robust location estimate.}
#'   \item{\code{cov}}{A numeric matrix of size \code{ncol(data) x ncol(data)}
#'     representing the robust covariance matrix estimate.}
#' }
#'
#' @references
#' Rousseeuw, P.J. and Driessen, K.V. (1999). A fast algorithm for the
#' minimum covariance determinant estimator. \emph{Technometrics}, 41(3), 212-223.
#'
#' Todorov, V. and Filzmoser, P. (2009). An object-oriented framework for
#' robust multivariate analysis. \emph{Journal of Statistical Software}, 32(3), 1-47.
#'
#' @examples
#' # Generate a simple numeric dataset
#' set.seed(42)
#' X <- matrix(rnorm(100 * 3), nrow = 100, ncol = 3)
#'
#' # MCD estimator (default)
#' result_mcd <- get_robust_cov(X, method = "mcd")
#' result_mcd$center
#' result_mcd$cov
#'
#' # OGK estimator
#' result_ogk <- get_robust_cov(X, method = "ogk")
#' result_ogk$center
#'
#' @export
get_robust_cov <- function(data, method = "mcd") {

  # ── Input validation ──────────────────────────────────────────────────────
  if (!is.matrix(data) && !is.data.frame(data)) {
    stop("'data' must be a numeric matrix or data frame.")
  }

  data <- as.matrix(data)

  if (!is.numeric(data)) {
    stop("'data' must contain only numeric values.")
  }

  if (nrow(data) < 2) {
    stop("'data' must have at least 2 rows.")
  }

  if (ncol(data) < 1) {
    stop("'data' must have at least 1 column.")
  }

  valid_methods <- c("mcd", "mve", "mest", "mmest", "sde", "sest", "ogk")
  method <- tolower(trimws(method))

  if (!method %in% valid_methods) {
    stop(paste0(
      "'method' must be one of: ",
      paste(valid_methods, collapse = ", "),
      ". Received: '", method, "'."
    ))
  }

  # ── Fit robust estimator ──────────────────────────────────────────────────
  fit <- switch(method,
    "mcd"   = rrcov::CovMcd(data),
    "mve"   = rrcov::CovMve(data),
    "mest"  = rrcov::CovMest(data),
    "mmest" = rrcov::CovMMest(data),
    "sde"   = rrcov::CovSde(data),
    "sest"  = rrcov::CovSest(data),
    "ogk"   = rrcov::CovOgk(data)
  )

  # ── Return center and covariance ──────────────────────────────────────────
  list(
    center = fit@center,
    cov    = fit@cov
  )
}
