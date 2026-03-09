
#' Haberman Survival Imbalanced Dataset
#'
#' Binary imbalanced dataset from Haberman survival study (1958-1970).
#' Minority class represents patients who did not survive 5+ years
#' after breast cancer surgery.
#'
#' @format A data frame with 306 rows and 4 columns:
#' \describe{
#'   \item{age}{Age of patient at operation (numeric).}
#'   \item{year}{Year of operation, 1958-1969 (numeric).}
#'   \item{nodes}{Number of positive axillary nodes detected (numeric).}
#'   \item{class}{\code{"negative"} = survived 5+ years (n=225);
#'     \code{"positive"} = did not survive (n=81). IR = 2.78.}
#' }
#' @source KEEL Repository \url{https://sci2s.ugr.es/keel/}. Used as benchmark
#'   dataset in Hawrami et al. (2025).
#' @examples
#' data(haberman)
#' table(haberman$class)
#' balanced <- ROBOS_RM_SMOTE(dt = haberman, target = "positive", eIR = 1)
#' table(balanced$class)
"haberman"

