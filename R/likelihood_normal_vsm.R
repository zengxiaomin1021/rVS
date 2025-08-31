#' Calculate Likelihood for Normal Distribution in VSM Model
#'
#' Computes the log-likelihood of observed tree ring width data under a normal distribution
#' assumption, comparing VSM model predictions against actual observations.
#'
#' @param pValues Numeric vector. Parameter values to be evaluated in the likelihood function.
#' @param sum Logical. If \code{TRUE} (default), returns the sum of log-likelihood values;
#'            if \code{FALSE}, returns individual likelihood values.
#'
#' @return A numeric value representing the log-likelihood. Returns \code{-Inf} for
#'         invalid or boundary conditions (NaN, NA, or zero likelihood).
#'
#' @details
#' The function performs the following steps:
#' \enumerate{
#'   \item Updates model parameters with provided values
#'   \item Generates predictions using the VSM model
#'   \item Standardizes both predicted and observed tree ring width data to z-scores
#'   \item Computes log-likelihood using normal distribution density function
#'   \item Handles boundary conditions to ensure numerical stability
#' }
#'
#' The likelihood is calculated as the sum of log probabilities from a normal distribution
#' where the mean is the observed z-scores and the standard deviation is parameter p[45].
#'
#' @examples
#' \dontrun{
#' # Example usage:
#' result <- likelihood_normal_vsm(pValues = c(0, 3, 10,	26, 35, 0.006, 0.08, 0.45, 0.84, 300, 0.21, 0.7, 0.01, 820, 0.005, 30, 0.65, 0.25, 0.18, 20, 10, 0.006, 30, 3, 0, 0, 1, 50, 14, 10, 1, 0.04, 0.6, 1.9, 0.25, 0.42, 2.5, 0.04, 1, 8, 9, 9.5, 10, 0.2, 0.5))
#' }
#'
#' @seealso \code{\link[stats]{dnorm}} for normal distribution density function
#'
#' @export

likelihood_normal_vsm <- function(pValues, sum = TRUE) {
  # Update parameters with provided values
  p <- par$def
  p[parSel] <- pValues

  # Generate predictions using VSM model
  predicted <- VSM_R(T = T_r, P = P_r, phi = phi, syear = syear, eyear = eyear,
                     p = p[1:44])

  # Calculate z-scores for predicted tree ring width (excluding first year)
  zscore_predict_trw <- (predicted$trw[2:(eyear - syear + 1)] -
                           mean(predicted$trw[2:(eyear - syear + 1)])) /
    sd(predicted$trw[2:(eyear - syear + 1)])

  # Calculate z-scores for observed tree ring width (excluding first year)
  zscore_observe_trw <- (RW[2:(eyear - syear + 1)] -
                           mean(RW[2:(eyear - syear + 1)])) /
    sd(RW[2:(eyear - syear + 1)])

  # Compute log-likelihood using normal distribution
  llvalues <- sum(stats::dnorm(zscore_predict_trw,
                               mean = zscore_observe_trw,
                               sd = p[45],
                               log = TRUE)) |>
    unlist() |>
    sum()

  # Handle boundary conditions: invalid values return -Inf
  if (is.nan(llvalues) | is.na(llvalues) | llvalues == 0) {
    llvalues <- -Inf
  }

  return(llvalues)
}
