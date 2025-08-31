#' Calculate Likelihood for Normal Distribution in VS-Lite Model
#'
#' Computes the log-likelihood of observed tree ring width data under a normal distribution
#' assumption, comparing VS-Lite model predictions against actual observations.
#'
#' @param pValues Numeric vector. Parameter values to be evaluated in the likelihood function.
#' @param sum Logical. If \code{TRUE} (default), returns the sum of log-likelihood values.
#'            Currently not used in the function but maintained for consistency with similar functions.
#'
#' @return A numeric value representing the log-likelihood. Returns \code{-Inf} for
#'         invalid or boundary conditions (NaN, NA, or zero likelihood).
#'
#' @details
#' The function performs the following steps:
#' \enumerate{
#'   \item Updates model parameters with provided values
#'   \item Generates predictions using the VS-Lite model
#'   \item Standardizes both predicted and observed tree ring width data to z-scores
#'   \item Computes log-likelihood using normal distribution density function
#'   \item Handles boundary conditions to ensure numerical stability
#' }
#'
#' The likelihood is calculated as the sum of log probabilities from a normal distribution
#' where the mean is the observed z-scores and the standard deviation is parameter p[12].
#' The first year of data is excluded from the analysis as it often serves as initialization.
#'
#' @examples
#' \dontrun{
#' # Example usage:
#' result <- likelihood_normal_vslite(pValues = c(1, 18, 0.1, 0.4, 0.76, 0.01,0.093,1.886,5.8,1000,0.7))
#' }
#'
#' @seealso
#' \code{\link[stats]{dnorm}} for normal distribution density function,
#' \code{\link{VSLite}} for the VS-Lite model implementation
#'
#' @export

likelihood_normal_vslite <- function(pValues, sum = TRUE) {
  # Update parameters with provided values
  p <- par$def
  p[parSel] <- pValues

  # Generate predictions using VS-Lite model
  predicted <- VSLite(syear = syear, eyear = eyear, phi = sitecoords[1],
                      T = Tmp, P = P, p = p[1:11])

  # Calculate z-scores for predicted tree ring width (excluding first year)
  zscore_predict_trw <- (predicted$trw[2:(eyear - syear + 1)] -
                           mean(predicted$trw[2:(eyear - syear + 1)])) /
    sd(predicted$trw[2:(eyear - syear + 1)])

  # Calculate z-scores for observed tree ring width (excluding first year)
  zscore_observe_trw <- (trw.obs[2:(eyear - syear + 1)] -
                           mean(trw.obs[2:(eyear - syear + 1)])) /
    sd(trw.obs[2:(eyear - syear + 1)])

  # Compute log-likelihood using normal distribution
  llvalues <- sum(stats::dnorm(zscore_predict_trw,
                               mean = zscore_observe_trw,
                               sd = p[12],
                               log = TRUE)) |>
    unlist() |>
    sum()

  # Handle boundary conditions: invalid values return -Inf
  if (is.nan(llvalues) | is.na(llvalues) | llvalues == 0) {
    llvalues <- -Inf
  }

  return(llvalues)
}
