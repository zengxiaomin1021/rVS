#' @title Check if a Year is a Leap Year
#'
#' @description This function determines whether a given year is a leap year according to
#'     the Gregorian calendar rules.
#'
#' @param x An integer representing the year to be checked.
#'
#' @return A logical value: \code{TRUE} if the year is a leap year, \code{FALSE} otherwise.
#'
#' @details
#' A year is a leap year if it satisfies one of the following conditions:
#' \itemize{
#'   \item Divisible by 4 but not by 100 (e.g., 2020, 2024)
#'   \item Divisible by 400 (e.g., 2000, 2400)
#' }
#' Years divisible by 100 but not by 400 are NOT leap years (e.g., 1900, 2100).
#'
#' @examples
#' leap(2000)  # TRUE - divisible by 400
#' leap(2020)  # TRUE - divisible by 4 but not by 100
#' leap(1900)  # FALSE - divisible by 100 but not by 400
#' leap(2021)  # FALSE - not divisible by 4
#'
#' @export

leap <- function(x) {
  # First condition: must be divisible by 4
  if (x %% 4 == 0) {

    # Second condition: either divisible by 400, OR not divisible by 100
    if (((x %% 100 == 0) & (x %% 400 == 0)) | (x %% 100 != 0)) {
      return(TRUE)  # Meets leap year criteria
    } else {
      return(FALSE) # Century year not divisible by 400
    }

  } else {
    # Not divisible by 4 - definitely not a leap year
    return(FALSE)
  }
}
