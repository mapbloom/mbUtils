#' Convert Decimal Hours to "HH:MM" Format
#'
#' Converts a numeric value representing hours in decimal form to a character string
#' formatted as hours and minutes ("HH:MM"). Handles rounding so that 60 minutes
#' rolls over to an additional hour.
#'
#' @param decimal_hours Numeric vector. Hours expressed as decimal values (can be positive or negative).
#'
#' @return Character vector with time formatted as zero-padded "HH:MM".
#'
#' @examples
#' convert_to_hours_minutes(1.75)  # Returns "01:45"
#' convert_to_hours_minutes(c(0.5, 2.0, 3.999))  # Returns c("00:30", "02:00", "04:00")
#'
#' @export
#' @family mbUtils
convert_to_hours_minutes <- function(decimal_hours) {
  hours <- floor(abs(decimal_hours))
  minutes <- round((abs(decimal_hours) - hours) * 60)
  if (any(minutes==60)) {
    hours[which(minutes==60)] <- hours[which(minutes==60)] + 1
    minutes[which(minutes==60)] <- 0
  }
  sprintf("%02d:%02d", hours, minutes)
}
