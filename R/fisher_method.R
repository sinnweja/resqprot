## 8/12/26:
## borrow code from RecordTest package on github: https://github.com/JorgeCastilloMateo/RecordTest/
## update for use 

#' Fisher method of combining p-values from independent tests
#'
#' @param p.values vector of p-values
#' @param na.rm logical, if TRUE, remove NA p-values before combining
#' @returns an S3 structure with htest for hypothesis test class 
#' @export

fisher_method <- function(p.values, na.rm=TRUE) {
  
  DNAME <- deparse(substitute(p.values))
  METHOD <- "Fisher's method (Fisher's combined probability test)"
  if(na.rm) {
    p.values <- p.values[!is.na(p.values)] ## line added for robustness, after git download
  }
    
  if (!all(p.values >= 0) || !all(p.values <= 1)) { 
    stop("'p.values' should take values between 0 and 1") 
  }
  
  X0 <- c("X-squared" = -2 * sum(log(p.values)))
  df <- c("df" = 2 * length(p.values))
  
  pv <- stats::pchisq(q = X0, df = df, lower.tail = FALSE)
  
  structure(list(statistic = X0, parameter = df,
                 p.value = pv, 
                 method = METHOD, data.name = DNAME), class = "htest")
}
