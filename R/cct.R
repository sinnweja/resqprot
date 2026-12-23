
#' An analytical p-value combination method using the Cauchy distribution
#'
#' The \code{cct} function takes in a numeric vector of p-values, a numeric
#' vector of non-negative weights, and return the aggregated p-value using Cauchy method.
#' @param pvals a numeric vector of p-values, where each of the element is
#' between 0 to 1, to be combined.
#' @param weights a numeric vector of non-negative weights. If \code{NULL}, the
#' equal weights are assumed (default = NULL).
#' @return The aggregated p-value combining p-values from the vector \code{pvals}.
#' @examples pvalues <- c(2e-02, 4e-04, 0.2, 0.1, 0.8)
#' @examples cct(pvals = pvalues)
#' @references Liu, Y., & Xie, J. (2020). Cauchy combination test: a powerful test
#' with analytic p-value calculation under arbitrary dependency structures.
#' \emph{Journal of the American Statistical Association}, \emph{115}(529), 393-402.
#' (\href{https://doi.org/10.1080/01621459.2018.1554485}{pub})
#' @export

cct <- function(pvals, weights=NULL, eps=0.001){

    
  #### check if all pvals NA
  if(sum(is.na(pvals))==length(pvals)) {
        pvals[is.na(pvals)] <- 1.0 - eps
  }
  
  ## if a portion of p-val is NA, make them the mean of the others
  pvals[is.na(pvals)] <- mean(pvals, na.rm=TRUE)
    
  ## check if any pvals equal to 1   
  if(sum(pvals >= 1.0)>0) {
        pvals[pvals >= 1.0] <- 1.0 - eps
  }
   

  #### check the validity of weights (default: equal weights)
  if(is.null(weights) | any(weights < 0)) {
    weights <- rep(1/length(pvals),length(pvals))
  }
  ## standardize wgts to sum to 1
  if(sum(weights) != 1) {
    weights <- weights/sum(weights)
  }
    
  #### check if there are very small non-zero p-values
  is.small <- (pvals < 1e-10)
  if (sum(is.small) == 0){
    cct.stat <- sum(weights*tan((0.5-pvals)*pi))
  } else{
    cct.stat <- sum((weights[is.small]/pvals[is.small])/pi)
    cct.stat <- cct.stat + sum(weights[!is.small]*tan((0.5-pvals[!is.small])*pi))
  }

  #### check if the test statistic is very large.
  if(is.na(cct.stat) | cct.stat > 1e+10){
    cct.stat <- 1e+10
    pval <- (1/cct.stat)/pi
  } else{
    pval <- 1-pcauchy(cct.stat)
  }
  return(pval)
}
