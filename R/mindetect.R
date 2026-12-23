#' Find minimum samples needed for a detection difference between cases and controls
#'
#' For n-samples and grouped features vector, simulate data for Y (nxp matrix of features),
#' a covariate for survival, and survival time and event status. A matrix Zt for the design
#' of the features, containing indicators for group membership of the features.
#' 
#' @param ncase the number of case samples in the experiment
#' @param ncontrol number of control samples in the experiment
#' @param pval p-value cutoff for testable difference in detection between cases and controls
#' 
#' @details uses a chi-square test assuming either all detected samples are either cases or controls
#' at the minimal number of samples detectable.
#' 
#' @return numeric value of the number of samples needed to be able to find a difference in detection
#' 
#' @export
#' @examples
#' mindetect(ncase=10,    ncontrol=10,    pval=0.1)
#' mindetect(ncase=10,    ncontrol=20,    pval=0.05)
#' mindetect(ncase=20,    ncontrol=10,    pval=0.05)
#' mindetect(ncase=40,    ncontrol=15,    pval=0.05)

mindetect <- function(ncase, ncontrol, pval=.05) {

    if(is.null(ncase) | is.null(ncontrol) | ncase<5 | ncontrol<5) {
        warning("invalid ncase or ncontrol")
        ret <- -1 
    } else {
            
        options(warn=-1)
        casenum <- 2:(ncase)
        controlnum <- 2:(ncontrol)
        testdf <- data.frame(ncase=c(casenum, rep(0, length(controlnum))),
                             ncontrol=c(rep(0, length(casenum)), controlnum))
                             
      
      testdf$prop.pval <- apply(testdf[, c("ncase", "ncontrol")], 1,
           function(x, na = ncase, nb = ncontrol) {
               chisq.test(x = rbind(c(x), c(na, nb)))$p.value
           })
  
  
      testdf$diff.pval <- testdf$prop.pval - pval    
      nobs <- with(testdf[testdf$diff.pval <= 0,], 
                        ncase + ncontrol)
        
      ret <- min(nobs, na.rm=TRUE)
    }
    return(ret)
}
