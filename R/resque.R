#' Combined test for detection and abundance tests for label-free mass-spec proteomics
#'
#' @param protmat matrix of proteins (columns) for a set of samples (rows)
#' @param case vector of case-control status (values 1=case, 0=control) to match samples in rows of protmat
#' @param minobs.abund minimum of samples to use for testing in small groups for abundance.
#' @param minobs.det minimum of samples to use for testing in small groups for detection.
#' @param method.det method for detection testing. firth-logistic and prop-test supported.
#' @param method.abund method for abundance testing. proDA and GLM supported.
#' @param epsilon.abund convergence paramater for abundance test when proDA method is used
#' @param glm.imp.level imputation level for missing values in glm abundance method, proportion of the lowest non-missing value per protein.
#' @param pcut for applying the minobs to detection test, the p-value at which the difference in proportions in detection between cases and controls would be significant if all detected were in either group
#' @returns data.frame of test results for both tests, and cct_p for combined test
#' @example
#' nprot <- 100
#' sim.effect <- c(2)
#' set.seed(101010)
#' sim.N20 <- proDA::generate_synthetic_data(n_proteins=nprot,
#' n_conditions=2,effect_size=sim.effect, n_replicates=20,
#' dropout_curve_position=20.5, dropout_curve_scale= -2)
#' simprot20 <- t(sim.N20$Y)
#' case20 <- 1*grepl("Condition_2",sim.N20$group)
#' n.minobs <- mindetect(ncase=sum(case20==1), ncontrol=sum(case20==0), pval=0.05)
#' set.seed(1010)
#' resq.m5 <- resque(simprot20, case=case20, minobs.det=n.minobs, minobs.abund=6)
#' resq.m5[1:5,]
#' @export

resque <- function(protmat, case, minobs.abund=NULL, minobs.det=NULL, method.det="firth-logistic", method.abund="proDA", epsilon.abund=0.02, pcut=0.05, glm.imp.level=.2) {

    ## columns of protmat are samples (length of case vec)
    if(nrow(protmat) != length(case)) {
        stop("protmat and case do not match dimensions")
    }
    
    detmat <- !is.na(protmat)
    detmod <- fit_detect(detmat, case, minobs=minobs.det, method=method.det)
    abundmod <- fit_abund(protmat, case, minobs=minobs.abund, method=method.abund, eps=epsilon.abund, glm.imp.level=glm.imp.level)
    
    df.comb <- merge(detmod, abundmod, by = "feature_id", all.x=TRUE, all.y=TRUE)
    
    ## deprecated: fisher's combined p-value, which assumes independence
    ##df.comb$fisher_p <- apply(df.comb[,c("det_p","abund_p")], 1,
    ##                        function(x) fisher_method(x)$p.value)
    
    ## considered applying weights according to total sample size used in each test
    ## but this makes little difference
    
    df.comb$cct_p <- apply(df.comb[,c("det_p","abund_p", "nobs")], 1,
                                function(x, ncase=length(case)) {
                                  wt = c((ncase-x[3])/ncase, x[3]/ncase);
                                  return(cct(x[1:2],weights=wt))
                                }
                           )
    
    df.comb$category <- with(df.comb, ifelse(!is.na(det_p) & det_p < pcut & !is.na(abund_p) & abund_p < pcut, "det+abund",
                            ifelse(abund_p < pcut, "abund_only",
                              ifelse(det_p < pcut, "det_only",     
                              ifelse(is.na(det_p) & is.na(abund_p), "not-tested","not-signif")))))
    return(as.data.frame(df.comb))
    
}

