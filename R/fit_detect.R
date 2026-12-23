
## Define a function to fit the detection component for one protein.
## Input y is one column of det.mat:
## TRUE/FALSE for detected/missing across samples

fit_detect <- function(ymat, case, minobs=4, method="firth-logistic") {
  
  ret <- bind_rows(lapply(seq_len(ncol(ymat)), function(j) {
    bind_cols(
      tibble(feature_id = colnames(ymat)[j]),
      fit_detecti(ymat[,j], case=case, minobs=minobs, method=method)
   )
  }))
##  %>%  mutate(
## Adjust detection-model p-values across all protein features.
##    det_p_fdr = p.adjust(det_p, method = "fdr"),
##    det_p_bh= p.adjust(det_p, method="BH") )
  return(as.data.frame(ret))
}

    

fit_detecti <- function(y, case, minobs=4, method="firth-logistic") {
  ## Convert TRUE/FALSE to 1/0.
  y <- as.integer(y)
  #detcase <- sum(y[case==1])
  #detcont <- sum(y[case==0])
  dd <- data.frame(
    detected = y,
    case = as.integer(case)
  )
  
    ## If the feature is always detected or always missing, there is no variation to model.
    ## also catch to not estimate if too few detected or un-detected
  if ((length(unique(y)) < 2)  | (sum(y) < minobs) | ((length(y) - sum(y)) < minobs)) {
      return(tibble(
        det_case_pct=sum(dd$detected[dd$case==1])/sum(dd$case==1),
        det_control_pct=sum(dd$detected[dd$case==0])/sum(dd$case==0),         
        det_beta = NA_real_,
        det_se = NA_real_,
        det_or = NA_real_,
        det_p = NA_real_,
        det_model = "insufficient_detection"
    ))
  }

    ## simple test of proportions
    if(method == "prop-test") {
      tab <- table(dd$case, dd$detected)
      propout <- prop.test(tab)
      or <- (propout$estimate[1]/(1-propout$estimate[1])) / (propout$estimate[2]/(1-propout$estimate[2]))
      return(data.frame(
        det_case_pct=sum(dd$detected[dd$case==1])/sum(dd$case==1),
        det_control_pct=sum(dd$detected[dd$case==0])/sum(dd$case==0),  
        det_beta = log(or),
        det_se = NA, 
        det_or = or,
        det_p = propout$p.value,
        det_model = "prop-test"
    ))
  }
  ## Create model data.
  ## detected is the binary outcome.
    
  ## Prefer brglm2 if available.
  ## brglm2 fits bias-reduced logistic regression, which is useful when
  ## detection is rare or when there is near-complete separation between groups.
  if (method == "firth-logistic") {
    fit <- tryCatch(
      glm(
        detected ~ case,
        data = dd,
        family = binomial(),
        method = brglm2::brglmFit,
        type = "AS_mean"
      ),
      error = function(e) NULL
    )

    ## If the model fit succeeds, extract the coefficient, standard error,
    ## odds ratio, and p-value for cancer/control detection difference.
    if (!is.null(fit)) {
      ss <- coef(summary(fit))

      return(data.frame(
        det_case_pct=sum(dd$detected[dd$case==1])/sum(dd$case==1),
        det_control_pct=sum(dd$detected[dd$case==0])/sum(dd$case==0),  
        #det_case=sum(dd$detected[dd$case==1]),
        #det_control=sum(dd$detected[dd$case==0]),
        det_beta = ss["case", "Estimate"],
        det_se = ss["case", "Std. Error"],
        det_or = exp(ss["case", "Estimate"]),
        det_p = ss["case", "Pr(>|z|)"],
        det_model = "firth_logistic"
      ))
    }
  }
  ## if fit does not work, this was a step to still use fishers exact test
  ## Extract Fisher's exact test p-value for association between group and detection.
  #p <- suppressWarnings(fisher.test(tab)$p.value)

  #tibble(
  #  det_case_pct=NA_real_,
  #  det_control_pct=NA_real_,
  #  det_beta = NA_real_,
  #  det_se = NA_real_,
  #  det_or = NA_real_,
  #  det_p = p,
  #  det_model = "fisher_exact"
  #)
}

