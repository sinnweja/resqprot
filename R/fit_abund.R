## abundance model, using the proDA model.
fit_abund <- function(protmat, group, minobs=5, method="proDA", eps=.01, glm.imp.level=.2) {

  casegroup <- ifelse(group==1, "case", "control")
  ## input expects rows as proteins; transpose for proDA
  protmat <- t(protmat)

  ## check the method, if unmatched to expected, set to proDA
  if(!(method %in% c("proDA", "glm"))) {
      warning(paste0("method: ", method, " not matched, setting to proDA."))
      method <- "proDA"
  }
            
  features <- data.frame(feature_id = rownames(protmat), nobs=rowSums(!is.na(protmat)))
  protsub <- protmat[features$nobs >= minobs,]
  ## glm run
  if(method == "glm") {
      fit.glm <- fit_abund_glm(t(protsub), group, minobs=minobs, imp.level=glm.imp.level)
      df.abund <- fit.glm %>% mutate(abund_log2fc=abund_beta)
  }
  
  if(method == "proDA") {  
    fit.proda <- proDA::proDA(
                            protsub, #protmat,
                            epsilon=eps, # method default 0.001
                            max_iter=12, # method default is 20
                            ##n_subsample=ceiling(.5*length(casegroup)),
                            design = casegroup)
   
    ## Test the cancer-control abundance contrast for every protein.
    df.abund <- as.data.frame(
        proDA::test_diff(
                   fit.proda,
                   contrast = "case - control", 
                   sort_by = NULL,
                   n_max = Inf
               ) %>% mutate(
                         feature_id = name,
                         abund_p = pval,
                         abund_log2fc = diff,
                         proda_t = t_statistic,
                         abund_se = se, 
                         abund_model="proDA"
                     )
    )
  }

    if(is.null(df.abund)) {
        warning("abundance method ", method, " not found")
        df.abund <- data.frame(feature_id=NA,, nobs=NA, abund_log2fc=NA,
                               abund_se=NA, abund_p=NA, abund_model=NA)
    } 
    df.abund <- merge(df.abund, features, by="feature_id", all.x=TRUE, all.y=TRUE)
    df.abund$abund_model[is.na(df.abund$abund_model)] <- "insufficient_obs"  
    return(df.abund %>% select(feature_id, nobs, abund_log2fc, abund_se, abund_p, abund_model))

    
}




## Function to fit abundance trends in non-missing protein abundance
fit_abund_glm <- function(ymat, case, minobs=6, imp.level=.2) {
  res <- bind_rows(lapply(seq_len(ncol(ymat)), function(j) {
    bind_cols(
      tibble(feature_id = colnames(ymat)[j]),
      fit_abund_glmi(ymat[,j], case=case, minobs=minobs, imp.level=imp.level)
   )
  }))
  
  return(as.data.frame(res))
}
fit_abund_glm_logistic <- function(ymat, case, minobs=6, imp.level=.2) {
  res <- bind_rows(lapply(seq_len(ncol(ymat)), function(j) {
    bind_cols(
      tibble(feature_id = colnames(ymat)[j]),
      fit_abund_glmi_logistic(ymat[,j], case=case, minobs=minobs, imp.level=imp.level)
   )
  }))
  
  return(as.data.frame(res))
}

fit_abund_glmi_logistic <- function(yvec, case=case, minobs=6, imp.level=0.2) {

    if(sum(!is.na(yvec)) > minobs) {
        ## sufficient for abundance
        if(imp.level > 0) {
            yvec[is.na(yvec)] <- min(yvec, na.rm=TRUE) * imp.level
        }
        fit <- tryCatch(glm(case ~ yvec, family="binomial"), error=function(e) NULL)
        if(!is.null(fit)) {
            fitout <- summary(fit)$coeff
            ## insert logic if no fit
            fiti <- data.frame(abund_beta=fitout[2,1], abund_se=fitout[2,2],
                           abund_p=fitout[2,4], 
                           abund_model="glm_logistic")
            return(fiti)
        } else {
            ## bad fit
            fiti <- data.frame(abund_beta=NA, abund_se=NA, abund_p=NA,
                               abund_model="improper fit")
        }
    } else {
    ## failed minobs
      fiti <- data.frame(abund_beta=NA, abund_se=NA, abund_p=NA,
                           abund_model="insufficient data")
    }
    return(fiti)
}
fit_abund_glmi <- function(yvec, case=case, minobs=6, imp.level=0.2) {

    if(sum(!is.na(yvec)) > minobs) {
        ## sufficient for abundance
        if(imp.level > 0) {
            yvec[is.na(yvec)] <- min(yvec, na.rm=TRUE) * imp.level
        }
        fit <- tryCatch(glm(yvec ~ case, family="gaussian"), error=function(e) NULL)
        if(!is.null(fit)) {
            fitout <- summary(fit)$coeff
            ## insert logic if no fit
            fiti <- data.frame(abund_beta=fitout[2,1], abund_se=fitout[2,2],
                           abund_p=fitout[2,4], 
                           abund_model="glm")
            return(fiti)
        } else {
            ## bad fit
            fiti <- data.frame(abund_beta=NA, abund_se=NA, abund_p=NA,
                               abund_model="improper fit")
        }
    } else {
    ## failed minobs
      fiti <- data.frame(abund_beta=NA, abund_se=NA, abund_p=NA,
                           abund_model="insufficient data")
    }
    return(fiti)
}

