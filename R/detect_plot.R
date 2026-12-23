
#' Detection and missing percentage plot
#'
#' @param protmat matrix of proteins (columns) for a set of samples (rows)
#' @param case vector of case-control status (values 1=case, 0=control) to match samples in rows of protmat
#' @param misspct level of percent missingness at which proteins with lower pct to annotate on the plot
#' @param pcut p-value cutoff for which a simple detection test would have power to detect
#' @param minobs minimum observed values for a protein to be tested
#' @param col.misspct color for proteins under misspct threshold
#' @param col.null color for proteins that are not significant
#' @param col.excluded color for proteins not tested with minobs cutoff
#' @param pch.det plot character (character or numeric code) for displaying proteins which would be significant at pcut level for the detection differences between cases and controls
#' @param pch.null plot character (character or numeric code) for displaying proteins not significant for detection test
#' @returns nothing
#' @export

detect_plot <- function(protmat, case, cex = 2, minobs = 3, misspct = 0.5, 
                                   jitfactor = 1.5, pcut = 0.05,
                                   col.null = "royalblue", pch.det = "x", pch.null = "o", 
                                   col.misspct = "red", col.excluded = "gray") {
  
  ## Assume case is 0/1, no missings
  ncase <- sum(case == 1)
  ncontrol <- sum(case == 0)
  
  ## Assume protmat has rows as samples, columns as proteins
  protmetrics <- data.frame(
    id = colnames(protmat),
    Case_N_detect = colSums(!is.na(protmat[which(case == 1), , drop = FALSE])),
    Control_N_detect = colSums(!is.na(protmat[which(case == 0), , drop = FALSE]))
  )
  
  protmetrics$excluded <- (protmetrics$Case_N_detect + protmetrics$Control_N_detect) < minobs
  protmetrics$misspct.all <- (protmetrics$Case_N_detect + protmetrics$Control_N_detect) / length(case)
  protmetrics$misspct.case <- protmetrics$Case_N_detect / ncase
  protmetrics$misspct.control <- protmetrics$Control_N_detect / ncontrol
  
  protmetrics$p.chisq <- apply(
    protmetrics[, c("Case_N_detect", "Control_N_detect")], 1,
    function(x, na = ncase, nb = ncontrol) {
      chisq.test(x = rbind(c(x), c(na, nb)))$p.value
    }
  )
  
  ## Create categorical variables for clean ggplot2 aesthetic mapping
  miss_label <- paste0("miss pct > ", format(1 - misspct))
  sig_label  <- paste0("det pval < ", pcut)
  
  protmetrics$status <- ifelse(
    protmetrics$excluded, "excluded",
    ifelse(protmetrics$misspct.all <= misspct, miss_label, "null")
  )
  protmetrics$sig <- ifelse(protmetrics$p.chisq < pcut, "sig", "nonsig")
  
  ## Match base R's jitter() spread: amount = factor * z / 50
  jit_w <- jitfactor * diff(range(protmetrics$Control_N_detect)) / 50
  jit_h <- jitfactor * diff(range(protmetrics$Case_N_detect)) / 50

  ## Build ggplot
  p <- ggplot(protmetrics, aes(x = Control_N_detect, y = Case_N_detect)) +
    geom_point(
      aes(color = status, shape = sig, size = sig),
      position = position_jitter(width = jit_w, height = jit_h)
    ) +
    scale_color_manual(
      values = setNames(
        c(col.excluded, col.misspct, col.null),
        c("excluded", miss_label, "null")
      ),
      breaks = c("excluded", miss_label, "null"),
      labels = c("excluded", miss_label, sig_label)
    ) +
    scale_shape_manual(
      values = c("sig" = pch.det, "nonsig" = pch.null),
      guide = "none"
    ) +
    scale_size_manual(
      values = c("sig" = cex * 2, "nonsig" = cex),
      guide = "none"
    ) +
    ## Override legend shapes/sizes so the third entry uses pch.det
    guides(color = guide_legend(
      override.aes = list(
        shape = c(pch.null, pch.null, pch.det),
        size = c(cex, cex, cex * 2)
      )
      )) + 
    theme_bw() 
  
  return(p)
}
