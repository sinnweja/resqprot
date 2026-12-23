
volcano_plot <- function(df, add.label=FALSE, cex.null=.25, cex.signif=1, min.pdigits=15,
                          cex.label=.3, pcut.signif=0.05, pcut.label=0.001) {

    df[is.na(df$det_p),"det_p"] <- .95
    df[is.na(df$abund_p),"abund_p"] <- .95

    df[-1*log10(df$abund_p) > min.pdigits,"abund_p"] <- 1*10^-(1*min.pdigits)
    df[is.na(df$abund_log2fc),"abund_log2fc"] <- 1.0
    
    df$plot_label <- ""
    if(add.label) {
        df$plot_label <- with(df, ifelse(cct_p < pcut.label, feature_id,""))
    }
    df$abund_group <- with(df, ifelse(abund_p <= pcut.signif, "abund_signif","abund_non-signif"))           
    df$colgrp <- with(df, ifelse(det_p <= pcut.signif & det_or < 1.0, "det_p sig, OR < 1", #"cyan",
                          ifelse(det_p <= pcut.signif & det_or > 1.0, "det_p sig, OR > 1", #"red",
                          ifelse(abund_p <= pcut.signif, "abund_p sig",
                          "non-signif"))))
    
    xmax <- max(c(1,max(abs(range(df$abund_log2fc, na.rm=TRUE))))) * 1.05
    xlims <- c(-1*xmax, xmax)
    ymax <- max(c(2,max(-1*log10(df$abund_p),na.rm=TRUE))) * 1.05
    ylims <- c(0,ymax)
  
    ## 4. Generate the volcano plot
    gp <- ggplot(df, aes(x = abund_log2fc, y = -1*log10(abund_p), label=plot_label, shape=abund_group)) +
        ## Plot points colored by one variable
        geom_point(aes(color = colgrp), alpha = 0.8, size = 2.5) +
        scale_shape_manual(values = c("abund_signif" = "diamond", "abund_non-signif" = "circle")) +
      coord_cartesian(xlim = xlims, ylim=ylims) +
      ## Add non-overlapping labels from a different variable
      geom_text_repel(
          aes(label = plot_label),
          #text.colour="black"          
          max.overlaps = 15,
          box.padding = 0.4,
          na.rm = TRUE
      ) + 
      ## Add threshold reference lines
      geom_hline(yintercept = -log10(pcut.signif), linetype = "dashed", color = "grey40") +
     
      ## Customize colors (grey out non-significant points)
      scale_color_manual(
          values = c(
              "det_p sig, OR < 1" = "cyan",
              "det_p sig, OR > 1" = "red",
              "abund_p sig" = "black",
              "non-signif" = "grey80"
          )
  ) +
  ## Clean theme and labels
  theme_classic() +
  labs(
    x = expression(log[2]("Fold Change")),
    y = expression(-log[10]("p-value")),
    color = "Category"
  )
  return(gp)    
}
