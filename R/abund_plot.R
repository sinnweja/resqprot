

abund_plot <- function(prot, group, pname="protein", color.group=c("blue","green"),
                         nbins=30, imp.level=c("case"=.25, "control"=.2)) { #c(case=.25, control=.2) {

   
   if(any(is.na(prot))) {
        impcase <- imp.level['case'] * min(prot, na.rm=TRUE)
        impcontrol <- imp.level['control'] * min(prot, na.rm=TRUE)
        prot[is.na(prot) & group==0] <- impcontrol
        prot[is.na(prot) & group==1] <- impcase
   }
   if(length(color.group) != length(unique(group))) {
       message("number of groups not equal to number of colors")
       color.group <- RColorBrewer:::brewer.pal(length(unique(group)), "Set1")
   }
   
   protdf <- data.frame(prot=prot, group=ifelse(group==0,"control","case"))
    
   ggplot(protdf, aes(x = prot, fill = group)) +
   geom_histogram(position = "identity", alpha = 0.5, bins=nbins) +
   scale_fill_manual(values = color.group) +
   theme_minimal() +
   xlab(paste0(pname, " log2-intensity")) +    
   theme(legend.position = "top")
}
