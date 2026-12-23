#' Logistic Dropout Function for Protein Abundance
#' 
#' @param abundance Numeric vector of true protein abundances (often log-transformed).
#' @param center The inflection point (threshold) where the dropout probability is 0.5 (50%).
#' @param scale  steepness of the logistic curve, where lower values mean a sharper missingness difference.
#' @return A vector of the original abundance with simulated missing values
#' 
#' @examples
#' abund <- rnorm(100, mean=20, sd=4)
#' summary(abund)
#' sum(is.na(sim_abund_dropout(abund, 18, 1)))
#' sum(is.na(sim_abund_dropout(abund, 20, 1)))
#' @export
sim_abund_dropout <- function(abundance, center, scale) {
  
  ## Standard logistic function: p = 1 / (1 + exp(k * (abundance - x0)))
  probs <- 1 / (1 + exp((abundance - center)/scale))  
  
  # Generate random binomial trials (1 = observed, 0 = missing)
  # Note: higher probability means higher chance of being MISSING if 
  # the formula defines p as missingness probability. 
  # Here, we treat 'prob' as the probability of being dropped out (missing).
  is_missing <- runif(length(abundance)) < probs
  new_abund <- abundance
  new_abund[is_missing] <- NA    
  return(new_abund)
}
