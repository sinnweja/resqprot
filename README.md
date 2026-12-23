# resqprot
R package for proteomics to "rescue" proteins for analysis with high missing pct

## Overview of `resqprot`

An R package for proteomics to "rescue" proteins for analysis with high missing
percentages in case and control experiments.

## The `resque()` function

The main analysis function in `resqprot`. Takes as input a matrix of log2-normalized
proteins, without imputation of missing values,  with rows as proteins and columns as samples,
and a case-control status (0/1) vector corresponding to the same samples.
Returns a data.frame in the same order as the input protein matrix, with the cct_p
combined p-value that would prioritize proteins for follow-up analyses.

## Plot method:  `detect_plot()`

Given the same log2-normalized matrix of proteins, and vector of case-control status, makes a plot of missingness per protein.

## Plot method: `volcano_plot()`

From the output of `resque()`, makes a volcano plot using log2fc and abund_p from the abundance
test, with points annotated by detection and abundance test significance.