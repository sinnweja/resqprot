# resqprot
R package for proteomics to "rescue" proteins for analysis with high missing pct

## Overview of `resqprot`

An R package for proteomics to "rescue" proteins for analysis with high missing
percentages in case and control experiments.

## The `resque()`

Takes as input a matrix of proteins with rows as proteins and columns as samples,
and a case-control status (0/1) corresponding to the same samples. Returns a
data.frame in the same order as the inputdata, with the cct_p combined p-value
that would prioritize proteins for follow-up analyses.

## Plot methods:  `detect_plot()` and `volcano_plot()`

More to come