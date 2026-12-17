# fig5

Prepared by `code/04_analyses/03_moderation.R` and read by `code/05_figures/05_moderation.R`.

Young, old, urban and rural are percentages. GRDI ranges from 0 to 100 and education from 0 to 1. Healthcare uses ln(1 + minutes) with tick labels in minutes. Linear gradients are ratios per standard deviation.

### curves.csv

`moderator` proxy identifier · `estimand` estimator or geographic scale · `m` proxy grid value · `irr` displacement ratio · `lo` lower 95% bound · `hi` upper 95% bound · `est_lab` estimator label · `mod_lab` proxy label.

### density.csv

`moderator` proxy identifier · `x` proxy grid value · `a` relative opacity, 0–0.75 · `width` bin width in proxy units.

### gradients.csv

`moderator` proxy identifier · `estimand` estimator or geographic scale · `term` coefficient or comparison · `irr` displacement ratio · `lo` lower 95% bound · `hi` upper 95% bound · `p` two-sided p-value · `est_lab` estimator label · `mod_lab` proxy label.
