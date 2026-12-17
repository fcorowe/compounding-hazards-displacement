source("code/05_figures/plot-inputs.R")
R <- read_figure("fig3", "estimates")
# ---- figure: prior vs future same-hazard records (A1) and place FE (B0, B1) ----------------------------------------
EST2 <- c(PPML = "Total displacement (PPML)", OLS = "Typical displacement (OLS)")
P <- R[spec %in% c("A1", "B1", "B0") & grepl("_same", term)]
P[, `:=`(window = factor(fifelse(grepl("^lead", term), "Later: 31–365 days after", "Preceding: 31–365 days before"), levels = c("Preceding: 31–365 days before", "Later: 31–365 days after")),
         x = dash(sub("^(rec|lead)_same", "", term)), est_lab = factor(EST2[estimand], levels = EST2),
         model = factor(c(A1 = "Country-by-year fixed effects", B1 = "+ place (1° cell) fixed effects", B0 = "+ place fixed effects, all years (preceding only)")[spec],
                        levels = c("Country-by-year fixed effects", "+ place (1° cell) fixed effects", "+ place fixed effects, all years (preceding only)")))]
WC <- c("Preceding: 31–365 days before" = PRE, "Later: 31–365 days after" = LATER)
fF <- ggplot(P[spec != "B0"], aes(x, irr, colour = window, shape = window)) + geom_hline(yintercept = 1, linewidth = 0.3, colour = INK2) +
  geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(width = 0.5), size = 0.4, linewidth = 0.5, fatten = 2) +
  facet_grid(est_lab ~ model) + scale_y_log10(breaks = c(0.5, 1, 2, 4), labels = c("0.5", "1", "2", "4")) +
  scale_colour_manual(values = WC, name = "Disasters of the same type within 100 km") + scale_shape_manual(values = c(16, 16), name = "Disasters of the same type within 100 km") +
  labs(x = "Number of disasters of the same type in the window (reference: none)", y = "Displacement ratio (log scale; 95% CI)") +
  th + theme(legend.position = "top")
save_fig(fF, "fig3", 180, 110)   # Figure 3
