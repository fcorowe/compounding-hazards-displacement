source("code/05_figures/plot-inputs.R")
cf <- read_figure("fig2", "coefficients")
cn <- read_figure("fig6", "coefficients")
lab <- data.table(term = c("rec_same1", "rec_same2-4", "rec_same5+", "rec_diff1", "rec_diff2-4", "rec_diff5+",
                           "conc_same1", "conc_same2-4", "conc_same5+", "conc_diff1", "conc_diff2-4", "conc_diff5+", "drought6"),
                  panel = rep(c("Preceding,\nsame hazard type\n(31–365 days)", "Preceding,\ndifferent hazard type\n(31–365 days)",
                                "Concurrent,\nsame hazard type\n(±30 days)", "Concurrent,\ndifferent hazard type\n(±30 days)", "Drought"), c(3, 3, 3, 3, 1)),   # three-line strips fit the Fig. 2 panel width
                  x = c(rep(c("1", "2–4", "5+"), 4), "SPEI-6\n≤ −1"))
cf <- merge(cf, lab, by = "term"); cf[, panel := factor(panel, levels = unique(lab$panel))]
cf[, estimand := factor(estimand, levels = names(EST))]
fig2 <- ggplot(cf, aes(x, exp(est), colour = estimand, shape = estimand)) +
  geom_hline(yintercept = 1, linewidth = 0.3, colour = INK2) +
  geom_pointrange(aes(ymin = exp(lo), ymax = exp(hi)), position = position_dodge(width = 0.5), size = 0.35, linewidth = 0.5, fatten = 2.2) +
  facet_grid(. ~ panel, scales = "free_x", space = "free_x") +
  scale_y_log10(breaks = c(0.25, 0.5, 1, 2, 4, 8), labels = c("0.25", "0.5", "1", "2", "4", "8")) +
  scale_colour_manual(values = EST, name = NULL) + scale_shape_manual(values = c(16, 15), name = NULL) +
  labs(x = "Number of compounding disasters in the window (reference: none)", y = "Displacement ratio (log scale; 95% CI)") +
  th + theme(legend.position = "top", strip.text = element_text(size = 7))
save_fig(fig2, "fig2", 180, 80)

SC <- c("Local (disaster, 100 km)" = "#2a78d6", "National (nationally recorded disaster)" = "#eb6834")
cn <- merge(cn, lab[term != "drought6"], by = "term"); cn[, panel := factor(panel, levels = unique(lab$panel))]
cn[, estimand := factor(estimand, levels = names(SC))]
fig6 <- ggplot(cn, aes(x, exp(est), colour = estimand, shape = estimand)) +
  geom_hline(yintercept = 1, linewidth = 0.3, colour = INK2) +
  geom_pointrange(aes(ymin = exp(lo), ymax = exp(hi)), position = position_dodge(width = 0.5), size = 0.35, linewidth = 0.5, fatten = 2.2) +
  facet_grid(. ~ panel) + scale_y_log10(breaks = c(0.25, 0.5, 1, 2, 4, 8), labels = c("0.25", "0.5", "1", "2", "4", "8")) +
  scale_colour_manual(values = SC, name = NULL) + scale_shape_manual(values = c(16, 15), name = NULL) +
  labs(x = "Number of compounding disasters in the window (reference: none)", y = "Displacement ratio (PPML, log scale; 95% CI)") +
  th + theme(legend.position = "top", strip.text = element_text(size = 7))
save_fig(fig6, "fig6", 180, 75)   # Figure 6
