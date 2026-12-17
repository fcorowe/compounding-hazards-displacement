source("code/05_figures/plot-inputs.R")
R <- read_figure("figS-influence", "estimates")
EST2 <- c(PPML = "Total displacement (PPML)", OLS = "Typical displacement (OLS)")
R[, `:=`(est_lab = factor(EST2[estimand], levels = EST2), x = dash(sub("rec_same", "", term)))]
lab_pts <- R[group == "country", .SD[c(which.min(irr), which.max(irr))], by = .(estimand, term)]
set.seed(1)   # reproducible jitter
fS <- ggplot() + geom_hline(yintercept = 1, linewidth = 0.3, colour = INK2) +
  geom_jitter(data = R[group == "country"], aes(x, irr), width = 0.08, height = 0, size = 0.6, colour = "#9aa0a6", alpha = 0.7) +
  geom_point(data = R[group == "region"], aes(x, irr), shape = 2, size = 1.4, colour = "#eb6834", position = position_nudge(x = -0.15)) +
  geom_pointrange(data = R[group == "main"], aes(x, irr, ymin = lo, ymax = hi), colour = PRE, size = 0.3, linewidth = 0.6, fatten = 2,
                  position = position_nudge(x = -0.32)) +
  geom_text(data = lab_pts, aes(x, irr, label = dropped), size = 7 / .pt, family = fam, colour = INK2, hjust = 0, position = position_nudge(x = 0.12)) +
  facet_wrap(~est_lab, scales = "free_y", ncol = 1) + scale_y_log10(breaks = ratio_breaks, labels = lab_num) +
  # layout: panels stacked so country labels (right of the grey points) clear the region triangles (left)
  scale_x_discrete(expand = expansion(add = c(0.6, 0.7))) +
  labs(x = "Preceding disasters of the same type (100 km, 31–365 days; reference: none)", y = "Displacement ratio (log scale)",
       caption = NULL) + th
save_fig(fS, "figS-influence", 180, 140)
