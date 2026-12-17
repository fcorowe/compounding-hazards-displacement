source("code/05_figures/plot-inputs.R")
cy <- read_figure("figS-coverage", "countries")
cov <- read_figure("figS-coverage", "records")[, hazard := factor(hazard, levels = rev(names(HZ)))]
sA <- ggplot(cov, aes(Year, N, fill = hazard)) +
  geom_col(width = 0.75, colour = "white", linewidth = 0.15) + scale_fill_manual(values = HZ, name = NULL, breaks = names(HZ)) +
  scale_y_continuous(labels = label_comma(), expand = c(0, 0)) + labs(x = NULL, y = "Disasters") + th + theme(legend.position = "top")
sB <- ggplot(cy, aes(Year, countries)) + geom_line(linewidth = 0.6, colour = INK2) + geom_point(size = 0.9, colour = INK2) +
  scale_y_continuous(limits = c(0, NA)) + labs(x = NULL, y = "Countries with ≥1 disaster") + th
save_fig((sA | sB) + plot_annotation(tag_levels = "a"), "figS-coverage", 180, 70)
