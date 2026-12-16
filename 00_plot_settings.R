#!/usr/bin/env Rscript
# 00_plot_settings.R
# ==================
# Author: Joe Wan
# Shared plot settings and helpers for all figures in the manuscript.

library(ggplot2)
library(cowplot)

# Print a heading with a matching underline.
print.heading <- function(text) {
    cat("\n", text, "\n", strrep("-", nchar(text)), "\n", sep="")
}

# Replace strings in factors while preserving levels.
replace.factor <- function(x, ...) {
    result <- stringr::str_replace_all(x, ...)
    levels <- stringr::str_replace_all(levels(x), ...)
    return(factor(result, levels = levels))
}

# Output directory
out.dir <- file.path(dirname(normalizePath(sys.frame(1)$ofile)), "outputs", "")
dir.create(out.dir, recursive = TRUE, showWarnings = FALSE)

# 3. Shared style for the evenness-productivity analyses
# ====================================================
draft.theme <- theme_cowplot(font_size = 11) +
    theme(
        text = element_text(size = 11),
        axis.text = element_text(size = 10),
        axis.title = element_text(size = 11),
        legend.text = element_text(size = 10),
        legend.title = element_text(size = 10),
        strip.text = element_text(size = 11)
    ) +
    theme(strip.background = element_blank())
plot.linewidth <- 0.75

# Plot units and dimensions
mm.to.in <- 1 / 25.4
full.width <- 173 * mm.to.in
two.column.width <- 110 * mm.to.in
one.column.width <- 82 * mm.to.in


# Extend the imported palettes while retaining their original names and values.
orange <- c("#FFC27D", "#FFA154", "#F37329", "#CC3B02", "#A62100")
green <- c("#D1FF82", "#9BDB4D", "#68B723", "#3A9104", "#206B00")
blue <- c("#8CD5FF", "#64BAFF", "#3689E6", "#0D52BF", "#002E99")
prodeq.col <- green[3]
prodeq.lite <- green[2]
fk.col <- orange[3]
stabilizing.col <- blue[2]
stabilizing.lite <- blue[1]
neutral.color <- "gray90"
observational.color <- "gray80"
reference.color <- "gray80"
significance.colors <- c("TRUE" = "black", "FALSE" = reference.color)
community.colors <- c(
    "0" = reference.color, "1" = prodeq.col,
    "2" = fk.col, "3" = stabilizing.col
)

plot.point.size <- 1.5
plot.annotation.size <- 3.5
plot.significance.size <- 5
plot.bar.width <- 0.8
plot.reference.linewidth <- 0.5
plot.theme <- draft.theme + theme(
    legend.position = "bottom",
    plot.margin = margin(8, 14, 8, 8)
)
plot.theme.no.legend <- plot.theme + theme(legend.position = "none")
plot.theme.categories <- theme(axis.text.x = element_text(angle = 45, hjust = 1))
theme_set(plot.theme)
# Apply shared weights even when a layer does not specify them explicitly.
for (geom in c("line", "path", "smooth", "density", "errorbar")) {
    update_geom_defaults(geom, list(linewidth = plot.linewidth))
}
update_geom_defaults("point", list(size = plot.point.size))

plot.theme.horizontal.legend <- theme(
    legend.title = element_blank(), legend.text = element_text(size = 8),
    legend.key.width = unit(0.65, "cm"), legend.key.height = unit(0.3, "cm"),
    legend.spacing.x = unit(0.1, "cm"), legend.margin = margin(0, 0, 0, 0)
)

# Export with ordinary ggsave() calls in each analysis script. Fixed heights
# allow room for labels and legends; theme(aspect.ratio=...) sets panel shape.
# Only the Unicode en dash in Figure 6a requires the Cairo PDF device.
