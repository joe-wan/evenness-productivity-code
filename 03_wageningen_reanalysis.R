#!/usr/bin/env Rscript
# 03_wageningen_reanalysis.R
# ==========================
# Author: Joe Wan
# Reanalyzes results from the Wageningen biodiversity experiment (see main text
# and Appendix S4 for details) to calculate evenness--productivity
# relationships by year, fit competition coefficients, and calculate pairwise
# functional coexistence metrics. Produces Fig. 6a-c and Supplementary Figs.
# S4.1-S4.3.

library(dplyr)
library(tidyr)
library(tibble)
library(stringr)
library(ggplot2)
library(broom)
library(scales)

# Source shared plot settings for all analyses
source("00_plot_settings.R")
# Source evenness calculation helpers
source("00_evenness_calculations.R")

# Paths for data
raw.path <- "inputs/03_wageningen_raw_biomass.csv"
evenness.productivity.path <- "inputs/03_wageningen_evenness_productivity.csv"
monocultures.path <- "inputs/03_wageningen_monocultures.csv"
coefficients.path <- "inputs/03_wageningen_coefficients.csv"

# Plot area conversion factor (m^2)
plot.area <- 0.36
# 0.6 m x 0.6 m = 0.36 m^2

# 1. Load data
# ============
evenness.productivity.df <- NULL
monocultures.df <- NULL
coefficients.df <- NULL
biomass.raw <- NULL
species.codes <- NULL

print.heading("Loading data from inputs/")

# If any output files are missing, we need to re-calculate them
recalculate <- any(!sapply(c(evenness.productivity.path, monocultures.path, coefficients.path),
    file.exists))
# Also recalculate if the user passed the "--recalculate" flag
if ("--recalculate" %in% commandArgs()) recalculate <- TRUE

# Inform the user whether we are recalculating
if (recalculate) {
    message("Recalculating entire analysis from raw biomass data...")
    # Ensure the file exists
    if (!file.exists(raw.path)) stop(paste0(
        "Raw biomass not found at ", raw.path, "; stopping.\n",
        "These data are available on request from Jasper van Ruijven ",
        "(jasper.vanruijven@wur.nl)."))
    biomass.raw <- read.csv(raw.path, stringsAsFactors=F)
} else {
    message("Loading summary data from:")
    message("    ", evenness.productivity.path)
    evenness.productivity.df <- read.csv(evenness.productivity.path, stringsAsFactors=F)
    
    message("    ", monocultures.path)
    monocultures.df <- read.csv(monocultures.path, stringsAsFactors=F)

    message("    ", coefficients.path)
    coefficients.df <- read.csv(coefficients.path, stringsAsFactors=F)
}

# 2. Calculate evenness/productivity
# ==================================
if (recalculate) {
    # Pre-process: raw dataset stores biomasses in columns Ac through Ra
    biomass.long <- biomass.raw %>%
        select(-total.biomass) %>%
        gather("species", "biomass", -c(block, plot, year, richness)) %>%
        # Rescale biomass to g/m^2
        mutate(biomass=biomass / plot.area) %>%
        filter(!is.na(biomass))

    # Evenness/productivity (03_wageningen_evenness_productivity)
    # -----------------------------------------------------------
    # Calculate each evenness index for each observation
    evenness.df <- biomass.long %>%
        group_by(block, plot, year) %>%
        summarise(abundances=list(biomass), .groups="drop") %>%
        crossing(evenness.indices) %>%
        select(block, plot, year, abundances, fun) %>%
        rowwise() %>%
        mutate(evenness=get(fun)(abundances)) %>%
        ungroup() %>%
        select(-abundances) %>%
        spread(fun, evenness)
    # Get character vectors of species compositions
    composition.df <- biomass.long %>%
        group_by(block, plot, year) %>%
        arrange(species) %>%
        summarise(composition=paste0(species, collapse=","), .groups="drop")
    # Get total productivity for each block/plot/year
    productivity.df <- biomass.long %>% 
        group_by(block, plot, year) %>%
        summarise(productivity=sum(biomass), .groups="drop")
    # Add composition and productivity to evenness metric data frame
    evenness.productivity.df <- evenness.df %>%
        left_join(composition.df, by=c("block", "plot", "year")) %>%
        left_join(productivity.df, by=c("block", "plot", "year")) %>%
        select(block, plot, year, composition, productivity, everything())
    # Save
    write.csv(evenness.productivity.df, evenness.productivity.path, row.names=F)

    # Average monoculture biomasses (03_wageningen_monocultures)
    # ----------------------------------------------------------
    monocultures.df <- biomass.long %>% ungroup() %>%
        filter(richness == 1) %>%
        group_by(year, species) %>%
        summarise(biomass=mean(biomass), n.plots=n(), .groups="drop") %>%
        arrange(species, year)
    # Save
    write.csv(monocultures.df, monocultures.path, row.names=F)
}

# Add average monoculture biomass for each community
# --------------------------------------------------
reference.df <- evenness.productivity.df %>%
    distinct(year, composition) %>%
    mutate(species=str_split(composition, ",")) %>% 
    unnest(species) %>%
    left_join(monocultures.df, by=c("year", "species")) %>%
    group_by(year, composition) %>%
    summarise(mean.K=mean(biomass), .groups="drop")
evenness.productivity.df <- evenness.productivity.df %>%
    left_join(reference.df, by=c("year", "composition")) %>%
    mutate(scaled.productivity=productivity / mean.K)

# Get species codes in standard alphabetic order
species.codes <- sort(unique(monocultures.df$species))
cat(paste("Species:", paste(species.codes, collapse=", "), "\n\n"))


# 3. Evenness--productivity relationships (Fig. 6)
# ================================================
print.heading("Evenness--productivity relationships (Fig. 6)")

# Exclude monocultures, retaining communities with multiple species.
evenness.productivity.df <- evenness.productivity.df %>%
    filter(str_detect(composition, ","))

# Fit the yearly evenness--productivity relationship
summary.df <- evenness.productivity.df %>% nest(.by=year) %>%
    mutate(summary=lapply(data, function(df)
        tidy(lm(scaled.productivity ~ hill1.evenness, data=df), conf.int=T))) %>%
    select(-data) %>% unnest(summary) %>%
    # Discard the intercept and retain only evenness slope
    filter(term == "hill1.evenness")

# Fig. 6a: evenness--productivity slope over time
# -----------------------------------------------
# Helper to assign probability codes for plot labels.
get.probability.code <- function(p) case_when(
    p < 0.05 ~ "*", p < 0.1 ~ ".", TRUE ~ "")

# Add a visual trend line for year 2001 onward
smooth.model <- summary.df %>% 
    filter(year > 2000) %>% 
    lm(formula=estimate ~ year)
smooth.df <- data.frame(year=seq(1.5, 11.5, by=0.1) + 1999)
smooth.df$estimate <- predict(smooth.model, newdata=smooth.df)

# Make plot
trend.plot <- summary.df %>%
    ggplot(aes(x=year - 1999, y=estimate, color=p.value < 0.05)) +
    geom_text(aes(y=conf.high, label=get.probability.code(p.value)),
        size=plot.significance.size, vjust=-0.2, color="black") +
    geom_errorbar(aes(ymin=conf.low, ymax=conf.high), width=0.2) +
    geom_line(data=smooth.df, aes(x=year - 1999, y=estimate),
        color="black", linewidth=plot.linewidth, linetype="dashed") +
    geom_hline(yintercept=0, linewidth=plot.reference.linewidth) +
    scale_color_manual(values=significance.colors) +
    scale_x_continuous(breaks=breaks_width(3)) +
    scale_y_continuous(breaks=breaks_width(2)) +
    coord_cartesian(xlim=c(0, 12), ylim=c(-4, 2), expand=F) +
    xlab("time (years)") +
    ylab("evenness–prod.\nslope") +
    plot.theme.no.legend + theme(aspect.ratio=1.1)
ggsave(file.path(out.dir, "06_a_evenness_productivity_trend.pdf"),
    plot=trend.plot, width=one.column.width, height=3.278, units="in",
    device=grDevices::cairo_pdf)

# Fig. 6b: Final evenness–productivity relationship
# -------------------------------------------------
# Get the last year only
end.df <- filter(evenness.productivity.df, year == 2010)

# Make data frame with predictions and confidence interval
end.model <- lm(scaled.productivity ~ hill1.evenness,
    data=end.df)
cat("Final evenness--productivity relationship:\n")
cat("    slope:", coef(end.model)[["hill1.evenness"]], "\n")
cat("    p =", coef(summary(end.model))["hill1.evenness", "Pr(>|t|)"], "\n")
end.pred.df <- data.frame(hill1.evenness=seq(0.2, 1, length=801))
end.pred.df <- as.data.frame(
        predict(end.model, newdata=end.pred.df, interval="confidence")) %>%
    bind_cols(end.pred.df)

# Make plot
final.plot <- ggplot(end.df, aes(x=hill1.evenness)) +
    geom_point(aes(y=scaled.productivity), size=plot.point.size) +
    geom_line(aes(y=fit), data=end.pred.df) +
    geom_ribbon(aes(ymin=lwr, ymax=upr),
        fill="black", alpha=0.2,
        data=end.pred.df) +
    scale_x_continuous(breaks=breaks_width(0.2)) +
    scale_y_continuous(breaks=breaks_width(2)) +
    coord_cartesian(xlim=c(0.2, 1), y=c(0, 6), expand=F, clip=F) +
    xlab(expression(paste("evenness, ", {}^1 * E))) +
    ylab(expression(atop("scaled productivity", sum(N) / bar(K)))) +
    plot.theme.no.legend + theme(aspect.ratio=1.1)

ggsave(file.path(out.dir, "06_b_evenness_productivity_final.pdf"),
    plot=final.plot, width=one.column.width, height=3.097, units="in")


# 4. Compare different evenness indices for supplementary figures
# ===============================================================
# Calculate all evenness indices
# List of indices: evenness.indices (from 00_evenness_calculations.R)
comparison.df <- evenness.productivity.df %>%
    select(year, scaled.productivity, all_of(evenness.indices$fun)) %>%
    pivot_longer(cols=all_of(evenness.indices$fun),
        names_to="fun", values_to="evenness") %>%
    # Remove non-finite values (occurs for Whittaker's index)
    filter(is.finite(evenness), is.finite(scaled.productivity)) %>%
    left_join(select(evenness.indices, fun, notation.plotmath), by="fun") %>%
    mutate(index=factor(notation.plotmath,
        levels=evenness.indices$notation.plotmath)) %>%
    select(-fun, -notation.plotmath)

# Extract slope, confidence interval, and significance for each index/year
comparison.summary <- comparison.df %>%
    nest(.by=c(year, index)) %>%
    mutate(summary=lapply(data, function(df)
        tidy(lm(scaled.productivity ~ evenness, data=df), conf.int=TRUE))) %>%
    select(-data) %>%
    unnest(summary) %>%
    filter(term == "evenness")

# Fixed ticks for panels where automatic breaks obscure the slope scale.
eq.index <- evenness.indices$notation.plotmath[evenness.indices$evenness.index=="Eq"]
kirwan.index <- evenness.indices$notation.plotmath[evenness.indices$evenness.index=="Simpson/Kirwan"]
trend.y.scales <- ggh4x::facetted_pos_scales(y=list(
    index==eq.index ~ scale_y_continuous(breaks=c(-2, 0)),
    index==kirwan.index ~ scale_y_continuous(breaks=c(-1, 0, 1))
))

# Make plot for temporal trend
trend.comparison.plot <- ggplot(comparison.summary, aes(x=year - 1999, y=estimate)) +
    geom_hline(yintercept=0, linewidth=plot.reference.linewidth) +
    geom_errorbar(aes(ymin=conf.low, ymax=conf.high, color=p.value < 0.05), width=0.2) +
    geom_text(aes(y=conf.high, label=get.probability.code(p.value)),
        size=plot.significance.size / 2, vjust=-0.2) +
    geom_smooth(data=filter(comparison.summary, year > 2000), method="lm",
        formula=y ~ x, se=FALSE, color="black", linetype="dashed") +
    scale_color_manual(values=significance.colors) +
    scale_x_continuous(breaks=seq(0, 12, 3), limits=c(0, 12)) +
    scale_y_continuous(n.breaks=3) +
    facet_wrap(~ index, nrow=3, scales="free_y", labeller=label_parsed,
        axes="all", axis.labels="all") +
    trend.y.scales +
    xlab("time (years)") +
    ylab("evenness–productivity slope") +
    plot.theme.no.legend +
    theme(strip.text=element_text(size=8, margin=margin(b=8)),
        axis.title=element_text(size=10), axis.text=element_text(size=8))
ggsave(file.path(out.dir, "S4_2_evenness_productivity_trend.pdf"),
    plot=trend.comparison.plot, width=full.width, height=0.7*two.column.width, units="in",
    device=grDevices::cairo_pdf)

final.comparison.plot <- comparison.df %>% filter(year == 2010) %>%
    ggplot(aes(x=evenness, y=scaled.productivity)) +
    geom_point(size=plot.point.size / 2) +
    geom_smooth(method="lm", formula=y ~ x, color="black", fill="black", alpha=0.2) +
    facet_wrap(~ index, nrow=3, scales="free_x", labeller=label_parsed,
        axes="all", axis.labels="all") +
    coord_cartesian(ylim=c(0, 6)) +
    xlab("evenness") +
    ylab(expression(atop("scaled productivity", sum(N) / bar(K)))) +
    plot.theme.no.legend +
    theme(panel.spacing.x=unit(42, "pt"),
        axis.title.y=element_text(margin=margin(r=12)),
        strip.text=element_text(size=8, margin=margin(b=8)),
        axis.title=element_text(size=10), axis.text=element_text(size=8))

ggsave(file.path(out.dir, "S4_3_evenness_productivity_final.pdf"),
    plot=final.comparison.plot, width=full.width, height=0.7*two.column.width, units="in",
    device=grDevices::cairo_pdf)


# 5. Fit competition coefficients
# ===============================
# Helper to fit all sensitivities for a given species code
ricker.fit <- function(sp) {
    # Add predictors
    pred.df <- growth.predictors %>%
        right_join(filter(growth, species == sp),
            suffix=c('', '.y'), by=c("block", "plot", "year")) %>%
        filter(ratio > 0, is.finite(ratio))
    # Make formula
    formula <- paste0("log(ratio) ~ ", paste(species.codes, collapse=" + "))

    # Fit the model
    model <- lm(formula, data=pred.df)
    coefs <- model$coefficients
    slope.names <- names(coefs)[-1]
    names(coefs) <- c('r', paste('b', slope.names, sep="."))
    rownames_to_column(as.data.frame(coefs), "term") %>%
        rename(value=coefs)
}

# Fallback: constrain fits
constrained.fit <- function(sp) {
    # Get the equilibrium biomass from the monoculture data
    K <- monocultures.df %>%
        filter(species == sp) %>%
        filter(year == max(year)) %>% pull(biomass)
    # We will constrain the fit to alpha_ii = 1/K

    # Make predictor matrix
    pred.df <- growth.predictors %>%
        right_join(filter(growth, species == sp),
            suffix=c('', '.y'), by=c("block", "plot", "year")) %>%
        filter(ratio > 0, is.finite(ratio)) %>%
        # Fit r_i*(1 - N_i/K_i) to force carrying capacity to K_i
        mutate(focal=1 - .data[[sp]] / K)
    other.species <- setdiff(species.codes, sp)

    # Fit
    model <- lm(reformulate(c("focal", other.species),
        response="log(ratio)", intercept=FALSE), data=pred.df)
    r <- coef(model)[["focal"]]
    slopes <- setNames(numeric(length(species.codes)), species.codes)
    slopes[[sp]] <- -r / K
    slopes[other.species] <- coef(model)[other.species]
    coefs <- c(r=r, setNames(slopes, paste('b', species.codes, sep=".")))
    rownames_to_column(as.data.frame(coefs), "term") %>%
        rename(value=coefs)
}

# Only fit the competition coefficients if we are recalculating
if (recalculate) {
    print.heading("Fit competition coefficients")

    # Prepare data
    # ------------
    # For each block/plot/year, join the value from the next year
    growth <- biomass.long %>%
        left_join(transmute(biomass.long, block, plot, species,
                year=year - 1, biomass.next=biomass),
            by=c("block", "plot", "species", "year")) %>%
        mutate(ratio=biomass.next / biomass)
    # The predictor matrix is shared by the free and constrained fits.
    growth.predictors <- biomass.long %>%
        select(species, biomass, block, plot, year) %>%
        spread(species, biomass, fill=0)

    # Dynamic fits to rates of change
    # -------------------------------
    ricker.fit.df <- data.frame(species=species.codes) %>%
        rowwise() %>%
        mutate(fits=list(ricker.fit(species))) %>%
        ungroup() %>%
        unnest(fits) %>%
        rename(recipient=species) %>%
        mutate(
            donor=str_split_i(term, "\\.", 2),
            type=str_split_i(term, "\\.", 1))

    # Raw regression slopes in log(N_i(t+1)/N_i(t))=r_i + sum_j b_ij N_j(t).
    b.ricker <- filter(ricker.fit.df, type == "b") %>%
        select(donor, recipient, value) %>%
        spread(donor, value) %>%
        column_to_rownames("recipient") %>%
        as.matrix() %>%
        # Order recipient rows and donor columns according to standard order
        .[species.codes, species.codes]

    r.vector <- filter(ricker.fit.df, type == "r") %>%
        select(recipient, value) %>%
        column_to_rownames("recipient") %>%
        as.matrix() %>%
        # Order recipients and get a vector
        .[species.codes, ]

    # Alpha is defined such that: log growth = r_i * (1 - sum_j alpha_ij N_j)
    alpha.matrix <- -b.ricker / r.vector

    # Set to NA any rows for which alpha_ii is negative
    bad.rows <- which(diag(alpha.matrix) < 0)
    bad.species <- species.codes[bad.rows]
    alpha.matrix[bad.rows, ] <- NA
    r.vector[bad.rows] <- NA

    # Refit invalid species using constrained carrying capacity
    # ---------------------------------------------------------
    cat(paste("   Refitting using constrained K:", paste(bad.species, collapse=", "), "\n")) 

    # Refit each row and associated r, replacing
    for (sp in bad.species) {
        fit <- constrained.fit(sp)
        r <- fit$value[fit$term == "r"]
        slopes <- fit$value[match(paste('b', species.codes, sep="."), fit$term)]
        r.vector[[sp]] <- r
        alpha.matrix[sp, ] <- -slopes / r
    }

    # Re-format alpha matrix into data frame
    coefficients.df <- as.data.frame(alpha.matrix) %>%
        rownames_to_column("species") %>%
        left_join(data.frame(species=species.codes, constrained.fit=species.codes %in% bad.species, r=r.vector), 
            by=c("species")) %>%
        select(species, constrained.fit, r, everything())
    write.csv(coefficients.df, coefficients.path, row.names=F)
} else {
    # Reconstruct alpha matrix and r vector
    alpha.matrix <- coefficients.df %>%
        select(-r) %>%
        column_to_rownames("species") %>%
        as.matrix() %>%
        .[species.codes, species.codes]
    
    r.vector <- coefficients.df %>%
        select(species, r) %>%
        column_to_rownames("species") %>%
        as.matrix() %>%
        .[species.codes, ]

    bad.species <- coefficients.df %>%
        filter(constrained.fit) %>%
        pull(species)
    bad.rows <- which(species.codes %in% bad.species)
}

# From competition coefficients alpha, get pairwise niche, fitness, and K differences.
get.pairwise.matrices <- function(alpha) {
    n <- nrow(alpha)
    ND <- FD <- KD <- matrix(NA, n, n, dimnames=dimnames(alpha))
    for (i in seq_len(n)) {
        for (j in seq_len(n)) {
            if (i != j) {
                ND[i,j] <- -log(sqrt((alpha[i,j]*alpha[j,i]) / (alpha[i,i]*alpha[j,j])))
                # FD > 0 means species i has a fitness advantage.
                FD[i,j] <- log(sqrt((alpha[j,j]*alpha[j,i]) / (alpha[i,i]*alpha[i,j])))
                KD[i,j] <- 1/alpha[i,i] - 1/alpha[j,j]
            }
        }
    }
    as.data.frame(as.table(ND)) %>%
        transmute(recipient=Var1, donor=Var2, ND=Freq,
            FD=as.vector(FD), KD=as.vector(KD))
}

# Get pairwise niche, fitness, and K differences for all species pairs
full.pairwise.df <- get.pairwise.matrices(alpha.matrix) %>%
    filter(donor != recipient, !is.na(ND), !is.na(KD))
# Note: ordered pairs, so each pair appears twice!

# We will repeat without and with bad.species, so define reusable helpers:
# Get predictions and confidence intervals
get.pairwise.predictions <- function(model) {
    # Include the 5% axis expansion beyond the nominal x limits.
    data <- data.frame(KD=seq(-165, 165, length.out=2001))
    bind_cols(data, as.data.frame(predict(model, newdata=data, interval="confidence"))) %>%
        rename(FD=fit)
}
# Make plot
get.pairwise.plot <- function(data, predictions) {
    ggplot(data, aes(x=KD, y=FD)) +
    geom_point(aes(fill=KD > 0),
        size=plot.point.size, shape=21, color="black") +
    geom_line(aes(y=FD), data=predictions) +
    geom_ribbon(aes(ymin=lwr, ymax=upr),
        fill="black", alpha=0.2,
        data=predictions) +
    geom_hline(yintercept=0, linetype="dashed") +
    geom_vline(xintercept=0, linetype="dashed") +
    scale_fill_manual(values=c("TRUE"="black", "FALSE"="white")) +
    scale_x_continuous(breaks=c(-150, 0, 150),
        expand=expansion(mult=0.05)) +
    scale_y_continuous(breaks=c(-2, 0, 2),
        expand=expansion(mult=0.05)) +
    coord_cartesian(xlim=c(-150, 150), ylim=c(-2, 2)) +
    xlab(expression(paste("prod. diff., ", Delta * K, " (", plain(g) / plain(m)^2, ")"))) +
    ylab(expression(paste("fitness diff., ", plain(FD)))) +
    plot.theme.no.legend + theme(aspect.ratio=1) +
    guides(fill=guide_legend(ncol=1), color=guide_legend(ncol=1),
        linetype=guide_legend(ncol=1))
}

# Fig. 6c: Pairwise fitness--function relationship
# ------------------------------------------------
print.heading("Fig. 6c: Pairwise fitness--function relationship, excluding bad species")
pairwise.df <- filter(full.pairwise.df, 
    # Filter positive productivity differences so each pair appears once
    KD > 0, 
    # Skip pairs involving a species with a bad fit
    !(donor %in% bad.species), !(recipient %in% bad.species))
pairwise.model <- lm(FD ~ -1 + KD, 
    data=pairwise.df)
pairwise.plot.df <- filter(full.pairwise.df,
    !(donor %in% bad.species), !(recipient %in% bad.species))
pairwise.pred.df <- get.pairwise.predictions(pairwise.model)
productivity.fitness.plot <- get.pairwise.plot(pairwise.plot.df, pairwise.pred.df)
ggsave(file.path(out.dir, "06_c_productivity_fitness.pdf"),
    plot=productivity.fitness.plot,
    width=one.column.width, height=3, units="in")

# Share coefficient and p-value
cat("Productivity--fitness relationship:\n")
cat("    slope:", coef(pairwise.model)[["KD"]], "\n")
cat("    p =", coef(summary(pairwise.model))["KD", "Pr(>|t|)"], "\n")

# Supplementary Fig. S4.1: Fitness--function including all species
# ----------------------------------------------------------------
print.heading("Supplementary Fig. S4.1: Fitness--function including species with constrained fits")
pairwise.alt.model <- lm(FD ~ -1 + KD, data = filter(full.pairwise.df, KD > 0))
pairwise.alt.pred.df <- get.pairwise.predictions(pairwise.alt.model)
productivity.fitness.all.plot <- get.pairwise.plot(full.pairwise.df, pairwise.alt.pred.df)
ggsave(file.path(out.dir, "S4_1_productivity_fitness_all.pdf"),
    plot=productivity.fitness.all.plot,
    width=one.column.width, height=3, units="in")

# Share coefficient and p-value
cat("Productivity--fitness relationship including all species:\n")
cat("    slope:", coef(pairwise.alt.model)[["KD"]], "\n")
cat("    p =", coef(summary(pairwise.alt.model))["KD", "Pr(>|t|)"], "\n")

