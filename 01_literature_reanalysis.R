#!/usr/bin/env Rscript
# 01_literature_reanalysis.R
# ==========================
# Author: Joe Wan
# Statistical analysis of the literature re-analysis dataset (Box 2). Generates
# main text Figs. 2a-f and its p-values, confidence intervals, and summary
# statistics, plus Supplementary Fig. S2.1 (number of measurements) and
# Table S2.1 (proposed mechanisms).

# General helpers
library(dplyr)
library(tidyr)
library(stringr)
library(tibble)

# Statistical tests
library(multcomp)
library(car)

# Plotting
library(ggplot2)
library(scales)

# Load shared graph settings
source("00_plot_settings.R")

# 1. Load the study data
# ======================
studies.data <- read.csv("inputs/01_studies.csv", stringsAsFactors = F)
# Adjust distinctions for main-text analysis
studies.data <- studies.data %>%
    mutate(
        # Combine all non-positive/negative relationships into "none"
        relationship.broad=factor(
            if_else(relationship %in% c("positive", "negative"), relationship, "none"),
            levels=c("positive", "none", "negative")),
        # Distinguish direct vs. indirect experimental studies
        study.type.fine=factor(
            if_else(study.type == "experimental", paste(evenness.treatment, study.type), study.type),
            levels=c("observational", "direct experimental", "indirect experimental")),
        # Organism groups as factor
        organism.group=factor(organism.group),
        # For convenience, logical columns for positive/negative outcomes
        positive=(relationship.broad == "positive"),
        negative=(relationship.broad == "negative"))
# Note: this object is later used for statistical tests.

# Evenness index mappings and labels
evenness.indices <- tribble(
    ~evenness.index, ~evenness.index.broad, ~name, ~notation, ~notation.plotmath,
    "Berger-Parker", NA_character_, "dominance", "D_D", "paste(\"dominance, \", D[D])",
    "Bulla", NA_character_, "Bulla", "O", "paste(\"Bulla, \", O)",
    "Camargo", NA_character_, "Camargo", "E^\\prime", "paste(\"Camargo, \", E * minute)",
    "Eq", NA_character_, NA_character_, "E_Q", "E[Q]",
    "Evar", NA_character_, NA_character_, "E_\\mathrm{var}", "E[plain(var)]",
    "Hill", NA_character_, "Hill", "{}^{1} E", "paste(\"Hill, \", {}^1 * E)",
    "Kirwan", "Simpson", "Kirwan", "E", "\"Kirwan\"",
    "PIE", "Simpson", NA_character_, "\\mathrm{PIE}", "\"PIE\"",
    "Pielou", NA_character_, "Pielou", "J^\\prime", "paste(\"Pielou, \", J * minute)",
    "Simpson", NA_character_, "Simpson", "{}^{2} E", "paste(\"Simpson, \", {}^2 * E)",
    "Simpson-Stevens", "Simpson", "Simpson--Stevens", NA_character_, "\"Simpson-Stevens\"",
    "Whittaker", NA_character_, "Whittaker", "E_c", "paste(\"Whittaker, \", E[c])",
    "functional", NA_character_, "functional", NA_character_, "\"functional\"",
    "phylogenetic", NA_character_, "phylogenetic", NA_character_, "\"phylogenetic\"",
    "proportion", NA_character_, "proportion", NA_character_, "\"proportion\"",
    "rank-abundance", NA_character_, "rank-abundance", NA_character_, "\"rank-abundance\""
)


# 2. Make bar plots of study characteristics and outcomes
# =======================================================

# Shared scales for outcome and study type
outcome.fill <- scale_fill_manual(
    values=c(green[2], neutral.color, orange[2]),
    name="evenness–functioning relationship:",
    labels=c("positive", "none", "negative"),
    guide=guide_legend(title.position="top"))
study.type.fill <- scale_fill_manual(values=c(
        "observational"=observational.color,
        "direct experimental"=blue[2],
        "indirect experimental"=blue[3]), 
    name="study type")

# Helper to set nice y-axis scale
study.count.scale <- function(step=10) {
    scale_y_continuous(limits=function(limits) {
        c(0, max(step, ceiling(limits[2] / step) * step))})
}

# Bar plot aspect ratio
bar.aspect <- 2/3

# Fig. 2a: Study type
# -------------------
study.type.plot <- studies.data %>%
    # Split study type label onto two lines
    mutate(study.type.fine=replace.factor(study.type.fine, " ", "\n")) %>%
ggplot() +
    geom_bar(aes(x=study.type.fine, fill=relationship.broad),
        position="stack", width=plot.bar.width) +
    coord_cartesian(
        xlim=c(0.5 - (1 - plot.bar.width) / 2, 3 + 0.5 + (1 - plot.bar.width) / 2),
        expand=F) +
    outcome.fill +
    study.count.scale() +
    xlab(NULL) + ylab("study count") +
    plot.theme + plot.theme.categories + theme(aspect.ratio=bar.aspect)

ggsave(file.path(out.dir, "02_a_study_type.pdf"), plot=study.type.plot,
    width=two.column.width, height=4, units="in")

# Fig. 2b: Organism group
# -----------------------
# Get organism frequency ranking
organism.order <- studies.data %>%
    count(organism.group) %>%
    # Groups with 3 studies or fewer pooled into "other"
    filter(n > 3) %>%
    arrange(-n) %>%
    pull(organism.group)
organism.order <- c(as.character(organism.order), "other")

# Make plot
organism.plot <- studies.data %>%
    mutate(organism.group=if_else(organism.group %in% organism.order, 
        organism.group, "other")) %>%
    mutate(organism.group=factor(organism.group, levels=organism.order)) %>%
ggplot() +
    geom_bar(aes(x=organism.group, fill=relationship.broad),
        position="stack", width=plot.bar.width) +
    xlab(NULL) + ylab("study count") +
    coord_cartesian(
        xlim=c(0.5 - (1 - plot.bar.width) / 2, length(organism.order) + (1 - plot.bar.width) / 2 + 0.5),
        expand=F) +
    outcome.fill +
    study.count.scale(step=20) +
    plot.theme + plot.theme.categories + theme(aspect.ratio=2/3)

ggsave(file.path(out.dir, "02_b_organism_group.pdf"), plot=organism.plot,
    width=two.column.width, height=4, units="in")

# Fig. 2c: Evenness index
# -----------------------
# Group evenness indices
index.data <- studies.data %>%
    # Split multiple indices into separate rows
    mutate(evenness.index=str_split(evenness.index, pattern=", ")) %>%
    unnest(evenness.index) %>%
    # Add info from CSV
    left_join(dplyr::select(evenness.indices, 
            evenness.index, evenness.index.broad),
        by="evenness.index") %>%
    # Apply the CSV's grouping
    mutate(evenness.index.broad=ifelse(is.na(evenness.index.broad), 
        evenness.index, evenness.index.broad)) %>%
    # Group non-indices and unspecified into "none"
    mutate(evenness.index.broad=if_else(is.na(evenness.index.broad) |
        evenness.index.broad %in% c("", "proportion", "rank-abundance"), "none", evenness.index.broad)) %>%
    # Count each study once per broad index
    distinct(id, evenness.index.broad, .keep_all=TRUE)
# Get frequency ranking
freq.order <- index.data %>%
    filter(evenness.index.broad != "none") %>%
    count(evenness.index.broad) %>%
    # Indices with 2 studies or fewer pooled into "other"
    filter(n > 2) %>%
    arrange(-n) %>%
    pull(evenness.index.broad)
# Keep dominance immediately after Heip.
freq.order <- setdiff(freq.order, "Berger-Parker")
freq.order <- append(freq.order, "Berger-Parker", after=match("Heip", freq.order))
freq.order <- c(freq.order, "other", "none")
# Add to data
index.data <- index.data %>%
    mutate(evenness.index.broader = if_else(evenness.index.broad %in% freq.order, evenness.index.broad, "other")) %>%
    mutate(evenness.index.broader = factor(evenness.index.broader, levels = freq.order))
# Note: this object is later used for statistical tests.

# Labeller to convert evenness index names to plotmath
metric.labels <- function(labels) {
    notation <- evenness.indices$notation.plotmath[
        match(labels, evenness.indices$evenness.index)]
    missing <- is.na(notation) | notation == ""
    notation[missing] <- encodeString(labels[missing], quote='"')
    parse(text=notation)
}

# Plot evenness index
# Pooling rare indices can place several records from one study in "other".
index.plot.data <- index.data %>%
    distinct(id, evenness.index.broader, .keep_all=TRUE)
evenness.index.plot <- ggplot(index.plot.data) +
    geom_bar(aes(x=evenness.index.broader, fill=relationship.broad),
        width=plot.bar.width, position="stack") +
    coord_cartesian(
        xlim=c(0.5 - (1 - plot.bar.width) / 2, length(freq.order) + (1 - plot.bar.width) / 2 + 0.5),
        expand=F) +
    scale_x_discrete(labels=metric.labels) +
    study.count.scale() +
    outcome.fill +
    xlab(NULL) + ylab("study count") +
    plot.theme + plot.theme.categories + theme(aspect.ratio=bar.aspect)

ggsave(file.path(out.dir, "02_c_evenness_metric.pdf"), plot=evenness.index.plot,
    width=two.column.width, height=4, units="in")

# Fig. 2d: Function measure
# -------------------------
# Separate measures and group different versions of productivity
productivity.measures <- c("productivity", "standing biomass", 
    "resource use efficiency", "secondary production")
measure.df <- studies.data %>%
    mutate(measure=str_split(function.measure, ", ")) %>%
    unnest(measure) %>%
    mutate(measure.group=if_else(measure %in% productivity.measures, 
        "productivity", measure))
# Pool measures with 2 or fewer studies into "other"
other.measures <- measure.df %>%
    count(measure, name="count") %>%
    filter(count <= 2) %>%
    pull(measure)
measure.df <- measure.df %>%
    mutate(measure=if_else(measure %in% other.measures, "other", measure))
# Note: this object is later used for statistical tests.

# Count each study once per grouped measure
measure.plot.data <- measure.df %>%
    group_by(measure.group) %>%
    mutate(measure.group=if (n_distinct(id) <= 2) "other" else measure.group) %>%
    ungroup() %>%
    group_by(id, measure.group) %>%
    slice_head(n=1) %>%
    ungroup()
measure.group.levels <- measure.plot.data %>%
    count(measure.group) %>%
    arrange(measure.group == "other", desc(n)) %>%
    pull(measure.group)
measure.plot.data <- measure.plot.data %>%
    mutate(measure.group=factor(measure.group, levels=measure.group.levels))
# Note: this object is later used for statistical tests.

# Count each study once per pooled measure.
# Keep the grouped plot data above based on all original measure groups.
measure.df <- measure.df %>%
    distinct(id, measure, .keep_all=TRUE)

# Helper to abbreviate function labels
measure.labels <- function(labels) str_replace_all(labels, c(
    "^decomposition$"="decomp.",
    "^multifunctionality$"="multifunc.",
    "^other carbon cycling$"="other C cycling",
    "^temporal stability$"="temp. stability"))

# Make plot
measure.plot <- ggplot(measure.plot.data) +
    geom_bar(aes(x=measure.group, fill=relationship.broad),
        width=plot.bar.width, position="stack") +
    coord_cartesian(
        xlim=c(0.5 - (1 - plot.bar.width) / 2, length(measure.group.levels) + (1 - plot.bar.width) / 2 + 0.5),
        expand=F) +
    scale_x_discrete(labels=measure.labels) +
    study.count.scale() +
    outcome.fill +
    xlab(NULL) + ylab("study count") +
    plot.theme + plot.theme.categories + theme(aspect.ratio=bar.aspect)

ggsave(file.path(out.dir, "02_d_function_measure.pdf"), plot=measure.plot,
    width=two.column.width, height=4, units="in")

# Fig. 2e: Maximum species richness
# ---------------------------------
species.plot <- ggplot(studies.data, aes(x=richness.maximum, fill=study.type.fine)) +
    geom_histogram(binwidth=1/2, boundary=0) +
    coord_cartesian(xlim=c(1, NA), expand=F) +
    scale_x_log10(breaks=breaks_log(n=5), labels=label_number(big.mark="")) +
    study.count.scale() +
    study.type.fill +
    xlab("number of species") + ylab("study count") +
    plot.theme + plot.theme.categories +
    theme(axis.text.x=element_text(angle=0, hjust=0.5), aspect.ratio=bar.aspect)

ggsave(file.path(out.dir, "02_e_number_of_species.pdf"), plot=species.plot,
    width=two.column.width, height=4, units="in")

# Fig. 2f: Study length
# ---------------------
study.length.plot <- studies.data %>%
    filter(study.type != "observational") %>%
    ggplot(aes(x=study.length/365, fill=study.type.fine)) +
    geom_histogram(binwidth=1,
        # Force alignment with units
        boundary=0) +
    coord_cartesian(xlim=c(0, NA), expand=F) +
    scale_x_continuous(breaks=breaks_pretty(n=4)) +
    study.count.scale() +
    study.type.fill +
    xlab("duration (years)") + ylab("study count") +
    plot.theme + plot.theme.categories +
    theme(axis.text.x=element_text(angle=0, hjust=0.5), aspect.ratio=bar.aspect)

ggsave(file.path(out.dir, "02_f_study_length.pdf"), plot=study.length.plot,
    width=two.column.width, height=4, units="in")

# Supplementary Fig. S2.1: Number of measurements
# -----------------------------------------------
measurement.breaks <- c(1, 2, 5, 10, 20, 50, 100, 200, 500)
measurements.plot <- ggplot(studies.data, aes(x=n.measurements, fill=study.type.fine)) +
    # Each bin includes its lower cutoff and excludes its upper cutoff.
    geom_histogram(breaks=measurement.breaks, closed="left") +
    scale_x_log10(breaks=measurement.breaks, expand=expansion(mult=0)) +
    coord_cartesian(xlim=c(1, 500)) +
    scale_y_continuous(expand=expansion(mult=c(0, 0.05))) +
    study.type.fill +
    xlab("number of measurements") + ylab("study count") +
    plot.theme + plot.theme.categories +
    theme(legend.position="bottom", axis.text.x=element_text(angle=0, hjust=0.5),
        aspect.ratio=bar.aspect)

ggsave(file.path(out.dir, "S2_1_number_measurements.pdf"), plot=measurements.plot,
    width=two.column.width, height=4, units="in", bg="white")


# 3. Statistical tests
# ====================
# Helper functions
# ----------------
# Get confidence intervals via a model with no intercept
get.cis <- function(model) {
    # Get profile-likelihood confidence intervals (logit scale)
    estimates <- coef(model)
    cis <- confint(model)
    # Convert back to proportions
    estimates <- plogis(estimates)
    cis <- plogis(cis)
    # Combine and return
    result <- data.frame(predictor=names(estimates), estimate=estimates,
        lower=cis[, 1], upper=cis[, 2])
    row.names(result) <- NULL
    return(result)
}

# Automatically get confidence intervals for both positive and negative outcomes
get.cis.table <- function(data, predictor) {
    result <- bind_rows(lapply(c("positive", "negative"), function(outcome) {
        model <- glm(reformulate(predictor, response=outcome, intercept=FALSE),
            data=data, family=binomial)
        get.cis(model) %>% mutate(outcome = outcome, .before = 1)
    }))
    # Remove predictor prefix from coefficient names.
    result$predictor <- str_remove(result$predictor, fixed(predictor))
    return(result)
}

# Print outcome percentages and intervals in aligned columns.
print.cis <- function(data) {
    cat("Confidence intervals:\n")
    data <- data %>% arrange(predictor, match(outcome, c("positive", "negative")))
    prefix <- paste0(data$predictor, ": ")
    width <- max(nchar(prefix))
    prefix[duplicated(data$predictor)] <- ""
    interval <- ifelse(is.na(data$lower) | is.na(data$upper), "",
        sprintf(" (%6.2f%% - %6.2f%%)", 100*data$lower, 100*data$upper))
    cat(sprintf("%-*s%-8s %6.2f%%%s\n",
        width, prefix, data$outcome, 100*data$estimate, interval), sep="")
}

# Print the response and first predictor's main-effect p-value.
print.p <- function(model, test) {
    response <- all.vars(formula(model))[1]
    predictor <- attr(terms(model), "term.labels")[1]
    cat("    ", response, " p = ", test[predictor, "Pr(>Chisq)"], "\n", sep="")
}

# Tests for Fig. 2a (study type)
# ------------------------------
print.heading("Tests for Fig. 2a (study type)")
cat("ANOVA for effect of study type:\n")
type.p.model <- glm(positive ~ study.type.fine,
    data=studies.data, family=binomial)
type.p.test <- Anova(type.p.model, type = "II")
print.p(type.p.model, type.p.test)

type.n.model <- glm(negative ~ study.type.fine,
    data=studies.data, family=binomial)
type.n.test <- Anova(type.n.model, type = "II")
print.p(type.n.model, type.n.test)

# Confidence intervals for positive and negative outcome proportions.
type.cis <- get.cis.table(studies.data, "study.type.fine") %>%
    mutate(variable = "study.type.fine", .before = 1)
print.cis(type.cis)

# Tests for Fig. 2b (organism group)
# ----------------------------------
print.heading("Tests for Fig. 2b (organism group)")
cat("ANOVA for effect of organism group:\n")
organism.p.model <- glm(positive ~ organism.group,
    data=studies.data, family=binomial)
organism.p.test <- Anova(organism.p.model, type = "II")
print.p(organism.p.model, organism.p.test)

organism.n.model <- glm(negative ~ organism.group,
    data=studies.data, family=binomial)
organism.n.test <- Anova(organism.n.model, type = "II")
print.p(organism.n.model, organism.n.test)

cat("ANOVA for effect of organism group with study-type interaction:\n")
organism.p.controlled.model <- glm(positive ~ organism.group*study.type.fine,
    data=studies.data, family=binomial)
organism.p.controlled.test <- Anova(organism.p.controlled.model, type = "II")
print.p(organism.p.controlled.model, organism.p.controlled.test)

organism.n.controlled.model <- glm(negative ~ organism.group*study.type.fine,
    data=studies.data, family=binomial)
organism.n.controlled.test <- Anova(organism.n.controlled.model, type = "II")
print.p(organism.n.controlled.model, organism.n.controlled.test)

# Pairwise comparisons among the four separately visualized organism groups.
# Match the existing two-sided Wald tests, without multiplicity adjustment or
# study-type covariates. Keep the contrast order explicit for the export keys.
organism.contrasts <- c(
    plant_phytoplankton = "plants - phytoplankton = 0",
    plant_animals = "plants - animals = 0",
    plant_bacteria = "plants - bacteria = 0",
    phytoplankton_animals = "phytoplankton - animals = 0",
    phytoplankton_bacteria = "phytoplankton - bacteria = 0",
    animals_bacteria = "animals - bacteria = 0"
)
cat("Pairwise comparisons (positive):\n")
organism.p.pairwise <- summary(glht(organism.p.model,
    linfct = mcp(organism.group = organism.contrasts)
), test = adjusted("none"))
cat(paste0("    ", capture.output(print(organism.p.pairwise$test$pvalues))), sep="\n")
cat("\n")
cat("Pairwise comparisons (negative):\n")
organism.n.pairwise <- summary(glht(organism.n.model,
    linfct = mcp(organism.group = organism.contrasts)
), test = adjusted("none"))
cat(paste0("    ", capture.output(print(organism.n.pairwise$test$pvalues))), sep="\n")
cat("\n")

# Confidence intervals for positive and negative outcome proportions.
organism.cis <- get.cis.table(studies.data, "organism.group") %>%
    mutate(variable = "organism.group", .before = 1)
print.cis(organism.cis)

# Tests for Fig. 2c (evenness index)
# ----------------------------------
print.heading("Tests for Fig. 2c (evenness index)")
# Descriptions include none; index analyses only compare calculated indices.
index.records <- index.data %>% 
    group_by(id, evenness.index.broad) %>% slice_head(n=1) %>% ungroup()
index.analysis.data <- index.records %>% filter(evenness.index.broad != "none")

cat("ANOVA for effect of evenness index:\n")
index.p.model <- glm(positive ~ evenness.index.broad,
    data=index.analysis.data, family=binomial)
index.p.test <- Anova(index.p.model, type = "II")
print.p(index.p.model, index.p.test)

index.n.model <- glm(negative ~ evenness.index.broad,
    data=index.analysis.data, family=binomial)
index.n.test <- Anova(index.n.model, type = "II")
print.p(index.n.model, index.n.test)

cat("ANOVA for effect of evenness index with study-type interaction:\n")
index.p.controlled.model <- glm(positive ~ evenness.index.broad*study.type.fine,
    data=index.analysis.data, family=binomial)
index.p.controlled.test <- Anova(index.p.controlled.model, type = "II")
print.p(index.p.controlled.model, index.p.controlled.test)

index.n.controlled.model <- glm(negative ~ evenness.index.broad*study.type.fine,
    data=index.analysis.data, family=binomial)
index.n.controlled.test <- Anova(index.n.controlled.model, type = "II")
print.p(index.n.controlled.model, index.n.controlled.test)

# Confidence intervals for positive and negative outcome proportions.
index.cis <- get.cis.table(index.analysis.data, "evenness.index.broad") %>%
    mutate(variable = "evenness.index.broad", .before = 1)
print.cis(index.cis)

# Tests for Fig. 2d (function measure)
# ------------------------------------
print.heading("Tests for Fig. 2d (function measure)")
# Main-text results use the broad groups, counting each study once per group
# and pooling rare groups in the same way as the measure plot.
cat("ANOVA for effect of function measure (grouped):\n")
measure.grouped.p.model <- glm(positive ~ measure.group,
    data=measure.plot.data, family=binomial)
measure.grouped.p.test <- Anova(measure.grouped.p.model, type = "II")
print.p(measure.grouped.p.model, measure.grouped.p.test)

measure.grouped.n.model <- glm(negative ~ measure.group,
    data=measure.plot.data, family=binomial)
measure.grouped.n.test <- Anova(measure.grouped.n.model, type = "II")
print.p(measure.grouped.n.model, measure.grouped.n.test)

cat("ANOVA for effect of function measure (grouped) with study-type interaction:\n")
measure.grouped.p.controlled.model <- glm(positive ~ measure.group*study.type.fine,
    data=measure.plot.data, family=binomial)
measure.grouped.p.controlled.test <- Anova(measure.grouped.p.controlled.model, type = "II")
print.p(measure.grouped.p.controlled.model, measure.grouped.p.controlled.test)

measure.grouped.n.controlled.model <- glm(negative ~ measure.group*study.type.fine,
    data=measure.plot.data, family=binomial)
measure.grouped.n.controlled.test <- Anova(measure.grouped.n.controlled.model, type = "II")
print.p(measure.grouped.n.controlled.model, measure.grouped.n.controlled.test)

# Tests for Fig. 2e (maximum species richness)
# --------------------------------------------
print.heading("Tests for Fig. 2e (maximum species richness)")
richness.data <- studies.data %>% filter(is.finite(richness.maximum), richness.maximum > 0)

cat("ANOVA for effect of maximum species richness:\n")
richness.p.model <- glm(positive ~ log(richness.maximum),
    data=richness.data, family=binomial)
richness.p.test <- Anova(richness.p.model, type = "II")
print.p(richness.p.model, richness.p.test)

richness.n.model <- glm(negative ~ log(richness.maximum),
    data=richness.data, family=binomial)
richness.n.test <- Anova(richness.n.model, type = "II")
print.p(richness.n.model, richness.n.test)

cat("ANOVA for effect of maximum species richness with study-type interaction:\n")
richness.p.controlled.model <- glm(positive ~ log(richness.maximum)*study.type.fine,
    data=richness.data, family=binomial)
richness.p.controlled.test <- Anova(richness.p.controlled.model, type = "II")
print.p(richness.p.controlled.model, richness.p.controlled.test)

richness.n.controlled.model <- glm(negative ~ log(richness.maximum)*study.type.fine,
    data=richness.data, family=binomial)
richness.n.controlled.test <- Anova(richness.n.controlled.model, type = "II")
print.p(richness.n.controlled.model, richness.n.controlled.test)

# Tests for Fig. 2f (study duration)
# ----------------------------------
print.heading("Tests for Fig. 2f (study duration)")
# Duration effects across direct and indirect experiments. Follow the existing
# log-duration analysis; missing and zero durations cannot enter these models.
duration.data <- studies.data %>%
    filter(study.type == "experimental", is.finite(study.length), study.length > 0)
cat("ANOVA for effect of study duration:\n")
duration.p.model <- glm(positive ~ log(study.length),
    data=duration.data, family=binomial)
duration.p.test <- Anova(duration.p.model, type = "II")
print.p(duration.p.model, duration.p.test)

duration.n.model <- glm(negative ~ log(study.length),
    data=duration.data, family=binomial)
duration.n.test <- Anova(duration.n.model, type = "II")
print.p(duration.n.model, duration.n.test)

cat("ANOVA for effect of study duration with study-type interaction:\n")
duration.p.controlled.model <- glm(positive ~ log(study.length)*study.type.fine,
    data=duration.data, family=binomial)
duration.p.controlled.test <- Anova(duration.p.controlled.model, type = "II")
print.p(duration.p.controlled.model, duration.p.controlled.test)

duration.n.controlled.model <- glm(negative ~ log(study.length)*study.type.fine,
    data=duration.data, family=binomial)
duration.n.controlled.test <- Anova(duration.n.controlled.model, type = "II")
print.p(duration.n.controlled.model, duration.n.controlled.test)


# 4. Tabular outputs
# ==================
# Table S2.1: Supplementary mechanism table
# -----------------------------------------
mechanism.mapping <- tribble(
    ~proposed.mechanism, ~category, ~citation, ~display,
    "complementarity", "complementarity@", "loreau_partitioning_2001", NA,
    "selection", "mass-ratio@", "loreau_partitioning_2001", NA,
    "mass-ratio", "mass-ratio@", "grime_benefits_1998", NA,
    "facilitation", "complementarity@", NA, NA,
    "niche differentiation", "complementarity@", NA, NA,
    "sampling", "mass-ratio@", "loreau_separating_1998", NA,
    "dominance-resistance", "other", "mouillot_richness_2005", "dominance--resistance",
    "functional redundancy", "other", "mancuso_evenness_2023", NA,
    "", "none", NA, NA,
    "identity of the dominant species", "mass-ratio@", NA, NA
) %>%
    mutate(category = if_else(str_ends(category, "@"),
        paste(str_remove_all(category, "@"), "and related explanations"), category
    ))

mechanism.summary <- studies.data %>%
    mutate(proposed.mechanism = str_split(proposed.mechanism, ', ')) %>%
    unnest(proposed.mechanism) %>%
    group_by(id, proposed.mechanism) %>% slice_head(n=1) %>% ungroup()

# A study can invoke several mechanisms in one category; count it only once
# in that category's total and its positive/negative outcome counts.
mechanism.groups <- mechanism.summary %>%
    left_join(mechanism.mapping, "proposed.mechanism") %>%
    group_by(id, category) %>% slice_head(n=1) %>% ungroup() %>%
    group_by(category) %>%
    summarize(count = n(), positive = sum(positive), negative = sum(negative)) %>%
    transmute(
        proposed.mechanism = category,
        header = T, category, count, positive, negative
    )

mechanism.group.order <- c("other", "none")
mechanism.group.order <- mechanism.groups %>%
    arrange(desc(count)) %>%
    filter(!proposed.mechanism %in% mechanism.group.order) %>%
    pull(proposed.mechanism) %>%
    c(mechanism.group.order)

mechanism.summary <- mechanism.summary %>%
    group_by(proposed.mechanism) %>%
    filter(proposed.mechanism != "") %>%
    summarize(count = n(), positive = sum(positive), negative = sum(negative)) %>%
    mutate(header = F) %>%
    left_join(mechanism.mapping, "proposed.mechanism") %>%
    bind_rows(mechanism.groups) %>%
    mutate(category = factor(category, mechanism.group.order)) %>%
    mutate(positive.percent = round(100 * positive / count), negative.percent = round(100 * negative / count)) %>%
    arrange(category, desc(header), desc(count))

# Export the supplementary explanation table, including grouped totals.
mechanism.summary %>%
    dplyr::select(proposed.mechanism, count, positive, positive.percent, negative, negative.percent) %>%
    write.csv(file.path(out.dir, "S2_1_proposed_mechanisms.csv"), row.names=FALSE)
