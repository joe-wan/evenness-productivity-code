#!/usr/bin/env Rscript
# 02_resource_competition.R
# =========================
# Author: Joe Wan
# Implements a mechanistic multispecies resource competition model based on the
# analysis of Wan et al. 2025 (10.1002/ecm.70033), modified to investigate 
# evenness-functioning relationships. Generates main text Figs. 4b and 5, plus 
# Supplementary Fig. S3.1.

library(deSolve)
library(dplyr)
library(tidyr)
library(stringr)
library(tibble)
library(ggplot2)

# Source shared plot settings for all analyses
source("00_plot_settings.R")
# Source evenness calculation helpers
source("00_evenness_calculations.R")

# Paths for data
traits.path <- "inputs/02_random_traits.R"

# 0. Code from Wan et al. 2025
# ============================
# Code here is adapted from the original analysis (10.5281/zenodo.16423509;
# https://github.com/joe-wan/functional-coexistence-code/)

# Source the helpers which are directly reused from Wan et al. 2025
source("00_resource_competition_helpers.R")

# Modified trait generation function to allow separate coefficients of variation
# for the different resource uptake and interference parameters
get.generated.traits <- function(metaparams, n.sp) {
    # Convert mean/cv and generate the vector-valued parameters
    mu.params <- get.lognormal.params(metaparams$mu.mean, cv=metaparams$mu.cv)
    mus <- rlnorm(n.sp, meanlog=mu.params$mu, sdlog=mu.params$sigma)
    eff.params <- get.beta.params(metaparams$eff.mean, cv=metaparams$eff.cv)
    effs <- rbeta(n.sp, shape1=eff.params$alpha, shape2=eff.params$beta)
    up.params <- get.lognormal.params(metaparams$up.mean, cv=metaparams$up.cv)
    ups <- rlnorm(n.sp, meanlog=up.params$mu, sdlog=up.params$sigma)

    # Generate matrices of mean and sds for B
    B.intra.params <- get.lognormal.params(metaparams$B.intra.mean, cv=metaparams$B.intra.cv)
    B.inter.params <- get.lognormal.params(metaparams$B.inter.mean, cv=metaparams$B.inter.cv)
    B.mu <- (1 - diag(n.sp)) * B.inter.params$mu + diag(n.sp) * B.intra.params$mu
    B.sigma <- (1 - diag(n.sp)) * B.inter.params$sigma + diag(n.sp) * B.intra.params$sigma
    B <- exp(B.mu + matrix(rnorm(n.sp^2), nrow=n.sp, ncol=n.sp) * B.sigma)

    return(list(mus=mus, effs=effs, ups=ups, B=B))
}


# 1. Define model parameters and randomly draw traits
# ===================================================
# General parameters (matching Wan et al. 2025)
n.sp <- 20      # Number of species to simulate
R0 <- 100       # Initial resource concentration

# Distribution from which to generate the species traits, new to this analysis
metaparams <- list(
    mu.mean=0.25, mu.cv=0.025,           # Lognormal mortality
    up.mean=20, up.cv=0.25,              # Lognormal uptake
    eff.mean=0.3, eff.cv=0.3,            # Beta efficiency
    B.inter.mean=0.05, B.inter.cv=0.015, # Lognormal inter. interference
    B.intra.mean=250, B.intra.cv=0.015)  # Lognormal intra. interference

# Load saved traits, or regenerate them when missing or explicitly requested.
start.seed <- 20251015 # Updated seed
print.heading("Loading data from inputs/")
recalculate <- !file.exists(traits.path)
if ("--recalculate" %in% commandArgs()) recalculate <- TRUE

if (recalculate) {
    message("Regenerating random traits...")
    set.seed(start.seed)
    traits <- get.generated.traits(metaparams, n.sp)
    traits$R0 <- R0
    dput(traits, file=traits.path,
        control=c("keepNA", "keepInteger", "niceNames", "showAttributes", "digits17"))
} else {
    message("Loading random traits from:")
    message("    ", traits.path)
    traits <- dget(traits.path)
}
# This forms community 0 in the output figure

# 2. Modify interactions to simulate the three unevenness drivers
# ===============================================================
# Starting state (community 0)
# ----------------------------
# Get niche/fitness diff. and carrying capacity distributions
nfds <- get.nfds(traits)
Ks <- get.Ks(traits)
mean.K <- mean(Ks)
# Get pairwise carrying capacity differences
deltaK <- outer(Ks, Ks, "-")

# There are three ways to increase evenness:
# (1) reduce cv[K], (2) decrease cov[F,K], or (3) reduce cv[F]
# We cannot directly independently manipulate these
# quantities but we can:
# (1) reduce cv[K] while keeping NFDs constant [same as original analysis 
#     for functional equalization]
# (2) add some factor of deltaK to log(FR)
# (3) increase rho while keeping Ks constant [same as original analysis for stabilization]

# Calculate slope of total biomass against evenness
get.biomass.slope <- function(total.biomass, evenness) return(
    unname(coef(lm(total.biomass ~ evenness))["evenness"]))

# Process 1: Productivity variation
# ---------------------------------
print.heading("Simulating process 1 (productivity variation)")

# Scale the distribution of (log) Ks around reference value by an exponent cK
scale.Ks <- function(Ks, cK) mean.K * (Ks / mean.K)^cK
cK.values <- seq(1, 2.5, length=101)
cat("    Range: cK =", min(cK.values), "to", max(cK.values), "\n")

# Get simulated equilibria for each value of cK
prodeq.df <- get.process.df(cK.values, nfds, Ks,
        function(rhos, frs, Ks, cK) return(
            list(rhos=rhos, frs=frs, Ks=scale.Ks(Ks, cK)))) %>%
    rename(cK=d) %>%
    select(-factor) %>%
    mutate(mean.Ks=vapply(Ks, mean, numeric(1))) %>%
    # Simulate to equilibrium
    add.simulated.equilibria()

# Calculate evenness and scaled productivity
prodeq.df <- prodeq.df %>% rowwise() %>%
    mutate(evenness=hill1.evenness(eq), productivity=sum(eq)/mean.Ks) %>%
    ungroup

# Report evenness, scaled productivity, and slope
cat("    Final evenness: 1E =", tail(prodeq.df$evenness, 1), "\n")
cat("    Final scaled productivity =", tail(prodeq.df$productivity, 1), "\n")
slope.simulation.neutral <- get.biomass.slope(
    prodeq.df$productivity, prodeq.df$evenness)
cat("    Evenness-function slope =", slope.simulation.neutral, "\n")

# Process 2: Fitness--function
# -----------------------------------------
print.heading("Simulating process 2 (fitness--function)")

# Add cFD*deltaK to log(FR), equivalent to multiplying by exp(cFD*deltaK).
scale.frs <- function(frs, cFD, Ks) {
    deltaK <- outer(Ks, Ks, "-")
    return(frs * exp(cFD * deltaK))
}
cFD.values <- seq(0, 0.037, length=101)
cat("    Range: cFD =", min(cFD.values), "to", max(cFD.values), "\n")

# Get simulated equilibria for each value of cFD
fk.df <- get.process.df(cFD.values, nfds, Ks,
        function(rhos, frs, Ks, cFD) return(
            list(rhos=rhos, frs=scale.frs(frs, cFD, Ks), Ks=Ks))) %>%
    rename(cFD=d) %>%
    select(-factor) %>%
    # Simulate to equilibrium
    add.simulated.equilibria()

# Calculate evenness and scaled productivity
fk.df <- fk.df %>%
    mutate(mean.Ks=vapply(Ks, mean, numeric(1))) %>%
    rowwise() %>%
    mutate(evenness=hill1.evenness(eq), productivity=sum(eq)/mean.Ks) %>%
    ungroup

# Report evenness, scaled productivity, and slope
cat("    Final evenness: 1E =", tail(fk.df$evenness, 1), "\n")
cat("    Final scaled productivity =", tail(fk.df$productivity, 1), "\n")
slope.simulation.fitness.function <- get.biomass.slope(
    fk.df$productivity, fk.df$evenness)
cat("    Evenness-function slope =", slope.simulation.fitness.function, "\n")

# Process 3: Destabilization
# ---------------------------
print.heading("Simulating process 3 (destabilization)")

# Decrease stabilizing niche differences by increasing niche overlap rho.
# Add cND to log(rho_ij), equivalent to multiplying rho_ij by exp(cND).
scale.rhos <- function(rhos, cND) {
    new.rhos <- exp(log(rhos) + cND)
    # Reset diagonals to one
    for (j in 1:length(Ks)) new.rhos[j, j] <- 1
    return(new.rhos)
}
cND.values <- seq(0, 1.03, length=101)
cat("    Range: cND =", min(cND.values), "to", max(cND.values), "\n")

# Get simulated equilibria for each value of cND
stabilizing.df <- get.process.df(cND.values, nfds, Ks,
        function(rhos, frs, Ks, cND) return(
            list(rhos=scale.rhos(rhos, cND), frs=frs, Ks=Ks))) %>%
    rename(cND=d) %>%
    select(-factor) %>%
    # Simulate to equilibrium
    add.simulated.equilibria()

# Calculate evenness and scaled productivity
stabilizing.df <- stabilizing.df %>%
    mutate(mean.Ks=vapply(Ks, mean, numeric(1))) %>%
    rowwise() %>%
    mutate(evenness=hill1.evenness(eq), productivity=sum(eq)/mean.Ks) %>%
    ungroup

# Report evenness, scaled productivity, and slope
cat("    Final evenness: 1E =", tail(stabilizing.df$evenness, 1), "\n")
cat("    Final scaled productivity =", tail(stabilizing.df$productivity, 1), "\n")
slope.simulation.competitive.impacts <- get.biomass.slope(
    stabilizing.df$productivity, stabilizing.df$evenness)
cat("    Evenness-function slope =", slope.simulation.competitive.impacts, "\n")

# 3. Visualize how processes change distributions (Fig. 4b)
# =========================================================
# Fig. 4b, plot 1: initial/final monoculture productivity
# -------------------------------------------------------
K.df <- bind_rows(
    data.frame(K=Ks, point="initial"),
    data.frame(K=prodeq.df$Ks[[nrow(prodeq.df)]], point="final"))
    
K.plot <- ggplot(K.df, aes(x=K, fill=point, linetype=point)) +
    geom_density(adjust=2) +
    scale_fill_manual(values=c(initial=NA, final=prodeq.lite)) +
    scale_linetype_manual(values=c(initial="dashed", final="solid")) +
    scale_x_continuous(expand=c(0, 0)) +
    scale_y_continuous(breaks=scales::breaks_width(0.1),
        limits=c(0, 0.15), expand=c(0, 0)) +
    xlab(expression(paste("productivity, ", K))) + ylab("density") +
    plot.theme + plot.theme.horizontal.legend +
    theme(aspect.ratio=0.4) +
    guides(fill=guide_legend(nrow=1), color=guide_legend(nrow=1),
        linetype=guide_legend(nrow=1))

ggsave(file.path(out.dir, "04_b_1_productivity_variation.pdf"),
    plot=K.plot,
    width=one.column.width, height=1.986, units="in")

# Fig. 4b, plot 2: initial and final fitness-function
# ---------------------------------------------------
upper <- upper.tri(deltaK) # Indices where i < j
fk.plot.df <- data.frame(
    deltaK=rep(deltaK[upper], 2),
    log.fr=c(log(nfds$frs[upper]), log(fk.df$frs[[nrow(fk.df)]][upper])),
    point=rep(c("initial", "final"), each=sum(upper)))

FK.plot <- ggplot(fk.plot.df, aes(x=deltaK, y=log.fr)) +
    geom_point(aes(fill=point), shape=21, stroke=0, size=plot.point.size) +
    geom_smooth(aes(linetype=point), 
        method="lm", se=F, fullrange=T, color="black") +
    scale_fill_manual(values=c(initial=reference.color, final=fk.col)) +
    scale_linetype_manual(values=c(initial="dashed", final="solid")) +
    scale_x_continuous(limits=c(-10, 10),
        breaks=c(-10, 0, 10), expand=c(0.04, 0)) +
    scale_y_continuous(breaks=c(-0.5, 0, 0.5)) +
    facet_wrap(~ factor(point, levels=c("initial", "final")), nrow=1) +
    coord_cartesian(ylim=c(-0.6, 0.6), expand=F) +
    xlab(expression(paste("productivity diff., ", Delta * K))) +
    ylab(expression(paste("fitness diff., ", plain(FD)))) +
    plot.theme + plot.theme.horizontal.legend +
    theme(aspect.ratio=1) +
    guides(fill=guide_legend(nrow=1), color=guide_legend(nrow=1),
        linetype=guide_legend(nrow=1))

ggsave(file.path(out.dir, "04_b_2_fitness_function.pdf"),
    plot=FK.plot,
    width=one.column.width, height=2.333, units="in")

# Fig. 4b, plot 3: initial and final niche difference
# ---------------------------------------------------
rho.df <- bind_rows(
    data.frame(rho=nfds$rhos[upper], point="initial"),
    data.frame(rho=stabilizing.df$rhos[[nrow(stabilizing.df)]][upper], point="final"))

F.plot <- ggplot(rho.df, aes(x=-log(rho), fill=point, linetype=point)) +
    geom_density(adjust=1.5) +
    scale_fill_manual(values=c(initial=NA, final=stabilizing.lite)) +
    scale_linetype_manual(values=c(initial="dashed", final="solid")) +
    scale_x_continuous(limits=c(0, 2.0), breaks=seq(0, 2.0, by=0.5),
        labels=scales::label_number(accuracy=0.1), expand=c(0, 0)) +
    scale_y_continuous(breaks=scales::breaks_width(2),
        limits=c(0, 4), expand=c(0, 0)) +
    xlab(expression(paste("niche diff., ", plain(ND) == -log(rho)))) + ylab("density") +
    plot.theme + plot.theme.horizontal.legend +
    theme(aspect.ratio=0.4) +
    guides(fill=guide_legend(nrow=1), color=guide_legend(nrow=1),
        linetype=guide_legend(nrow=1))

ggsave(file.path(out.dir, "04_b_3_niche_differences.pdf"),
    plot=F.plot,
    width=one.column.width, height=2.000, units="in")


# 4. Visualize simulation trajectories
# ====================================
# Fig. 5, bottom: evenness--productivity trajectories
# ---------------------------------------------------
# Combine all processes into a single data frame
all.df <- bind_rows(
    mutate(prodeq.df, community=1),
    mutate(fk.df, community=2), mutate(stabilizing.df, community=3))

# Highlight initial community (0), then endpoints of processes (1-3).
start.df <- all.df %>% 
    slice(1) %>% mutate(community=0)
end.df <- all.df %>% 
    group_by(community) %>% slice_tail(n=1) %>% ungroup()
example.df <- bind_rows(start.df, end.df)

# Leave a fixed horizontal gap around the endpoint labels.
all.df.filtered <- all.df %>%
    left_join(transmute(end.df, community, x.end=evenness), by="community") %>%
    filter(abs(evenness - start.df$evenness) > 0.03, 
        abs(evenness - x.end) > 0.03)

# Plot trajectories
trajectory.plot <- ggplot(mapping=aes(evenness, productivity)) +
    geom_path(aes(color=factor(community)),
        data=all.df.filtered, linewidth=plot.linewidth,
        arrow=arrow(length=unit(0.2, "cm"), type="open")) +
    geom_label(aes(label=community), data=example.df, fill="white", 
        linewidth=0, size=plot.annotation.size) +
    scale_color_manual(values=community.colors) +
    coord_cartesian(expand=TRUE) +
    expand_limits(y=1) +
    scale_x_continuous(limits=c(0.65, 1.0), breaks=seq(0.7, 1.0, by=0.1),
        labels=scales::label_number(accuracy=0.1), expand=c(0, 0)) +
    xlab(expression(paste("evenness, ", {}^1 * E))) +
    ylab(expression(atop("scaled productivity", sum(N) / bar(K)))) +
    plot.theme + theme(legend.position="none", aspect.ratio=0.729408) +
    guides(fill=guide_legend(ncol=1), color=guide_legend(ncol=1),
        linetype=guide_legend(ncol=1))

ggsave(file.path(out.dir, "05_evenness_productivity_trajectories.pdf"), 
    plot=trajectory.plot, width=one.column.width, height=2.25, units="in")

# Fig. 5, top: species abundance distributions
# --------------------------------------------
# Make a species abundance distribution plot for each community
sad.df <- example.df %>%
    get.species.df() %>%
    group_by(community) %>%
    arrange(desc(N), .by_group=TRUE) %>%
    mutate(rank=row_number()) %>%
    ungroup()

# Make plot
sad.plot <- ggplot(sad.df, aes(x=rank, y=N / mean.Ks, fill=factor(community))) +
    geom_col(width=plot.bar.width) +
    scale_fill_manual(values=community.colors) +
    scale_x_continuous(breaks=c(10, 20)) +
    scale_y_continuous(limits=c(0, 0.85), breaks=c(0, 0.4, 0.8)) +
    facet_wrap(~ factor(community, levels=3:0), nrow=1) +
    coord_cartesian(xlim=c(0.5, 20.5), expand=F) +
    xlab("species rank") +
    ylab(expression(atop("scaled abund.,", N / bar(K)))) +
    plot.theme + theme(legend.position="none", aspect.ratio=1.45)

ggsave(file.path(out.dir, "05_species_abundance_distributions.pdf"),
    plot=sad.plot, width=full.width, height=3, units="in")



# 5. Visualize alternative evenness indices (Supplementary Fig. S3.1)
# ===================================================================
# Helper to recalculate trajectories for one evenness index.
get.alternative.trajectory <- function(i) all.df %>% mutate(
        evenness=vapply(eq, get(evenness.indices$fun[i]), numeric(1)),
        evenness.index=evenness.indices$notation.plotmath[i])

# Apply all evenness indices to the simulated trajectories
comparison.df <- bind_rows(lapply(seq_len(nrow(evenness.indices)),
        get.alternative.trajectory)) %>%
    filter(is.finite(evenness)) %>%
    mutate(evenness.index=factor(evenness.index, 
        levels=evenness.indices$notation.plotmath))

# Get start and end labels for each evenness index.
comparison.start <- comparison.df %>%
    filter(community == 1) %>%
    group_by(evenness.index) %>% 
    slice_min(index, n=1, with_ties=F) %>%
    ungroup() %>% mutate(community=0)
comparison.end <- comparison.df %>%
    group_by(evenness.index, community) %>% 
    slice_max(index, n=1, with_ties=F) %>%
    ungroup()
comparison.labels <- bind_rows(comparison.end, comparison.start)

# Make and export plot
trajectory.comparison.plot <- ggplot(comparison.df, aes(x=evenness, y=productivity)) +
    geom_path(aes(color=factor(community)), linewidth=plot.linewidth,
        arrow=arrow(length=unit(0.2, "cm"), type="open")) +
    geom_label(aes(label=community), data=comparison.labels,
        fill="white", linewidth=0, size=2) +
    scale_color_manual(values=community.colors) +
    facet_wrap(~ evenness.index, nrow=3, scales="free_x", labeller=label_parsed,
        axes="all", axis.labels="all") +
    expand_limits(y=1) +
    xlab("evenness") +
    ylab(expression(atop("scaled productivity", sum(N) / bar(K)))) +
    plot.theme.no.legend +
    theme(strip.text=element_text(size=8, margin=margin(b=8)),
        axis.title=element_text(size=10), axis.text=element_text(size=8))

ggsave(file.path(out.dir, "S3_1_evenness_productivity_trajectories.pdf"),
    plot=trajectory.comparison.plot, width=full.width, height=0.7*full.width, units="in",
    device=grDevices::cairo_pdf)
