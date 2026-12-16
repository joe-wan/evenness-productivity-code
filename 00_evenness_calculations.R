#!/usr/bin/env Rscript
# 00_evenness_calculations.R
# ==========================
# Author: Joe Wan
# Functions for calculating evenness indices from species abundances, following
# definitions in Appendix S1, Table S1.1.

# 1. Basic quantities for evenness calculations
# =============================================
richness <- function(abundances, drop.zeros=FALSE) {
    if (drop.zeros) abundances <- abundances[abundances > 0]
    return(length(abundances))
}

hill.number <- function(abundances, q=1, log=FALSE) {
    if (all(abundances == 0)) return(NA)
    abundances <- abundances[abundances > 0]
    p <- abundances / sum(abundances)
    if (q == 1) {
        H <- -sum(p * log(p))
        if (log) return(H)
        return(exp(H))
    } else {
        D <- sum(p^q)^(1/(1-q))
        if (log) return(log(D))
        return(D)
    }
}

# 2. Evenness indices from Appendix S1, Table S1
# ==============================================
# Shannon-based metrics
# ---------------------
# Calculate evenness: Hill number--based 1E
hill1.evenness <- function(abundances, drop.zeros=FALSE) {
    if (all(abundances == 0)) return(NA)
    S <- richness(abundances, drop.zeros=drop.zeros)
    D1 <- hill.number(abundances, q=1)
    return(D1 / S)
}

# Pielou's J'
pielou.evenness <- function(abundances, drop.zeros=FALSE) {
    if (all(abundances == 0)) return(NA)
    S <- richness(abundances, drop.zeros=drop.zeros)
    H <- hill.number(abundances, q=1, log=TRUE)
    return(H / log(S))
}

# Heip's evenness
heip.evenness <- function(abundances, drop.zeros=FALSE) {
    if (all(abundances == 0)) return(NA)
    S <- richness(abundances, drop.zeros=drop.zeros)
    D1 <- hill.number(abundances, q=1)
    return((D1 - 1) / (S - 1))
}

# Simpson evenness (common 1/D form)
simpson.evenness <- function(abundances, drop.zeros=FALSE) {
    if (all(abundances == 0)) return(NA)
    S <- richness(abundances, drop.zeros=drop.zeros)
    D2 <- hill.number(abundances, q=2)
    return(D2 / S)
}

# Simpson 1-D (or Kirwan) evenness
kirwan.evenness <- function(abundances, drop.zeros=FALSE) {
    if (all(abundances == 0)) return(NA)
    S <- richness(abundances, drop.zeros=drop.zeros)
    D2 <- hill.number(abundances, q=2)
    return((1 - 1/D2) / (1 - 1/S))
}

# Probability of interspecific encounter (PIE)
pie.diversity <- function(abundances, drop.zeros=FALSE) {
    if (all(abundances == 0)) return(NA)
    D2 <- hill.number(abundances, q=2)
    return(1 - 1/D2)
}

# Measures of variation
# ---------------------
Evar.evenness <- function(abundances, drop.zeros=TRUE) {
    if (!drop.zeros && any(abundances == 0)) stop(
        "Abundances must be nonzero when drop.zeros=FALSE, since log(0) is undefined.")
    logp <- log(abundances[abundances > 0] / sum(abundances))
    # Population, not sample, variance:
    variance <- sum((logp - mean(logp))^2) / length(logp)
    return(1 - (2/pi) * atan(variance))
}

# Gini (un)evenness (rank formula from Chao and Ricotta 2019)
gini.unevenness <- function(abundances, drop.zeros=FALSE) {
    if (all(abundances == 0)) return(NA)
    S <- richness(abundances, drop.zeros=drop.zeros)
    if (drop.zeros) abundances <- abundances[abundances > 0]
    p <- abundances / sum(abundances)
    p <- sort(p, decreasing=TRUE)
    result <- 1 + 1/S
    for (r in 1:S) {
        result <- result - (2 * r * p[r]) / S
    }
    return(result)
}

# Camargo evenness (= 1 - Gini evenness) using absolute difference formula
camargo.evenness <- function(abundances, drop.zeros=FALSE) {
    if (all(abundances == 0)) return(NA)
    if (drop.zeros) abundances <- abundances[abundances > 0]
    abundances <- abundances / sum(abundances)
    S <- length(abundances)
    G <- 0
    for (i in 1:S) {
        for (j in seq_len(i - 1L)) {
            G <- G + abs(abundances[i] - abundances[j]) / S
        }
    }
    return(1 - G)
}

whittaker.evenness <- function(abundances, drop.zeros=TRUE) {
    if (!drop.zeros && any(abundances == 0)) stop(
        "Abundances must be nonzero when drop.zeros=FALSE, since log(0) is undefined.")
    if (all(abundances == 0)) return(NA)
    abundances <- abundances[abundances > 0]
    S <- length(abundances)
    return(S / (log(max(abundances)) - log(min(abundances))))
}

# Rank--abundance metrics
# -----------------------
rank.abundance.slope.evenness <- function(abundances, drop.zeros=TRUE) {
    if (!drop.zeros && any(abundances == 0)) stop(
        "Abundances must be nonzero when drop.zeros=FALSE, since log(0) is undefined.")
    if (all(abundances == 0)) return(NA)
    abundances <- sort(abundances[abundances > 0], decreasing=TRUE)
    abundances <- abundances / sum(abundances)
    S <- length(abundances)
    ranks <- 1:S
    log.abundances <- log(abundances)
    slope <- lm(log.abundances ~ ranks)$coefficients[2]
    return(unname(slope))
}

EQ.evenness <- function(abundances, drop.zeros=TRUE) {
    if (!drop.zeros && any(abundances == 0)) stop(
        "Abundances must be nonzero when drop.zeros=FALSE, since log(0) is undefined.")
    if (all(abundances == 0)) return(NA)
    abundances <- sort(abundances[abundances > 0], decreasing=TRUE)
    abundances <- abundances / sum(abundances)
    S <- length(abundances)
    if (all(abundances == abundances[1])) return(1)
    relative.ranks <- seq_len(S) / S
    log.abundances <- log(abundances)
    slope <- lm(relative.ranks ~ log.abundances)$coefficients[2]
    return(unname(-(2/pi) * atan(slope)))
}

# Other metrics
# -------------
bulla.evenness <- function(abundances, drop.zeros=FALSE, normalize=FALSE) {
    if (all(abundances == 0)) return(NA)
    S <- richness(abundances, drop.zeros=drop.zeros)
    if (drop.zeros) abundances <- abundances[abundances > 0]
    p <- abundances / sum(abundances)
    result <- 0
    for (i in 1:S) {
        result <- result + min(p[i], 1/S)
    }
    if (normalize) return((result - 1/S) / (1 - 1/S))
    return(result)
}

DD.unevenness <- function(abundances, drop.zeros=FALSE) {
    if (all(abundances == 0)) return(NA)
    p <- abundances / sum(abundances)
    return(max(p))
}
DD.evenness <- function(abundances, drop.zeros=FALSE) 1 - DD.unevenness(abundances, drop.zeros=drop.zeros)

# Metrics used in the comparison plots, in Appendix S1 table order.
# Function names, LaTeX notation, and plotmath expressions are stored as strings.
evenness.indices <- tibble::tribble(
    ~evenness.index,  ~fun,                 ~notation,            ~notation.plotmath,
    "Pielou",         "pielou.evenness",    "J^\\prime",          'paste("Pielou, ", J * minute)',
    "Hill",           "hill1.evenness",     "{}^{1}E",            'paste("Hill, ", {}^1 * E)',
    "Heip",           "heip.evenness",      "E_{\\mathrm{Heip}}",  "plain(Heip)",
    "Simpson",        "simpson.evenness",   "{}^{2}E",            'paste("Simpson, ", {}^2 * E)',
    "Simpson/Kirwan", "kirwan.evenness",    "E_{1-D}",  "paste(\"Simpson/Kirwan \", E[1-D])",
    "PIE",            "pie.diversity",      "\\mathrm{PIE}",      "plain(PIE)",
    "Evar",           "Evar.evenness",      "E_{\\mathrm{var}}",  "paste(\"Smith & Wilson's \", E[plain(var)])",
    "Camargo",        "camargo.evenness",   "E^\\prime",  "paste(\"Camargo's \", E * minute)",
    "Whittaker",      "whittaker.evenness", "E_c",  "paste(\"Whittaker's \", E[c])",
    "Eq",             "EQ.evenness",        "E_Q",  "paste(\"Smith & Wilson's \", E[Q])",
    "Berger-Parker",  "DD.evenness",        "1-D_D",  "paste(\"Berger–Parker, \", 1 - D[D])",
    "Bulla",          "bulla.evenness",     "O",  "paste(\"Bulla's \", O)"
)
