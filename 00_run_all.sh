#!/usr/bin/env bash
# 00_run_all.sh
# =============
# Author: Joe Wan
# Runs all code in the evenness-productivity-code project, generating all 
# figures, tables, and numbers in the manuscript and appendices. Run from the
# base directory.

mkdir -p outputs
Rscript 01_literature_reanalysis.R > outputs/01_literature_reanalysis.log
Rscript 02_resource_competition.R > outputs/02_resource_competition.log
Rscript 03_wageningen_reanalysis.R > outputs/03_wageningen_reanalysis.log
