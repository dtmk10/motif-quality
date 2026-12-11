#!/usr/bin/env Rscript

##=============================================================================##
##                           Extracting motif sites                            ##
##=============================================================================##

## This script is for motif sites extraction. ##
## RSAT output sites in a file with .ft extension. This is not a BED file, so ##
## we need to process it and, in addition, trim the sites based on what was   ##
## trimmed from a motif. Here we will use as an input the .ft files and trim  ##
## values. The goal is a BED file that later will be converted into FASTA.    ##

#####################
## Load R packages ##
#####################

required.libraries <- c(
    "data.table",
    "optparse",
    "tidyverse")

for (lib in required.libraries) {
    suppressPackageStartupMessages(
        library(
            lib,
            character.only = TRUE,
            quietly = T))
}

#############
## Options ##
#############

options(stringsAsFactors = FALSE)
options(scipen = 999)

####################
## Read arguments ##
####################

option_list = list(

    make_option(
        c("-s", "--motif_sites"),
        type = "character",
        default = NULL,
        help = "A path to the file with RSAT sites. (Mandatory)",
        metavar = "character"),

    make_option(
        c("-t", "--trim_values"),
        type = "character",
        default = NULL,
        help = "A path to the file with trim values. (Mandatory)",
        metavar = "character"),
    
    make_option(
        c("-g", "--genome_assembly"),
        type = "character",
        default = NULL,
        help = "A character string with genome assembly ID. (Mandatory)",
        metavar = "character"),

    make_option(
        c("-o", "--output_file"),
        type = "character",
        default = NULL,
        help = "Output BED file. (Mandatory)",
        metavar = "character")
)

opt_parser = OptionParser(option_list = option_list)
opt = parse_args(opt_parser)

############
## Syntax ##
############

### Syntax:
## Rscript bin/extract_motif_sites.R \
##  -s GTRD-Homo-sapiens_DatasetID_1776_hg38_CTBP1_dyads_m1.ft \
##  -t GTRD-Homo-sapiens_DatasetID_1776_hg38_CTBP1_dyads_m1_trim_values.txt \
##  -g hg38 \
##  -o test_sites.bed

########################
## Set variable names ##
########################

MOTIF_SITES     <- opt$motif_sites
TRIM_VALUES     <- opt$trim_values
GENOME_ASSEMBLY <- opt$genome_assembly
OUTPUT_FILE     <- opt$output_file

## Debug
# MOTIF_SITES <- "/storage/mathelierarea/processed/ieva/projects/JASPAR_2026/jaspar_curation_pipeline/curation_results/data_02_test/top_motifs/CB-HS-ChIP-I98-hg38-ZNF131/oligos_7nt_mkv5_m1.ft"
# TRIM_VALUES <- "/storage/mathelierarea/processed/ieva/projects/JASPAR_2026/jaspar_curation_pipeline/curation_results/data_02_test/top_motifs/CB-HS-ChIP-I98-hg38-ZNF131/oligos_7nt_mkv5_m1_trim_values.txt"
# GENOME_ASSEMBLY <- "hg38"
# OUTPUT_FILE <- "/storage/mathelierarea/processed/ieva/projects/JASPAR_2026/jaspar_curation_pipeline/test_sites_extraction/test_sites.bed"

###############################
## Creating output directory ##
###############################

dir.create(dirname(OUTPUT_FILE), showWarnings = FALSE, recursive = TRUE)

########################
## Reading sites file ##
########################

## Reading feature file for target motif:
motif_sites <- data.table::fread(
    MOTIF_SITES,
    header = TRUE,
    sep = "\t")
motif_sites <- tidyr::separate(
    motif_sites,
    site,
    sep = ":",
    into = c("chr", "start_end"))
motif_sites <- tidyr::separate(
    motif_sites,
    start_end,
    sep = "-",
    into = c("site_start", "site_end"))

motif_sites <- motif_sites %>%
    dplyr::mutate(
        strand = ifelse(
        strand == "D",
        yes = "+", 
        no  = "-"))

#########################
## Reading trim values ##
#########################

## Reading trim values for target motif:
trim_values <- data.table::fread(
    TRIM_VALUES,
    sep = "\t",
    header = TRUE)

#############################
## Building sites BED file ##
#############################

## Building BED file by selecting sites region and then adjusting
## by trim values:

motif_sites <- motif_sites %>%
    dplyr::mutate(
        start = as.numeric(site_start) + as.numeric(start) - 1,
        end   = as.numeric(site_start) + as.numeric(end)) %>%
    dplyr::mutate(
        start = ifelse(
            strand == "+",
            yes = start + trim_values$trim_left,
            no  = start + trim_values$trim_right)) %>%
    dplyr::mutate(
        end   = ifelse(
            strand == "+",
            yes = end - trim_values$trim_right,
            no = end - trim_values$trim_left))

## Adding regions names:
motif_sites <- motif_sites %>%
    dplyr::mutate(name = paste0(
        GENOME_ASSEMBLY, "_",
        chr, ":",
        start, "-",
        end)) %>%
    dplyr::mutate(score = ".")

## Selecting only what is needed for BED:
motif_sites <- motif_sites %>%
    dplyr::select(
        chr, 
        start,
        end, 
        name,
        score,
        strand)

######################################
## Checking the length of the sites ##
######################################

if (all((motif_sites$end - motif_sites$start) == (trim_values$motif_size - trim_values$trim_left - trim_values$trim_right))) {
    message("All sites have the same length.")
} else {
    stop("Not all sites have the same length.")
}

###################
## Exporting BED ##
###################

data.table::fwrite(
    motif_sites,
    file = OUTPUT_FILE,
    sep = "\t",
    col.names = FALSE)

###################
## End of Script ##
###################