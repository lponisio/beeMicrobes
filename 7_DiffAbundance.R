# This script runs differential abundance analyses to detect microbes especially
#   differentially abundant in infected or uninfected bees

##-----------------------------------------##
## Load packages and set working directory ##
##-----------------------------------------##
rm(list=ls())
setwd("~/")
source("lab_paths.R")
local.path

dir.microbes <- file.path(local.path, "beeMicrobes")
setwd(dir.microbes)

library(readxl)
library(tidyverse)
library(phyloseq) #bioconductor
library(qiime2R) #github
library(ALDEx3)
remotes::install_github("david-barnett/microViz")
library(microViz)
# Load in bee/microbe samples
load('data/allNetSums_final.RData')
#source("~/Desktop/node_taxonomy_labels.R")

##---------- ##
## Data prep ##
##---------- ##

# one object for all pathogen names
path_vars  <- c("ApicystisSpp", "AscosphaeraSpp", "CrithidiaBombi", "CrithidiaExpoeki",
                "CrithidiaSpp", "NosemaCeranae", "NosemaBombi")

#... and all trait names
trait_vars <- c("NestLocation", "PrimaryNestMaterial", "NestConstruction",
                "NestPartitions", "Sociality", "MeanITD", "Family", "Apis")

# select relevant columns from specimen data
meta_dat <- all.indiv.mets %>%
  select(UniqueID, Site, SiteYear, GenusSpecies, Genus,
         all_of(c(trait_vars, path_vars))
         ) %>%
  mutate(AnyPathogen = as.integer(if_any(all_of(path_vars), ~ .x == 1))
         ); rownames(meta_dat) <- meta_dat$UniqueID

# Load up qiime output into phyloseq
qiime_dir <- "../beeMicrobes_saved/beeMicrobes_pipeline_output"

# build phyloseq object
bee_ps <- qza_to_phyloseq(
  features = file.path(qiime_dir, "merged/16s/tablef4.qza"),
  tree     = file.path(qiime_dir, "merged/16s/rooted-tree16s.qza"),
  taxonomy = file.path(qiime_dir, "merged/16s/taxonomy16s.qza"),
  metadata = file.path(qiime_dir, "maps/16s/beeMicrobes_combined_map_no-ctrls.txt"))

# filter phyloseq
# Filter to only our final sample set
bee_ps <- prune_samples(sample_names(bee_ps) %in% meta_dat$UniqueID, bee_ps)
#replace phyloseq boilerplate metadata with the trimmed down metadata
sample_data(bee_ps) <- sample_data(meta_dat)
# prune out any empty samples
bee_ps <- prune_samples(sample_sums(bee_ps) > 0, bee_ps)

# redefine path_vars with AnyPathogen
path_vars  <- c("AnyPathogen", "ApicystisSpp", "AscosphaeraSpp", "CrithidiaBombi", "CrithidiaExpoeki",
                "CrithidiaSpp", "NosemaCeranae", "NosemaBombi")

# make each pathogen column into a 0/1 factor
for (v in path_vars) {
  sample_data(bee_ps)[[v]] <- factor(sample_data(bee_ps)[[v]],
                                     levels = c(0, 1),
                                     labels = c("Uninfected", "Infected"))
}

##-------------------- ##
## ALDEX3 Prep and Run ##
##-------------------- ##

###--- Function to lapply ALDEx3 Runs ---###

# Fit one ALDEx3 model for one pathogen column.
# `rhs` is the rest of the formula after the pathogen, e.g.
#   "(1 | Genus) + (1 | Site)", or NULL for the pathogen alone.
run_aldex3 <- function(var, Y, md, rhs = "(1 | Genus) + (1 | Site)",
                       method = "lme4", nsample = 250, gamma = 0.5) {
  message(format(Sys.time(), "%H:%M:%S"), "  Running ", var,
          " (", match(var, path_vars), " of ", length(path_vars), ")")
  f <- as.formula(paste("~", paste(c(var, rhs), collapse = " + ")))
  keep <- complete.cases(md[, all.vars(f), drop = FALSE])   # drop bees with NA in any model variable
  set.seed(42)
  aldex(Y[, keep], f,
        data    = md[keep, ],
        method  = method,
        nsample = nsample,
        scale   = clr.sm,
        gamma   = gamma)
}

###--- general data prep ---###

# Rename taxa to Genus_N once, so names are the same in every subset
bee_ps  <- tax_fix(bee_ps)                       # fill missing genus names first
key     <- taxa_names(bee_ps)                    # original ASV IDs
bee_ps  <- tax_rename(bee_ps, rank = "Genus", sep = "_")
asv_key <- data.frame(ASV = key, name = taxa_names(bee_ps))

# Counts (taxa as rows) with rare taxa (< 5% of samples) pooled into "other"
otu_2_aldex <- function(ps) {
  Y <- as(otu_table(ps), "matrix")
  if (!taxa_are_rows(ps)) Y <- t(Y)
  rare <- rowMeans(Y > 0) < 0.05
  rbind(Y[!rare, ], other = colSums(Y[rare, , drop = FALSE]))
}

###--- All bee species ---###

allbee.fits <- setNames(lapply(path_vars, run_aldex3,
                               Y   = otu_2_aldex(bee_ps),
                               md  = data.frame(sample_data(bee_ps)),
                               rhs = "(1 | Genus) + (1 | Site)"),
                        path_vars)
save(allbee.fits, file = "~/Desktop/allbee.fits.ALDExResults.RData")

###--- Bombus Only ---###
bombus_ps <- subset_samples(bee_ps, Genus == "Bombus") %>% # filter to bombus
  prune_taxa(taxa_sums(.)>0, .) # remove zero-abundance taxa

bombus.fits <- setNames(lapply(path_vars, run_aldex3,
                               Y   = otu_2_aldex(bombus_ps),
                               md  = data.frame(sample_data(bombus_ps)),
                               rhs = "(1 | Site)"),
                        path_vars)
save(allbee.fits, file = "~/Desktop/bombus.fits.ALDExResults.RData")

###--- Melissodes Only ---###
mel_ps <- subset_samples(bee_ps, Genus == "Melissodes") %>% # filter to melissodes
  prune_taxa(taxa_sums(.)>0, .) # remove zero-abundance taxa

mel.fits <- setNames(lapply(path_vars, run_aldex3,
                               Y   = otu_2_aldex(mel_ps),
                               md  = data.frame(sample_data(mel_ps)),
                               rhs = "(1 | Site)"),
                        path_vars)

###--- Apis Only ---###
apis_ps <- subset_samples(bee_ps, Genus == "Apis") %>% # filter to apis
  prune_taxa(taxa_sums(.)>0, .) # remove zero-abundance taxa

apis.fits <- setNames(lapply(path_vars, run_aldex3,
                            Y   = otu_2_aldex(apis_ps),
                            md  = data.frame(sample_data(apis_ps)),
                            rhs = "(1 | Site)"),
                     path_vars)

###--- Lasioglossum Incompletum ---###
lasio_ps <- subset_samples(bee_ps, GenusSpecies == "Lasioglossum incompletum") %>% # filter to everything but apis
  prune_taxa(taxa_sums(.)>0, .) # remove zero-abundance taxa

lasio.fits <- setNames(lapply(path_vars, run_aldex3,
                                Y   = otu_2_aldex(lasio_ps),
                                md  = data.frame(sample_data(lasio_ps)),
                                rhs = "(1 | Site)"),
                         path_vars)

###--- Non-Apis Bees ---###
all.indiv.mets %>% group_by(GenusSpecies) %>% summarize(num_indivs = n()) %>% view()
nonapis_ps <- subset_samples(bee_ps, Genus != "Apis") %>% # filter to everything but apis
  prune_taxa(taxa_sums(.)>0, .) # remove zero-abundance taxa

nonapis.fits <- setNames(lapply(path_vars, run_aldex3,
                                Y   = otu_2_aldex(nonapis_ps),
                                md  = data.frame(sample_data(nonapis_ps)),
                                rhs = "(1 | Site) + (1 | Genus)"),
                         path_vars)

###--- Non-Abundant Bees ---###
bee_counts <- table(sample_data(bee_ps)$GenusSpecies) # tally bee species abundance
keep_species <- names(bee_counts)[bee_counts < 100] # subset to the names of species with >100 indivs

lowabund_ps <- prune_samples(sample_data(bee_ps)$GenusSpecies %in% keep_species, bee_ps)  %>% # filter to non-abundant bees
  prune_taxa(taxa_sums(.)>0, .) # remove zero-abundance taxa
lowabund_ps

lowabund.fits <- setNames(lapply(path_vars, run_aldex3,
                                Y   = otu_2_aldex(lowabund_ps),
                                md  = data.frame(sample_data(lowabund_ps)),
                                rhs = "(1 | Site) + (1 | Family)"),
                         path_vars)

daa.fits.list <- list(allbee.fits, bombus.fits, apis.fits,
                      mel.fits, lasio.fits, nonapis.fits, lowabund.fits)

# Save the DAA fits to a file
save(daa.fits.list, file = "./data/beeMicrobes_differential_abundance_fits.Rdata")

##-------------------- ##
## Plot ALDEx3 results ##
##-------------------- ##
# Wrapper function for the four diagnostic and results plots
aldex.summary.plots <- function(fit) {
  path_name <- grep("Infected$", rownames(fit$X), value = TRUE)   # e.g. "NosemaCeranaeInfected"
  
  old_par <- par(mfrow = c(2, 2))
  on.exit(par(old_par)) # restore layout afterwards
  
  plot1 <- function(type, title, ...) {
    do.call(aldex.plot, list(fit, contrast = path_name, plot = type,
                             main = paste(title, "-", path_name), ...))
    }
  plot1("vol",   "Volcano plot")
  plot1("eff",   "Effect plot")
  plot1("MA",    "MA plot")
  plot1("water", "Waterfall plot", water.col = c("orange", "purple"))
}

###--- All Bee Species Plots ---###
# look at these one at a time
aldex.summary.plots(fit = allbee.fits$AnyPathogen) # Any Pathogen
aldex.summary.plots(fit = allbee.fits$ApicystisSpp) # Apicystis
aldex.summary.plots(fit = allbee.fits$AscosphaeraSpp) # Ascosphaera
aldex.summary.plots(fit = allbee.fits$CrithidiaBombi) # Crithidia bombi
aldex.summary.plots(fit = allbee.fits$CrithidiaExpoeki) # Crithidia expoeki
aldex.summary.plots(fit = allbee.fits$CrithidiaSpp) # Crithidia spp
aldex.summary.plots(fit = allbee.fits$NosemaCeranae) # Nosema ceranae
aldex.summary.plots(fit = allbee.fits$NosemaBombi) # Nosema bombi

###--- Bombus Plots ---###
# look at these one at a time
aldex.summary.plots(fit = bombus.fits$AnyPathogen) # Any Pathogen
aldex.summary.plots(fit = bombus.fits$ApicystisSpp) # Apicystis
aldex.summary.plots(fit = bombus.fits$AscosphaeraSpp) # Ascosphaera
aldex.summary.plots(fit = bombus.fits$CrithidiaBombi) # Crithidia bombi
aldex.summary.plots(fit = bombus.fits$CrithidiaExpoeki) # Crithidia expoeki
aldex.summary.plots(fit = bombus.fits$CrithidiaSpp) # Crithidia spp
aldex.summary.plots(fit = bombus.fits$NosemaCeranae) # Nosema ceranae
aldex.summary.plots(fit = bombus.fits$NosemaBombi) # Nosema bombi
sig_all <- lapply(bombus.fits, function(f) {
  s <- summary(f)
  subset(s, grepl("Infected$", parameter) & p.val.adj < 0.05)
})

sig_all
sapply(sig_all, nrow)   # number of significant taxa per pathogen
###--- Apis Plots ---###
# look at these one at a time
aldex.summary.plots(fit = apis.fits$AnyPathogen) # Any Pathogen
aldex.summary.plots(fit = apis.fits$ApicystisSpp) # Apicystis
aldex.summary.plots(fit = apis.fits$AscosphaeraSpp) # Ascosphaera
aldex.summary.plots(fit = apis.fits$CrithidiaBombi) # Crithidia bombi
aldex.summary.plots(fit = apis.fits$CrithidiaExpoeki) # Crithidia expoeki
aldex.summary.plots(fit = apis.fits$CrithidiaSpp) # Crithidia spp
aldex.summary.plots(fit = apis.fits$NosemaCeranae) # Nosema ceranae
aldex.summary.plots(fit = apis.fits$NosemaBombi) # Nosema bombi

###--- Melissodes Plots ---###
# look at these one at a time
aldex.summary.plots(fit = mel.fits$AnyPathogen) # Any Pathogen
aldex.summary.plots(fit = mel.fits$ApicystisSpp) # Apicystis
aldex.summary.plots(fit = mel.fits$AscosphaeraSpp) # Ascosphaera
aldex.summary.plots(fit = mel.fits$CrithidiaBombi) # Crithidia bombi
aldex.summary.plots(fit = mel.fits$CrithidiaExpoeki) # Crithidia expoeki
aldex.summary.plots(fit = mel.fits$CrithidiaSpp) # Crithidia spp
aldex.summary.plots(fit = mel.fits$NosemaCeranae) # Nosema ceranae
aldex.summary.plots(fit = mel.fits$NosemaBombi) # Nosema bombi

###--- Lasioglossum incompletum Plots ---###
# look at these one at a time
aldex.summary.plots(fit = lasio.fits$AnyPathogen) # Any Pathogen
aldex.summary.plots(fit = lasio.fits$ApicystisSpp) # Apicystis
aldex.summary.plots(fit = lasio.fits$AscosphaeraSpp) # Ascosphaera
aldex.summary.plots(fit = lasio.fits$CrithidiaBombi) # Crithidia bombi
aldex.summary.plots(fit = lasio.fits$CrithidiaExpoeki) # Crithidia expoeki
aldex.summary.plots(fit = lasio.fits$CrithidiaSpp) # Crithidia spp
aldex.summary.plots(fit = lasio.fits$NosemaCeranae) # Nosema ceranae
aldex.summary.plots(fit = lasio.fits$NosemaBombi) # Nosema bombi

###--- Non-Apis Plots ---###
# look at these one at a time
aldex.summary.plots(fit = nonapis.fits$AnyPathogen) # Any Pathogen
aldex.summary.plots(fit = nonapis.fits$ApicystisSpp) # Apicystis
aldex.summary.plots(fit = nonapis.fits$AscosphaeraSpp) # Ascosphaera
aldex.summary.plots(fit = nonapis.fits$CrithidiaBombi) # Crithidia bombi
aldex.summary.plots(fit = nonapis.fits$CrithidiaExpoeki) # Crithidia expoeki
aldex.summary.plots(fit = nonapis.fits$CrithidiaSpp) # Crithidia spp
aldex.summary.plots(fit = nonapis.fits$NosemaCeranae) # Nosema ceranae
aldex.summary.plots(fit = nonapis.fits$NosemaBombi) # Nosema bombi

###--- Low Abundance Species Plots ---###
# look at these one at a time
aldex.summary.plots(fit = lowabund.fits$AnyPathogen) # Any Pathogen
aldex.summary.plots(fit = lowabund.fits$ApicystisSpp) # Apicystis
aldex.summary.plots(fit = lowabund.fits$AscosphaeraSpp) # Ascosphaera
aldex.summary.plots(fit = lowabund.fits$CrithidiaBombi) # Crithidia bombi
aldex.summary.plots(fit = lowabund.fits$CrithidiaExpoeki) # Crithidia expoeki
aldex.summary.plots(fit = lowabund.fits$CrithidiaSpp) # Crithidia spp
aldex.summary.plots(fit = lowabund.fits$NosemaCeranae) # Nosema ceranae
aldex.summary.plots(fit = lowabund.fits$NosemaBombi) # Nosema bombi


