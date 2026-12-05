# just a quick accordance check between RNAset-based mut calling and WGS
rm(list=ls())

# set working directory to the project directory
setwd("~/PhD_Workspace/Project_HER2E/")

#packages
source("scripts/3_genomic/src/gen_functions.R")
source("scripts/4_CN/src/cn_functions.R")
library(ggplot2)
library(tidyverse)
library(readxl)


#######################################################################
#######################################################################

# load data
wgs.mutatations <- as.data.frame((read_excel("./data/SCANB/3_genomic/raw/HER2_enriched_coding_and_drivers_3March23.xlsx", sheet = "AllCodingSubs"))) %>% 
  dplyr::select(c(Sample,VD_Gene))
View(wgs.mutatations)

# FIND ID KEY TO CONVERT TO S NUMBERS - also do for WF plot


rna.mutations <- as.data.frame(read.csv("./data/SCANB/3_genomic/raw/SCANBrel4_ExprSomMutations.csv",header=TRUE,stringsAsFactors = FALSE))
View(head(rna.mutations))

rna.mutations.long <- rna.mutations %>% 
  pivot_longer(!Gene, names_to = "Sample", values_to = "Mutation")
View(head(rna.mutations.long))


