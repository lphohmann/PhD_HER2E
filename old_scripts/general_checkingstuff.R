# Script: checking stuff
#TODO: - change the BOSCH rs1 column to 0 for cases that doint have review treatment annotation

# empty environment
rm(list=ls())

# set working directory to the project directory
setwd("~/PhD_Workspace/Project_HER2E/")

#packages
source("./scripts/1_clinical/src/clin_functions.R")
library(ggplot2)
library(tidyverse)
library(matrixStats)
library(pheatmap)
library(VennDiagram)
library(readxl)
library(ggfortify)
library(janitor)
library(biomaRt)

##########################################################################
# matching wgs data to annotation data
##########################################################################

# load annotation data 1
data.ids <- as.data.frame(
    read_excel("data/SCANB/3_genomic/raw/JVCimpression2022-11-09_ERpos_WGS_Batch1-3.xlsx")) %>% 
    dplyr::select(c(SENT.TUMOR, TUMOR.alias)) %>% 
    dplyr::rename(sampleID = SENT.TUMOR) 

# load annotation data 2
data <- as.data.frame(
    read_excel("data/SCANB/3_genomic/raw/SCANB_ERpos_Summary_11Nov22.xlsx",sheet=2)) %>% 
    dplyr::select(c(Batch, Tumour,`Final QC`)) %>% 
    mutate(sampleID = ifelse(
        Batch == 3, data.ids[data.ids$TUMOR.alias==Tumour,]$sampleID,Tumour))

data$sampleID <- substr(data$sampleID,1,7)
test <- loadRData("./data/SCANB/1_clinical/raw/fu.all_v1.1.Rdata")
View(head(test))

# load clin annotation data
clin.rel4 <- as.data.frame(
    read_excel("data/SCANB/1_clinical/raw/NPJ_release.xlsx"))

View(clin.rel4)
# check basal n
ERpHER2n.Basal <- clin.rel4 %>% 
  filter(Follow.up.cohort==TRUE) %>% 
  filter(NCN.PAM50 == "Basal") %>% 
  filter(ER=="Positive") %>% 
  filter(HER2=="Negative") %>% 
  dplyr::select(Sample, ER, HER2, NCN.PAM50)
save(ERpHER2n.Basal,file="./data/SCANB/1_clinical/processed/ERpHER2nBasal_samples.RData")
rm(list=ls())
load("./data/SCANB/1_clinical/processed/ERpHER2nBasal_samples.RData")

# select subgroup data
anno <- clin.rel4 %>% 
    filter(Follow.up.cohort==TRUE) %>% 
    filter(NCN.PAM50 == "Her2") %>% 
    filter(ER=="Positive") %>% 
    filter(HER2=="Negative") %>% 
    dplyr::rename(sampleID = Sample, PAM50 = NCN.PAM50) %>% 
    dplyr::select(sampleID, ER, HER2, PAM50)

her2e.wgs.samples.df <- merge(anno, data, by = "sampleID") %>% 
    dplyr::rename(rel4.Sample = sampleID, 
                  rel4.ER = ER,
                  rel4.HER2 = HER2,
                  rel4.PAM50 = PAM50)

save(her2e.wgs.samples.df, file = "./data/SCANB/3_genomic/raw/her2samples_wgs_status.RData")
load(file = "./data/SCANB/3_genomic/raw/her2samples_wgs_status.RData")
View(her2e.wgs.samples.df)
