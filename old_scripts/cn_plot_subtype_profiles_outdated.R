# Script: Copy number alterations in intrinsic subtypes (SCANB + BASIS)

# TODO:
# - 

# empty environment
rm(list=ls())

# set working directory to the project directory
setwd("~/PhD_Workspace/Project_HER2E/")

# indicate for which cohort the analysis is run (for plot naming)
cohort <- "COMBINED" 

# set/create output directory for plots
output.path <- "output/plots/4_CN/"
dir.create(output.path)

# set/create output directory for processed data
data.path <- paste("data/",cohort,"/4_CN/processed/",sep="")
dir.create(data.path)

#packages
library(ggplot2)
library(tidyverse)
library(readxl)
library(rtracklayer)
library(liftOver)
#library(gwascat)
library(GenomicRanges)
library(rtracklayer)
#library(Homo.sapiens)
#library(BiocGenerics)
#library(liftOver)
#library(R.utils)
#BiocManager::install("Repitools")
library(Repitools)
?liftOver
################################################################################
# loading all CN data
################################################################################

load("data/BASIS/4_CN/processed/LumA_CollectedFrequencyData.RData")
cn.luma <- my.frequency.list
load("data/BASIS/4_CN/processed/LumB_CollectedFrequencyData.RData")
cn.lumb <- my.frequency.list
load("data/BASIS/4_CN/processed/ERpHER2p_CollectedFrequencyData.RData")
cn.her2p <- my.frequency.list
#View(cn.luma$fData)
#View(head(cn.luma$CN_Gain))
#View(head(cn.luma$fData))


# test for a 
gaindf <- as.data.frame(cn.luma$CN_Gain) %>% rownames_to_column(var="reporterId") %>% dplyr::rename(Gain=2)
lossdf <- as.data.frame(cn.luma$CN_Loss) %>% rownames_to_column(var="reporterId") %>% dplyr::rename(Loss=2)
metadf <- as.data.frame(cn.luma$fData)
combdf <- as.data.frame(merge(merge(gaindf,lossdf,by="reporterId"),metadf, by="reporterId"))

View(head(combdf))

# next get her2e data in the same format 
#load()

################################################################################
# make a leftover of the BASIS SNPs to build 38 which SCAN-B is on. 

# Should be fairly simple as the SNPs are included in the Affymetrix SNP6 assay for which you can easily either from Affymetrix manifest files that you download or through R-packages map to build 38. Then you simply get new coordinates.



# just get new SNP coordinates that you add to the fData object in the script (like $stop_B38, $start_B38, $chr_B38). Then use those instead where needed (sorting, etc) in the actual plotting or dumping of the data for a later co-plotting. The mapping of startReporter and stopReporter probably needs to be done as the in the script, but once that is done, moving onwards with B38 coordinates should be feasible.


################################################################################

View(head(cn.luma$fData))
str(cn.luma)

# load file with annotations 
# from https://www.affymetrix.com/support/support_result.affx?entity=genomewidesnp_6&keyword=&filters=Annot%23&chk_200_22=Annot
url <- "https://www.affymetrix.com/analysis/downloads/na35/genotyping/GenomeWideSNP_6.na35.annot.csv.zip"
destfile <- "data/BASIS/4_CN/raw/GenomeWideSNP_6.na35.annot.csv.zip"
download.file(url, destfile)

# unzip in terminal before this step
anno.snp6.hg19 <- read.table("data/BASIS/4_CN/raw/GenomeWideSNP_6.na35.annot.csv", header=TRUE, skip = 18, sep = ",")  # based on hg19
View(head(anno.snp6.hg19))

# cn annotations
url <- "https://www.affymetrix.com/analysis/downloads/na35/genotyping/GenomeWideSNP_6.cn.na35.annot.csv.zip"
destfile <- "data/BASIS/4_CN/raw/GenomeWideSNP_6.cn.na35.annot.csv.zip"
download.file(url, destfile)

# unzip in terminal before this step
anno.cn.snp6.hg19 <- read.table("data/BASIS/4_CN/raw/GenomeWideSNP_6.cn.na35.annot.csv", header=TRUE, skip = 18, sep = ",")  # based on hg19
View(head(anno.cn.snp6.hg19))


# now get the new SNP coordinates 
# use the dbSNP identifiers to do so
# so just use these SNPs to get their new coordinates :D


# questions: 2 anno files online (latest release) 1 with dbSNP coordinates (1 position) and one with CN probe coordinates (start and end)
# how do these ids match to the ids in the basis files?
# does johan know the exact release? maybe the ids changed

head(cn.luma$fData$reporterId) # "SNP_A-8575395" 
head(anno.snp6.hg19$Probe.Set.ID) # "AFFX-SNP_10000979"

a <- substring(cn.luma$fData$reporterId, 7)
b <- substring(anno.snp6.hg19$Probe.Set.ID, 10)
c <- intersect(a,b)
length(a)
length(b)
length(c) # most of the ids dont match


# add them to the fData object in the script (like $stop_B38, $start_B38, $chr_B38)

################################################################################
# liftover of SNP-A positions
################################################################################



# get the right chain file
#url <- "https://hgdownload.soe.ucsc.edu/gbdb/hg19/liftOver/hg19ToHg38.over.chain.gz"
destfile <- "data/BASIS/4_CN/raw/hg19ToHg38.over.chain.gz"
#download.file(url, destfile)
#gunzip(destfile)
ch <- import.chain(gsub('.{3}$', '', destfile))

# get df in right format to make granges object
df <- cn.luma$fData %>% 
    mutate(end = centerPosition)  %>% 
    dplyr::rename(start = centerPosition) %>% mutate(chromosome = paste("chr",as.character(chromosome),sep = "")) %>% 
    mutate(chromosome = if_else(chromosome == "chr23","chrX",chromosome)) # change name to same as in chain file

# make granges object
gr.df <- makeGRangesFromDataFrame(df,seqnames.field = "chromosome",start.field = "start",end.field = "end", keep.extra.columns = TRUE,ignore.strand = TRUE) #starts.in.df.are.0based=FALSE # think not

# liftover
result <- liftOver(gr.df,ch) 
result <- unlist(result) #  convert to granges object

# compare to see if the coordinates changed -> it worked :D
df <- annoGR2DF(gr.df)
df %>% filter(reporterId == "SNP_A-8575395") # 564477
result.df <- annoGR2DF(result) 
result.df %>% filter(reporterId == "SNP_A-8575395") # 629097





################################################################################
# FOR 1 CHROMOSOME IT WORKS :)
# get df in right format to make granges object
df <- cn.luma$fData %>% 
    mutate(end = centerPosition)  %>% 
    dplyr::rename(start = centerPosition) %>% 
    filter(chromosome == 1) %>% mutate(chromosome = "chr1") # will aslo have to change 23 into chrx then?

# make granges object
gr.df <- makeGRangesFromDataFrame(df,seqnames.field = "chromosome",start.field = "start",end.field = "end", keep.extra.columns = TRUE,ignore.strand = TRUE) #starts.in.df.are.0based=FALSE idk try this if it doesnt work later

# liftover
result <- liftOver(gr.df,ch) # I have to use chromosome as the seq name
#result # GRangesList object of length 73403
result <- unlist(result) #  convert to granges object

# comapre to see if the coordinates changed -> it worked :D
annoGR2DF(gr.df) %>% filter(reporterId == "SNP_A-8575395") # 564477
annoGR2DF(result) %>% filter(reporterId == "SNP_A-8575395") # 629097

################################################################################



# Alt, try to match snp-A ids to dbsnp by comparing genomic positions
