setwd("~/PhD_Workspace/Project_Basal/")

x <- loadRData("./data/SCANB/2_transcriptomic/processed/All_LogScaled_gex.RData")
x <- cbind(Gene = row.names(x), x)

y <- loadRData("./data/SCANB/1_clinical/raw/Summarized_SCAN_B_rel4_NPJbreastCancer_with_ExternalReview_Bosch_data.RData")
y <- y[y$Follow.up.cohort == TRUE,]


write.csv(x, "/Users/le7524ho/Library/Mobile Documents/com~apple~CloudDocs/PhD/Courses/medbioinfo/ML_medbioinfo/Project/data/SCANB_LogScaled_gex.csv", row.names = FALSE)
write.csv(y, "/Users/le7524ho/Library/Mobile Documents/com~apple~CloudDocs/PhD/Courses/medbioinfo/ML_medbioinfo/Project/data/SCANB_rel4.csv", row.names = FALSE)

View(head(x))
