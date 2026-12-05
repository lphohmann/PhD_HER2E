# useful code snippets
# storing objects 
plot.list <- list() # object to store plots; note: if the output is not in string format use capture.output()
txt.out <- c() # object to store text output
# snippet to save plots (paste to end of script)
# pdf(file = plot.file, onefile = TRUE, height = 5, width = 5)
# for(i in 1:length(plot.list)) { 
#   print(i)
#   print(plot.list[[i]])
# }
# dev.off()
# snippet to save text output (paste to end of script)
#writeLines(txt.out, txt.file)
#-------------------------------------------------------------------------------
# snipped to take exection time
#start.time <- Sys.time()
# CODE
#end.time <- Sys.time()
#time.taken <- end.time - start.time
#time.taken



## access object name in lapply
# repository file prep
x <- loadRData("./data/SCANB/4_CN/processed/Segment_CN_states.RData")
# add sample name as column for each
x <- lapply(seq_along(x), y=x, n=names(x), function(i, y, n) {
  df <- y[[i]]
  sample <- n[[i]]
  df <- df %>% mutate(sampleID = sample) %>% relocate(sampleID,.before=chr)
  return(df)
})
# rbind together with sampleID column
df <- do.call("rbind", x)


##### make df from diffrent length vecotrs and fill with na
sq <- seq(max(length(luma.genes.loss),length(lumb.genes.loss)))

Genes_signif_LossFreqDiff <- data.frame(HER2E_vs_LumA=luma.genes.loss[sq],
                                        HER2E_vs_LumB=lumb.genes.loss[sq])
sq <- seq(max(length(luma.genes.gain),length(lumb.genes.gain)))
Genes_signif_GainFreqDiff <- data.frame(HER2E_vs_LumA=luma.genes.gain[sq],
                                        HER2E_vs_LumB=lumb.genes.gain[sq])
