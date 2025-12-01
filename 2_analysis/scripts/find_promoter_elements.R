library(GenomicRanges)
library(rtracklayer)
library(dplyr)
library(parallel)
library(Biostrings)
library(BSgenome.Dmelanogaster.UCSC.dm6)


# Load kc167 TSS data
tss <- get(load("/l/Zeitlinger/ZeitlingerLab/Manuscripts/TFIID/analysis/2_analysis/anno_cage_kc167_tss_pLaw_30_0.5tpm.RData"))

#Select genes with focused transcription initiation
narrow_tss <- tss[tss$interquantile_width <= 11,]

find_motif <- function(motif_name, fb_t_id,  mismatch=0) {
  
  motif_info <- subset(promoter_table, name == motif_name)
  motif <- DNAString(motif_info$motif)
  up_dis <- motif_info$window_start
  down_dis <- motif_info$window_end
  
  gene_tss <- tss[tss$fb_t_id %in% fb_t_id]
  
  if(up_dis >= 0 & down_dis >=0){
    tss_r <- resize(gene_tss, down_dis, "start") %>%
      resize(., down_dis - up_dis, "end")
  }
  if(up_dis < 0 & down_dis >=0){
    tss_r <- resize(gene_tss, down_dis, "start") %>%
      resize(., abs(up_dis)+down_dis, "end")
  }
  if(up_dis < 0 & down_dis <0){
    tss_r <- resize(gene_tss, abs(up_dis), "end") %>%
      resize(., abs(up_dis)-abs(down_dis), "start")
  }
  
  promoter_seq <- getSeq(Dmelanogaster, tss_r)
  names(promoter_seq) <- tss_r$fb_t_id
  
  count_df <- vcountPattern(motif, promoter_seq, fixed = FALSE, 
                            min.mismatch = 0, max.mismatch = mismatch) %>%
    data.frame(fb_t_id = fb_t_id, count =.)
  
  count_df$count <- ifelse(count_df$count >0, T, F)
  colnames(count_df)[2] <- motif_name
  count_df
}

promoter_table <- read.table("/l/Zeitlinger/ZeitlingerLab/Manuscripts/TFIID/analysis/2_analysis/rdata/promoter_elements.txt", header=T)
motifs <- promoter_table$name

motif_list_1mm <- mclapply(as.character(motifs), function(x){
  motif <- find_motif(motif_name=x, tss$fb_t_id, 1)
  motif
}, mc.cores =10)

motif_list_0mm <-   mclapply(as.character(motifs), function(x){
  motif <- find_motif(motif_name=x, tss$fb_t_id, 0)
  motif
}, mc.cores =10)

motif_df_1mm <- reshape::merge_recurse(motif_list_1mm)
motif_df_0mm <- reshape::merge_recurse(motif_list_0mm)

tss_info <- as.data.frame(tss)

motif_df_1mm <- merge(tss_info, motif_df_1mm)
motif_df_0mm <- merge(tss_info, motif_df_0mm)

tata_tss <- narrow_tss[narrow_tss$fb_t_id %in% subset(motif_df_1mm, TATA)$fb_t_id]
dpr_tss <- narrow_tss[narrow_tss$fb_t_id %in% subset(motif_df_0mm, !(TATA|TCT|DRE|Motif7|Motif1|Motif6) & (MTE|DPE|PB))$fb_t_id]
hk_tss <- narrow_tss[narrow_tss$fb_t_id %in% subset(motif_df_0mm, !(TATA|MTE|PB|DPE|TCT) & (DRE|Motif7|Motif1|Motif6))$fb_t_id]
tct_tss <- narrow_tss[narrow_tss$fb_t_id %in% subset(motif_df_0mm, TCT)$fb_t_id]

motif_tss_list <- list(tata=tata_tss, dpr=dpr_tss, tct=tct_tss, hk=hk_tss)
save(motif_tss_list, file = "/l/Zeitlinger/ZeitlingerLab/Manuscripts/TFIID/analysis/2_analysis/motif_list.RData")

