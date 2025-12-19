###############################################################################
## LOAD PACKAGES
###############################################################################

suppressPackageStartupMessages({
  library(GenomicRanges)
  library(rtracklayer)
  library(parallel)
  library(BSgenome.Dmelanogaster.UCSC.dm6)
})

###############################################################################
## PATHS & GLOBAL OPTIONS
###############################################################################

rds_dir     <- "/l/Zeitlinger/ZeitlingerLab/Manuscripts/TFIID/analysis/1_processing/rdata"
output_path <- "/l/Zeitlinger/ZeitlingerLab/Manuscripts/TFIID/analysis/2_analysis/merged_bw"

genome <- BSgenome.Dmelanogaster.UCSC.dm6
ncores <- 50

if (!dir.exists(output_path))
  dir.create(output_path, recursive = TRUE)

###############################################################################
## LOGGING SETUP
###############################################################################

log_file <- file.path(
  output_path,
  paste0("merge_log_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".log")
)

log_msg <- function(...) {
  msg <- paste0(
    "[", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "] ",
    paste0(..., collapse = "")
  )
  cat(msg, "\n", file = log_file, append = TRUE)
  message(msg)
}

log_msg("Pipeline started")

###############################################################################
## FACTORS
###############################################################################
factor_bases <- c(
  "kc167_dmso_rpb3",
  "kc167_dmso_tfiia",
  "kc167_dmso_tfiib",
  "kc167_dmso_tfiif",
  "kc167_dmso_nelf",
  "kc167_dmso_tbp_k",
  "kc167_dmso_taf1_p1",
  "kc167_dmso_taf2",
  "kc167_dmso_taf3",
  "kc167_dmso_taf4",
  "kc167_dmso_taf5_ap",
  "kc167_dmso_taf6",
  "kc167_dmso_taf7",
  "kc167_dmso_taf8",
  "kc167_dmso_taf9",
  "kc167_dmso_taf10",
  "kc167_dmso_taf11",
  "kc167_dmso_taf12",
  "kc167_dmso_taf13",
  "kc167_dmso_trf2",
  "kc167_triptolide_rpb3",
  "kc167_triptolide_tfiia",
  "kc167_triptolide_tfiib",
  "kc167_triptolide_tfiif",
  "kc167_triptolide_nelf",
  "kc167_triptolide_tbp_k",
  "kc167_triptolide_taf1_p1",
  "kc167_triptolide_taf2",
  "kc167_triptolide_taf3",
  "kc167_triptolide_taf4",
  "kc167_triptolide_taf5_ap",
  "kc167_triptolide_taf6",
  "kc167_triptolide_taf7",
  "kc167_triptolide_taf8",
  "kc167_triptolide_taf9",
  "kc167_triptolide_taf10",
  "kc167_triptolide_taf11",
  "kc167_triptolide_taf12",
  "kc167_triptolide_taf13",
  "kc167_triptolide_trf2",
  "kc167_nt_tbp",
  "kc167_nt_mot1_60",
  "kc167_nt_nc2a_40",
  "kc167_nt_nc2b_15"
)

###############################################################################
## OUTPUT NAME CLEANUP (FIXED)
###############################################################################

factor_out_bases <- factor_bases
factor_out_bases <- sub("_p1$", "", factor_out_bases)
factor_out_bases <- sub("_ap$", "", factor_out_bases)
factor_out_bases <- sub("_60$", "", factor_out_bases)
factor_out_bases <- sub("_40$", "", factor_out_bases)
factor_out_bases <- sub("_15$", "", factor_out_bases)

###############################################################################
## REPLICATE MAP
###############################################################################

replicate_map <- list(
  kc167_dmso_rpb3      = list(c(1,2)),
  kc167_dmso_tfiia     = list(c(1,2)),
  kc167_dmso_tfiib     = list(c(1,2)),
  kc167_dmso_tfiif     = list(c(1,2,3)),
  kc167_dmso_nelf      = list(c(1,2)),
  kc167_dmso_tbp_k     = list(c(1,2)),
  kc167_dmso_taf1_p1   = list(c(2,3)),
  kc167_dmso_taf2      = list(c(1,3)),
  kc167_dmso_taf3      = list(c(2,3)),
  kc167_dmso_taf4      = list(c(1,3)),
  kc167_dmso_taf5_ap   = list(c(1,3)),
  kc167_dmso_taf6      = list(c(1,2)),
  kc167_dmso_taf7      = list(c(2,3)),
  kc167_dmso_taf8      = list(c(2,3)),
  kc167_dmso_taf9      = list(c(1,3)),
  kc167_dmso_taf10     = list(c(1,2)),
  kc167_dmso_taf11     = list(c(2,3)),
  kc167_dmso_taf12     = list(c(1,2)),
  kc167_dmso_taf13     = list(c(1,3)),
  kc167_dmso_trf2      = list(c(1,2)),
  kc167_triptolide_rpb3    = list(c(1,2)),
  kc167_triptolide_tfiia   = list(c(1,2)),
  kc167_triptolide_tfiib   = list(c(1,2)),
  kc167_triptolide_tfiif   = list(c(2,3)),
  kc167_triptolide_nelf    = list(c(1,2,3)),
  kc167_triptolide_tbp_k   = list(c(1,3)),
  kc167_triptolide_taf1_p1 = list(c(1,2)),
  kc167_triptolide_taf2    = list(c(1,3)),
  kc167_triptolide_taf3    = list(c(2,3)),
  kc167_triptolide_taf4    = list(c(1,3)),
  kc167_triptolide_taf5_ap = list(c(2,3)),
  kc167_triptolide_taf6    = list(c(1,3)),
  kc167_triptolide_taf7    = list(c(1,3)),
  kc167_triptolide_taf8    = list(c(2,3)),
  kc167_triptolide_taf9    = list(c(1,3)),
  kc167_triptolide_taf10   = list(c(1,2)),
  kc167_triptolide_taf11   = list(c(2,3)),
  kc167_triptolide_taf12   = list(c(1,2)),
  kc167_triptolide_taf13   = list(c(1,3)),
  kc167_triptolide_trf2   = list(c(1,2)),
  kc167_nt_tbp   = list(c(1,2)),
  kc167_nt_mot1_60   = list(c(3)),
  kc167_nt_nc2a_40   = list(c(1,3)),
  kc167_nt_nc2b_15   = list(c(1,2))
)

###############################################################################
## PROCESS FUNCTIONS
###############################################################################

process_rep <- function(rep_id, base_factor) {
  
  path <- file.path(rds_dir, paste0(base_factor, "_nexus_", rep_id, ".granges.rds"))
  log_msg("Reading ", basename(path))
  
  gr <- readRDS(path)
  gr <- resize(gr, 1, "start")
  
  total_reads <- length(gr)
  
  list(
    pos = coverage(gr[strand(gr)=="+"]) / total_reads * 1e6,
    neg = coverage(gr[strand(gr)=="-"]) / total_reads * 1e6 * (-1)
  )
}

export_cov <- function(cov, prefix) {
  
  pos <- as(cov$pos, "GRanges")
  neg <- as(cov$neg, "GRanges")
  
  seqinfo(pos) <- seqinfo(genome)[seqlevels(pos)]
  seqinfo(neg) <- seqinfo(genome)[seqlevels(neg)]
  
  export.bw(pos, file.path(output_path, paste0(prefix, "_normalized_combined_positive.bw")))
  export.bw(neg, file.path(output_path, paste0(prefix, "_normalized_combined_negative.bw")))
  
  log_msg("Exported ", prefix)
}

process_factor <- function(i) {
  
  base <- factor_bases[i]
  out  <- factor_out_bases[i]
  
  tryCatch({
    
    log_msg("START factor ", base)
    
    for (combo in replicate_map[[base]]) {
      
      prefix <- paste0(out, "_r", paste(combo, collapse = "_"))
      covs <- lapply(combo, process_rep, base_factor = base)
      
      merged <- list(
        pos = Reduce("+", lapply(covs, `[[`, "pos")) / length(covs),
        neg = Reduce("+", lapply(covs, `[[`, "neg")) / length(covs)
      )
      
      export_cov(merged, prefix)
    }
    
    log_msg("DONE factor ", base)
    
  }, error = function(e) {
    log_msg("ERROR factor ", base, " : ", e$message)
  })
  
  NULL
}

###############################################################################
## MULTI-FACTOR PARALLELIZATION
###############################################################################

nworkers <- min(ncores, length(factor_bases))

factor_chunks <- split(
  seq_along(factor_bases),
  rep(seq_len(nworkers), length.out = length(factor_bases))
)

process_factor_chunk <- function(idx_vec) {
  for (i in idx_vec) process_factor(i)
  NULL
}

mclapply(
  factor_chunks,
  process_factor_chunk,
  mc.cores = nworkers
)

log_msg("Pipeline finished")
