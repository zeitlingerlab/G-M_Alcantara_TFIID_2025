###############################################################################
## LOAD PACKAGES
###############################################################################

suppressPackageStartupMessages({
  library(GenomicAlignments)
  library(GenomicRanges)
  library(rtracklayer)
  library(parallel)
  library(BSgenome.Dmelanogaster.UCSC.dm6)
})

###############################################################################
## PATHS & GLOBAL OPTIONS
###############################################################################

bam_dir     <- "/l/Zeitlinger/ZeitlingerLab/Manuscripts/TFIID/analysis/1_processing/bam"
output_path <- "/l/Zeitlinger/ZeitlingerLab/Manuscripts/TFIID/analysis/2_analysis/merged_bw"

genome  <- BSgenome.Dmelanogaster.UCSC.dm6
ncores  <- 40

if (!dir.exists(output_path))
  dir.create(output_path, recursive = TRUE)

###############################################################################
## LOGGING SETUP
###############################################################################

log_file <- file.path(
  output_path,
  paste0("cage_merge_log_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".log")
)

log_msg <- function(...) {
  msg <- paste0(
    "[", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "] ",
    paste0(..., collapse = "")
  )
  cat(msg, "\n", file = log_file, append = TRUE)
  message(msg)
}

log_msg("CAGE-seq pipeline started")

###############################################################################
## FACTORS (CAGE-SEQ ONLY)
###############################################################################

factor_bases <- c(
  "kc167_cage"
)

factor_out_bases <- factor_bases

###############################################################################
## REPLICATES: FIXED TO 1 AND 2
###############################################################################

replicate_map <- list(
  kc167_cage = list(c(1, 2))
)

###############################################################################
## PROCESS ONE CAGE BAM REPLICATE
###############################################################################

process_rep <- function(rep_id, base_factor) {
  
  bam_file <- file.path(
    bam_dir,
    paste0(base_factor, "_", rep_id, ".bam")
  )
  
  if (!file.exists(bam_file))
    stop("BAM file not found: ", bam_file)
  
  log_msg("Reading BAM: ", basename(bam_file))
  
  aln <- readGAlignments(bam_file)
  
  gr <- granges(aln)
  
  # CAGE = 5' end of read
  gr <- resize(gr, 1, fix = "start")
  
  total_reads <- length(gr)
  
  if (total_reads == 0)
    stop("No reads found in ", bam_file)
  
  gr.pos <- gr[strand(gr) == "+"]
  gr.neg <- gr[strand(gr) == "-"]
  
  cov.pos <- coverage(gr.pos) / total_reads * 1e6
  cov.neg <- coverage(gr.neg) / total_reads * 1e6 * (-1)
  
  list(pos = cov.pos, neg = cov.neg)
}


###############################################################################
## EXPORT BIGWIG
###############################################################################

export_cov <- function(cov, prefix) {
  
  pos <- as(cov$pos, "GRanges")
  neg <- as(cov$neg, "GRanges")
  
  seqinfo(pos) <- seqinfo(genome)[seqlevels(pos)]
  seqinfo(neg) <- seqinfo(genome)[seqlevels(neg)]
  
  export.bw(
    pos,
    file.path(output_path, paste0(prefix, "_rpm_combined_positive.bw"))
  )
  export.bw(
    neg,
    file.path(output_path, paste0(prefix, "_rpm_combined_negative.bw"))
  )
  
  log_msg("Exported BigWigs: ", prefix)
}

###############################################################################
## PROCESS ONE FACTOR
###############################################################################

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
## MULTI-FACTOR PARALLELIZATION (CONSISTENT WITH PREVIOUS SCRIPT)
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

log_msg("CAGE-seq pipeline finished")
