###############################################################################
# LOAD PACKAGES
###############################################################################

suppressPackageStartupMessages({
  library(rtracklayer)
  library(parallel)
  library(GenomicRanges)
  library(plyranges)
  library(data.table)
  library(BSgenome.Dmelanogaster.UCSC.dm6)
})

###############################################################################
# USER PATHS
###############################################################################

bw_list_file <- "/l/Zeitlinger/ZeitlingerLab/Manuscripts/TFIID/analysis/2_analysis/scripts/bigwig_list_short.txt"
bw_dir       <- "/l/Zeitlinger/ZeitlingerLab/Manuscripts/TFIID/analysis/1_processing/bw"

output_path  <- "/l/Zeitlinger/ZeitlingerLab/Manuscripts/TFIID/analysis/2_analysis/merge_bw_simon_short_final/"

###############################################################################
# USER OPTIONS (MATCH SIMON SCRIPT)
###############################################################################

normalization <- "rpm"       # "none" or "rpm"
extension     <- 0
fix           <- "start"    # "center", "start", or "end"
stranded      <- TRUE        # TRUE = + and - separate files
flip          <- TRUE        # recommended for ChIP-nexus negative strand
numworkers    <- 40          # CPU threads

genome <- BSgenome.Dmelanogaster.UCSC.dm6


###############################################################################
# LOAD BIGWIG LIST
###############################################################################

bw_names <- readLines(bw_list_file)
bw_names <- bw_names[nzchar(bw_names)]   # remove empty lines
bw_files <- file.path(bw_dir, bw_names)

if (any(!file.exists(bw_files))) {
  stop("❌ Missing BigWig files:\n",
       paste(bw_files[!file.exists(bw_files)], collapse="\n"))
}

###############################################################################
# GROUP REPLICATES TO MERGE
###############################################################################

get_group_id <- function(f) {
  name <- sub("\\.bw$", "", basename(f))
  sub("_(\\d+)(?=_[^_]+$)", "", name, perl = TRUE)
}


groups <- split(bw_files, vapply(bw_files, get_group_id, character(1)))


###############################################################################
# FAST IMPORT
###############################################################################

import_bw_dt <- function(file) as.data.table(import(file))


###############################################################################
# EXPAND BIGWIG SIGNAL INTO 1-bp READS
###############################################################################

expand_reads_dt <- function(dt) {
  
  dt <- dt[score != 0]
  
  dt[, strand := ifelse(score < 0, "-", "+")]
  dt[, score := abs(score)]
  
  dt[, {
    bp <- seq.int(start, end)
    .(
      seqnames = seqnames,
      start    = rep(bp, each = score),
      end      = rep(bp, each = score),
      strand   = strand
    )
  }, by = .(seqnames, start, end, strand)]
}


###############################################################################
# MERGE REPLICATES BEFORE COVERAGE
###############################################################################

convertBwToReadsGRanges <- function(files, workers) {
  
  message("📥 Importing:")
  print(basename(files))
  
  dt_list <- mclapply(files, import_bw_dt, mc.cores = workers)
  
  message("🧬 Expanding into 1-bp reads...")
  expanded_list <- mclapply(dt_list, expand_reads_dt, mc.cores = workers)
  
  dt <- rbindlist(expanded_list, use.names = TRUE)
  
  GRanges(
    seqnames = dt$seqnames,
    ranges   = IRanges(start = dt$start, end = dt$end),
    strand   = dt$strand
  )
}


###############################################################################
# COVERAGE + EXPORT — CLEAN NAMING
###############################################################################

export_coverage <- function(x, prefix) {
  
  message("📏 Resizing reads...")
  x <- resize(x, width = 1 + extension, fix = fix)
  
  message("📑 Sorting...")
  x <- sort(x)
  
  if (stranded) {
    
    message("➗ Computing stranded coverage...")
    pos <- as_ranges(coverage(subset(x, strand == "+")))
    neg <- as_ranges(coverage(subset(x, strand == "-")))
    
    if (normalization == "rpm") {
      scale <- 1e6 / length(x)
      pos$score <- pos$score * scale
      neg$score <- neg$score * scale
    }
    
    if (flip) neg$score <- -abs(neg$score)
    
    # restrict to valid dm6 seqlevels
    valid <- seqlevels(genome)
    pos <- keepSeqlevels(pos, valid, pruning.mode = "coarse")
    neg <- keepSeqlevels(neg, valid, pruning.mode = "coarse")
    
    # now assign seqinfo safely
    seqinfo(pos) <- seqinfo(genome)[seqlevels(pos)]
    seqinfo(neg) <- seqinfo(genome)[seqlevels(neg)]
    
    
    # filename logic
    suffix <- ifelse(normalization == "rpm", "rpm_combined", "combined")
    
    if (length(pos) > 0) {
      export.bw(pos, file.path(output_path,
                               sprintf("%s_%s_positive.bw", prefix, suffix)))
    } else {
      message("⚠️ No positive-strand signal — skipping export")
    }
    
    if (length(neg) > 0) {
      export.bw(neg, file.path(output_path,
                               sprintf("%s_%s_negative.bw", prefix, suffix)))
    } else {
      message("⚠️ No negative-strand signal — skipping export")
    }
    
    
  } else {
    
    message("➕ Computing combined coverage...")
    cov <- coverage(x)
    
    if (normalization == "rpm")
      cov <- cov * 1e6 / length(x)
    
    cov <- as_ranges(cov)
    seqinfo(cov) <- seqinfo(genome)[seqlevels(cov)]
    
    suffix <- ifelse(normalization == "rpm", "rpm_combined", "combined")
    
    export.bw(cov, file.path(output_path,
                             sprintf("%s_%s.bw", prefix, suffix)))
  }
  
  message("✅ Finished: ", prefix, "\n")
}


###############################################################################
# RUN PIPELINE
###############################################################################

if (!dir.exists(output_path)) dir.create(output_path, recursive = TRUE)

for (gid in names(groups)) {
  
  files <- groups[[gid]]
  
  # ✅ CLEAN NAMING — remove replicate numbers, p1, nexus, strand
  prefix <- gid
  
  # remove strand suffix
  prefix <- sub("_(positive|negative)$", "", prefix)
  
  # remove replicate identifiers p1, p2, p3...
  prefix <- gsub("_p[0-9]+", "", prefix)
  
  # remove "nexus"
  prefix <- gsub("_nexus", "", prefix)
  
  # collapse accidental multiple underscores
  prefix <- gsub("__+", "_", prefix)
  
  # trim leading/trailing underscores
  prefix <- gsub("^_|_$", "", prefix)
  
  # remove whitespace
  prefix <- trimws(prefix)
  
  message("========================================")
  message(" Merging replicates for: ", prefix)
  message("========================================")
  
  reads <- convertBwToReadsGRanges(files, workers = numworkers)
  
  export_coverage(
    x = reads,
    prefix = prefix
  )
}

message("\n🎉 ALL DONE — standardized filenames generated.\n")
