# Author : Simon Bourdareau
# Date : January 2025
# Institution : Stowers Institute for Medical Research
# Purpose : This R code contains functions used for merging single-nucleotide
#           BigWig representations of ChIP-nexus data into a single BigWig
#           Reads Per-Million (RPM) normalization can be applied to the merge BigWig.
#           Reads can be separated by strand.
#           Reads can be extended (the code is only valid with single-ended reads).

# Below are the versions of R and packages I advice using for reproducibility (versions more recent or close should work too)
# R-version           : 4.4.1
# rtracklayer         : 1.64.0
# parallel            : 4.4.1
# GenomicRanges       : 1.56.2
# plyranges           : 1.24.0
# GenomicAlignments   : 1.40.0
# data.table          : 1.16.2

suppressPackageStartupMessages(library(rtracklayer, warn.conflicts=F, quietly=T))
suppressPackageStartupMessages(library(parallel, warn.conflicts=F, quietly=T))
suppressPackageStartupMessages(library(GenomicRanges, warn.conflicts=F, quietly=T))
suppressPackageStartupMessages(library(plyranges, warn.conflicts=F, quietly=T))
suppressPackageStartupMessages(library(GenomicAlignments, warn.conflicts=F, quietly=T))
suppressPackageStartupMessages(library(data.table, warn.conflicts=F, quietly=T))


suppressPackageStartupMessages(library(optparse, warn.conflicts=F, quietly=T))

option_list <- list(
  make_option(c("-f", "--files"),
              type="character",
              help="Path and list of the ChIP-nexus bigWig files to merge, the list of /path/to/file must be ','-separated.
              !!!NOTE: The negative strand data must be negative values, in order for the script to discriminate between the reads' orientation."),
  make_option(c("--normalization"),
              type="character",
              default="none",
              help="A character string specifying the normalization method. Must be either 'none' or 'rpm'. default = 'none'; no normalization applied"),
  make_option(c("-e", "--extension"),
              type="integer",
              default=0,
              help="An integer specifying the extension length for resizing the reads. default = 0; no extension applied"),
  make_option(c("--fix"),
              type="character",
              default="center",
              help="A character string specifying the fix point for resizing. Must be 'center', 'start', or 'end'. default = 'center'"),
  make_option(c("-s", "--stranded"),
              type="logical",
              action = "store_true", default=FALSE,
              help="A logical value indicating to calculate coverage separately for each strand. default = FALSE"),
  make_option(c("--flip"),
              type="logical",
              action = "store_true", default=TRUE,
              help="A logical value indicating whether to flip the sign of the negative strand coverage. Set this to FALSE when you want both negative and positive nexus tracks to have positive values. default = TRUE"),
  make_option(c("-g", "--genome"),
              type="character",
              default=NA_character_,
              help="A BSgenome object representing the reference genome. No default value. Give the name of the package, e.g. 'BSgenome.Dmelanogaster.UCSC.dm6'"),
  make_option(c("-p", "--output_path"),
              type="character",
              default=".",
              help="A character string specifying the output directory. default = '.'"),
  make_option(c("-o", "--output_prefix_file"),
              type="character",
              default="undefined",
              help="A character string specifying the prefix for the output files. default = 'undefined'"),
  make_option(c("-n", "--numworkers"),
              type="integer",
              default=1,
              help="The number of workers for parallel processing. default = 1, single threaded")
)



## LOADING GENOME

opt <- parse_args(OptionParser(option_list=option_list, usage = "Rscript %prog [options]"))

suppressPackageStartupMessages(library(opt$genome, character.only=TRUE))

genome <- get(opt$genome)




## SOURCE CODE

#' @title Convert BigWig to Reads-like GRanges
#' @description This function converts BigWig files into a reads-like GRanges object.
#' It can handle multiple BigWig files and merge them into a single GRanges object.
#' It output each read into a separate GRanges based on the coverage per base.
#' @param bwFiles A character vector (for a single file) or list of BigWig file paths to be converted.
#' For ChIP-nexus, this function expect the minus-strand signal to have negative values in the bigwigs.
#' Negative and positive values are recommended being in separated files.
#' @return A GRanges object representing the expanded reads-like data.
convertBwToReadsGRanges <- function(bwFiles) {
  if (is.list(bwFiles)) {
    message("Merging BigWigs and generating a composed read-like GRanges.")
    gr <- rbindlist(lapply(bwFiles, function(bwFile) {
      as.data.table(rtracklayer::import(bwFile))
    }))
  } else if (is.character(bwFiles)) {
    message("Loading one BigWig and generating a read-like GRanges.")
    gr <- as.data.table(rtracklayer::import(bwFiles))
  }
  gr <- gr[gr$score != 0, ]
  gr[, strand := ifelse(score < 0, "-", "+")]
  gr[, score := abs(score)]  # Take absolute value of scores

  message("Transforming BigWigs data points into reads using data.table...")
  expanded_tbl <- gr[, .(
    start_expanded = rep(seq(start, end), each = score),  # Generate new start positions
    end_expanded = rep(seq(start, end), each = score)     # Generate new end positions
  ), by = .(seqnames, start, end, strand)]                # Group by these columns

  expanded_tbl[, `:=`(
    start = start_expanded,
    end = end_expanded,
    width = 1
  )]

  expanded_tbl[, `:=`(start_expanded = NULL, end_expanded = NULL)]

  message("Converting into a GRanges...")
  expanded_gr <- as(expanded_tbl, "GRanges")
  return(expanded_gr)
}





#' @title Calculate Coverage from  Reads-like GRanges
#' @description This function calculates coverage from a GRanges object, with options for normalization, extension, and strandedness. The results can be exported as BigWig files.
#' @param x A GRanges object or a list of GRanges objects.
#' @param normalization A character string specifying the normalization method. Must be either "none" or "rpm".
#' @param extension An integer specifying the extension length for resizing the reads. default = 0; no extension applied
#' @param fix A character string specifying the fix point for resizing. Must be "center", "start", or "end".
#' @param stranded A logical value indicating whether to calculate coverage separately for each strand.
#' @param flip A logical value indicating whether to flip the sign of the negative strand coverage. Set this to FALSE when you want both negative and positive nexus tracks to have positive values
#' @param genome A BSgenome object representing the reference genome.
#' @param output_path A character string specifying the output directory.
#' @param output_prefix_file A character string specifying the prefix for the output files.
#' @param numworkers An integer specifying the number of workers for parallel processing.
#' @return None. The function exports the coverage results as BigWig files.
get_coverage <- function(x, normalization = "none",  extension = 0, fix = "center", stranded = FALSE, flip = TRUE, genome, output_path = ".", output_prefix_file = "undefined", numworkers = 1){
  if(!(normalization %in% c("none", "rpm"))) {
    stop("Currently 'normalization' must be either 'none' or 'rpm'. No other normalization has been implemented.")
  }

  if (!inherits(genome, what = "BSgenome")) {
    stop("'genome' must be a BSgenome object.")
  }

  if (!dir.exists(paste(getwd(), "/", output_path, sep = ""))) {
    message("Output directory created!")
    dir.create(paste(getwd(), "/", output_path, sep = ""))
  } else {
    message("Output directory already exists!")
  }
  #Resize or extend every read
  if (inherits(x = x, what = "list")) {
    message("Merging reads from the different gRanges objects given into the list and the resize them to a width of ", 1 + extension)
    reads_merge <- do.call(c, mclapply(x, function(x_sub) {
      resize(x_sub, width = 1 + extension, fix = fix)
    }, mc.cores = numworkers))
  } else if (inherits(x = x, what = "GRanges")) {
    message("Resize the reads to a width of ", 1 + extension, ", from the ", fix, ".")
    reads_merge <- resize(x, width = 1 + extension, fix = fix)
  }

  invisible(gc())
  message("Sorting reads...")
  reads_merge <- sort(reads_merge)

  #Run this chunk if stranded == TRUE
  if (stranded == TRUE) {
    message("Calculating coverage on separated strands.")
    if (normalization == "none"){
      message("No normalization")
      cov_positive <- as_ranges(coverage(subset(reads_merge, strand == "+")))
      if (flip) {
        cov_negative <- as_ranges(coverage(subset(reads_merge, strand == "-"))*-1)
      } else {
        cov_negative <- as_ranges(coverage(subset(reads_merge, strand == "-")))
      }

    }

    if (normalization == "rpm"){
      message("RPM normalization")
      cov_positive <- as_ranges(coverage(subset(reads_merge, strand == "+"))*1e+06/length(reads_merge))
      if (flip) {
        cov_negative <- as_ranges(coverage(subset(reads_merge, strand == "-"))*-1*1e+06/length(reads_merge))
      } else {
        cov_negative <- as_ranges(coverage(subset(reads_merge, strand == "-"))*1e+06/length(reads_merge))
      }

    }

    seqinfo(cov_positive) <- seqinfo(genome)[seqnames(seqinfo(cov_positive))]
    seqinfo(cov_negative) <- seqinfo(genome)[seqnames(seqinfo(cov_negative))]

    #Export section
    message("Export...")
    if (normalization == "none"){
      bw_positive_out <- file.path(output_path, sprintf("%s_combined_positive.bw", output_prefix_file))
      export.bw(object = cov_positive, con = bw_positive_out)

      bw_negative_out <- file.path(output_path, sprintf("%s_combined_negative.bw", output_prefix_file))
      export.bw(object = cov_negative, con = bw_negative_out)
    }

    if (normalization == "rpm"){
      bw_positive_out <- file.path(output_path, sprintf("%s_rpm_combined_positive.bw", output_prefix_file))
      export.bw(object = cov_positive, con = bw_positive_out)

      bw_negative_out <- file.path(output_path, sprintf("%s_rpm_combined_negative.bw", output_prefix_file))
      export.bw(object = cov_negative, con = bw_negative_out)
    }
  }

  #Run this chunk if stranded == FALSE
  if (stranded == FALSE) {
    message("Calculating coverage on combined strands.")
    if (normalization == "none"){
      message("No normalization")
      cov <- as_ranges(coverage(reads_merge))
    }
    if (normalization == "rpm"){
      message("RPM normalization")
      cov <- as_ranges(coverage(reads_merge)*1e+06/length(reads_merge))
    }

    seqinfo(cov) <- seqinfo(genome)[seqnames(seqinfo(cov))]

    #Export section
    message("Export in a BigWig...")
    if (normalization == "none"){
      bw_out <- file.path(output_path, sprintf("%s_combined.bw", output_prefix_file))
      export.bw(object = cov, con = bw_out)
    }

    if (normalization == "rpm"){
      bw_out <- file.path(output_path, sprintf("%s_rpm_combined.bw", output_prefix_file))
      export.bw(object = cov, con = bw_out)
    }
  }
  invisible(gc())
  message("DONE!")
}





## HELPER

split_file_paths <- function(files) {

    file_list <- strsplit(files, ",")[[1]]
    file_list <- gsub("^\\s+|\\s+$", "", file_list)

    # Create a list of files with their paths
    file_paths <- list()
    for (file in file_list) {
        file_paths[[file]] <- file
    }

    return(as.list(file_paths))
}




## RUN


#Load the files
bwFiles <- split_file_paths(opt$files)

print("Reading through the following files:")
print(bwFiles)

#Merge the files
reads_combined <- convertBwToReadsGRanges(bwFiles)

#Calculate coverage from the files
get_coverage(x = reads_combined, normalization = opt$normalization,  extension = opt$extension, fix = opt$fix, stranded = opt$stranded, flip = opt$flip, genome = genome, output_path =  opt$output_path, output_prefix_file = opt$output_prefix_file, numworkers = opt$numworkers)
