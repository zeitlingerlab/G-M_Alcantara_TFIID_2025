Note from Simon : This is just a example for spike-in code. Needs rework if you want to use this.

library(GenomicRanges)
library(rtracklayer)
library(parallel)
library(progress)
library(vctrs)
require(CAGEfightR)
library(insight)



### Filter Genome prefix from Granges seqnames : dm6chr2L > chr2L
filterGenomeGranges <- function(gr, genomePrefix, removeNonStandardChromosomes = TRUE) {
  f <- function(gr, genomePrefix, removeNonStandardChromosomes) {
    gr <- gr[stringr::str_detect(string = as.character(seqnames(gr)), pattern = genomePrefix)]
    seqlevels(gr, pruning.mode="coarse") <- gsub(genomePrefix, "", seqlevels(gr))
    if (removeNonStandardChromosomes) {
      gr <- keepStandardChromosomes(gr, pruning.mode = "coarse")
    }
    return(gr)
  }

  if (is.list(gr)) {
    gr <- sapply(gr, FUN = function(X) {f(X, genomePrefix, removeNonStandardChromosomes)} , USE.NAMES = TRUE)
  } else { gr <- f(gr, genomePrefix, removeNonStandardChromosomes)}
  attr(gr, which = 'genomePrefix') <- genomePrefix
  attr(gr, which = 'removeNonStandardChromosomes') <- removeNonStandardChromosomes
  return(gr)
}


binGranges <- function(gr, bin_size = 100) {
  f <- function(gr, bin_size) {
    gr <- GenomicRanges::slidingWindows(gr, width = bin_size, step = bin_size)
    return(unlist(as(gr, "GRangesList")))
  }

  if (is.list(gr)) {
    gr <- sapply(gr, FUN = function(X) {f(X, bin_size)} , USE.NAMES = TRUE)
  } else { gr <- f(gr, bin_size)}
  return(gr)

}


downsampleGrangesToLessSequenced <- function(gr1, gr2, set.seed = NULL) {
  if (!is.null(set.seed)) { set.seed(set.seed) }
  f <- function(downsampledGR, numberReadsToDownsample) {
      downsampledGR <- downsampledGR %>% CAGEfightR::convertGRanges2GPos() %>% as("GRanges")
      total <- length(downsampledGR)
      if (any(colnames(elementMetadata(downsampledGR)) != "score")) { stop("'gr1' and 'gr2' must contain a elementMetadata column 'score'.")}
      rowsAvailable <- seq(length(downsampledGR))
      insight::print_color(paste0("==> Currently, it remains ", numberReadsToDownsample, " reads to downsample. \n"), "grey")
      #Downsampling by batches
      while (numberReadsToDownsample > 0) {
        row <- sample(rowsAvailable, size = numberReadsToDownsample, replace = TRUE, prob = downsampledGR[rowsAvailable]$score/sum(downsampledGR[rowsAvailable]$score))
        t <- vec_count(row, sort = "key") #Count the number of time a row got sampled
        t$score <- downsampledGR$score[t$key]
        #Allow for a sampling count max corresponding to the score
        t[t$count > t$score,]$count <- t[t$count > t$score,]$score
        downsampledGR[t$key]$score <- downsampledGR[t$key]$score - t$count
        sampled <- sum(t$count)
        numberReadsToDownsample <- numberReadsToDownsample - sampled
        rowsAvailable <- rowsAvailable[-t$key[t$count == t$score]]
        insight::print_color(paste0("==> Currently, it remains ", numberReadsToDownsample, " reads to downsample. ", sampled, " have been sampled out. \n"), "grey")
      }
      message("Alright, this element have been downsampled from ", total, " to ", sum(downsampledGR$score), " reads.")
      return(as(downsampledGR, "GRanges"))
  }

  if (is.list(gr1) & is.list(gr2)) {
    if (all(names(gr1) %in% names(gr2))) {
      gr1_ <- c()
      for (i in seq(length(gr1))) {
        gr1_ <- append(gr1_, gr1[[i]])
      }
      gr1_plus <- gr1_[gr1_$score > 0]
      gr1_plus <- gr1_plus %>% CAGEfightR::convertGRanges2GPos() %>% as("GRanges")
      gr1_minus <- gr1_[gr1_$score < 0]
      gr1_minus <- gr1_minus %>% CAGEfightR::convertGRanges2GPos() %>% as("GRanges")
      gr1_ <- c(gr1_plus, gr1_minus)

      gr2_ <- c()
      for (i in seq(length(gr1))) {
        gr2_ <- append(gr2_, gr2[[i]])
      }
      gr2_plus <- gr2_[gr2_$score > 0]
      gr2_plus <- gr2_plus %>% CAGEfightR::convertGRanges2GPos() %>% as("GRanges")
      gr2_minus <- gr2_[gr2_$score < 0]
      gr2_minus <- gr2_minus %>% CAGEfightR::convertGRanges2GPos() %>% as("GRanges")
      gr2_ <- c(gr2_plus, gr2_minus)

      totalReads <- c(sum(abs(gr1_$score)), sum(abs(gr2_$score)))
      message('gr1 : ', totalReads[1], " reads")
      message('gr2 : ', totalReads[2], " reads")
      max <- which.max(totalReads)
      min <- which.min(totalReads)
      numberReadsToDownsample <- totalReads[max] - totalReads[min]

      if (max == 1) {
        message("The downsampled gr will be the one passed through 'gr1'. It contains ", totalReads[max], ". ", numberReadsToDownsample, " reads will be removed down to ", totalReads[min], " reads.")
        downsampledGR <- gr1
      } else if (max == 2) {
        message("The downsampled gr will be the one passed through 'gr2'. It contains ", totalReads[max], ". ", numberReadsToDownsample, " reads will be removed down to ", totalReads[min], " reads.")
        downsampledGR <- gr2
      }

      for (name in names(downsampledGR)) {
        message("Downsampling for element : ", name)
        negative <- FALSE
        eval(parse(text = paste0("zeros_", name, " <- downsampledGR$", name, "[downsampledGR$", name, "$score == 0]")))

        if ( eval(parse(text = paste0("isEmpty(downsampledGR$", name, "[downsampledGR$", name, "$score > 0])"))) ) {
          negative <- TRUE
          eval(parse(text = paste0("downsampledGR$", name, "$score <- abs(downsampledGR$", name, "$score )")))
        }

        eval(parse(text = paste0("downsampledGR$", name, " <- downsampledGR$", name, "[downsampledGR$", name, "$score > 0]")))

        eval(parse(text = paste0("downsampledGR$", name, " <- f(downsampledGR$", name, ", numberReadsToDownsample = ", round(numberReadsToDownsample/2), ")")))

        eval(parse(text = paste0("downsampledGR$", name, " <- sortSeqlevels(c(downsampledGR$", name, ", zeros_", name, "))")))
        eval(parse(text = paste0("downsampledGR$", name, " <- sort(downsampledGR$", name, ", ignore.strand=TRUE)")))
        if (negative) {
          eval(parse(text = paste0("downsampledGR$", name, "$score <- downsampledGR$", name, "$score * -1")))
        }
      }
    }
  } else {

    #TO DO : Fill the section if not a list
  }

  #ADD attributes to the newly generated gr

  return(downsampledGR)
}

normalize_gr <- function(exp_gr, spikein_gr){
  message("Spike-in normalization...")
  f <- function(exp_gr, length_spikein_gr) {
    exp_gr <- exp_gr[exp_gr$score != 0] %>% CAGEfightR::convertGRanges2GPos() %>% as("GRanges")
    exp_gr$score <- exp_gr$score / length_spikein_gr * 1000000
    return(exp_gr)
  }

  if (is.list(exp_gr) & is.list(spikein_gr)) {
    if (all(names(exp_gr) %in% names(spikein_gr))) {

      spikein_gr_ <- c()
      for (i in seq(length(spikein_gr))) {
        spikein_gr_ <- append(spikein_gr_, spikein_gr[[i]])
      }
      spikein_gr_plus <- spikein_gr_[spikein_gr_$score > 0] %>% CAGEfightR::convertGRanges2GPos() %>% as("GRanges")
      spikein_gr_minus <- spikein_gr_[spikein_gr_$score < 0] %>% CAGEfightR::convertGRanges2GPos() %>% as("GRanges")
      length_spikein_gr <- sum(c(abs(spikein_gr_plus$score),abs(spikein_gr_minus$score))) #/length(names(spikein_gr))

      exp_gr_ <- c()
      for (i in seq(length(exp_gr))) {
        exp_gr_ <- append(exp_gr_, exp_gr[[i]])
      }
      exp_gr_plus <- exp_gr_[exp_gr_$score > 0] %>% CAGEfightR::convertGRanges2GPos() %>% as("GRanges")
      exp_gr_minus <- exp_gr_[exp_gr_$score < 0] %>% CAGEfightR::convertGRanges2GPos() %>% as("GRanges")
      length_exp_gr <- sum(c(abs(exp_gr_plus$score),abs(exp_gr_minus$score)))

      exp_gr <- sapply(exp_gr, FUN = function(X) {f(X, length_spikein_gr)} , USE.NAMES = TRUE)
    }


  } else {
    spikein_gr <- spikein_gr[spikein_gr$score != 0] %>% CAGEfightR::convertGRanges2GPos() %>% as("GRanges")
    length_spikein_gr <- sum(abs(spikein_gr$score))
    exp_gr <- f(exp_gr, length_spikein_gr)
  }
  attr(exp_gr, which = 'readsExperiementGr') <- length_exp_gr
  attr(exp_gr, which = 'readsSpikeinGr') <- length_spikein_gr
  return(exp_gr)
}

export.bw <- function(gr, prefixName = "test"){
  f <- function(gr, name) {
    if (is.null(name)) {
      rtracklayer::export.bw(gr, con = paste0(prefixName, ".bw"))
    } else {
      rtracklayer::export.bw(gr, con = paste0(prefixName, "_", name, ".bw"))
    }
  }
  if (is.list(gr)) {
    sapply(names(gr), FUN = function(name) {eval(parse(text = paste0("f(gr$", name, ", name = '", name, "')")))} , USE.NAMES = TRUE)
  } else { f(gr, name = NULL)}
  message("Export done!")
}




#Example :
setwd("/n/projects/sb2364")



flempty_24h_1ilifda_nanog_spike_in_nexus_2 <- list(neg = import.bw("/l/Zeitlinger/ZeitlingerLab/data/bigwigs/mesc_nanog_degron/mesc_e14tg2a_7-32_flag-empty_5_24h_1ilifda_nanog_spike_in_nexus_2_negative.bw"),
                                                   pos = import.bw("/l/Zeitlinger/ZeitlingerLab/data/bigwigs/mesc_nanog_degron/mesc_e14tg2a_7-32_flag-empty_5_24h_1ilifda_nanog_spike_in_nexus_2_positive.bw"))


flempty_24h_2i_nanog_spike_in_nexus_2 <- list(neg = import.bw("/l/Zeitlinger/ZeitlingerLab/data/bigwigs/mesc_nanog_degron/mesc_e14tg2a_7-32_flag-empty_5_24h_2ilif_nanog_spike_in_nexus_2_negative.bw"),
                                              pos = import.bw("/l/Zeitlinger/ZeitlingerLab/data/bigwigs/mesc_nanog_degron/mesc_e14tg2a_7-32_flag-empty_5_24h_2ilif_nanog_spike_in_nexus_2_positive.bw"))



flempty_24h_2i_nanog_spike_in_nexus_2_mm10 <- filterGenomeGranges(flempty_24h_2i_nanog_spike_in_nexus_2, genomePrefix = "mm10", removeNonStandardChromosomes = FALSE)
flempty_24h_2i_nanog_spike_in_nexus_2_dm6 <- filterGenomeGranges(flempty_24h_2i_nanog_spike_in_nexus_2, genomePrefix = "dm6", removeNonStandardChromosomes = FALSE)

flempty_24h_1ilifda_nanog_spike_in_nexus_2_mm10 <- filterGenomeGranges(flempty_24h_1ilifda_nanog_spike_in_nexus_2, genomePrefix = "mm10", removeNonStandardChromosomes = FALSE)
flempty_24h_1ilifda_nanog_spike_in_nexus_2_dm6 <- filterGenomeGranges(flempty_24h_1ilifda_nanog_spike_in_nexus_2, genomePrefix = "dm6", removeNonStandardChromosomes = FALSE)

flempty_24h_2i_nanog_spike_in_nexus_2_spike_in_normalized <- normalize_gr(exp_gr = flempty_24h_2i_nanog_spike_in_nexus_2_mm10, spikein_gr = flempty_24h_2i_nanog_spike_in_nexus_2_dm6)
flempty_24h_1ilifda_nanog_spike_in_nexus_2_spike_in_normalized <- normalize_gr(exp_gr = flempty_24h_1ilifda_nanog_spike_in_nexus_2_mm10, spikein_gr = flempty_24h_1ilifda_nanog_spike_in_nexus_2_dm6)



export.bw(flempty_24h_2i_nanog_spike_in_nexus_2_spike_in_normalized, prefixName = "mesc_e14tg2a_7-32_flag-empty_5_24h_2ilif_nanog_spike_in_normalized_2")
export.bw(flempty_24h_1ilifda_nanog_spike_in_nexus_2_spike_in_normalized, prefixName = "mesc_e14tg2a_7-32_flag-empty_5_24h_1ilifda_nanog_spike_in_normalized_2")
