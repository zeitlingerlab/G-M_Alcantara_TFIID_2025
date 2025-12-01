library(dplyr)

# Define base directory and conditions
base_path <- "/l/Zeitlinger/ZeitlingerLab/Manuscripts/TFIID/analysis/2_analysis/merge_bw_simon_short_final"
conditions <- c("dmso", "triptolide")

# Define factors
factors <- c(
  "tfiia", "tfiib", "tfiif", "tbp_k", "taf1", "taf2", "taf3", "taf4", "taf5", "taf6", "taf7", "taf8",
  "taf9", "taf10", "taf11", "taf12", "taf13", "trf2", "nc2a", "nc2b", "mot1", "rpb3", "nelf")

build_bigwig_df <- function(condition, factors, base_path) {
  data.frame(
    condition = rep(condition, length(factors)),
    factor = factors,
    pos = file.path(base_path, paste0("kc167_", condition, "_", factors, "_rpm_combined_positive.bw")),
    neg = file.path(base_path, paste0("kc167_", condition, "_", factors, "_rpm_combined_negative.bw")),
    stringsAsFactors = FALSE
  )
}

# Build data for all conditions and combine
bigwig_df <- do.call(rbind, lapply(conditions, build_bigwig_df, factors = factors, base_path = base_path))

# Save to CSV (ready for load_bigwig_list)
write.csv(bigwig_df, "bigwig_file_paths_simon.csv", row.names = FALSE, quote = FALSE)

# Optional: check structure
head(bigwig_df)
