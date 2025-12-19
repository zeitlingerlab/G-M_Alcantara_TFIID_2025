library(dplyr)
library(stringr)
library(purrr)
library(tibble)

setwd("/l/Zeitlinger/ZeitlingerLab/Manuscripts/TFIID/analysis/2_analysis/rdata/")

# -------------------------------------------------------------------
# 1. Directory containing merged BigWigs
# -------------------------------------------------------------------
bw_dir <- "/l/Zeitlinger/ZeitlingerLab/Manuscripts/TFIID/analysis/2_analysis/merged_bw"

# -------------------------------------------------------------------
# 2. List all BigWig files
# -------------------------------------------------------------------
files <- list.files(bw_dir, pattern = "\\.bw$", full.names = TRUE)

# -------------------------------------------------------------------
# 3. Parse condition, factor, strand
# -------------------------------------------------------------------
df <- tibble(
  filepath = files,
  filename = basename(files)
) %>%
  mutate(
    condition  = str_match(filename, "kc167_([^_]+)_")[,2],
    raw_factor = str_match(filename, "kc167_[^_]+_([^_]+)")[,2],
    factor     = str_replace(raw_factor, "_r[0-9_]+$", ""),
    strand     = case_when(
      str_detect(filename, "positive") ~ "pos",
      str_detect(filename, "negative") ~ "neg",
      TRUE ~ NA_character_
    )
  ) %>%
  arrange(condition, factor, strand)

# -------------------------------------------------------------------
# 4. Make CSV table (one row per factor per condition)
# -------------------------------------------------------------------
bigwig_table <- df %>%
  group_by(condition, factor) %>%
  reframe(
    pos = filepath[strand == "pos"],
    neg = filepath[strand == "neg"]
  ) %>%
  arrange(condition, factor)

# -------------------------------------------------------------------
# 5. Write to CSV
# -------------------------------------------------------------------
write.csv(
  bigwig_table,
  file = "bigwig_file_paths.csv",
  row.names = FALSE,
  quote = FALSE
)

# -------------------------------------------------------------------
# 6. Build named bigwig_list
# -------------------------------------------------------------------
bigwig_list <- bigwig_table %>%
  mutate(name = paste(condition, factor, sep = "_")) %>%
  transmute(
    name,
    value = map2(pos, neg, ~ list(pos = .x, neg = .y))
  ) %>%
  deframe()
