# --------------------------------------------------------------------
# Load bigwig list for a given condition (and optional subset of factors)
# --------------------------------------------------------------------
load_bigwig_list <- function(df, condition, factors = NULL) {
  # Filter by condition
  df_sub <- df[df$condition == condition, ]
  
  # If specific factors were provided, filter those too
  if (!is.null(factors)) {
    df_sub <- df_sub[df_sub$factor %in% factors, ]
  }
  
  # Build named list of positive/negative bigwig paths
  bw_list <- lapply(seq_len(nrow(df_sub)), function(i) {
    list(pos = df_sub$pos[i], neg = df_sub$neg[i])
  })
  
  # Use consistent naming: e.g. "dmso_tfiia", "dmso_tbp_k"
  names(bw_list) <- paste0(condition, "_", df_sub$factor)
  
  return(bw_list)
}
