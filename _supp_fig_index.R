# =============================================================================
# _supp_fig_index.R  --  Canonical supplementary-figure ordering
# -----------------------------------------------------------------------------
# Single source of truth for supplementary-figure numbers, shared by BOTH
# `nature_comms_draft.rmd` (main text) and `nature_comms_supplementary.rmd`.
#
# WHY: bookdown's \@ref() cross-references cannot cross the document boundary
# (the supplement knits as its own file), so every main-text reference to a
# supplementary figure would otherwise be a hand-typed integer. That makes any
# reshuffle a manual, error-prone sweep across two files. Instead, author with
# a stable symbolic KEY (e.g. "recall_chrom_stratified") everywhere, and let
# SF(key) resolve to the current integer at knit time.
#
# TO REORDER / ADD / DROP a supplementary figure:
#   1. Edit the `supp_fig_keys` vector below (reorder / insert / delete a key).
#   2. Move the corresponding figure block in the supplement to the matching
#      position (the vector order MUST track the physical figure order).
#   3. Re-knit. Every number in BOTH documents updates automatically.
#
# USAGE in an .Rmd:
#   ```{r} source("_supp_fig_index.R") ```           # in the setup chunk
#   ## Supplementary Fig. `r SF("recall_chrom_stratified")`. Title...
#   ... (Supplementary Fig. `r SF("recall_chrom_stratified")`) ...
#
# SF()  -> integer position of a key (errors loudly on an unknown key, so a
#          typo can never silently ship as a wrong or missing number).
# =============================================================================

supp_fig_keys <- c(
  # --- Cohort QC (first main-text mention) -----------------------------------
  "pca_gallery",                      # PCA gallery, unfiltered + filtered

  # --- Cross-method (truth-method x downsampling-method) grids ---------------
  "crossmethod_recall_cells",
  "crossmethod_recall_reads",
  "crossmethod_precision_cells",
  "crossmethod_precision_reads",

  # --- Downsampling grids by DE package --------------------------------------
  # One panel per cell type (a = Astro, b = Micro, c = Oligo); each image is a
  # 2x2 of DESeq2 / edgeR / limma-voom / the three pooled, so these four figures
  # also carry the method-pooled surfaces and grids that used to be separate.
  "bymethod_recall_grid",             # surface + measured grid, cells + UMI
  "bymethod_precision_grid",          # surface + measured grid, cells + UMI
  "bymethod_recall_counts",           # vs gene counts, tiny + small, cells + UMI
  "bymethod_precision_counts",        # vs gene counts, tiny + small, cells + UMI

  # --- AD versus control contrast (referenced) --------------------------------
  "ad_detection_trends"               # AD oligo panels: recall/precision, padj quartile, counts
)

# Resolve a key to its 1-based supplementary-figure number.
# Errors loudly on an unknown key so a typo cannot ship as a wrong/blank number.
SF <- function(key) {
  idx <- match(key, supp_fig_keys)
  if (anyNA(idx)) {
    stop(
      "SF(): unknown supplementary-figure key(s): ",
      paste(key[is.na(idx)], collapse = ", "),
      "\n  Known keys are defined in _supp_fig_index.R (supp_fig_keys).",
      call. = FALSE
    )
  }
  idx
}

# Guard against accidental duplicate keys (would make numbering ambiguous).
if (anyDuplicated(supp_fig_keys)) {
  stop(
    "_supp_fig_index.R: duplicate key(s) in supp_fig_keys: ",
    paste(unique(supp_fig_keys[duplicated(supp_fig_keys)]), collapse = ", "),
    call. = FALSE
  )
}
