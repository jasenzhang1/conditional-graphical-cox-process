# ------------------------------------------------------------------------------
#
# Replicate counts of the spike-train analysis (Supplementary Table S1).
#
# For each mouse, stratum (resting / running, VR on) and recorded week, counts
# the 10-second windows that enter estimation: the windows of the stratum that
# keep at least one of the selected neurons after the preprocessing of
# functions/00e_preprocessing.R (same settings as config/analysis_paper.sh).
#
# usage (from the repository root, after `make data`):
#
#   Rscript scripts_figures/replicate_counts_table.R
#
# output: tables/replicate_counts.csv (one row per mouse, stratum and week, with
#         the windows of the stratum, the windows used, and the median number of
#         usable windows per neuron) and tables/replicate_counts.tex (the table).
#
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(igraph)
})
source("functions/00e_preprocessing.R")
load("data/Brain_Region.RData")
dir.create("tables", showWarnings = FALSE)

IDs <- c("Tau1", "Tau2", "Tau3", "WT1", "WT2", "WT3")
strata <- c(resting = 0, running = 1)

out <- list()
for (ID in IDs) {
  load(file.path("data", paste0(ID, "_t10_data.rda")))  # LGCP_data
  ages <- as.data.table(LGCP_data[[3]])
  for (s in names(strata)) {
    mov <- strata[[s]]
    stratum_windows <- LGCP_data[[2]] %>% filter(movement == mov, VR == 1) %>% pull(subject_num)
    invisible(capture.output(suppressMessages(
      res <- convert_data_for_storage(LGCP_data, df_brain_region, ID, "week_only", mov, 1,
                                      "BOTH_100_NORMALIZED", 10, make_time_grid(30), 5, 50,
                                      integer(0), max_processes = 10000))))
    kept <- res$recovery_params$kept_subjects
    p <- res$simulation_params$p
    # usable (window, neuron) pairs: >= 5 spikes, i.e. present in event_times
    ids <- do.call(rbind, strsplit(names(res$event_times), "_"))
    usable <- data.table(week = ages$age[match(kept, ages$subject_num)][as.integer(ids[, 1])],
                         neuron = as.integer(ids[, 2]))
    per_neuron <- usable[, .N, by = .(week, neuron)][, .(median_usable_per_neuron = median(c(N, rep(0, p - .N)))), by = week]
    tab <- Reduce(function(a, b) merge(a, b, by = "week", all = TRUE), list(
      ages[subject_num %in% stratum_windows, .(windows = .N), by = .(week = age)],
      ages[subject_num %in% kept, .(used = .N), by = .(week = age)],
      per_neuron))
    tab[, `:=`(mouse = ID, stratum = s, p = p)]
    out[[length(out) + 1]] <- tab
  }
}
counts <- rbindlist(out, fill = TRUE)
setcolorder(counts, c("mouse", "stratum", "week", "windows", "used", "median_usable_per_neuron", "p"))
fwrite(counts, "tables/replicate_counts.csv")

# helpers for the LaTeX table
weeks <- sort(unique(unlist(lapply(IDs, function(ID) {
  load(file.path("data", paste0(ID, "_t10_data.rda"))); unique(LGCP_data[[3]]$age)
}))))
recorded <- lapply(setNames(IDs, IDs), function(ID) {
  load(file.path("data", paste0(ID, "_t10_data.rda"))); sort(unique(LGCP_data[[3]]$age))
})
cell <- function(ID, s, w) {
  if (!(w %in% recorded[[ID]])) return("--")
  v <- counts[mouse == ID & stratum == s & week == w, used]
  if (length(v) == 0 || is.na(v)) "0" else as.character(v)
}
# LaTeX table: weeks x (strain, stratum, mouse), windows used; "--" = no session
# that week. Column order: Tau rest | Tau run || WT rest | WT run (needs multirow).
col_order <- list(list(c("Tau1", "Tau2", "Tau3"), "resting"), list(c("Tau1", "Tau2", "Tau3"), "running"),
                  list(c("WT1", "WT2", "WT3"), "resting"),    list(c("WT1", "WT2", "WT3"), "running"))
row_cells <- function(f) unlist(lapply(col_order, function(g) sapply(g[[1]], function(ID) f(ID, g[[2]]))))
total <- function(ID, s) sum(counts[mouse == ID & stratum == s, used], na.rm = TRUE)
lines <- c(
  "\\begin{tabular}{|c|rrr|rrr||rrr|rrr|}",
  "\\hline",
  "\\multirow{3}{*}{\\textbf{Week}} & \\multicolumn{6}{c||}{\\textbf{Tau}} & \\multicolumn{6}{c|}{\\textbf{WT}} \\\\",
  "\\cline{2-13}",
  " & \\multicolumn{3}{c|}{\\textbf{Rest}} & \\multicolumn{3}{c||}{\\textbf{Run}} & \\multicolumn{3}{c|}{\\textbf{Rest}} & \\multicolumn{3}{c|}{\\textbf{Run}} \\\\",
  paste0(" & ", paste0("\\textbf{", rep(c(1, 2, 3), 4), "}", collapse = " & "), " \\\\"),
  "\\hline",
  sapply(weeks, function(w) paste0("\\textbf{", w, "} & ", paste(row_cells(function(ID, s) cell(ID, s, w)), collapse = " & "), " \\\\")),
  "\\hline",
  paste0("\\textbf{Total} & ", paste(row_cells(total), collapse = " & "), " \\\\"),
  "\\hline",
  "\\end{tabular}")
writeLines(lines, "tables/replicate_counts.tex")
cat("wrote tables/replicate_counts.csv and tables/replicate_counts.tex\n")
