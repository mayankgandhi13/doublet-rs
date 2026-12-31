#!/usr/bin/env Rscript
# Collects every benchmark run under a results directory and writes the
# tables and figures for the README, CV and write-up.
#
# Usage (from the repository root):
#   Rscript benchmark/report.R [results_dir] [cap_gib]
#   defaults: benchmark/results 16
#
# Each subdirectory of results_dir is one group of runs (e.g. capped-16G,
# reference, laptop-16g). A run counts as "capped" when its recorded cgroup
# cap is at most cap_gib; other runs are uncapped references.
#
# Writes to <results_dir>/report/:
#   runs.csv           every run, one row each, with its evidence
#   summary.md         headline, accuracy and agreement tables (Markdown)
#   memory.png/.svg    peak memory vs cells
#   runtime.png/.svg   doublet-detection time vs cells
#   timeline.png/.svg  resident memory over time for one dataset

suppressPackageStartupMessages(library(ggplot2))

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1) args[1] else "benchmark/results"
cap <- if (length(args) >= 2) as.numeric(args[2]) else 16
out <- file.path(root, "report")
dir.create(out, showWarnings = FALSE, recursive = TRUE)

pN <- 0.25
tools <- c("DoubletFinder", "doubletrs")
colors <- c(DoubletFinder = "#f47230", doubletrs = "#257de0", Seurat = "#00b894")
ink <- "#191919"
ink2 <- "#666666"

# ---- Collect runs ------------------------------------------------------------

read_kv <- function(f) {
  kv <- readLines(f, warn = FALSE)
  kv <- kv[grepl("=", kv)]
  as.list(setNames(sub("^[^=]*=", "", kv), sub("=.*", "", kv)))
}
num <- function(x) suppressWarnings(as.numeric(x))

# Peak RSS from /usr/bin/time output (native runs): GNU -v in kB, BSD -l in bytes.
time_peak_gib <- function(f) {
  if (!file.exists(f)) return(NA)
  x <- readLines(f, warn = FALSE)
  gnu <- grep("Maximum resident set size", x, value = TRUE)
  if (length(gnu)) return(num(gsub("[^0-9]", "", gnu[1])) / 2^20)
  bsd <- grep("maximum resident set size", x, value = TRUE)
  if (length(bsd)) return(num(gsub("[^0-9]", "", bsd[1])) / 2^30)
  NA
}

metas <- list.files(root, "\\.meta$", recursive = TRUE, full.names = TRUE)
metas <- metas[!startsWith(metas, out)]
if (!length(metas)) stop("no runs (*.meta) found under ", root)

runs <- do.call(rbind, lapply(metas, function(f) {
  m <- read_kv(f)
  base <- sub("\\.meta$", "", f)
  id <- strsplit(basename(base), "__")[[1]]
  r <- if (file.exists(paste0(base, ".csv"))) read.csv(paste0(base, ".csv")) else data.frame(status = NA)
  rss <- if (file.exists(paste0(base, ".rss.tsv"))) {
    tryCatch(read.delim(paste0(base, ".rss.tsv")), error = function(e) NULL)
  }
  get <- function(col) if (col %in% names(r)) r[[col]][1] else NA
  exit <- num(m$exit_code %||% NA)
  oom <- num(m$oom_killed %||% NA)
  status <- if (identical(get("status"), "ok") && (is.na(exit) || exit == 0)) {
    "ok"
  } else if (isTRUE(oom == 1) || isTRUE(exit == 137) || !is.na(m$alloc_refused %||% NA) &&
             m$alloc_refused != "NA") {
    "out of memory"
  } else if (isTRUE(exit == 3)) {
    "refused"
  } else {
    "failed"
  }
  peak <- num(get("peak_total_gib"))
  if (is.na(peak) && status == "ok") peak <- time_peak_gib(paste0(base, ".time"))
  data.frame(
    group = basename(dirname(f)), run_id = basename(base),
    dataset = id[1], tool = id[2], seed = num(sub("seed", "", id[3])),
    status = status, died_in = if (status == "ok") NA else get("stage"),
    alloc_refused = m$alloc_refused %||% NA,
    cap_gib = num(m$cap_gib %||% NA), swap_allowed_gib = num(m$swap_allowed_gib %||% NA),
    max_swap_used_gib = if (!is.null(rss) && nrow(rss)) max(rss$swap_gib, na.rm = TRUE) else NA,
    # Sampled each second; mapped file pages excluded (see run_case.sh).
    max_anon_sampled_gib = if (!is.null(rss) && nrow(rss) && "anon_gib" %in% names(rss)) {
      max(rss$anon_gib, na.rm = TRUE)
    } else NA,
    cells = num(get("cells")), genes = num(get("genes")), nonzeros = num(get("nonzeros")),
    known_doublets = num(get("known_doublets")), threads = num(get("threads")),
    seconds_load = num(get("seconds_load")), seconds_preprocess = num(get("seconds_preprocess")),
    seconds_detect = num(get("seconds_detect")), seconds_total = num(get("seconds_total")),
    peak_preprocess_gib = num(get("peak_preprocess_gib")), peak_detect_gib = num(get("peak_detect_gib")),
    peak_total_gib = peak, cgroup_peak_gib = num(m$cgroup_peak_gib %||% NA),
    auprc = num(get("auprc")), auroc = num(get("auroc")), precision_at_n = num(get("precision_at_n")),
    tool_version = get("tool_version"), doubletfinder_commit = get("doubletfinder_commit"),
    seurat_version = get("seurat_version"), host = m$host %||% NA, cpu_model = m$cpu_model %||% NA,
    wall_seconds = num(m$wall_seconds %||% NA), path = base,
    stringsAsFactors = FALSE
  )
}))

# Runs that died before reporting their size take it from another run.
size <- tapply(runs$cells, runs$dataset, function(x) suppressWarnings(max(x, na.rm = TRUE)))
runs$cells[is.na(runs$cells)] <- size[runs$dataset[is.na(runs$cells)]]
runs$capped <- !is.na(runs$cap_gib) & runs$cap_gib <= cap + 0.5
write.csv(runs[order(runs$cells, runs$dataset, runs$tool, runs$seed), names(runs) != "path"],
          file.path(out, "runs.csv"), row.names = FALSE)

if (any(runs$max_swap_used_gib > 0, na.rm = TRUE)) {
  warning("some runs used swap; their memory numbers are not RAM-only: ",
          paste(runs$run_id[runs$max_swap_used_gib > 0 & !is.na(runs$max_swap_used_gib)], collapse = ", "))
}

# ---- Summaries -----------------------------------------------------------------

# Seurat-only memory (load + preprocessing) per dataset; both tools share it.
floor_gib <- tapply(runs$peak_preprocess_gib, runs$dataset, function(x) suppressWarnings(max(x, na.rm = TRUE)))
floor_gib[!is.finite(floor_gib)] <- NA
# DoubletFinder's distance matrix: 8 bytes x (cells / (1 - pN))^2.
dist_gib <- function(cells) 8 * (round(cells / (1 - pN)))^2 / 2^30

datasets <- unique(runs[order(runs$cells), c("dataset", "cells")])
summ <- do.call(rbind, lapply(seq_len(nrow(datasets)), function(i) {
  do.call(rbind, lapply(tools, function(t) {
    sel <- runs$dataset == datasets$dataset[i] & runs$tool == t
    cap_runs <- runs[sel & runs$capped, ]
    ref_runs <- runs[sel & !runs$capped & runs$status == "ok", ]
    ok <- cap_runs[cap_runs$status == "ok", ]
    nz <- runs$nonzeros[runs$dataset == datasets$dataset[i]]
    data.frame(
      dataset = datasets$dataset[i], cells = datasets$cells[i], tool = t,
      genes_per_cell = round(suppressWarnings(max(nz, na.rm = TRUE)) / datasets$cells[i]),
      capped_runs = nrow(cap_runs), capped_ok = nrow(ok),
      cap_used_gib = if (nrow(cap_runs)) max(cap_runs$cap_gib) else NA,
      alloc_refused = if (any(cap_runs$alloc_refused != "NA", na.rm = TRUE))
        cap_runs$alloc_refused[cap_runs$alloc_refused != "NA" & !is.na(cap_runs$alloc_refused)][1] else NA,
      capped_status = if (!nrow(cap_runs)) NA else if (nrow(ok) == nrow(cap_runs)) "ok"
                      else if (any(cap_runs$status == "out of memory")) "out of memory" else "failed",
      peak_gib = if (nrow(ok)) max(ok$peak_total_gib) else NA,
      detect_seconds = if (nrow(ok)) median(ok$seconds_detect) else NA,
      total_seconds = if (nrow(ok)) median(ok$seconds_total) else NA,
      uncapped_peak_gib = if (nrow(ref_runs)) max(ref_runs$peak_total_gib) else NA,
      uncapped_detect_seconds = if (nrow(ref_runs)) median(ref_runs$seconds_detect) else NA,
      seurat_only_gib = floor_gib[[datasets$dataset[i]]],
      predicted_doubletfinder_gib = if (t == "DoubletFinder")
        floor_gib[[datasets$dataset[i]]] + dist_gib(datasets$cells[i]) else NA
    )
  }))
}))
summ <- summ[summ$capped_runs > 0 | !is.na(summ$uncapped_peak_gib), ]
write.csv(summ, file.path(out, "summary.csv"), row.names = FALSE)

fmt_gib <- function(x) ifelse(is.na(x), "", ifelse(x < 10, sprintf("%.1f GiB", x), sprintf("%.0f GiB", x)))
fmt_time <- function(s) ifelse(is.na(s), "", ifelse(s < 90, sprintf("%.0f s", s),
                                ifelse(s < 5400, sprintf("%.0f min", s / 60), sprintf("%.1f h", s / 3600))))
cell_text <- function(r) {
  if (is.na(r$capped_status)) {
    return(if (!is.na(r$uncapped_peak_gib)) paste(fmt_gib(r$uncapped_peak_gib), "(uncapped)") else "not run")
  }
  if (r$capped_status == "ok") return(fmt_gib(r$peak_gib))
  if (r$capped_status != "out of memory") return("failed")
  need <- if (!is.na(r$uncapped_peak_gib)) sprintf(" (needs %s)", fmt_gib(r$uncapped_peak_gib))
          else if (!is.na(r$alloc_refused)) sprintf(" (tried to allocate %s)", sub("b$", "iB", r$alloc_refused))
          else if (!is.na(r$predicted_doubletfinder_gib)) sprintf(" (~%s predicted)", fmt_gib(r$predicted_doubletfinder_gib))
          else ""
  sprintf("out of memory at %g GiB%s", r$cap_used_gib, need)
}
time_text <- function(r) {
  if (!is.na(r$detect_seconds)) fmt_time(r$detect_seconds)
  else if (!is.na(r$uncapped_detect_seconds)) paste(fmt_time(r$uncapped_detect_seconds), "(uncapped)")
  else "–"
}

md <- c(
  "# doubletrs vs DoubletFinder: memory benchmark", "",
  sprintf("Generated %s from %d runs in `%s`.", format(Sys.Date()), nrow(runs), root), "",
  sprintf("## Peak memory and time under a hard %s GiB cap",
          paste(sort(unique(runs$cap_gib[runs$capped])), collapse = " / ")), "",
  "| Dataset | Cells | Genes / cell | DoubletFinder peak | doubletrs peak | DoubletFinder time | doubletrs time |",
  "|---|---:|---:|---|---|---:|---:|"
)
for (d in unique(summ$dataset)) {
  df <- summ[summ$dataset == d & summ$tool == "DoubletFinder", ]
  rs <- summ[summ$dataset == d & summ$tool == "doubletrs", ]
  blank <- function(x) if (nrow(x)) x else NULL
  md <- c(md, sprintf("| %s | %s | %s | %s | %s | %s | %s |", d,
    format(summ$cells[summ$dataset == d][1], big.mark = ",", scientific = FALSE),
    format(summ$genes_per_cell[summ$dataset == d][1], big.mark = ",", scientific = FALSE),
    if (nrow(df)) cell_text(df) else "not run", if (nrow(rs)) cell_text(rs) else "not run",
    if (nrow(df)) time_text(df) else "–", if (nrow(rs)) time_text(rs) else "–"))
}
md <- c(md, "",
  "Peak memory: highest resident set size of the whole R process (load, Seurat preprocessing,",
  "doublet detection), worst of all seeds; GiB = 2^30 bytes. Time: median doublet-detection step",
  "(`doubletFinder()` call); Seurat preprocessing, shared by both tools, is excluded.",
  sprintf("Each run: fresh process, cgroup memory cap %s GiB, swap disabled, %s threads for doubletrs.",
          paste(sort(unique(runs$cap_gib[runs$capped])), collapse = " / "), paste(sort(unique(na.omit(runs$threads[runs$capped]))), collapse = "/")),
  "\"Predicted\" = Seurat-only peak + 8 bytes x (cells / 0.75)^2 for DoubletFinder's distance matrix.", "")

# Accuracy against known doublets.
acc <- runs[runs$status == "ok" & !is.na(runs$auprc), ]
if (nrow(acc)) {
  md <- c(md, "## Accuracy against experimentally identified doublets", "",
          "| Dataset | Cells | Tool | AUPRC | AUROC | Precision at true count | Seeds |",
          "|---|---:|---|---:|---:|---:|---:|")
  for (d in unique(acc$dataset[order(acc$cells)])) for (t in tools) {
    a <- acc[acc$dataset == d & acc$tool == t & !duplicated(acc$seed[acc$dataset == d & acc$tool == t]), ]
    if (!nrow(a)) next
    ms <- function(x) if (length(x) > 1) sprintf("%.3f (%.3f)", mean(x), sd(x)) else sprintf("%.3f", x)
    md <- c(md, sprintf("| %s | %s | %s | %s | %s | %s | %d |", d, format(a$cells[1], big.mark = ","),
                        t, ms(a$auprc), ms(a$auroc), ms(a$precision_at_n), nrow(a)))
  }
  md <- c(md, "", "Mean (sd) over seeds. Threshold for precision: the true number of doublets.", "")
}

# Agreement: same dataset and seed, both tools completed.
pairs <- merge(runs[runs$tool == "DoubletFinder" & runs$status == "ok", c("dataset", "seed", "cells", "path")],
               runs[runs$tool == "doubletrs" & runs$status == "ok", c("dataset", "seed", "path")],
               by = c("dataset", "seed"), suffixes = c("_df", "_rs"))
pairs <- pairs[!duplicated(pairs[c("dataset", "seed")]), ]
if (nrow(pairs)) {
  md <- c(md, "## Agreement with DoubletFinder (same data, same seed)", "",
          "| Dataset | Seed | Cells | Identical pANN | Max abs. difference | Pearson r | Same doublet calls |",
          "|---|---:|---:|---:|---:|---:|---:|")
  agree <- do.call(rbind, lapply(seq_len(nrow(pairs)), function(i) {
    a <- read.csv(paste0(pairs$path_df[i], ".scores.csv.gz"))
    b <- read.csv(paste0(pairs$path_rs[i], ".scores.csv.gz"))
    stopifnot(nrow(a) == nrow(b))
    both <- sum(a$doublet & b$doublet)
    data.frame(dataset = pairs$dataset[i], seed = pairs$seed[i], cells = nrow(a),
               identical = sum(a$pANN == b$pANN), max_diff = max(abs(a$pANN - b$pANN)),
               r = cor(a$pANN, b$pANN), jaccard = both / sum(a$doublet | b$doublet))
  }))
  agree <- agree[order(agree$cells, agree$dataset, agree$seed), ]
  write.csv(agree, file.path(out, "agreement.csv"), row.names = FALSE)
  md <- c(md, sprintf("| %s | %d | %s | %s / %s | %.2g | %.6f | %.1f%% |", agree$dataset, agree$seed,
                      format(agree$cells, big.mark = ","), format(agree$identical, big.mark = ","),
                      format(agree$cells, big.mark = ","), agree$max_diff, agree$r, 100 * agree$jaccard), "",
          "Same doublet calls: cells called by both / cells called by either (Jaccard).", "")
}

md <- c(md, "## Environment", "",
  sprintf("- doubletrs %s; DoubletFinder %s (commit %s); Seurat %s",
          paste(unique(na.omit(runs$tool_version[runs$tool == "doubletrs"])), collapse = ", "),
          paste(unique(na.omit(runs$tool_version[runs$tool == "DoubletFinder"])), collapse = ", "),
          paste(substr(unique(na.omit(runs$doubletfinder_commit)), 1, 7), collapse = ", "),
          paste(unique(na.omit(runs$seurat_version)), collapse = ", ")),
  sprintf("- CPUs: %s", paste(unique(na.omit(runs$cpu_model)), collapse = "; ")),
  sprintf("- Hosts: %d; groups: %s", length(unique(runs$host)), paste(unique(runs$group), collapse = ", ")),
  "", "![Peak memory](memory.png)", "", "![Runtime](runtime.png)", "", "![Memory over time](timeline.png)")
writeLines(md, file.path(out, "summary.md"))

# ---- Figures -------------------------------------------------------------------

theme_bench <- theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(color = "#e6e6e6", linewidth = 0.4),
        axis.text = element_text(color = ink2), axis.title = element_text(color = ink2),
        plot.title = element_text(color = ink, face = "bold"), plot.subtitle = element_text(color = ink2),
        plot.caption = element_text(color = ink2, hjust = 0), legend.position = "none",
        plot.title.position = "plot", plot.caption.position = "plot")

save_fig <- function(p, name, w = 7.5, h = 4.6) {
  ggsave(file.path(out, paste0(name, ".png")), p, width = w, height = h, dpi = 200, bg = "white")
  ggsave(file.path(out, paste0(name, ".svg")), p, width = w, height = h, device = grDevices::svg, bg = "white")
}
fig_cap <- if (any(runs$capped)) max(runs$cap_gib[runs$capped]) else cap
kcells <- function(x) paste0(format(x / 1000, trim = TRUE), "k")
# A size ladder: datasets named <prefix>-<n>k with at least two sizes get a line.
summ$ladder <- sub("-[0-9]+k$", "", summ$dataset)
summ$ladder[!grepl("-[0-9]+k$", summ$dataset)] <- NA
ladders <- names(which(table(unique(summ[c("ladder", "dataset")])$ladder) >= 2))
cap_line <- function(label_x, y_mult = 1.08) list(
  geom_hline(yintercept = fig_cap, linetype = "dashed", linewidth = 0.5, color = ink2),
  annotate("text", x = label_x, y = fig_cap * y_mult, label = sprintf("%g GiB memory cap", fig_cap),
           hjust = 0, vjust = 0, size = 3.2, color = ink2))

# Memory vs cells.
pts <- rbind(
  data.frame(cells = summ$cells, gib = summ$peak_gib, tool = summ$tool, kind = "under cap",
             ladder = summ$ladder),
  data.frame(cells = summ$cells, gib = summ$uncapped_peak_gib, tool = summ$tool, kind = "uncapped",
             ladder = summ$ladder),
  data.frame(cells = summ$cells, gib = ifelse(summ$capped_status == "out of memory", summ$cap_used_gib, NA),
             tool = summ$tool, kind = "killed", ladder = summ$ladder))
pts <- pts[!is.na(pts$gib), ]
floor_pts <- unique(data.frame(cells = summ$cells, gib = summ$seurat_only_gib, ladder = summ$ladder))
floor_pts <- floor_pts[!is.na(floor_pts$gib), ]
x_max <- max(summ$cells)
fit <- if (nrow(floor_pts) >= 2) lm(gib ~ cells, floor_pts) else NULL
curve <- data.frame(cells = seq(min(summ$cells), x_max, length.out = 200))
curve$gib <- (if (is.null(fit)) median(floor_pts$gib) else predict(fit, curve)) + dist_gib(curve$cells)
line_pts <- pts[pts$kind != "killed" & pts$ladder %in% ladders, ]
line_pts <- line_pts[order(line_pts$tool, line_pts$ladder, line_pts$cells), ]
two_plus <- function(d, key) d[ave(seq_len(nrow(d)), key, FUN = length) >= 2, , drop = FALSE]
line_pts <- two_plus(line_pts, interaction(line_pts$tool, line_pts$ladder, line_pts$kind))
floor_line <- two_plus(floor_pts[floor_pts$ladder %in% ladders, ], floor_pts$ladder[floor_pts$ladder %in% ladders])
end <- function(d) d[which.max(d$cells), ]
labels <- rbind(
  transform(end(curve), tool = "DoubletFinder", text = "DoubletFinder\n(predicted)"),
  if (any(pts$tool == "doubletrs" & pts$kind != "killed"))
    transform(end(pts[pts$tool == "doubletrs" & pts$kind != "killed", c("cells", "gib")]),
              tool = "doubletrs", text = "doubletrs"),
  if (nrow(floor_pts)) transform(end(floor_pts[c("cells", "gib")]), tool = "Seurat",
                                 text = "Seurat alone"))
y_hi <- max(c(pts$gib, curve$gib, fig_cap), na.rm = TRUE) * 1.3
y_lo <- min(c(pts$gib, floor_pts$gib), na.rm = TRUE) / 1.3

p_mem <- ggplot() + cap_line(min(summ$cells)) +
  geom_line(data = curve, aes(cells, gib), color = colors[["DoubletFinder"]], linetype = "22", linewidth = 0.7) +
  geom_line(data = floor_line, aes(cells, gib, group = ladder),
            color = colors[["Seurat"]], linewidth = 0.7) +
  geom_point(data = floor_pts, aes(cells, gib), color = colors[["Seurat"]], size = 2.2) +
  geom_line(data = line_pts, aes(cells, gib, color = tool, group = interaction(tool, ladder, kind)), linewidth = 0.9) +
  geom_point(data = pts[pts$kind != "killed", ], aes(cells, gib, color = tool, shape = kind), size = 2.8,
             stroke = 1) +
  geom_point(data = pts[pts$kind == "killed", ], aes(cells, gib, color = tool), shape = 4, size = 3.2, stroke = 1.3) +
  geom_text(data = labels, aes(cells, gib, label = text), color = ink, hjust = 0, nudge_x = x_max * 0.015,
            size = 3.3, lineheight = 0.9) +
  scale_color_manual(values = colors) + scale_shape_manual(values = c("under cap" = 16, "uncapped" = 1)) +
  scale_x_continuous(labels = kcells, expand = expansion(mult = c(0.03, 0.22))) +
  scale_y_log10(breaks = c(0.5, 1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024),
                labels = function(b) paste(b, "GiB"), limits = c(y_lo, y_hi)) +
  labs(title = "Peak memory of a full doublet-detection run",
       subtitle = paste0("Whole R process, worst of all seeds. Filled: completed under the cap;\n",
                         "open: uncapped reference run; x: ran out of memory under the cap."),
       x = "Cells", y = NULL,
       caption = "DoubletFinder predicted = Seurat-only peak + 8 bytes x (cells / 0.75)^2 for its distance matrix.") +
  theme_bench
save_fig(p_mem, "memory")

# Doublet-detection time vs cells.
tp <- rbind(data.frame(cells = summ$cells, s = summ$detect_seconds, tool = summ$tool, ladder = summ$ladder,
                       kind = "under cap"),
            data.frame(cells = summ$cells, s = summ$uncapped_detect_seconds, tool = summ$tool,
                       ladder = summ$ladder, kind = "uncapped"))
tp <- tp[!is.na(tp$s), ]
if (nrow(tp)) {
  tl <- do.call(rbind, lapply(split(tp, tp$tool), end))
  p_time <- ggplot(tp, aes(cells, s, color = tool)) +
    geom_line(data = (function(d) two_plus(d[order(d$cells), ], interaction(d$tool, d$ladder)[order(d$cells)]))(tp[tp$ladder %in% ladders, ]),
              aes(group = interaction(tool, ladder)), linewidth = 0.9) +
    geom_point(aes(shape = kind), size = 2.8, stroke = 1) +
    geom_text(data = tl, aes(label = tool), color = ink, hjust = 0, nudge_x = x_max * 0.015, size = 3.3) +
    scale_color_manual(values = colors) + scale_shape_manual(values = c("under cap" = 16, "uncapped" = 1)) +
    scale_x_continuous(labels = kcells, expand = expansion(mult = c(0.03, 0.2))) +
    scale_y_log10(labels = fmt_time) +
    labs(title = "Time for the doublet-detection step", x = "Cells", y = NULL,
         subtitle = "Median over seeds; shared Seurat preprocessing excluded. Open: uncapped reference run.") +
    theme_bench
  save_fig(p_time, "runtime")
}

# Resident memory over time for one dataset: preferably one where DoubletFinder
# hit the cap and doubletrs did not, otherwise the largest both completed.
pick <- function() {
  w <- merge(summ[summ$tool == "DoubletFinder", c("dataset", "cells", "capped_status")],
             summ[summ$tool == "doubletrs", c("dataset", "capped_status")], by = "dataset")
  oom <- w[w$capped_status.x == "out of memory" & w$capped_status.y == "ok", ]
  if (nrow(oom)) return(oom$dataset[which.min(oom$cells)])
  both <- w[w$capped_status.x == "ok" & w$capped_status.y == "ok", ]
  if (nrow(both)) both$dataset[which.max(both$cells)] else NA
}
featured <- pick()
if (!is.na(featured)) {
  tl <- do.call(rbind, lapply(tools, function(t) {
    r <- runs[runs$dataset == featured & runs$tool == t & runs$capped, ]
    r <- r[order(r$seed), ][1, ]
    f <- paste0(r$path, ".rss.tsv")
    if (is.na(r$path) || !file.exists(f)) return(NULL)
    x <- read.delim(f)
    if (!nrow(x)) return(NULL)
    data.frame(minutes = x$seconds / 60, gib = x$rss_gib, tool = t, status = r$status)
  }))
  if (!is.null(tl)) {
    ends <- do.call(rbind, lapply(split(tl, tl$tool), function(d) d[nrow(d), ]))
    ends$text <- ifelse(ends$status == "ok", ends$tool, paste(ends$tool, "\nout of memory"))
    p_tl <- ggplot(tl, aes(minutes, gib, color = tool)) + cap_line(0, 1.03) +
      geom_line(linewidth = 0.9) +
      geom_point(data = ends[ends$status != "ok", ], shape = 4, size = 3.5, stroke = 1.4) +
      geom_text(data = ends, aes(label = text), color = ink, hjust = 0, nudge_x = max(tl$minutes) * 0.015,
                size = 3.3, lineheight = 0.9) +
      scale_color_manual(values = colors) +
      scale_x_continuous(expand = expansion(mult = c(0.02, 0.35))) +
      scale_y_continuous(labels = function(b) paste(b, "GiB"), limits = c(0, max(fig_cap, tl$gib) * 1.12)) +
      labs(title = sprintf("Memory over time: %s (%s cells)", featured,
                           format(summ$cells[summ$dataset == featured][1], big.mark = ",", scientific = FALSE)),
           subtitle = "Resident memory of the R process, sampled every second (seed 1).",
           x = "Minutes", y = NULL) +
      theme_bench
    save_fig(p_tl, "timeline")
  }
}

cat(sprintf("Wrote %s (%d runs)\n", out, nrow(runs)))
cat(md[seq_len(min(length(md), grep("^Peak memory:", md)[1] - 1))], sep = "\n")
