## summarise.R -- reads runs/<cell>/b*.rds, writes cell_summary.csv, tables.md and pooled_S6.csv.
## Usage: Rscript summarise.R [runs folder]
## ---- archive paths (the convention is in README.md, "How to run") ----------------------------------------
EDGE_ARCHIVE_ROOT <- local({
  r <- Sys.getenv("EDGE_ARCHIVE_ROOT")
  if (!nzchar(r)) {
    f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
    r <- if (length(f)) file.path(dirname(normalizePath(f[1], winslash = "/")), "..", "..") else getwd()
  }
  r <- normalizePath(r, winslash = "/", mustWork = FALSE)
  Sys.setenv(EDGE_ARCHIVE_ROOT = r)        # so worker processes started from here resolve the same root
  r
})
edge_path <- function(...) file.path(EDGE_ARCHIVE_ROOT, ...)
## -------------------------------------------------------------------------------------------------------------
SIMS <- edge_path("results", "studies_2026_12")
BAT  <- edge_path("results", "blocks")
args <- commandArgs(TRUE)
runs <- if (length(args) >= 1) args[1] else file.path(SIMS, "runs")
tag  <- if (length(args) >= 2) args[2] else ""
C <- read.csv(file.path(SIMS, "cells.csv"), stringsAsFactors = FALSE)

load_cell <- function(cell) {
  fs <- list.files(file.path(runs, cell), pattern = "^b\\d+\\.rds$", full.names = TRUE)
  if (!length(fs)) return(NULL)
  L <- lapply(fs, readRDS)
  sec <- sum(vapply(L, function(M) as.numeric(attr(M, "sec")), numeric(1)))
  nm <- unique(unlist(lapply(L, colnames)))
  L <- lapply(L, function(M) { Z <- matrix(NA_real_, nrow(M), length(nm), dimnames = list(NULL, nm))
    Z[, colnames(M)] <- M; Z })
  M <- do.call(rbind, L); M <- M[order(M[, "rep"]), , drop = FALSE]
  attr(M, "sec") <- sec
  M
}
mse <- function(v) { v <- v[is.finite(v)]; c(mean(v), sd(v) / sqrt(length(v))) }
rate <- function(p, a = 0.05) { p <- p[is.finite(p)]; r <- mean(p < a); c(r, sqrt(r * (1 - r) / length(p)), length(p)) }
f3 <- function(x) sprintf("%.3f", x)
fr <- function(p) { r <- rate(p); sprintf("%.3f (%.3f)", r[1], r[2]) }
fm <- function(v, d = 3) { m <- mse(v); sprintf(paste0("%.", d, "f (%.", d, "f)"), m[1], m[2]) }
fm4 <- function(v) fm(v, 4)

tests <- c("edge_def", "edge10", "hl10", "stukel")
byt <- c("by_ext_def", "by_ext10", "by_dev_def", "by_dev10", "by_hl10")
rows <- list(); MM <- list()
for (i in seq_len(nrow(C))) {
  M <- load_cell(C$cell[i]); if (is.null(M)) next
  MM[[C$cell[i]]] <- M
  fpdup <- sum(duplicated(M[, c("fp_sumy", "fp_x1"), drop = FALSE]))
  r <- data.frame(C[i, c("study", "cell", "n", "k", "m", "err", "xdist", "fit", "seed")], reps = nrow(M),
                  cpu_sec = round(attr(M, "sec"), 1), failed = sum(is.na(M[, "edge_def"])), fp_dup = fpdup,
                  nonconv = sum(M[, "conv"] == 0, na.rm = TRUE), stringsAsFactors = FALSE)
  for (v in c("slope", "slope_d", "ici", "ndrop", "ndrop_clean", "ndrop_bad", "scr_slope", "scr_ici")) {
    m <- mse(M[, v]); r[[v]] <- m[1]; r[[paste0(v, "_se")]] <- m[2] }
  for (t in c(tests, paste0("scr_", tests))) { q <- rate(M[, t]); r[[t]] <- q[1]; r[[paste0(t, "_se")]] <- q[2]
    r[[paste0(t, "_n")]] <- q[3] }
  if (C$fit[i] == "by") {
    r$by_wby <- sum(M[, "by_method"] == 1, na.rm = TRUE); r$by_by <- sum(M[, "by_method"] == 2, na.rm = TRUE)
    r$by_fail <- sum(is.na(M[, "by_method"]))
    for (v in c("by_slope", "by_ici")) { m <- mse(M[, v]); r[[v]] <- m[1]; r[[paste0(v, "_se")]] <- m[2] }
    for (t in byt) { q <- rate(M[, t]); r[[t]] <- q[1]; r[[paste0(t, "_se")]] <- q[2]; r[[paste0(t, "_n")]] <- q[3] }
  }
  rows[[length(rows) + 1L]] <- r
}
S <- do.call(rbind, lapply(rows, function(r) { r[setdiff(unique(unlist(lapply(rows, names))), names(r))] <- NA; r }))
write.csv(S, file.path(SIMS, paste0("cell_summary", tag, ".csv")), row.names = FALSE)

## ---------------------------------------------------------------- markdown tables
out <- character(0)
P <- function(...) out <<- c(out, paste0(...))
lab <- function(cell) { r <- C[C$cell == cell, ]
  e <- switch(r$err, none = "clean", mult = sprintf("x times %g", r$m), sign = "x -> -x",
              replace = "x -> new U(-3,3)", dflip = "d flipped")
  e }
tab_main <- function(cells, title, extra_scr = TRUE) {
  P("### ", title); P("")
  P("| n | k | error | reps | slope ratio | clean ICI | EDGE default | EDGE G=10 | HL10 | Stukel |")
  P("|---|---|---|---|---|---|---|---|---|---|")
  for (cc in cells) { M <- MM[[cc]]; if (is.null(M)) next; r <- C[C$cell == cc, ]
    P("| ", r$n, " | ", r$k, " | ", lab(cc), " | ", nrow(M), " | ", fm(M[, "slope"]), " | ", fm4(M[, "ici"]), " | ",
      fr(M[, "edge_def"]), " | ", fr(M[, "edge10"]), " | ", fr(M[, "hl10"]), " | ", fr(M[, "stukel"]), " |") }
  P("")
  if (extra_scr) {
    P("After the covariate-only screen (Tukey fences on recorded x, refit):"); P("")
    P("| n | k | error | dropped | clean dropped | bad dropped | slope ratio | clean ICI | EDGE default | EDGE G=10 | HL10 | Stukel |")
    P("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for (cc in cells) { M <- MM[[cc]]; if (is.null(M)) next; r <- C[C$cell == cc, ]
      P("| ", r$n, " | ", r$k, " | ", lab(cc), " | ", sprintf("%.2f", mean(M[, "ndrop"])), " | ",
        sprintf("%.2f", mean(M[, "ndrop_clean"])), " | ", sprintf("%.2f", mean(M[, "ndrop_bad"])), " | ",
        fm(M[, "scr_slope"]), " | ", fm4(M[, "scr_ici"]), " | ", fr(M[, "scr_edge_def"]), " | ",
        fr(M[, "scr_edge10"]), " | ", fr(M[, "scr_hl10"]), " | ", fr(M[, "scr_stukel"]), " |") }
    P("")
  }
}
for (st in c("S1", "S2", "S3", "S4")) {
  cc <- C$cell[C$study == st]; cc <- cc[cc %in% names(MM)]
  if (length(cc)) tab_main(cc, st, st != "S3")
}
cc <- C$cell[C$study == "S5"]; cc <- cc[cc %in% names(MM)]
if (length(cc)) {
  P("### S5 Bianco-Yohai"); P("")
  P("| k | error | reps | WBY / BY / failed | BY slope ratio | BY clean ICI | EDGE frozen default | EDGE frozen G=10 | EDGE ML-Omega default | EDGE ML-Omega G=10 | HL10 on BY risks |")
  P("|---|---|---|---|---|---|---|---|---|---|---|")
  for (c1 in cc) { M <- MM[[c1]]; r <- C[C$cell == c1, ]
    P("| ", r$k, " | ", lab(c1), " | ", nrow(M), " | ", sum(M[, "by_method"] == 1, na.rm = TRUE), " / ",
      sum(M[, "by_method"] == 2, na.rm = TRUE), " / ", sum(is.na(M[, "by_method"])), " | ", fm(M[, "by_slope"]), " | ",
      fm4(M[, "by_ici"]), " | ", fr(M[, "by_ext_def"]), " | ", fr(M[, "by_ext10"]), " | ", fr(M[, "by_dev_def"]), " | ",
      fr(M[, "by_dev10"]), " | ", fr(M[, "by_hl10"]), " |") }
  P("")
  P("Same data sets, maximum-likelihood fit: "); P("")
  P("| k | error | ML slope ratio | ML clean ICI | EDGE default | EDGE G=10 | HL10 | Stukel |"); P("|---|---|---|---|---|---|---|---|")
  for (c1 in cc) { M <- MM[[c1]]; r <- C[C$cell == c1, ]
    P("| ", r$k, " | ", lab(c1), " | ", fm(M[, "slope"]), " | ", fm4(M[, "ici"]), " | ", fr(M[, "edge_def"]), " | ",
      fr(M[, "edge10"]), " | ", fr(M[, "hl10"]), " | ", fr(M[, "stukel"]), " |") }
  P("")
}

## ---------------------------------------------------------------- S6 pooling
wilson <- function(x, n, z = qnorm(0.975)) { p <- x / n; c0 <- p + z^2 / (2 * n)
  h <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)); (c(c0 - h, c0 + h)) / (1 + z^2 / n) }
pool <- data.frame(n = c(1000, 1000, 1000, 5000, 5000, 5000, 5000), k = c(10, 2, 5, 10, 5, 10, 25),
                   m = c(4, -4, -4, 4, -4, -4, 4))
prow <- list()
for (i in seq_len(nrow(pool))) {
  n <- pool$n[i]; k <- pool$k[i]; m <- pool$m[i]; rt <- sprintf("%03d", round(1000 * k / n))
  f <- if (m == 4) file.path(BAT, "9", sprintf("logit_C1_r%s_n%d_pvalues.csv.gz", rt, n)) else
    file.path(BAT, "C1b", sprintf("c1b_r%s_n%d_pvalues.csv.gz", rt, n))
  old <- read.csv(gzfile(f))
  stopifnot(all(old$k_corrupt == k, na.rm = TRUE))
  cell <- C$cell[C$study == "S1" & C$n == n & C$k == k & !is.na(C$m) & C$m == m]
  M <- MM[[cell]]
  for (tt in list(c("EDGE default", "EDGE.poly3.u.Grule", "edge_def"), c("EDGE G=10", "EDGE.poly3.u.G10", "edge10"))) {
    po <- old[[tt[2]]]; po <- po[is.finite(po)]; xo <- sum(po < 0.05)
    pn <- if (is.null(M)) numeric(0) else M[, tt[3]]; pn <- pn[is.finite(pn)]; xn <- sum(pn < 0.05)
    w <- wilson(xo + xn, length(po) + length(pn))
    prow[[length(prow) + 1L]] <- data.frame(n = n, k = k, m = m, test = tt[1], table_rate = xo / length(po),
      table_reps = length(po), new_rate = if (length(pn)) xn / length(pn) else NA, new_reps = length(pn),
      pooled = (xo + xn) / (length(po) + length(pn)), pooled_reps = length(po) + length(pn),
      wilson_lo = w[1], wilson_hi = w[2])
  }
}
PO <- do.call(rbind, prow)
write.csv(PO, file.path(SIMS, paste0("pooled_S6", tag, ".csv")), row.names = FALSE)
P("### S6 pooled threshold cells"); P("")
P("| n | k | error | test | table rate (reps) | new rate (reps) | pooled rate (reps) | 95% Wilson interval |")
P("|---|---|---|---|---|---|---|---|")
for (i in seq_len(nrow(PO))) with(PO[i, ], P("| ", n, " | ", k, " | x times ", m, " | ", test, " | ", f3(table_rate), " (", table_reps,
  ") | ", f3(new_rate), " (", new_reps, ") | ", f3(pooled), " (", pooled_reps, ") | ", f3(wilson_lo), " to ", f3(wilson_hi), " |"))
P("")
P("Checks: replicates with a failed EDGE fit = ", sum(S$failed), "; duplicated data-set fingerprints within a cell = ",
  sum(S$fp_dup), "; glm fits not converged = ", sum(S$nonconv), "; total CPU seconds in replicates = ", round(sum(S$cpu_sec)))
writeLines(out, file.path(SIMS, paste0("tables", tag, ".md")))
cat(out, sep = "\n")
