## check_table_cell.R -- regenerate the 1000 stored data sets of the severity-table cell n = 1000, k = 10,
## x times 4 (block 9, cell logit_C1_r010_n1000, seed_base 300040000) and test them with ebrahim.gof 3.1.0.
## Question: is the gap between the stored EDGE G = 10 rate (0.085) and the fresh S1 rate (0.060) due to the code
## version or to chance?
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
suppressMessages(library(parallel))
SIMS <- edge_path("results", "studies_2026_12")
BAT  <- edge_path("results", "blocks")
old <- read.csv(gzfile(file.path(BAT, "9", "logit_C1_r010_n1000_pvalues.csv.gz")))
one <- function(rep) {
  RNGkind("L'Ecuyer-CMRG"); set.seed(300040000 + rep)
  n <- 1000
  x <- runif(n, -3, 3); d <- rbinom(n, 1, 0.5); p <- plogis(0.6 * x + 0.5 * d); y <- rbinom(n, 1, p)
  idx <- sample.int(n, 10); x[idx] <- 4 * x[idx]
  fit <- suppressWarnings(glm(y ~ x + d, family = binomial))
  r <- suppressWarnings(ebrahim.gof::edge.gof(fit))
  c(rep = rep, bx = unname(coef(fit)[2]), def = r$p_value[1], g10 = r$p_value[2])
}
cl <- makeCluster(20); clusterEvalQ(cl, suppressMessages(library(ebrahim.gof)))
R <- do.call(rbind, parLapply(cl, old$rep, one)); stopCluster(cl)
R <- as.data.frame(R); m <- match(old$rep, R$rep)
cat("same data (max |b.x difference|):", max(abs(old$b.x - R$bx[m]), na.rm = TRUE), "\n")
cat("stored  default", mean(old$EDGE.poly3.u.Grule < .05), " G10", mean(old$EDGE.poly3.u.G10 < .05), "\n")
cat("3.1.0   default", mean(R$def[m] < .05), " G10", mean(R$g10[m] < .05), "\n")
cat("max |p difference| default", max(abs(old$EDGE.poly3.u.Grule - R$def[m])), " G10",
    max(abs(old$EDGE.poly3.u.G10 - R$g10[m])), "\n")
