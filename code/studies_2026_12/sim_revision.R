## sim_revision.R -- simulations for the EDGE revision (25 Dec 2026).
##
## Studies (see SUMMARY.md for the results):
##   S1  fit damage and a covariate-only screen, every row of the severity table (n = 1000, 5000)
##   S2  in-range errors a range screen cannot see: sign error, random replacement, flipped binary covariate
##   S3  damage curve: n = 1000, k = 10, x multiplied by m for m from -1 to -40
##   S4  second design: x ~ N(0, 1.5^2)
##   S5  Bianco-Yohai fit (robustbase::glmrob, method "WBY", "BY" as fallback), then tests on its risks
##
## Base design: x ~ U(-3,3), d ~ Bernoulli(0.5), true logit 0.6x + 0.5d; the fitted model has an intercept.
## Corruption: k records chosen at random; the outcome is drawn at the TRUE covariates.
##
## Random numbers: RNGkind("L'Ecuyer-CMRG"); each cell has its own seed (study seed + 1000 * cell number);
## replicate r uses the r-th stream after that seed (parallel::nextRNGStream applied r times). Every replicate
## reseeds, so a result does not depend on the order of work or on random numbers used inside a fitting routine.
##
## Resumable: replicates run in blocks of BLOCK; each finished block is written atomically to
## runs/<cell>/b<first rep>.rds and skipped on a rerun.
##
## Usage: Rscript sim_revision.R <studies, comma separated> [nrep override] [output root] [workers]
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
args <- commandArgs(TRUE)
studies <- if (length(args) >= 1) strsplit(args[1], ",")[[1]] else c("S1", "S2", "S3", "S4", "S5")
nrep_override <- if (length(args) >= 2 && args[2] != "NA") as.integer(args[2]) else NA_integer_
outroot <- if (length(args) >= 3) args[3] else file.path(SIMS, "runs")
nwork <- if (length(args) >= 4) as.integer(args[4]) else 20L
BLOCK <- 25L

## ---------------------------------------------------------------- cells
cell_table <- function() {
  rows <- list()
  add <- function(study, n, k, m = NA, err = "mult", xdist = "unif", fit = "ml", nrep = 2000L)
    rows[[length(rows) + 1L]] <<- data.frame(study = study, n = n, k = k, m = m, err = err, xdist = xdist,
                                             fit = fit, nrep = nrep, stringsAsFactors = FALSE)
  ## S1: the severity table
  for (n in c(1000L, 5000L)) {
    ks <- if (n == 1000L) c(1L, 2L, 5L, 10L) else c(5L, 10L, 25L, 50L)
    add("S1", n, 0L, NA, "none")
    for (m in c(4, -4)) for (k in ks) add("S1", n, k, m)
  }
  ## S2: in-range errors
  for (e in c("sign", "replace", "dflip")) for (k in c(5L, 10L, 20L))
    add("S2", 1000L, k, if (e == "sign") -1 else NA, e)
  ## S3: damage curve
  for (m in c(-1, -2, -3, -4, -6, -8, -10, -15, -20, -40)) add("S3", 1000L, 10L, m)
  ## S4: normal covariate
  add("S4", 1000L, 0L, NA, "none", "norm")
  for (m in c(4, -4)) add("S4", 1000L, 10L, m, "mult", "norm")
  ## S5: Bianco-Yohai
  add("S5", 1000L, 0L, NA, "none", "unif", "by", 1000L)
  for (m in c(4, -4)) add("S5", 1000L, 10L, m, "mult", "unif", "by", 1000L)
  C <- do.call(rbind, rows)
  study_seed <- c(S1 = 20261251, S2 = 20261252, S3 = 20261253, S4 = 20261254, S5 = 20261255)
  C$idx <- ave(seq_len(nrow(C)), C$study, FUN = seq_along)
  C$seed <- study_seed[C$study] + 1000 * C$idx
  C$cell <- with(C, sprintf("%s_n%d_k%d_%s%s_%s_%s", study, n, k, err,
                            ifelse(is.na(m), "", sprintf("m%g", m)), xdist, fit))
  C$cell <- gsub("-", "neg", C$cell)
  C
}

## ---------------------------------------------------------------- tests
hl10 <- function(y, p, G = 10) {
  g <- pmin(ceiling(rank(p, ties.method = "first") / (length(p) / G)), G)
  O <- tapply(y, g, sum); E <- tapply(p, g, sum); ng <- tapply(p, g, length)
  pb <- E / ng
  st <- sum((O - E)^2 / (ng * pb * (1 - pb)))
  pchisq(st, G - 2, lower.tail = FALSE)
}
## Stukel's joint score test for the two extra parameters (two added directions, as in Stukel 1988)
stukel <- function(fit) {
  y <- fit$y; p <- fitted(fit); eta <- fit$linear.predictors; X <- model.matrix(fit)
  Z <- cbind(0.5 * eta^2 * (eta >= 0), -0.5 * eta^2 * (eta < 0))
  W <- p * (1 - p); u <- colSums(Z * (y - p))
  ZWX <- crossprod(Z, W * X)
  I <- crossprod(Z, W * Z) - ZWX %*% solve(crossprod(X, W * X), t(ZWX))
  st <- tryCatch(as.numeric(crossprod(u, solve(I, u))), error = function(e) NA)
  pchisq(st, 2, lower.tail = FALSE)
}
## EDGE (ebrahim.gof 3.1.0, cubic basis, unit form): row 1 = default partition, row 2 = ten groups
edge2 <- function(...) {
  r <- tryCatch(suppressWarnings(ebrahim.gof::edge.gof(...)), error = function(e) NULL)
  if (is.null(r) || nrow(r) < 2) return(c(NA_real_, NA_real_))
  stopifnot(grepl("default", r$Partition[1]), grepl("G = 10", r$Partition[2]))
  r$p_value[1:2]
}
four <- function(fit) {
  e <- edge2(fit)
  c(edge_def = e[1], edge10 = e[2], hl10 = hl10(fit$y, fitted(fit)), stukel = stukel(fit))
}

## ---------------------------------------------------------------- one replicate
one_rep <- function(cell) {
  n <- cell$n
  x <- if (cell$xdist == "unif") runif(n, -3, 3) else rnorm(n, 0, 1.5)
  d <- rbinom(n, 1, 0.5)
  pt <- plogis(0.6 * x + 0.5 * d)
  y <- rbinom(n, 1, pt)
  xr <- x; dr <- d; bad <- integer(0)
  if (cell$k > 0) {
    bad <- sample.int(n, cell$k)
    if (cell$err %in% c("mult", "sign")) xr[bad] <- cell$m * x[bad]
    else if (cell$err == "replace") xr[bad] <- runif(cell$k, -3, 3)
    else if (cell$err == "dflip") dr[bad] <- 1 - d[bad]
    else stop("unknown error type")
  }
  fp <- c(fp_sumy = sum(y), fp_x1 = x[1])          # fingerprint of the data set
  clean <- setdiff(seq_len(n), bad)
  ici <- function(b) mean(abs(plogis(b[1] + b[2] * x[clean] + b[3] * d[clean]) - pt[clean]))
  dat <- data.frame(y = y, x = xr, d = dr)
  fit <- suppressWarnings(glm(y ~ x + d, family = binomial, data = dat))
  b <- coef(fit)
  out <- c(fp, slope = unname(b[2]) / 0.6, slope_d = unname(b[3]) / 0.5, ici = ici(b),
           conv = as.numeric(fit$converged), four(fit))
  ## covariate-only screen: Tukey fences (1.5 IQR) on the recorded x; the outcome is not used
  q <- quantile(xr, c(0.25, 0.75), names = FALSE); h <- 1.5 * (q[2] - q[1])
  keep <- xr >= q[1] - h & xr <= q[2] + h
  fit2 <- suppressWarnings(glm(y ~ x + d, family = binomial, data = dat[keep, ]))
  b2 <- coef(fit2); t2 <- four(fit2)
  names(t2) <- paste0("scr_", names(t2))
  out <- c(out, ndrop = sum(!keep), ndrop_clean = sum(!keep[clean]),
           ndrop_bad = if (length(bad)) sum(!keep[bad]) else 0,
           scr_slope = unname(b2[2]) / 0.6, scr_ici = ici(b2), t2)
  if (cell$fit == "by") {
    rb <- NULL; meth <- NA
    for (mm in c("WBY", "BY")) {
      rb <- tryCatch(suppressWarnings(robustbase::glmrob(y ~ x + d, family = binomial, data = dat,
                                                          method = mm)), error = function(e) NULL)
      if (!is.null(rb) && all(is.finite(coef(rb)))) { meth <- if (mm == "WBY") 1 else 2; break }
      rb <- NULL
    }
    if (is.null(rb)) {
      out <- c(out, by_method = NA, by_slope = NA, by_ici = NA, by_ext_def = NA, by_ext10 = NA,
               by_dev_def = NA, by_dev10 = NA, by_hl10 = NA, by_conv = NA)
    } else {
      bb <- coef(rb)
      pr <- as.numeric(plogis(model.matrix(~ x + d, dat) %*% bb))
      X <- model.matrix(~ x + d, dat)
      ex <- edge2(y = y, predicted_probs = pr, external = TRUE)
      dv <- edge2(y = y, predicted_probs = pr, X = X)
      out <- c(out, by_method = meth, by_slope = unname(bb[2]) / 0.6, by_ici = ici(bb),
               by_ext_def = ex[1], by_ext10 = ex[2], by_dev_def = dv[1], by_dev10 = dv[2],
               by_hl10 = hl10(y, pr), by_conv = as.numeric(isTRUE(rb$convergence)))
    }
  }
  out
}

## ---------------------------------------------------------------- one block of replicates
run_block <- function(task) {
  cell <- task$cell; r1 <- task$r1; r2 <- task$r2
  f <- file.path(task$dir, sprintf("b%05d.rds", r1))
  if (file.exists(f)) return(0L)
  RNGkind("L'Ecuyer-CMRG")
  set.seed(cell$seed)
  s <- .Random.seed
  for (i in seq_len(r1 - 1L)) s <- parallel::nextRNGStream(s)
  res <- vector("list", r2 - r1 + 1L)
  t0 <- proc.time()[3]
  for (r in r1:r2) {
    s <- parallel::nextRNGStream(s)
    assign(".Random.seed", s, envir = .GlobalEnv)
    v <- tryCatch(one_rep(cell), error = function(e) c(err = 1))
    res[[r - r1 + 1L]] <- c(rep = r, v)
  }
  nm <- unique(unlist(lapply(res, names)))
  M <- t(vapply(res, function(v) { z <- setNames(rep(NA_real_, length(nm)), nm); z[names(v)] <- v; z },
                numeric(length(nm))))
  attr(M, "sec") <- proc.time()[3] - t0
  tmp <- paste0(f, ".tmp")
  saveRDS(M, tmp)
  file.rename(tmp, f)
  1L
}

## ---------------------------------------------------------------- main
if (sys.nframe() == 0L) {
  suppressMessages({ library(parallel) })
  C <- cell_table()
  C <- C[C$study %in% studies, ]
  if (!is.na(nrep_override)) C$nrep <- pmin(C$nrep, nrep_override)
  dir.create(outroot, showWarnings = FALSE, recursive = TRUE)
  write.csv(cell_table(), file.path(SIMS, "cells.csv"), row.names = FALSE)
  tasks <- list()
  for (i in seq_len(nrow(C))) {
    dd <- file.path(outroot, C$cell[i]); dir.create(dd, showWarnings = FALSE)
    for (r1 in seq(1L, C$nrep[i], by = BLOCK)) {
      r2 <- min(r1 + BLOCK - 1L, C$nrep[i])
      if (!file.exists(file.path(dd, sprintf("b%05d.rds", r1))))
        tasks[[length(tasks) + 1L]] <- list(cell = as.list(C[i, ]), r1 = r1, r2 = r2, dir = dd)
    }
  }
  ## heavy cells first so the pool stays busy at the end
  wt <- vapply(tasks, function(t) t$cell$n * (1 + 20 * (t$cell$fit == "by")), numeric(1))
  tasks <- tasks[order(-wt)]
  logf <- file.path(SIMS, "run.log")
  cat(format(Sys.time()), "start", paste(studies, collapse = ","), "tasks", length(tasks),
      "outroot", outroot, "\n", file = logf, append = TRUE)
  if (length(tasks)) {
    t0 <- Sys.time()
    cl <- makeCluster(min(nwork, length(tasks)))
    on.exit(stopCluster(cl))
    clusterExport(cl, c("one_rep", "four", "edge2", "hl10", "stukel", "run_block"))
    clusterEvalQ(cl, { suppressMessages({ library(ebrahim.gof); library(robustbase) }); NULL })
    done <- clusterApplyLB(cl, tasks, run_block)
    cat(format(Sys.time()), "end; blocks written", sum(unlist(done)), "minutes",
        round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2), "\n", file = logf, append = TRUE)
  }
}
