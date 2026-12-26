## fig16_damage.R -- rejection rate of each test against the damage the corrupted records do to the fit.
##
## Data: base design, n = 1000, k = 10 records with x multiplied by m, m from -1 to -40 (study S3 of the
## revision simulations, 2000 data sets per value of m). The x axis is the mean calibration error of the fitted
## model on the clean records, ICI = mean over clean records of |fitted risk at the true covariates - true risk|.
## The value with no corrupted record (study S1, n = 1000, k = 0) is marked by a vertical line.
## Input: cell_summary.csv written by summarise.R in the revision simulation folder.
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
FIG  <- edge_path("manuscript", "figures")
S <- read.csv(file.path(SIMS, "cell_summary.csv"), stringsAsFactors = FALSE)
D <- S[S$study == "S3", ]
D <- D[order(D$ici), ]
clean <- S[S$study == "S1" & S$n == 1000 & S$k == 0, "ici"]
stopifnot(nrow(D) == 10, length(clean) == 1)

tests <- c(edge_def = "EDGE, default partition", edge10 = "EDGE, ten groups",
           hl10 = "Hosmer-Lemeshow, ten groups", stukel = "Stukel")
col <- c(edge_def = "black", edge10 = "grey35", hl10 = "grey55", stukel = "grey20")
lty <- c(edge_def = 1, edge10 = 2, hl10 = 4, stukel = 3)
pch <- c(edge_def = 19, edge10 = 1, hl10 = 2, stukel = 15)

pdf(file.path(FIG, "Fig16_damage.pdf"), width = 6.5, height = 4.6, family = "Helvetica", useDingbats = FALSE)
par(cex = 1, mar = c(4.2, 4.2, 2.6, 0.8), mgp = c(2.6, 0.7, 0), las = 1)
xl <- range(c(clean, D$ici)) * c(0.9, 1.08)
plot(NA, xlim = xl, ylim = c(0, 1), log = "x", xlab = "Calibration error of the fit on clean records (ICI)",
     ylab = "Rejection rate at the 5% level", axes = FALSE)
xt <- c(0.02, 0.03, 0.05, 0.1, 0.15)
axis(1, at = xt, labels = format(xt)); axis(2); box()
## the value of m at each point, on the top axis
lab <- sprintf("%g", D$m)
axis(3, at = D$ici, labels = FALSE, tcl = -0.3)
keep <- c(TRUE, diff(log(D$ici)) > 0.045)            # skip labels that would overlap
mtext(lab[keep], side = 3, at = D$ici[keep], line = 0.35, cex = 0.8)
mtext("m", side = 3, at = xl[1], line = 0.35, cex = 0.8, adj = 1.6)
abline(h = c(0.05, 0.10), lty = 3, col = "grey40")
abline(v = clean, lty = 5, col = "grey70")
for (t in names(tests)) {
  lines(D$ici, D[[t]], col = col[t], lty = lty[t], lwd = 1.6)
  points(D$ici, D[[t]], col = col[t], pch = pch[t], cex = 0.9)
}
legend("right", legend = c(tests, "no corrupted record", "5% and 10%"), col = c(col, "grey70", "grey40"),
       lty = c(lty, 5, 3), pch = c(pch, NA, NA), lwd = c(rep(1.6, 4), 1, 1), bty = "n", cex = 0.8, inset = 0.01)
dev.off()
