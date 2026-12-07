## Empirical phase: subsampling real datasets to n=10/15.
## Datasets: psych::bfi (public) and, if accessible, the restricted clinical bases.
## IMPORTANT: we do NOT compute sensitivity/specificity against any "true" network.
## Only dispersion and agreement are reported.
DRE <- "./results unidad (zarakaeldiosdelcaos@gmail.com)/GGM_SmallN_TUS/iteraciones_experimentales/ITER_2026-11-26_01"
setwd(DRE)
Sys.setenv(EXP026_BOOT = "0")
source("02_script_EXP026_UHD001.R")

OUT <- file.path(DRE, "05_empirico_EXP026.csv")

## ---------------------------------------------------------------- bfi ------
data(bfi, package = "psych")
items <- bfi[, 1:25]
items <- items[complete.cases(items), ]
items <- as.data.frame(scale(items))
cat("bfi complete cases:", nrow(items), "x", ncol(items), "\n")
p <- ncol(items)

## empirical reference: estimated on the FULL sample. This is a reference,
## NOT a true network. Recorded as such.
Sfull <- cov(items)
ref_path <- glasso_path(Sfull, nrow(items), L = 50)
ref_crit <- criteria_sel(ref_path, Sfull, nrow(items), p)
ref_sets <- lapply(ref_crit, function(k)
  if (is.na(k)) rep(FALSE, p*(p-1)/2) else ref_path$wi[[k]][upper.tri(matrix(0,p,p))] != 0)
cat("reference edge counts by criterion:\n")
print(sapply(ref_sets, sum))

res <- list()
for (nn in c(10L, 15L)) {
  R <- as.integer(Sys.getenv("R_EMP", "200"))
  rr <- parallel::mclapply(seq_len(R), function(r) {
    set.seed(SEED_BASE + 900000L + nn * 1000L + r)
    ii <- sample.int(nrow(items), nn)
    X  <- as.matrix(items[ii, ])
    S  <- cov(X)
    pt <- tryCatch(glasso_path(S, nn, L = 40), error = function(e) NULL)
    if (is.null(pt)) return(NULL)
    cr <- criteria_sel(pt, S, nn, p)
    ut <- upper.tri(matrix(0, p, p))
    # per-criterion: edge count and Jaccard against the empirical reference
    out <- lapply(names(cr), function(nm) {
      k <- cr[[nm]]
      if (is.na(k)) return(data.frame(n = nn, rep = r, method = nm,
                                      n_edges = 0, jacc_vs_ref = NA))
      s <- pt$wi[[k]][ut] != 0
      j <- if (sum(s | ref_sets[[nm]]) == 0) NA else
        sum(s & ref_sets[[nm]]) / sum(s | ref_sets[[nm]])
      data.frame(n = nn, rep = r, method = nm, n_edges = sum(s), jacc_vs_ref = j)
    })
    do.call(rbind, out)
  }, mc.cores = 1)   # windows: sequential to avoid mclapply
  rr <- Filter(Negate(is.null), rr)
  if (length(rr)) res[[length(res) + 1]] <- do.call(rbind, rr)
  cat("n =", nn, "done,", length(rr), "replicates\n")
}
out <- do.call(rbind, res)
data.table::fwrite(out, OUT)

cat("\n=== empirical dispersion (bfi, n in {10,15}) ===\n")
suppressMessages(library(data.table))
d <- as.data.table(out)
print(d[, .(mean_edges = round(mean(n_edges),2),
            sd_edges   = round(sd(n_edges),2),
            mean_jacc  = round(mean(jacc_vs_ref, na.rm=TRUE),3),
            R = uniqueN(rep)), by = .(n, method)][order(n, method)])
cat("\nwritten:", OUT, "\n")
