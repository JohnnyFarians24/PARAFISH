# Reference scores for the decontam port in databases/database_metrics.py (plan 1.7).
#
# Runs decontam's isContaminant(method = "prevalence") on every 2 x 2 presence table for
# 1-12 negative controls against 3-141 samples, and writes the scores the Python port must
# reproduce (tests/test_decontam.py). Needs R with bioconductor-decontam; was run with
# decontam 1.30.0 and R 4.5:
#   Rscript scripts/decontam_reference.R && gzip -c ... (see tests/test_decontam.py)
suppressMessages(library(decontam))
out <- list()
for (nc in c(1,2,3,4,6,8,12)) for (ns in c(3,5,10,20,50,141)) {
  bs <- if (ns <= 50) 0:ns else unique(c(0:12, seq(15, ns, by=9), ns-1, ns))
  combos <- expand.grid(a=0:nc, b=bs)
  m <- matrix(0, nrow=nc+ns, ncol=nrow(combos)+1)
  for (j in seq_len(nrow(combos))) {
    a <- combos$a[j]; b <- combos$b[j]
    if (a > 0) m[1:a, j] <- 1
    if (b > 0) m[nc + (1:b), j] <- 1
  }
  m[, ncol(m)] <- 1
  colnames(m) <- paste0("f", seq_len(ncol(m)))
  neg <- c(rep(TRUE, nc), rep(FALSE, ns))
  res <- suppressWarnings(isContaminant(m, neg=neg, method="prevalence", threshold=0.1, detailed=TRUE))
  k <- nrow(combos)
  out[[length(out)+1]] <- data.frame(nc=nc, ns=ns, a=combos$a, b=combos$b, p=res$p.prev[1:k], contaminant=res$contaminant[1:k])
}
d <- do.call(rbind, out)
write.csv(d, "decontam_scores.csv", row.names=FALSE)
cat(nrow(d), sum(is.na(d$p)), sum(d$contaminant), "\n")
