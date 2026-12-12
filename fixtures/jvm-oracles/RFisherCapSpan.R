#!/usr/bin/env Rscript
# Cap-spanning Fisher exact oracle for VarDictRust (audit finding 13).
#
# R `stats::fisher.test` is the reference for the default (non --fisher) mode, but
# it also runs a conditional-MLE root search over the whole support, which is
# impractical at ~1e6 support points. These p-values are R's exact definitions
# evaluated with the vectorized hypergeometric primitives instead:
#   p_less    = P[X <= x]              = phyper(x, m, n, k)
#   p_greater = P[X >= x]              = phyper(x - 1, m, n, k, lower.tail = FALSE)
#   p_two     = sum(d[d <= d[x] * (1 + 1e-7)]) with d = dhyper(...) normalized
#               (fisher.test's two-sided rule).
# Tables mirror FisherOracle.java's cap-span mode.

tables <- list(
  c(262000, 262287, 262288, 262000),     # support 524288 (below cap)
  c(524000, 524575, 524576, 524000),     # support 1048576 (at cap)
  c(523646, 524930, 524930, 523646),     # support 1048577 (just above cap)
  c(1048000, 1049151, 1049152, 1048000), # support 2097152
  c(1166000, 834000, 934000, 666000),    # support 1500001, lo > 0
  c(2000000, 0, 100000, 1600000)         # support 1600001, x == hi
)

cat("# generator=fixtures/jvm-oracles/RFisherCapSpan.R\n")
cat("# r.version=", R.version.string, "\n", sep = "")
cat("# columns: ref_fwd\tref_rev\talt_fwd\talt_rev\tp_two\tp_less\tp_greater\n")

for (t in tables) {
  rf <- t[1]; rr <- t[2]; af <- t[3]; ar <- t[4]
  m <- rf + rr; n <- af + ar; k <- rf + af
  lo <- max(0, k - n); hi <- min(k, m)
  d <- dhyper(lo:hi, m, n, k)
  d <- d / sum(d)
  dx <- d[rf - lo + 1]
  p_two <- sum(d[d <= dx * (1 + 1e-7)])
  p_less <- phyper(rf, m, n, k)
  p_greater <- phyper(rf - 1, m, n, k, lower.tail = FALSE)
  cat(sprintf("%d\t%d\t%d\t%d\t%.17g\t%.17g\t%.17g\n",
              rf, rr, af, ar, p_two, p_less, p_greater))
}
