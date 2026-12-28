# Tract and county rank agreement with building-sampled assignment on the same estimand.
# Usage: Rscript R/09_rankings.R (from the repository root; see README.md for the data folders)
source(here::here("R/functions.R"))
new_log("09_rankings")
AD <- file.path(PRJ, "output/assign")
OD <- file.path(PRJ, "output/rank")
LAYERS <- MAIN
PS <- c(0.9, 0.95, 0.98, 0.99); pmain <- function(uk) if (uk == "tract") 0.98 else 0.9
set.seed(20261227)

# probability that each item is within the top d (vector of depths) under random tie-breaking; x: higher = higher rank
ptop <- function(x, d) { n <- length(x); a <- vapply(x, function(v) sum(x > v), 0); t <- vapply(x, function(v) sum(x == v), 0)
  pmin(pmax(outer(d, a, "-") / rep(t, each = length(d)), 0), 1) }        # length(d) x n
exp_overlap <- function(r, x, d) rowSums(ptop(r, d) * ptop(x, d))       # expected overlap at each depth
topdec_exp <- function(r, x) { k <- ceiling(0.1 * length(r)); exp_overlap(r, x, k) / k }
rbo_exp <- function(r, x, ps) { n <- length(r); d <- seq_len(n); A <- exp_overlap(r, x, d) / d
  vapply(ps, function(p) (1 - p) * sum(p^(d - 1) * A) + A[n] * p^n, 0) }
rbo_draws <- function(r, x, p, B = 50) { n <- length(r)
  range(replicate(B, { p1 <- n + 1 - rank(r, ties.method = "random"); p2 <- n + 1 - rank(x, ties.method = "random")
    A <- cumsum(tabulate(pmax(p1, p2), n)) / seq_len(n); (1 - p) * sum(p^(seq_len(n) - 1) * A) + A[n] * p^n })) }
metrics <- function(ref, x, uk, draws = TRUE) { ok <- is.finite(x) & is.finite(ref); r <- ref[ok]; v <- x[ok]   # units blank on either side are left out (counted)
  na <- c(list(units_ranked = sum(ok), spearman = NA_real_, kendall = NA_real_, top_decile_agree = NA_real_, rbo = NA_real_, rbo_draw_min = NA_real_, rbo_draw_max = NA_real_,
               spearman_nonzero_ref = NA_real_), setNames(as.list(rep(NA_real_, length(PS))), sprintf("rbo_p%.2f", PS)))
  if (sum(ok) < 10 || !isTRUE(sd(v) > 0) || !isTRUE(sd(r) > 0)) return(na)
  nz <- r > 0; rb <- rbo_exp(r, v, PS); rd <- if (draws) rbo_draws(r, v, pmain(uk)) else c(NA_real_, NA_real_)
  c(list(units_ranked = sum(ok), spearman = cor(v, r, method = "spearman"), kendall = cor(v, r, method = "kendall"), top_decile_agree = topdec_exp(r, v),
         rbo = rb[PS == pmain(uk)], rbo_draw_min = rd[1], rbo_draw_max = rd[2],
         spearman_nonzero_ref = if (sum(nz) > 9 && sd(v[nz]) > 0) cor(v[nz], r[nz], method = "spearman") else NA_real_),
    setNames(as.list(rb), sprintf("rbo_p%.2f", PS))) }
fam_of <- function(s) fifelse(grepl("^sh", s), "share", fifelse(s == "xmean", "mean dB above 45", fifelse(s == "max", "maximum cell", "unit mean")))

OUT <- list(); VERS <- list(); TOPP <- list()
for (ly in LAYERS) {
  S <- fread(inp(file.path(AD, sprintf("scores_%s.csv.gz", ly))), colClasses = list(character = "u"))[people > 0]
  ref_sh <- shname(REFSH[[ly]])
  for (uk in c("tract", "county")) {
    R <- S[unit == uk & shift == ref_sh & weight == "bw" & variant == "point"]            # BSA scores, every summary/floor
    C <- S[unit == uk & shift == ref_sh & variant == "point" & summary %in% c("sh55", "emean", "amean", "xmean", "max")]
    C <- C[!(weight == "bw")]                                                              # choices: area, pop, bc weighting
    keys <- unique(C[, .(weight, summary, floor)])
    for (i in seq_len(nrow(keys))) { k <- keys[i]; x <- C[weight == k$weight & summary == k$summary & floor == k$floor, .(u, value)]
      refs <- list()
      mref <- R[summary == k$summary & floor == k$floor, .(u, ref = value)]
      if (nrow(mref) && k$summary != "max") refs$matched <- list(name = paste0(k$summary, "_", k$floor, "_bw"), d = mref)
      if (k$summary %in% c("emean", "amean", "max")) refs$`cross-estimand` <- list(name = "xmean_bw", d = R[summary == "xmean", .(u, ref = value)])
      for (cn in names(refs)) { A <- mrg(x, refs[[cn]]$d, "u", one_to_one = TRUE)
        m <- metrics(A$ref, A$value, uk)
        OUT[[length(OUT) + 1]] <- data.table(layer = ly, unit = uk, reference = refs[[cn]]$name, comparison = cn, variant = "point", shift = ref_sh, weight = k$weight,
          summary = k$summary, floor = k$floor, family = fam_of(k$summary), units = nrow(A), units_blank = sum(is.na(A$value) | !is.finite(A$value)), ref_zero_units = sum(A$ref == 0, na.rm = TRUE),
          ref_tied_units = sum(duplicated(A$ref) | duplicated(A$ref, fromLast = TRUE)), as.data.table(m)) }
    }
    # BSA versions: noise floor, choices vs every version, top-decile probability
    for (es in c("xmean", "sh55")) {
      ref0 <- R[summary == es, .(u, ref = value)]
      # the 18 other BSA versions of the paper: point at every other shift, other variants at the reference shift
      # (variants at shift 0 are in the scores file but are not BSA versions of the paper)
      V <- S[unit == uk & weight == "bw" & summary == es & !(variant == "point" & shift == ref_sh) & (variant == "point" | shift == ref_sh)]
      vk <- unique(V[, .(variant, shift)])
      allv <- rbind(ref0[, .(u, value = ref, version = "point ref")], V[, .(u, value, version = paste(variant, shift))])
      kk <- ceiling(0.1 * nrow(ref0))
      tp <- allv[, .(u, p = ptop(value, kk)[1, ]), by = version][, .(p_top_decile = mean(p), versions = .N), by = u]
      TOPP[[length(TOPP) + 1]] <- mrg(tp, ref0, "u", one_to_one = TRUE)[, `:=`(layer = ly, unit = uk, estimand = es)]
      for (j in seq_len(nrow(vk))) { y <- V[variant == vk$variant[j] & shift == vk$shift[j], .(u, value)]; A <- mrg(y, ref0, "u", one_to_one = TRUE)
        m <- metrics(A$ref, A$value, uk, draws = FALSE)
        OUT[[length(OUT) + 1]] <- data.table(layer = ly, unit = uk, reference = paste0(es, "_bw"), comparison = "BSA noise floor", variant = vk$variant[j], shift = vk$shift[j], weight = "bw",
          summary = es, floor = "none", family = fam_of(es), units = nrow(A), units_blank = sum(is.na(A$value)), ref_zero_units = sum(A$ref == 0, na.rm = TRUE),
          ref_tied_units = sum(duplicated(A$ref) | duplicated(A$ref, fromLast = TRUE)), as.data.table(m)) }
      ch <- C[summary == es]; chk <- unique(ch[, .(weight, floor)])
      for (i in seq_len(nrow(chk))) { x <- ch[weight == chk$weight[i] & floor == chk$floor[i], .(u, value)]
        for (j in seq_len(nrow(vk)) ) { y <- V[variant == vk$variant[j] & shift == vk$shift[j], .(u, ref = value)]; A <- mrg(x, y, "u", one_to_one = TRUE)
          ok <- is.finite(A$value) & is.finite(A$ref); if (sum(ok) < 10 || sd(A$value[ok]) == 0 || sd(A$ref[ok]) == 0) next
          VERS[[length(VERS) + 1]] <- data.table(layer = ly, unit = uk, estimand = es, weight = chk$weight[i], floor = chk$floor[i], bsa_version = paste(vk$variant[j], vk$shift[j]),
            kendall = cor(A$value[ok], A$ref[ok], method = "kendall"), top_decile_agree = topdec_exp(A$ref[ok], A$value[ok]), rbo = rbo_exp(A$ref[ok], A$value[ok], pmain(uk))) } }
    }
    r <- rbindlist(OUT, fill = TRUE)[layer == ly & unit == uk]
    for (q in list(c("area", "sh55", "none"), c("pop", "sh55", "none"), c("pop", "xmean", "none"), c("area", "xmean", "none"), c("area", "emean", "f45"), c("area", "amean", "f45"), c("area", "emean", "f0"))) {
      x <- r[comparison == "matched" & weight == q[1] & summary == q[2] & floor == q[3]]
      if (nrow(x)) lg("%-14s %-6s matched %-4s %-5s %-4s rho %.3f (non-zero BSA units %.3f) | tau-b %.3f | top-decile %.2f | RBO p=%.2f %.3f [random ties %.3f-%.3f] (p 0.90/0.95/0.98/0.99: %.3f/%.3f/%.3f/%.3f) | units %d, BSA zero %d, BSA tied %d",
                      ly, uk, q[1], q[2], q[3], x$spearman, x$spearman_nonzero_ref, x$kendall, x$top_decile_agree, pmain(uk), x$rbo, x$rbo_draw_min, x$rbo_draw_max,
                      x$rbo_p0.90, x$rbo_p0.95, x$rbo_p0.98, x$rbo_p0.99, x$units_ranked, x$ref_zero_units, x$ref_tied_units)
    }
    for (q in list(c("area", "amean", "excl"), c("area", "emean", "f0"))) { x <- r[comparison == "cross-estimand" & weight == q[1] & summary == q[2] & floor == q[3]]
      if (nrow(x)) lg("%-14s %-6s cross-estimand (supplement) %-4s %-5s %-4s vs xmean_bw: tau-b %.3f | top-decile %.2f | RBO %.3f", ly, uk, q[1], q[2], q[3], x$kendall, x$top_decile_agree, x$rbo) }
    nf <- r[comparison == "BSA noise floor"]
    for (es in c("xmean", "sh55")) { y <- nf[summary == es]; if (nrow(y)) lg("%-14s %-6s BSA noise floor %-5s over %d BSA versions: tau-b 5th pct %.2f (min %.2f, max %.2f) | top-decile 5th pct %.2f (min %.2f) | RBO 5th pct %.2f (min %.2f)",
      ly, uk, es, nrow(y), quantile(y$kendall, .05, na.rm = TRUE), min(y$kendall, na.rm = TRUE), max(y$kendall, na.rm = TRUE), quantile(y$top_decile_agree, .05, na.rm = TRUE),
      min(y$top_decile_agree, na.rm = TRUE), quantile(y$rbo, .05, na.rm = TRUE), min(y$rbo, na.rm = TRUE)) }
    vv <- rbindlist(VERS)[layer == ly & unit == uk]
    for (q in list(c("area", "sh55", "none"), c("pop", "xmean", "none"))) { y <- vv[weight == q[1] & estimand == q[2]]
      if (nrow(y)) lg("%-14s %-6s %-4s %-5s against each of %d BSA versions: tau-b median %.2f (%.2f-%.2f) | top-decile median %.2f (%.2f-%.2f) | RBO median %.3f (%.3f-%.3f)",
                      ly, uk, q[1], q[2], nrow(y), median(y$kendall), min(y$kendall), max(y$kendall), median(y$top_decile_agree), min(y$top_decile_agree), max(y$top_decile_agree),
                      median(y$rbo), min(y$rbo), max(y$rbo)) }
    tp <- rbindlist(TOPP)[layer == ly & unit == uk]
    for (es in c("xmean", "sh55")) { y <- tp[estimand == es]; lg("%-14s %-6s BSA top decile across versions (%s): units in it under every version %d, under none %d, sometimes %d", ly, uk, es,
      sum(y$p_top_decile > 1 - 1e-9), sum(y$p_top_decile < 1e-9), sum(y$p_top_decile >= 1e-9 & y$p_top_decile <= 1 - 1e-9)) }
  }
  flush_log()
}
O <- rbindlist(OUT, fill = TRUE)
wcsv(O, file.path(OD, "rank_stability.csv"))
wcsv(rbindlist(VERS), file.path(OD, "rank_vs_bsa_versions.csv"))
wcsv(rbindlist(TOPP), file.path(OD, "bsa_topdecile_prob.csv"))
end_log()
