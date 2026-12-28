# Burden (annoyance, sleep disturbance, IHD attributable fraction) by assignment; NTNEM bands; Monte Carlo.
# Usage: Rscript R/10_burden.R (from the repository root; see README.md for the data folders)
source(here::here("R/functions.R"))
new_log("10_burden")
OD <- file.path(PRJ, "output/burden")
AD <- file.path(PRJ, "output/assign")
J <- load_blocks()
HA_C <- list(road = c(78.9270, -3.1162, 0.0342), rail = c(38.1596, -2.05538, 0.0285), aviation = c(-50.9693, 1.0168, 0.0072))
HSD_C <- list(road = c(19.4312, -0.9336, 0.0126), rail = c(67.5406, -3.1852, 0.0391), aviation = c(16.7885, -0.9293, 0.0198))
HA_MAX <- c(road = 80, rail = 80, aviation = 70)
IHD <- list(vankempen = list(road = c(rr = 1.08, lo = 1.01, hi = 1.15, l0 = 53), aviation = c(rr = 1.09, lo = 1.04, hi = 1.15, l0 = 47)),
            minkin = list(road = c(rr = 1.02, lo = 1.01, hi = 1.04, l0 = 45), aviation = c(rr = 1.03, lo = 0.99, hi = 1.07, l0 = 45)))
# diurnal profile: day = evening level; night = day + k. Offsets relative to LAeq,24h
prof <- function(k) { laeq <- 10 * log10((16 + 8 * 10^(k / 10)) / 24); lden <- 10 * log10((12 + 4 * 10^0.5 + 8 * 10^((k + 10) / 10)) / 24)
  c(den = lden - laeq, night = k - laeq) }
k_for <- function(off) uniroot(function(k) prof(k)["den"] - off, c(-40, 10))$root
BRINK <- c(road = 3.3, rail = 6.1, aviation = 3.6)
K0 <- sapply(BRINK, k_for)
KR <- list(road = c(K0[["road"]] - 2, 0), aviation = c(K0[["aviation"]] - 2, 0), rail = c(K0[["rail"]] - 2, 3))
for (m in names(K0)) lg("profile %-8s Brink Lden - LAeq %+.1f dB -> night - day k = %+.2f dB -> Lnight - LAeq %+.2f dB; MC k range [%+.1f, %+.1f] -> Lden offset [%+.2f, %+.2f], Lnight offset [%+.2f, %+.2f]",
                        m, BRINK[[m]], K0[[m]], prof(K0[[m]])["night"], KR[[m]][1], KR[[m]][2], prof(KR[[m]][1])["den"], prof(KR[[m]][2])["den"], prof(KR[[m]][1])["night"], prof(KR[[m]][2])["night"])
lg("flat profile check: Lden - LAeq = %+.2f dB, Lnight - LAeq = %+.2f dB (expected +6.4, 0)", prof(0)["den"], prof(0)["night"])

q2 <- function(c, x) c[1] + c[2] * x + c[3] * x^2
burden <- function(d, erf = "road", k = K0[[erf]], rr = NULL, src = "vankempen") {
  N <- sum(d$p); ok <- ge(d$L, 45); L <- d$L[ok]; p <- d$p[ok]; o <- prof(k)
  lden <- L + o[["den"]]; ha <- pmin(pmax(q2(HA_C[[erf]], pmin(lden, HA_MAX[[erf]])), 0), 100) / 100
  ln <- L + o[["night"]]; hsd <- ifelse(ln < 40, 0, pmin(pmax(q2(HSD_C[[erf]], pmin(ln, 65)), 0), 100) / 100)
  paf <- function(s, r = NULL) { e <- IHD[[s]][[erf]]; if (is.null(e)) return(NA_real_); r <- if (is.null(r)) e[["rr"]] else r
    R <- r^(pmax(lden - e[["l0"]], 0) / 10); ex <- sum(p * (R - 1)); ex / (ex + N) }
  c(people_in_extent = N, exposed45 = sum(p), HA = sum(p * ha), HA_den45 = sum((p * ha)[lden >= 45]), HA_den53 = sum((p * ha)[lden >= 53]), HA_den55 = sum((p * ha)[lden >= 55]),
    HSD = sum(p * hsd), PAF_vankempen = paf("vankempen", if (src == "vankempen") rr else NULL), PAF_minkin = paf("minkin", if (src == "minkin") rr else NULL))
}
# person-level (BSA) distribution: bin means, people over bins; the full table of people incl. below 45 (L = NA)
dist_person <- function(ly, variant = "point", shift = shname(REFSH[[ly]]), Jp = J, wt = "bw") {
  X <- block_table(Jp, ly, shift, NULL, variant)[outside == FALSE & tot > 0]
  HA <- read_area(ly, area_file(ly, shift))[bin >= -1]
  if (wt == "bw") { HB <- bldg_rows(read_bldg(ly), shift, variant)[bin >= -1]
    h <- rbind(HB[GEOID20 %in% X[bsrc == "bldg", GEOID20], .(GEOID20, bin, w, l)], HA[GEOID20 %in% X[bsrc == "area_fallback", GEOID20], .(GEOID20, bin, w, l)])
  } else h <- HA[GEOID20 %in% X$GEOID20, .(GEOID20, bin, w, l)]
  h <- h[, .(w = sum(w), l = sum(l)), by = .(GEOID20, bin)]
  h <- mrg(h, X[, .(GEOID20, tot)], "GEOID20")[, p := tot * w / sum(w), by = GEOID20]
  h[, .(L = round(fifelse(bin == -1, NA_real_, l / w), 6), p)][, .(p = sum(p)), by = L]
}
dist_unit_area <- function(ly, nch, Jp = J) {   # unit area share at exact 1 dB levels, applied to the unit's people (in-extent blocks)
  HA <- read_area(ly, S0)[bin >= -1 & GEOID20 %in% Jp$GEOID20]
  inx <- mrg(HA[, .(M = sum(w)), by = GEOID20], Jp[, .(GEOID20, A)], "GEOID20", one_to_one = TRUE)[M >= 1e-3 * A, GEOID20]
  HA <- HA[GEOID20 %in% inx]; Jp <- Jp[GEOID20 %in% inx]; HA[, u := substr(GEOID20, 1, nch)]
  ua <- HA[, .(w = sum(w), l = sum(l)), by = .(u, bin)][, sh := w / sum(w), by = u]
  pu <- Jp[, .(people = sum(tot)), by = .(u = substr(GEOID20, 1, nch))]
  d <- mrg(ua, pu, "u")
  d[, .(L = round(fifelse(bin == -1, NA_real_, l / w), 6), p = people * sh)][, .(p = sum(p)), by = L]
}
BANDS <- c(45, 50, 60, 70, 80, 90, 100)
band_at <- function(d, u) {   # band level = lower + u x width, one u for all rows (u = 0 lower, 0.5 midpoint, 1 upper)
  b <- findInterval(d$L + TOL, BANDS); b[b >= length(BANDS)] <- length(BANDS) - 1; lo <- BANDS[pmax(b, 1)]; hi <- BANDS[pmax(b, 1) + 1]
  Lb <- lo + u * (hi - lo); Lb[is.na(d$L)] <- NA_real_; data.table(L = Lb, p = d$p)
}
unit_mean_dist <- function(ly, w, uk, summ, fl_name, Jp = J) {
  X <- block_table(Jp, ly, S0); D <- wblock(X, w); ff <- fit_by_county(D)
  fl <- floor_values(X[outside == FALSE], ff, if (w %in% c("bw", "bc")) "b" else "a")
  nn <- which(is.na(fl$nps$l)); if (length(nn)) { fl$nps$l[nn] <- fl$cens$l[nn]; fl$nps$e[nn] <- fl$cens$e[nn] }
  su <- summ_units(D, fl, w, uk); s <- su$S[summary == summ & floor == fl_name & people > 0]
  data.table(L = s$value, p = s$people)   # NA values (unvalued) count as below 45
}

## 1-3. methods x layers --------------------------------------------------------------------------------------------------
LAYERS5 <- MAIN
RES <- list(); DIST <- list()
for (ly in LAYERS5) {
  mode <- sub("_.*", "", ly); erf <- if (mode == "combined") "road" else mode; ref_sh <- shname(REFSH[[ly]])
  HB <- read_bldg(ly); X0 <- block_table(J, ly, ref_sh, HB, "point"); fb_ids <- X0[bsrc == "area_fallback" & tot > 0, GEOID20]
  Jn <- copy(J); Jn[GEOID20 %in% fb_ids, tot := 0]
  for (pv in c("all", "nofb")) {
    Jp <- if (pv == "all") J else Jn
    add <- function(method, d, family) { DIST[[paste(ly, pv, method)]] <<- d; b <- burden(d, erf)
      RES[[length(RES) + 1]] <<- data.table(layer = ly, pop = pv, family = family, method = method, erf = erf, t(b)) }
    bg <- dist_unit_area(ly, 12, Jp)
    add("BSA point (reference shift)", dist_person(ly, "point", ref_sh, Jp), "BSA")
    if (pv == "all") {
      a2 <- fread(file.path(AD, sprintf("assign_%s.csv", ly)))[is_reference == TRUE, n45]   # must equal script 07
      chk <- DIST[[paste(ly, pv, "BSA point (reference shift)")]][!is.na(L) & L >= 45, sum(p)]
      stopifnot(abs(chk - a2) < 1e-6 * a2); lg("%-14s BSA people >= 45 dB equals 07_assignments.R (%s)", ly, fmt(a2))
      A10 <- fread(file.path(AD, sprintf("assign_%s.csv", ly)))[pop == "all" & variant == "point" & shift == S0]
      b10 <- A10[unit == "block_group" & weight == "area" & summary == "share" & floor == "none", n45]; b13 <- bg[ge(L, 45), sum(p)]
      stopifnot(length(b10) == 1, abs(b13 - b10) < 1e-6 * b10); lg("%-14s block-group area share >= 45 dB equals 07_assignments.R (%s)", ly, fmt(b10))
      p10 <- A10[unit == "person" & weight == "pop" & summary == "distribution" & floor == "none", n45]; d0 <- dist_person(ly, "point", S0, J, "pop"); p13 <- d0[ge(L, 45), sum(p)]
      stopifnot(length(p10) == 1, abs(p13 - p10) < 1e-6 * p10); lg("%-14s people even within block (shift 0) >= 45 dB equals 07_assignments.R (%s)", ly, fmt(p10))
      for (va in c("bilinear", "facade", "unc_size", "fbnear")) add(sprintf("BSA %s (reference shift)", va), dist_person(ly, va, ref_sh), "BSA variant")
      add("BSA regavg (reference shift + ring)", dist_person(ly, "regavg", ref_sh), "BSA variant")
      for (s in setdiff(unique(HB[variant == "point", shift]), ref_sh)) add(sprintf("BSA point %s", s), dist_person(ly, "point", s), "BSA shift")
      add("people even within block", d0, "person")
      add("tract area share, 1 dB", dist_unit_area(ly, 11), "share")
      add("county area share, 1 dB", dist_unit_area(ly, 5), "share")
      add("tract area arithmetic mean of mapped cells (Letellier 2023 practice)", unit_mean_dist(ly, "area", "tract", "amean", "excl"), "unit mean")
      add("county area arithmetic mean of mapped cells (Tong 2023 practice)", unit_mean_dist(ly, "area", "county", "amean", "excl"), "unit mean")
      add("block-group area arithmetic mean, 45 dB floor (Ardakani 2026-type)", unit_mean_dist(ly, "area", "block_group", "amean", "f45"), "unit mean")
      add("tract population energy mean, censored floor", unit_mean_dist(ly, "pop", "tract", "emean", "cens"), "unit mean")
    }
    add("block-group area share, 1 dB (NTNEM input, unbanded)", bg, "share")
    for (u in c(0, 0.5, 1)) add(sprintf("NTNEM bands, %s", c("lower bound", "midpoint", "upper bound")[u * 2 + 1]), band_at(bg, u), "NTNEM banded")
  }
  R <- rbindlist(RES)[layer == ly]
  for (pv in c("all", "nofb")) { r0 <- R[pop == pv & method == "BSA point (reference shift)"]
    for (i in which(R$pop == pv)) lg("%-14s %-4s %-70s >=45 %9s (x%.2f) | HA %8s (x%.2f) | HSD %8s (x%.2f) | PAF vK %.5f (x%.2f) | PAF Minkin %.5f (x%.2f)", ly, pv, R$method[i],
      fmt(R$exposed45[i]), R$exposed45[i] / r0$exposed45, fmt(R$HA[i]), R$HA[i] / r0$HA, fmt(R$HSD[i]), R$HSD[i] / r0$HSD, R$PAF_vankempen[i], R$PAF_vankempen[i] / r0$PAF_vankempen, R$PAF_minkin[i], R$PAF_minkin[i] / r0$PAF_minkin) }
  flush_log()
}
B <- rbindlist(RES)
QN <- c("exposed45", "HA", "HA_den45", "HA_den53", "HA_den55", "HSD", "PAF_vankempen", "PAF_minkin")
R0 <- B[method == "BSA point (reference shift)", c("layer", "pop", QN), with = FALSE]; setnames(R0, QN, paste0("bsa_", QN))
B <- mrg(B, R0, c("layer", "pop"), all.x = TRUE)
for (k in QN) set(B, j = paste0("ratio_", k), value = B[[k]] / B[[paste0("bsa_", k)]])
B[, `:=`(daly_ratio_lo = pmin(ratio_HA, ratio_HSD), daly_ratio_hi = pmax(ratio_HA, ratio_HSD))]
B[, (paste0("bsa_", QN)) := NULL]
wcsv(B, file.path(OD, "burden_methods.csv"))
# headline: exact 1 dB block-group area share vs BSA, range over BSA variants and shifts
for (ly in LAYERS5) { b <- B[layer == ly & pop == "all"]; h <- b[method == "block-group area share, 1 dB (NTNEM input, unbanded)"]
  alt <- b[family %in% c("BSA", "BSA variant", "BSA shift")]
  rng <- function(k) { v <- h[[k]] / alt[[k]]; sprintf("x%.2f (BSA variants/shifts x%.2f-%.2f)", h[[paste0("ratio_", k)]], min(v), max(v)) }
  lg("HEADLINE %-14s BG area share 1 dB / BSA: >=45 %s | HA %s | HSD %s | PAF vK %s | PAF Minkin %s | HA from Lden>=55 %s", ly, rng("exposed45"), rng("HA"), rng("HSD"), rng("PAF_vankempen"), rng("PAF_minkin"), rng("HA_den55")) }

## mode-specific sums (primary) ---------------------------------------------------------------------------------------------
{
  M <- B[pop == "all" & !grepl("^combined", layer)][, year := sub(".*_", "", layer)]
  meths <- intersect(M[, .N, by = .(year, method)][N == 3, method], unique(M$method))
  MS <- M[method %in% meths, .(HA = sum(HA), HSD = sum(HSD), exposed45_sum = sum(exposed45), HA_den55 = sum(HA_den55)), by = .(year, method)]
  MS <- mrg(MS, MS[method == "BSA point (reference shift)", .(year, rHA = HA, rHSD = HSD, rE = exposed45_sum, rH55 = HA_den55)], "year", all.x = TRUE)
  MS[, `:=`(ratio_HA = HA / rHA, ratio_HSD = HSD / rHSD, ratio_exposed45_sum = exposed45_sum / rE, ratio_HA_den55 = HA_den55 / rH55)][, c("rHA", "rHSD", "rE", "rH55") := NULL]
  wcsv(MS, file.path(OD, "burden_modes.csv"))
  for (i in seq_len(nrow(MS))) lg("modes summed %s %-70s HA %8s (x%.2f) | HSD %8s (x%.2f) | HA Lden>=55 x%.2f", MS$year[i], MS$method[i], fmt(MS$HA[i]), MS$ratio_HA[i], fmt(MS$HSD[i]), MS$ratio_HSD[i], MS$ratio_HA_den55[i])
}

## 4. NTNEM replication band by band -----------------------------------------------------------------------------------------
{
  d <- DIST[["combined_2020 all block-group area share, 1 dB (NTNEM input, unbanded)"]]
  bb <- d[!is.na(L) & L >= 45, .(ours = sum(p)), by = .(band = cut(L, c(45, 50, 60, 70, Inf), right = FALSE, labels = c("45-50", "50-60", "60-70", "70+")))]
  NB <- mrg(data.table(band = c("45-50", "50-60", "60-70", "70+"), published = c(301060, 195670, 40505, 9946)), bb[, .(band = as.character(band), ours)], "band", all.x = TRUE)
  NB <- rbind(NB, data.table(band = "total >= 45", published = 547181, ours = sum(NB$ours)))
  NB[, `:=`(ratio = ours / published, pct_ours = 100 * ours / sum(J$tot), pct_published = 100 * published / 2981835)]
  wcsv(NB, file.path(OD, "ntnem_bands.csv"))
  for (i in seq_len(nrow(NB))) lg("NTNEM replication combined 2020 band %-12s ours %9s vs published %9s (x%.3f; %.2f%% vs %.2f%% of population; denominators 2,961,279 vs 2,981,835)", NB$band[i], fmt(NB$ours[i]), fmt(NB$published[i]), NB$ratio[i], NB$pct_ours[i], NB$pct_published[i])
}

## 5. Huang & Seto 2024 ----------------------------------------------------------------------------------------------------
{
  HS <- data.table(mode = c("aviation", "rail", "road"), published_exposed = c(194765, 192856, 176841), published_HA = c(58324, 28238, 30670))
  HSo <- rbindlist(lapply(HS$mode, function(md) {
    d <- DIST[[sprintf("%s_2020 all block-group area share, 1 dB (NTNEM input, unbanded)", md)]]
    ha <- function(dd) { ok <- !is.na(dd$L) & dd$L >= 45; sum(dd$p[ok] * pmin(pmax(q2(HA_C[[md]], pmin(dd$L[ok] + 6.4, HA_MAX[[md]])), 0), 100) / 100) }
    data.table(mode = md, bg_area_ge45 = d[!is.na(L) & L >= 45, sum(p)], bg_area_ge47_6 = d[!is.na(L) & L >= 47.6, sum(p)],
               HA_exact = ha(d), HA_band_low = ha(band_at(d, 0)), HA_band_mid = ha(band_at(d, 0.5)), HA_band_up = ha(band_at(d, 1)),
               people_outside_extent = block_table(J, sprintf("%s_2020", md), S0)[outside == TRUE, sum(tot)])
  }))
  HSo <- mrg(HS, HSo, "mode", one_to_one = TRUE)
  HSo[, `:=`(exposed_ratio_ge45 = published_exposed / bg_area_ge45, HA_ratio_low = published_HA / HA_band_low, HA_ratio_mid = published_HA / HA_band_mid, HA_ratio_up = published_HA / HA_band_up)]
  wcsv(HSo, file.path(OD, "huang_seto_check.csv"))
  for (i in seq_len(nrow(HSo))) with(HSo[i], lg("Huang & Seto 2024 MS %-8s published >=54 Lden %s vs our BG area share >=45 LAeq %s (published/ours %.3f) [>=47.6 LAeq: %s] | HA published %s vs ours with flat +6.4 at exact levels %s, band lower %s, midpoint %s, upper %s (published/ours %.2f/%.2f/%.2f) | people outside extent %s",
    mode, fmt(published_exposed), fmt(bg_area_ge45), exposed_ratio_ge45, fmt(bg_area_ge47_6), fmt(published_HA), fmt(HA_exact), fmt(HA_band_low), fmt(HA_band_mid), fmt(HA_band_up), HA_ratio_low, HA_ratio_mid, HA_ratio_up, fmt(people_outside_extent)))
}
flush_log()

## 6. Monte Carlo -------------------------------------------------------------------------------------------------------------
set.seed(20261227); ND <- 2000
MCL <- list(modes_2020 = c("road_2020", "rail_2020", "aviation_2020"), modes_2022 = c("road_2022", "rail_2022", "aviation_2022"),
                                                                composite_2020 = "combined_2020", composite_2022 = "combined_2022")
MC <- list()
for (nm in names(MCL)) {
  lys <- MCL[[nm]]
  pre <- lapply(lys, function(ly) { ref_sh <- shname(REFSH[[ly]])
    refs <- c(list(point = lapply(c(list(REFSH[[ly]]), lapply(RING, function(d) REFSH[[ly]] + d)), function(s) DIST[[paste(ly, "all", if (shname(s) == ref_sh) "BSA point (reference shift)" else sprintf("BSA point %s", shname(s)))]])),
              list(bilinear = list(DIST[[paste(ly, "all", "BSA bilinear (reference shift)")]]), facade = list(DIST[[paste(ly, "all", "BSA facade (reference shift)")]]),
                   regavg = list(DIST[[paste(ly, "all", "BSA regavg (reference shift + ring)")]])))
    stopifnot(all(!sapply(unlist(refs, recursive = FALSE), is.null)))
    list(bg = DIST[[paste(ly, "all", "block-group area share, 1 dB (NTNEM input, unbanded)")]], refs = refs, erf = if (grepl("^combined", ly)) "road" else sub("_.*", "", ly)) })
  for (k in seq_len(ND)) {
    u <- runif(1); src <- sample(c("vankempen", "minkin"), 1); va <- sample(c("point", "bilinear", "facade", "regavg"), 1); si <- if (va == "point") sample.int(9, 1) else 1L
    kk <- sapply(c("road", "rail", "aviation"), function(m) runif(1, KR[[m]][1], KR[[m]][2]))
    zr <- rnorm(1)
    a <- b <- e <- 0
    for (P in pre) { ev <- IHD[[src]][[P$erf]]; rr <- if (is.null(ev)) NULL else exp(log(ev[["rr"]]) + zr * (log(ev[["hi"]]) - log(ev[["lo"]])) / (2 * qnorm(0.975)))
      x1 <- burden(band_at(P$bg, u), P$erf, kk[[P$erf]], rr, src); x2 <- burden(P$refs[[va]][[si]], P$erf, kk[[P$erf]], rr, src); x3 <- burden(P$bg, P$erf, kk[[P$erf]], rr, src)
      a <- a + x1[c("HA", "HSD", "exposed45")]; b <- b + x2[c("HA", "HSD", "exposed45")]; e <- e + x3[c("HA", "HSD", "exposed45")]
      if (P$erf == "road") { pf <- paste0("PAF_", src); MC_paf <- c(x1[[pf]], x2[[pf]], x3[[pf]]) } }
    MC[[length(MC) + 1]] <- data.table(set = nm, draw = k, u = u, ihd_source = src, rr_z = zr, bsa_variant = va, bsa_shift = si, k_road = kk[["road"]], k_rail = kk[["rail"]], k_aviation = kk[["aviation"]],
                                       banded_HA = a[["HA"]], banded_HSD = a[["HSD"]], exact_HA = e[["HA"]], exact_HSD = e[["HSD"]], bsa_HA = b[["HA"]], bsa_HSD = b[["HSD"]],
                                       banded_exp = a[["exposed45"]], bsa_exp = b[["exposed45"]], banded_PAF_road = MC_paf[1], bsa_PAF_road = MC_paf[2], exact_PAF_road = MC_paf[3])
  }
  m <- rbindlist(MC)[set == nm]
  qs <- function(x) sprintf("%.2f (%.2f, %.2f)", median(x), quantile(x, .025), quantile(x, .975))
  lg("MC %-15s ratio to BSA, median (2.5-97.5%%): banded HA %s | exact 1 dB HA %s | banded HSD %s | exact HSD %s | banded road IHD PAF %s | exact road IHD PAF %s", nm,
     qs(m$banded_HA / m$bsa_HA), qs(m$exact_HA / m$bsa_HA), qs(m$banded_HSD / m$bsa_HSD), qs(m$exact_HSD / m$bsa_HSD), qs(m$banded_PAF_road / m$bsa_PAF_road), qs(m$exact_PAF_road / m$bsa_PAF_road))
  flush_log()
}
MC <- rbindlist(MC); wcsv(MC, file.path(OD, "burden_mc.csv"))
# first-order variance shares of log ratios by factor (binned conditional means, 10 bins, bias-corrected for noise)
AT <- list()
for (nm in unique(MC$set)) { m <- MC[set == nm]; m[, ref := paste(bsa_variant, bsa_shift)]
  for (yv in c("banded_HA", "exact_HA", "banded_PAF_road", "exact_PAF_road")) { y <- log(m[[yv]] / m[[sub("banded_|exact_", "bsa_", yv)]]); if (all(!is.finite(y))) next; y[!is.finite(y)] <- NA
    vt <- var(y, na.rm = TRUE)
    for (f in c("u", "ihd_source", "rr_z", "ref", "k_road", "k_rail", "k_aviation")) { g <- m[[f]]; if (is.numeric(g)) g <- cut(g, unique(quantile(g, seq(0, 1, .1))), include.lowest = TRUE)
      cm <- tapply(y, g, mean, na.rm = TRUE); n <- tapply(!is.na(y), g, sum)
      AT[[length(AT) + 1]] <- data.table(set = nm, outcome = yv, factor = f, first_order_share = max(0, sum(n * (cm - mean(y, na.rm = TRUE))^2, na.rm = TRUE) / sum(n) / vt - (sum(n > 0) - 1) / (sum(n) - 1))) } } }  # minus the expected share of pure noise across G groups
AT <- rbindlist(AT); wcsv(AT, file.path(OD, "burden_mc_attribution.csv"))
for (nm in unique(AT$set)) for (yv in unique(AT$outcome)) { a <- AT[set == nm & outcome == yv]; if (nrow(a)) lg("MC attribution %-15s %-16s %s", nm, yv, paste(sprintf("%s %.0f%%", a$factor, 100 * a$first_order_share), collapse = "; ")) }
end_log()
