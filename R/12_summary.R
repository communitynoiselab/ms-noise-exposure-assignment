# Decomposition, specification curve, headline ratios with ranges, strata and summary tables.
# Usage: Rscript R/12_summary.R (from the repository root; see README.md for the data folders)
source(here::here("R/functions.R"))
new_log("12_summary")
RD <- file.path(PRJ, "output")
OS <- file.path(RD, "summary"); dir.create(OS, FALSE, TRUE)
LY <- c(MAIN, SEC)
LM <- MAIN
A <- rbindlist(lapply(LY, function(ly) fread(inp(file.path(RD, sprintf("assign/assign_%s.csv", ly))))), fill = TRUE)
NTOT <- A$people_total[1]; TH <- c(45, 55, 65)
modelab <- function(l) { m <- sub("_.*", "", l); y <- sub(".*_", "", l); paste0(c(road = "Road", rail = "Rail", aviation = "Aviation", combined = "All modes")[m], " ", y) }
mlev <- function(l) modelab(intersect(c("road_2020", "rail_2020", "aviation_2020", "combined_2020", "road_2022", "rail_2022", "aviation_2022", "combined_2022", SEC), l))
rsh <- function(ly) shname(REFSH[[ly]])

## BSA versions: comparator counts --------------------------------------------------------------------------------------
BSA <- A[pop == "all" & unit == "person" & weight == "bw" & summary == "distribution" & floor == "cens" & layer %in% LM]
BSA[, is_rs := shift == vapply(layer, rsh, "")]
BSA <- BSA[(is_rs) | variant == "point"]      # variants at the reference shift; the point variant at every shift
BSA[, bsa := fifelse(variant == "point" & !is_rs, paste0("point ", shift), paste0(variant, " ref"))]
lg("BSA versions per layer: %s", paste(BSA[, .N, by = layer][, sprintf("%s %d", layer, N)], collapse = "; "))
BR <- BSA[, .(lo45 = min(n45), hi45 = max(n45), lo55 = min(n55), hi55 = max(n55), lo65 = min(n65), hi65 = max(n65)), by = layer]
BP <- BSA[variant == "point" & (is_rs), .(layer, b45 = n45, b55 = n55, b65 = n65)]
for (i in seq_len(nrow(BR))) { b <- BP[layer == BR$layer[i]]
  lg("%-14s BSA point at reference shift >=45 %s >=55 %s >=65 %s | range over %d BSA versions >=45 %s-%s >=55 %s-%s >=65 %s-%s", BR$layer[i], fmt(b$b45), fmt(b$b55), fmt(b$b65),
     BSA[layer == BR$layer[i], .N], fmt(BR$lo45[i]), fmt(BR$hi45[i]), fmt(BR$lo55[i]), fmt(BR$hi55[i]), fmt(BR$lo65[i]), fmt(BR$hi65[i])) }
wcsv(BSA[, .(layer, bsa, variant, shift, is_rs, n45, n50, n55, n60, n65, n70, mean_excess)], file.path(OS, "bsa_versions.csv"))
# mean dB above 45 = prevalence x intensity: E[(L - 45)+] = P(L >= 45) x E[L - 45 | L >= 45]
PI <- BSA[variant == "point" & (is_rs), .(layer, mean_excess, prev45 = n45 / people_valued, intensity = mean_excess / (n45 / people_valued))]
wcsv(PI, file.path(OS, "bsa_prevalence_intensity.csv"))
for (i in seq_len(nrow(PI))) lg("%-14s BSA mean dB above 45 %.3f = prevalence >= 45 dB %.4f x mean excess among exposed %.2f dB", PI$layer[i], PI$mean_excess[i], PI$prev45[i], PI$intensity[i])

## 1. decomposition -----------------------------------------------------------------------------------------------------
UN <- c("block", "block_group", "tract", "county")
OPT <- data.table(summary = c("share", "amean", "amean", "emean"), floor = c("none", "excl", "f45", "cens"),
                  family = c("share", "mean", "mean", "mean"),
                  method = c("share at or above T (NTNEM practice)", "arithmetic mean of mapped cells (Letellier 2023 / Tong 2023)",
                             "arithmetic mean, 45 dB floor (Ardakani 2026-type)", "energy mean, censored floor"))
WRONG <- data.table(summary = c("emean", "amean", "max", "emean"), floor = c("f0", "f0", "none", "excl"),
                    method = c("energy mean, 0 dB floor", "arithmetic mean, 0 dB floor", "maximum cell", "energy mean of mapped cells only"))
C0 <- A[pop == "all" & variant == "point" & shift == S0 & layer %in% LM & unit %in% UN & weight %in% c("area", "pop")]
CF <- merge(C0, OPT, by = c("summary", "floor"))
# methods with more than 10% of people unvalued in any cell are left out of the decomposition (balance kept).
# Only the censored floor has unvalued people in this sense (county fit not identified). Under the arithmetic mean of
# mapped cells a unit with no mapped cell has every cell below 45 dB, so its people are below every threshold by
# construction: they are counted as below, not as unvalued.
unv <- CF[, .(max_pct_unvalued = if (floor[1] == "cens") max(100 * people_unvalued / (people_valued + people_unvalued), na.rm = TRUE) else 0,
              max_pct_no_mapped_cell = if (floor[1] == "excl") max(100 * people_unvalued / (people_valued + people_unvalued), na.rm = TRUE) else 0), by = method]
for (i in seq_len(nrow(unv))) lg("decomposition: %-62s max people unvalued over cells %.1f%%%s%s", unv$method[i], unv$max_pct_unvalued[i], if (unv$max_pct_unvalued[i] > 10) " -> left out (> 10%)" else "",
                                                if (unv$max_pct_no_mapped_cell[i] > 0) sprintf(" (people in units with no mapped cell, counted below every threshold: up to %.1f%%)", unv$max_pct_no_mapped_cell[i]) else "")
CF <- CF[method %in% unv[max_pct_unvalued <= 10, method]]
lg("decomposition options: %d rows (%s)", nrow(CF), paste(CF[, .N, by = .(family)][, sprintf("%s %d", family, N)], collapse = ", "))
# BSA versions labelled relative to the reference shift; "point at shift 0" left out (equals the reference for aviation)
rel_lab <- function(ly, variant, shift) { r <- REFSH[[ly]]
  vapply(seq_along(variant), function(i) { v <- variant[i]; sh <- shift[i]
    if (v != "point") return(paste(v, "ref"))
    if (sh == shname(r)) return("point ref")
    if (sh == S0) return("point shift 0")
    if (!is.null(OFF_OLD[[ly]]) && sh == shname(OFF_OLD[[ly]])) return("point old offset")
    xy <- as.numeric(regmatches(sh, gregexpr("[-+][0-9.]+", sh))[[1]]); d <- round(xy - r, 1); sprintf("point ref%+g,%+g", d[1], d[2]) }, "") }
BSA[, bsa_rel := rel_lab(layer[1], variant, shift), by = layer]
BD <- BSA[bsa_rel != "point shift 0"]
lg("BSA version levels in the decomposition (relative to the reference shift): %s", paste(BD[, .N, by = layer][, sprintf("%s %d", layer, N)], collapse = "; "))
stopifnot(BD[, uniqueN(bsa_rel), by = layer][, all(V1 == V1[1])], BD[, .N, by = bsa_rel][, all(N == length(LM))])
X <- merge(CF[, .(layer, unit, weight, method, family, n45, n55, n65)], BD[, .(layer, bsa = bsa_rel, r45 = n45, r55 = n55, r65 = n65)], by = "layer", allow.cartesian = TRUE)
lg("decomposition factorial rows: %d (layer x unit x weighting x method x BSA version)", nrow(X))
for (t in TH) { X[, paste0("pp", t) := 100 * (get(paste0("n", t)) - get(paste0("r", t))) / NTOT]; X[, paste0("abspp", t) := abs(get(paste0("pp", t)))] }
shapley <- function(d, y, fs) {
  vy <- var(d[[y]]); if (!is.finite(vy) || vy == 0) return(NULL)
  v <- function(S) if (!length(S)) 0 else { m <- d[, .(m = mean(get(y)), n = .N), by = S]; sum(m$n * (m$m - mean(d[[y]]))^2) / nrow(d) / (vy * (nrow(d) - 1) / nrow(d)) }
  p <- length(fs); subs <- unlist(lapply(0:p, function(k) combn(fs, k, simplify = FALSE)), recursive = FALSE)
  vv <- setNames(vapply(subs, v, 0), vapply(subs, function(s) paste(sort(s), collapse = "+"), ""))
  key <- function(s) paste(sort(s), collapse = "+"); gv <- function(S) if (!length(S)) 0 else vv[[key(S)]]
  sh <- vapply(fs, function(f) { o <- setdiff(fs, f); sum(vapply(unlist(lapply(0:(p - 1), function(k) combn(o, k, simplify = FALSE)), recursive = FALSE), function(S)
    factorial(length(S)) * factorial(p - length(S) - 1) / factorial(p) * (gv(c(S, f)) - gv(S)), 0)) }, 0)
  first <- vapply(fs, gv, 0); total <- vapply(fs, function(f) gv(fs) - gv(setdiff(fs, f)), 0)
  two <- if (p >= 2) combn(fs, 2, function(ij) gv(ij) - gv(ij[1]) - gv(ij[2])) else numeric()
  rbind(data.table(term = fs, kind = "Shapley", share = sh), data.table(term = fs, kind = "first-order", share = first), data.table(term = fs, kind = "total-order", share = total),
        if (p >= 2) data.table(term = combn(fs, 2, paste, collapse = " x "), kind = "two-way", share = two), data.table(term = "all", kind = "sd_pp", share = sd(d[[y]])))
}
DEC <- list()
for (resp in c("pp", "abspp")) for (fam in c("share", "mean")) for (t in TH) {
  d <- X[family == fam]; if (fam == "mean" && t == 45) d <- d[!grepl("mapped cells", method)]
  fs <- c("layer", "unit", "weight", if (fam == "mean" && uniqueN(d$method) > 1) "method", "bsa")
  cnt <- d[, .N, by = fs]; if (length(unique(cnt$N)) != 1) stop("decomposition factorial is not balanced (", fam, ")")
  s <- shapley(d, paste0(resp, t), fs); if (is.null(s)) next
  DEC[[length(DEC) + 1]] <- cbind(response = resp, family = fam, threshold = t, s)
  if (resp == "pp") lg("decomposition pooled %-5s >= %d dB (sd of pp difference %.2f): Shapley %s | first/total-order %s | two-way > 5%%: %s", fam, t, s[kind == "sd_pp", share],
     paste(s[kind == "Shapley", sprintf("%s %.0f%%", term, 100 * share)], collapse = "; "),
     paste(sprintf("%s %.0f/%.0f%%", fs, 100 * s[kind == "first-order", share], 100 * s[kind == "total-order", share]), collapse = "; "),
     paste(s[kind == "two-way" & share > 0.05, sprintf("%s %.0f%%", term, 100 * share)], collapse = "; "))
}
DEC <- rbindlist(DEC, fill = TRUE); wcsv(DEC, file.path(OS, "decomposition_shapley.csv"))
# primary: within each layer (no layer factor), every threshold
DL <- rbindlist(lapply(LM, function(ly) rbindlist(lapply(c("share", "mean"), function(fam) rbindlist(lapply(TH, function(t) {
  d <- X[layer == ly & family == fam]; if (fam == "mean" && t == 45) d <- d[!grepl("mapped cells", method)]
  s <- shapley(d, paste0("pp", t), c("unit", "weight", if (fam == "mean" && uniqueN(d$method) > 1) "method", "bsa"))
  if (is.null(s)) NULL else cbind(layer = ly, family = fam, threshold = t, s[kind %in% c("Shapley", "first-order", "total-order", "sd_pp")]) }))))))
wcsv(DL, file.path(OS, "decomposition_shapley_by_layer.csv"))
for (ly in LM) for (fam in c("share", "mean")) for (t in TH) { s <- DL[layer == ly & family == fam & threshold == t & kind == "Shapley"]
  if (nrow(s)) lg("decomposition within layer %-14s %-5s >= %d dB (sd %.2f pp) Shapley: %s", ly, fam, t, DL[layer == ly & family == fam & threshold == t & kind == "sd_pp", share],
                  paste(sprintf("%s %.0f%%", s$term, 100 * s$share), collapse = "; ")) }
# known-wrong group: pp error versus BSA point at the reference shift
KW <- merge(merge(C0, WRONG, by = c("summary", "floor")), BP, by = "layer")
for (t in TH) KW[, paste0("pp", t) := 100 * (get(paste0("n", t)) - get(paste0("b", t))) / NTOT]
wcsv(KW[, .(layer, unit, weight, method, n45, n55, n65, pp45, pp55, pp65)], file.path(OS, "known_wrong_options.csv"))
for (m in WRONG$method) { k <- KW[method == m]; if (nrow(k)) lg("known-wrong %-34s pp error vs BSA: >=45 %+.1f to %+.1f; >=55 %+.1f to %+.1f; >=65 %+.1f to %+.1f", m,
                                                            min(k$pp45), max(k$pp45), min(k$pp55), max(k$pp55), min(k$pp65), max(k$pp65)) }
# specification curve, >= 55 dB
SC <- rbind(CF[, .(layer, unit, weight, method, group = "published use", n55)], merge(C0, WRONG, by = c("summary", "floor"))[, .(layer, unit, weight, method, group = "known-wrong", n55)])
SC <- merge(SC, BP[, .(layer, b55)], by = "layer"); SC <- merge(SC, BR[, .(layer, lo55, hi55)], by = "layer")
SC[, `:=`(pp55 = 100 * (n55 - b55) / NTOT, in_noise_floor = n55 >= lo55 & n55 <= hi55)]
setorder(SC, layer, pp55); SC[, rank := seq_len(.N), by = layer]
wcsv(SC, file.path(OS, "specification_curve_55.csv"))
for (ly in LM) { s <- SC[layer == ly & group == "published use"]
  lg("spec curve %-14s >=55 dB: %d published-use specifications, pp error %+.2f to %+.2f (median %+.2f); %d of %d inside the BSA range %s-%s",
     ly, nrow(s), min(s$pp55), max(s$pp55), median(s$pp55), sum(s$in_noise_floor), nrow(s), fmt(s$lo55[1]), fmt(s$hi55[1])) }

## 2. tables ------------------------------------------------------------------------------------------------------------
SEL <- data.table(unit = c("person", "person", "block_group", "block_group", "tract", "county", "tract", "county", "block_group", "tract"),
                  weight = c("bw", "pop", "area", "area", "area", "area", "area", "area", "area", "pop"),
                  summary = c("distribution", "distribution", "share", "share", "share", "share", "amean", "amean", "amean", "emean"),
                  floor = c("cens", "cens", "none", "none", "none", "none", "excl", "excl", "f45", "cens"),
                  pop = c("all", "all", "all", "nofb", "all", "all", "all", "all", "all", "all"),
                  label = c("BSA (building-sampled, point, reference shift)", "People even within block", "Block group, area share (NTNEM input)",
                            "Block group, area share, fallback blocks set to 0", "Tract, area share", "County, area share",
                            "Tract, arithmetic mean of mapped cells (Letellier 2023)", "County, arithmetic mean of mapped cells (Tong 2023)",
                            "Block group, arithmetic mean, 45 dB floor (Ardakani 2026-type)", "Tract, people-weighted energy mean, censored floor"))
# BSA at the reference shift; every area-based row, people even within block included, on the map as published (shift 0; )
T1 <- A[layer %in% LM & variant == "point" & ((unit == "person" & weight == "bw" & shift == vapply(layer, rsh, "")) | ((unit != "person" | weight != "bw") & shift == S0))]
T1 <- merge(SEL, T1, by = c("unit", "weight", "summary", "floor", "pop"))
T1 <- merge(T1, BR, by = "layer"); T1[, order := match(label, SEL$label)]; setorder(T1, layer, order)
for (t in TH) { bb <- BP[, .(layer, b = get(paste0("b", t)))]; T1 <- merge(T1, setnames(bb, "b", paste0("b", t)), by = "layer") }
for (t in TH) T1[, paste0("x", t) := get(paste0("n", t)) / get(paste0("b", t))]
# nofb rows compare with BSA under the same population
NB <- A[pop == "nofb" & unit == "person" & weight == "bw" & summary == "distribution" & floor == "cens" & variant == "point" & shift == vapply(layer, rsh, ""), .(layer, nb45 = n45, nb55 = n55, nb65 = n65)]
T1 <- merge(T1, NB, by = "layer", all.x = TRUE)
for (t in TH) T1[pop == "nofb", paste0("x", t) := get(paste0("n", t)) / get(paste0("nb", t))]
setorder(T1, layer, order)
# people unvalued (censored floor: county fits not interior) reported; counts blank where more than 10% are unvalued
T1[, pct_unvalued := fifelse(floor == "cens", 100 * people_unvalued / (people_valued + people_unvalued), 0)]
T1[floor == "excl", people_unvalued := 0]  # no mapped cell: below every threshold by construction (see note above)
T1[pct_unvalued > 10, c("n45", "n55", "n65", "x45", "x55", "x65") := NA_real_]
wcsv(T1[, .(layer, label, pop, n45, n55, n65, x45, x55, x65, people_unvalued, pct_unvalued, bsa_lo45 = lo45, bsa_hi45 = hi45, bsa_lo55 = lo55, bsa_hi55 = hi55, bsa_lo65 = lo65, bsa_hi65 = hi65)], file.path(OS, "table_counts_selected.csv"))
for (i in which(T1$people_unvalued > 0)) lg("%-14s %-62s people unvalued %s (%.1f%%)%s", T1$layer[i], T1$label[i], fmt(T1$people_unvalued[i]), T1$pct_unvalued[i], if (T1$pct_unvalued[i] > 10) " -> counts left blank" else "")
for (ly in LM) { x <- T1[layer == ly]
  for (i in seq_len(nrow(x))) lg("%-14s %-62s >=45 %9s (x%5.2f) >=55 %8s (x%6.2f) >=65 %7s (x%6.2f)", ly, x$label[i], fmt(x$n45[i]), x$x45[i], fmt(x$n55[i]), x$x55[i], fmt(x$n65[i]), x$x65[i]) }
# registration
RG <- fread(inp(file.path(RD, "registration/registration_offsets.csv")))
wcsv(RG[, .(layer, ref_dx, ref_dy, est_from, stations_kept, lines_kept, dx, dx_lo, dx_hi, dy, dy_lo, dy_hi, phase_x, phase_y, old_dx, old_dy)], file.path(OS, "table_registration.csv"))
RS <- BSA[variant == "point", .(layer, shift, is_rs, n55)][, ratio55 := n55 / n55[is_rs], by = layer]
for (ly in LM) { r <- RS[layer == ly & !is_rs]; if (nrow(r)) lg("%-14s BSA >=55 dB at other shifts / reference shift: %.2f-%.2f (%d shifts)", ly, min(r$ratio55), max(r$ratio55), nrow(r)) }
# release and mode
RM <- A[variant == "point" & ((unit == "person" & weight == "bw" & summary == "distribution" & floor == "cens" & shift == vapply(layer, rsh, "")) |
                               (unit == "block_group" & weight == "area" & summary == "share" & shift == S0)),
        .(layer, pop, method = fifelse(unit == "person", "BSA", "block-group area share"), n45, n55, n65, people_valued)]
wcsv(RM, file.path(OS, "release_mode_counts.csv"))
for (i in seq_len(nrow(RM))) lg("release/mode %-14s %-5s %-22s >=45 %9s >=55 %8s >=65 %7s (people valued %s)", RM$layer[i], RM$pop[i], RM$method[i], fmt(RM$n45[i]), fmt(RM$n55[i]), fmt(RM$n65[i]), fmt(RM$people_valued[i]))
# floors (supplement): person-level BSA means by floor; Manski-type bounds
FL <- A[pop == "all" & unit == "person" & weight == "bw" & variant == "point" & layer %in% LM & shift == vapply(layer, rsh, "") & floor != "none", .(layer, floor, mean_arith, mean_energy)]
FLB <- dcast(FL, layer ~ floor, value.var = "mean_energy")
wcsv(FL, file.path(OS, "floor_means.csv")); wcsv(FLB, file.path(OS, "floor_bounds_energy_mean.csv"))
for (i in seq_len(nrow(FLB))) lg("%-14s population energy mean LAeq,24h: bounds [0 dB floor %.1f, 45 dB floor %.1f]; censored %.1f; uniform 35-45 %.1f; NPS L50 floor (natural ambient, not a transport level) %.1f",
                                FLB$layer[i], FLB$f0[i], FLB$f45[i], FLB$cens[i], FLB$unif[i], FLB$nps[i])
# strata
STF <- file.path(RD, "assign/strata_summary.csv"); if (file.exists(STF)) { ST <- fread(inp(STF)); wcsv(ST, file.path(OS, "table_strata.csv"))
  for (i in seq_len(nrow(ST))) if (ST$layer[i] %in% LM) lg("strata %-14s %-42s people %9s | bg share / BSA >=45 x%.2f >=55 x%.2f >=65 x%.2f", ST$layer[i], ST$stratum[i], fmt(ST$people[i]), ST$ratio45[i], ST$ratio55[i], ST$ratio65[i]) }  # Inf = BSA counts nobody in the stratum

## 3. summaries for Table S5 and the rankings ---------------------------------------------------
F1L <- c("road_2022", "rail_2022", "aviation_2022", "combined_2022")
# eta2 (fixed-effects between-unit share) with ranges over BSA versions (Table S5)
VD <- fread(inp(file.path(RD, "design/variance_decomp.csv")))
f2 <- melt(VD[scale == "excess" & layer %in% LM], id.vars = c("layer", "variant", "shift", "person_weighting", "is_ref_shift"), measure.vars = patterns("^eta2_"), variable.factor = TRUE, value.factor = FALSE, variable.name = "unit", value.name = "eta2")
f2[, unit := factor(sub("eta2_", "", unit), levels = c("block", "block_group", "tract", "county"), labels = c("Block", "Block group", "Tract", "County"))]
f2s <- f2[, .(lo = min(eta2), hi = max(eta2), pt = if (any(variant == "point" & is_ref_shift)) eta2[variant == "point" & is_ref_shift][1] else NA_real_), by = .(layer, person_weighting, unit)]
om <- melt(VD[scale == "excess" & layer %in% LM & ((variant == "point" & is_ref_shift) | person_weighting == "pop")], id.vars = c("layer", "person_weighting"), measure.vars = patterns("^omega2_"), variable.factor = FALSE, value.factor = FALSE, variable.name = "unit", value.name = "omega2")
om[, unit := factor(sub("omega2_", "", unit), levels = c("block", "block_group", "tract", "county"), labels = c("Block", "Block group", "Tract", "County"))]
f2s <- merge(f2s, om, by = c("layer", "person_weighting", "unit"), all.x = TRUE)
HU <- VD[layer %in% LM & variant == "point" & is_ref_shift & person_weighting == "bw" & scale %in% c("ind45", "intensity"), .(layer, scale, eta2_block, eta2_block_group, eta2_tract, eta2_county, omega2_tract, omega2_county)]
wcsv(HU, file.path(OS, "eta2_prevalence_intensity.csv"))
for (i in seq_len(nrow(HU))) with(HU[i], lg("hurdle split %-14s %-9s eta2 block %.1f%%, block group %.1f%%, tract %.1f%% (omega2 %.1f%%), county %.1f%% (omega2 %.1f%%)", layer, scale, eta2_block, eta2_block_group, eta2_tract, omega2_tract, eta2_county, omega2_county))
f2s[, `:=`(mode = factor(modelab(layer), levels = mlev(LM)), pw = fifelse(person_weighting == "bw", "BSA (residential buildings)", "People even within block"))]
wcsv(f2s, file.path(OS, "F2_eta2.csv"))
# rank agreement (text only)
RK <- fread(inp(file.path(RD, "rank/rank_stability.csv")))[layer %in% F1L]
RK[, `:=`(estimand = factor(fifelse(summary == "sh55", "Share at or above 55 dB", fifelse(summary == "xmean", "Mean dB above 45", "Unit mean (same floor as BSA)")),
                           levels = c("Mean dB above 45", "Share at or above 55 dB", "Unit mean (same floor as BSA)")),
          unit = factor(unit, levels = c("tract", "county"), labels = c("Tracts", "Counties")), mode = factor(modelab(layer), levels = mlev(F1L)),
          grp = fifelse(comparison == "matched", "Assignment choice", fifelse(comparison == "BSA noise floor", "BSA noise floor (other version)", "cross-estimand")))][grp != "cross-estimand"]
for (ly in F1L) for (es in levels(RK$estimand)) for (u in c("Tracts", "Counties")) { r <- RK[layer == ly & estimand == es & unit == u]
  r <- r[is.finite(kendall)]; mn <- function(x) if (length(x)) min(x) else NA_real_; mx <- function(x) if (length(x)) max(x) else NA_real_
  if (nrow(r)) lg("rank %-14s %-24s %-8s choices: tau-b %.2f-%.2f, top-decile %.2f-%.2f | BSA noise floor: tau-b >= %.2f, top-decile >= %.2f", ly, es, u,
                  mn(r[grp == "Assignment choice", kendall]), mx(r[grp == "Assignment choice", kendall]),
                  mn(r[grp == "Assignment choice", top_decile_agree]), mx(r[grp == "Assignment choice", top_decile_agree]),
                  mn(r[grp != "Assignment choice", kendall]), mn(r[grp != "Assignment choice", top_decile_agree])) }
# burden ratio from the Monte Carlo (text only)
MC <- fread(inp(file.path(RD, "burden/burden_mc.csv")))
qq <- function(x) list(med = median(x, na.rm = TRUE), lo = quantile(x, .025, na.rm = TRUE), hi = quantile(x, .975, na.rm = TRUE))
f4 <- rbindlist(lapply(list(c("banded", "HA", "Highly annoyed"), c("banded", "HSD", "Highly sleep-disturbed"), c("banded", "PAF_road", "Road IHD attributable fraction"),
                            c("exact", "HA", "Highly annoyed"), c("exact", "HSD", "Highly sleep-disturbed"), c("exact", "PAF_road", "Road IHD attributable fraction")), function(k)
  MC[, c(list(input = k[1], q = k[3]), qq(get(paste0(k[1], "_", k[2])) / get(paste0("bsa_", k[2])))), by = set]))
f4[, `:=`(input = factor(input, levels = c("banded", "exact"), labels = c("NTNEM bands (block group)", "Block group, exact 1 dB")),
          q = factor(q, levels = rev(c("Highly annoyed", "Highly sleep-disturbed", "Road IHD attributable fraction"))),
          set = factor(set, levels = intersect(c("modes_2020", "modes_2022", "composite_2020", "composite_2022"), unique(set)),
                       labels = c(modes_2020 = "Sum of modes 2020", modes_2022 = "Sum of modes 2022", composite_2020 = "All modes 2020", composite_2022 = "All modes 2022")[intersect(c("modes_2020", "modes_2022", "composite_2020", "composite_2022"), unique(set))]),
          lab = sprintf("%.2f (%.2f-%.2f)", med, lo, hi))]
wcsv(f4, file.path(OS, "burden_ratio_mc.csv"))
for (i in seq_len(nrow(f4))) lg("burden ratio / BSA %-18s %-26s %-30s %s", f4$set[i], f4$input[i], f4$q[i], f4$lab[i])

## 2b. headline ratios with ranges ----------------------------------------------------
HL <- list()
for (ly in LM) { rs_ <- rsh(ly); a <- A[layer == ly & variant == "point"]
  pick <- function(pp_, sh_, un_, wt_, sm_, fl_ = NULL, must = TRUE) { x <- a[pop == pp_ & shift == sh_ & unit == un_ & weight == wt_ & summary == sm_]
    if (!is.null(fl_)) x <- x[floor == fl_]; if (must) stopifnot(nrow(x) == 1); x }
  bg0 <- pick("all", S0, "block_group", "area", "share")
  bgR <- pick("all", rs_, "block_group", "area", "share", must = FALSE)
  bsR <- pick("all", rs_, "person", "bw", "distribution", "none")
  bs0 <- pick("all", S0, "person", "bw", "distribution", "none")
  nfb <- pick("nofb", rs_, "person", "bw", "distribution", "none")
  hu <- pick("hu", rs_, "person", "bw", "distribution", "none")
  V <- BSA[layer == ly]; fac <- V[variant == "facade" & (is_rs)]; fbn <- V[variant == "fbnear" & (is_rs)]
  for (t in TH) { n <- function(x) x[[paste0("n", t)]]; A0 <- n(bg0)
    HL[[length(HL) + 1]] <- data.table(layer = ly, threshold = t, bg_area_share = A0, bsa_point_ref = n(bsR), ratio_headline = A0 / n(bsR),
      ratio_all_versions_lo = A0 / max(n(V)), ratio_all_versions_hi = A0 / min(n(V)), bsa_versions = nrow(V),
      bsa_facade_ref = n(fac), ratio_point_facade_lo = min(A0 / n(fac), A0 / n(bsR)), ratio_point_facade_hi = max(A0 / n(fac), A0 / n(bsR)),
      ratio_matched_shift0 = A0 / n(bs0), bg_area_share_ref = if (nrow(bgR)) n(bgR) else NA_real_, ratio_matched_ref = if (nrow(bgR)) n(bgR) / n(bsR) else NA_real_,
      bsa_fallback_at_0 = n(nfb), ratio_fallback_bound_hi = A0 / n(nfb), fallback_share_of_bsa = 1 - n(nfb) / n(bsR),
      ratio_fbnear = A0 / n(fbn), bsa_hu = n(hu), ratio_hu = A0 / n(hu), direction_identified = A0 > max(n(V))) } }
HL <- rbindlist(HL)
NRf <- file.path(RD, "assign/nearroad_counts.csv")
if (file.exists(NRf)) { NR <- fread(inp(NRf))
  for (bm in unique(NR$buffer_m)) { x <- melt(NR[buffer_m == bm], id.vars = "layer", measure.vars = paste0("nearroad_excl", TH), variable.name = "threshold", value.name = "nr")
    x[, threshold := as.integer(sub("nearroad_excl", "", threshold))]; setnames(x, "nr", sprintf("bg_area_nearroad%02d", bm))
    HL <- merge(HL, x, by = c("layer", "threshold"), all.x = TRUE) }
  for (bm in unique(NR$buffer_m)) { k <- sprintf("bg_area_nearroad%02d", bm)
    HL[, paste0("ratio_nearroad", bm) := get(k) / bsa_point_ref][, paste0("gap_closed_nearroad", bm) := (bg_area_share - get(k)) / (bg_area_share - bsa_point_ref)] } }
wcsv(HL, file.path(OS, "headline_ratios.csv"))
for (i in seq_len(nrow(HL))) with(HL[i], lg("HEADLINE %-14s >= %d dB: BG area share %s / BSA point (reference) %s = x%.2f | all %d BSA versions x%.2f-%.2f%s | point-facade x%.2f-%.2f | matched shift 0 x%.2f | matched reference shift x%.2f | fallback at 0..area x%.2f-%.2f (fallback = %.0f%% of BSA count) | fbnear x%.2f | housing units x%.2f%s",
  layer, threshold, fmt(bg_area_share), fmt(bsa_point_ref), ratio_headline, bsa_versions, ratio_all_versions_lo, ratio_all_versions_hi, if (direction_identified) " (area share above every version)" else " (NOT above every version)",
  ratio_point_facade_lo, ratio_point_facade_hi, ratio_matched_shift0, ratio_matched_ref, ratio_headline, ratio_fallback_bound_hi, 100 * fallback_share_of_bsa, ratio_fbnear, ratio_hu,
  if ("ratio_nearroad15" %in% names(HL) && !is.na(ratio_nearroad15)) sprintf(" | near-road excluded 15 m x%.2f (closes %.0f%% of the gap), 30 m x%.2f (%.0f%%)", ratio_nearroad15, 100 * gap_closed_nearroad15, ratio_nearroad30, 100 * gap_closed_nearroad30) else ""))

## aviation >= 55/65 dB with and without the airport / air-base block groups ------------------------------------------
AIR <- c("280890301101", "280719503031", "280470017032")
AV <- rbindlist(lapply(intersect(c("aviation_2020", "aviation_2022"), LM), function(ly) { st <- fread(inp(file.path(RD, sprintf("assign/strata_%s.csv", ly))), colClasses = list(character = c("bg", "tract")))
  rbindlist(lapply(c(55, 65), function(t) data.table(layer = ly, threshold = t, bg_area_all = sum(st[[paste0("bgshare", t)]]), bg_area_wo_airports = sum(st[!bg %in% AIR][[paste0("bgshare", t)]]),
    bsa_all = sum(st[[paste0("bsa", t)]]), bsa_wo_airports = sum(st[!bg %in% AIR][[paste0("bsa", t)]]), airport_bg_people = sum(st[bg %in% AIR, people])))) }))
if (nrow(AV)) {
AV <- merge(AV, BR[, .(layer, lo55, hi55, lo65, hi65)], by = "layer")
AV[, `:=`(ratio_all = bg_area_all / bsa_all, ratio_wo_airports = bg_area_wo_airports / bsa_wo_airports, bsa_range_lo = fifelse(threshold == 55, lo55, lo65), bsa_range_hi = fifelse(threshold == 55, hi55, hi65))][, c("lo55", "hi55", "lo65", "hi65") := NULL]
wcsv(AV, file.path(OS, "aviation_airport_bg.csv"))
for (i in seq_len(nrow(AV))) with(AV[i], lg("aviation airports %-14s >= %d dB: BG area share %s, BSA %s [BSA versions %s-%s] (x%.2f) | without block groups %s (%s people): BG area share %s, BSA %s (x%.2f)",
  layer, threshold, fmt(bg_area_all), fmt(bsa_all), fmt(bsa_range_lo), fmt(bsa_range_hi), ratio_all, paste(AIR, collapse = ", "), fmt(airport_bg_people), fmt(bg_area_wo_airports), fmt(bsa_wo_airports), ratio_wo_airports)) }

## strata for the main text: differences in people and pp, ratios only where the BSA count is >= 10 ----------
if (file.exists(STF)) { SM <- ST[layer %in% c("road_2022", "combined_2022")]
  for (t in c(55, 65)) { SM[, paste0("diff", t) := get(paste0("bgshare", t)) - get(paste0("bsa", t))][, paste0("diff_pp", t) := 100 * get(paste0("diff", t)) / people]
    SM[, paste0("ratio_shown", t) := fifelse(get(paste0("bsa", t)) >= 10, get(paste0("bgshare", t)) / get(paste0("bsa", t)), NA_real_)] }
  wcsv(SM[, .(layer, stratum, people, bsa55, bgshare55, diff55, diff_pp55, ratio_shown55, bsa65, bgshare65, diff65, diff_pp65, ratio_shown65)], file.path(OS, "table_strata_main.csv"))
  for (i in seq_len(nrow(SM))) with(SM[i], lg("strata main %-14s %-34s people %9s | >= 55 dB BG area share %8s, BSA %8s, difference %+8s (%+.2f pp of the stratum), ratio %s",
    layer, stratum, fmt(people), fmt(bgshare55), fmt(bsa55), fmt(diff55), diff_pp55, if (is.na(ratio_shown55)) "suppressed (BSA < 10)" else sprintf("x%.2f", ratio_shown55))) }

## Monte Carlo reconciliation, 10_burden.R and 11_rr_replication.R ---------------------------------------------------------------------
RM14 <- fread(inp(file.path(RD, "burden/rr_replication_mc.csv")))
rc14 <- rbindlist(lapply(c("combined_2020", "combined_2022"), function(ly) { m <- RM14[layer == ly]
  rbindlist(lapply(list(c("b", "d", "NTNEM bands / BSA point (reference shift)"), c("b", "dmix", "NTNEM bands / any BSA version"), c("c", "dmix", "Block group exact 1 dB / any BSA version"),
                        c("b", "dfac", "NTNEM bands / BSA facade")), function(k)
    rbindlist(lapply(c("HA", "HSD", "PAF_ihd"), function(q) { x <- m[[paste0(k[1], "_", q)]] / m[[paste0(k[2], "_", q)]]; x <- x[is.finite(x)]
      data.table(step = "14 (Rojas-Rueda port)", set = sub("combined", "All modes", sub("_", " ", ly)), contrast = k[3], quantity = c(HA = "Highly annoyed", HSD = "Highly sleep-disturbed", PAF_ihd = "IHD attributable fraction")[[q]],
                 med = median(x), lo = quantile(x, .025), hi = quantile(x, .975), banding = "midpoints", conversion = "Lden = LAeq + PERT(0, 3, 5); Lnight = Lden + PERT(-11, -9, -7)",
                 ihd_erf = "RR 1.08 (log-normal) per 10 dB above 53 dB Lden", exposure_draws = if (k[2] == "dmix") "BSA version and shift (19 versions)" else "none (fixed BSA version)") })))) }))
rc13 <- f4[grepl("All modes", set), .(step = "13 (reconstruction)", set = as.character(set), contrast = fifelse(input == "NTNEM bands (block group)", "NTNEM bands (within-band u) / BSA version mix", "Block group exact 1 dB / BSA version mix"),
                                    quantity = fifelse(q == "Road IHD attributable fraction", "IHD attributable fraction", as.character(q)), med, lo, hi, banding = fifelse(input == "NTNEM bands (block group)", "uniform within band", "none"),
                                    conversion = "Brink per-mode diurnal profile (road +3.3 dB), night offset drawn", ihd_erf = "van Kempen 2018 (from 53 dB Lden) or Minkin 2025 (from 45 dB), equal probability",
                                    exposure_draws = "BSA variant (point, bilinear, facade, regavg) and point ring shift")]
RC <- rbind(rc13, rc14)
wcsv(RC, file.path(OS, "burden_mc_reconciled.csv"))
for (i in seq_len(nrow(RC))) with(RC[i], lg("MC reconciled step %-22s %-14s %-48s %-26s %.2f (%.2f-%.2f) | IHD ERF: %s | exposure draws: %s", step, set, contrast, quantity, med, lo, hi, ihd_erf, exposure_draws))
end_log()
