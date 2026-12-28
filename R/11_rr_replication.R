# R port of the Rojas-Rueda (2026) burden pipeline applied to Mississippi under each assignment.
# Usage: Rscript R/11_rr_replication.R (from the repository root; see README.md for the data folders)
source(here::here("R/functions.R"))
new_log("11_rr_replication")
OD <- file.path(PRJ, "output/burden")
J <- load_blocks()
lg("blocks %s, people %s", fmt(nrow(J)), fmt(sum(J$tot)))

## 0. port of calc_burden ----------------------------------------------------------------------------------------------
DEF <- list(rr_ihd = 1.08, rr_stroke = 1.025, rr_cm = 1.04, rr_t2dm = 1.07, rr_cvd_mort = 1.05, dw_annoyance = 0.011,
            dw_sleep = 0.010, dw_ihd = 0.08, dur_ihd = 5, dw_stroke = 0.07, dur_stroke = 4, dw_cm = 0.05, dur_cm = 6,
            dw_t2dm = 0.05, dur_t2dm = 10, remaining_le = 14.5, lden_offset = 3, lnight_offset = -9, road_fraction = 1,
            counterfactual = 53)
FRAC30 <- 0.647
RATES_US <- c(ihd = 540, stroke = 179, cm = 25, t2dm = 735, cvd = 480)          # their code, per 100,000 adults 30+
OUTC <- c(ihd = "rr_ihd", stroke = "rr_stroke", cm = "rr_cm", t2dm = "rr_t2dm", cvd = "rr_cvd_mort")
# L = LAeq,24h level per row (band midpoint or exact 1 dB bin mean; NA = below 45 dB, no burden), p = people,
# total = all people (incl. below 45), rates = per 100,000 adults 30+
rr_calc <- function(L, p, total, rates, P = DEF) {
  ok <- !is.na(L); L <- L[ok]; p <- p[ok]
  lden <- L + P$lden_offset
  hafun <- function(l) { lc <- pmin(l, 75); ifelse(lc >= 45, pmax(0, 78.9270 - 3.1162 * lc + 0.0342 * lc^2), 0) }
  ha <- hafun(lden)
  ln <- pmin(lden + P$lnight_offset, 65); hsd <- ifelse(ln >= 40, pmax(0, 31.18323 - 1.47351 * ln + 0.01851 * ln^2), 0)
  n_ha <- sum(p * ha) / 100; n_hsd <- sum(p * hsd) / 100
  up <- lden > P$counterfactual; d <- lden[up] - P$counterfactual; pp <- p[up] / total
  paf <- sapply(OUTC, function(k) { num <- sum(pp * (P[[k]]^(d / 10) - 1)); if (num > 0) num / (num + 1) else 0 })
  pop30 <- total * FRAC30
  cases <- paf * rates[names(OUTC)] * pop30 / 1e5
  yld_parts <- c(ihd = cases[["ihd"]] * P$dw_ihd * P$dur_ihd, stroke = cases[["stroke"]] * P$dw_stroke * DEF$dur_stroke,
                 cm = cases[["cm"]] * P$dw_cm * DEF$dur_cm, t2dm = cases[["t2dm"]] * P$dw_t2dm * DEF$dur_t2dm,
                 ha = n_ha * P$dw_annoyance, hsd = n_hsd * P$dw_sleep)
  rf <- P$road_fraction; yld <- sum(yld_parts) * rf; yll <- cases[["cvd"]] * P$remaining_le * rf
  # attributable annoyance: %HA above its value at the counterfactual, and HA at Lden >= 55
  ha_a53 <- sum(p * pmax(ha - hafun(P$counterfactual), 0)) / 100; ha_a45 <- sum(p * pmax(ha - hafun(45), 0)) / 100
  ha_55 <- sum((p * ha)[lden >= 55]) / 100
  c(total = total, exposed45 = sum(p), HA = n_ha * rf, HSD = n_hsd * rf, setNames(paf, paste0("PAF_", names(paf))),
    setNames(cases * rf, paste0("N_", names(cases))), setNames(yld_parts * rf, paste0("YLD_", names(yld_parts))),
    YLD = yld, YLL = yll, DALY = yld + yll, HA_attr53 = ha_a53 * rf, HA_attr45 = ha_a45 * rf, HA_den55 = ha_55 * rf,
    DALY_attrHA = yld + yll - yld_parts[["ha"]] * rf + ha_a53 * P$dw_annoyance * rf)
}
MIDS <- c(47.5, 55, 65, 75, 85, 95)

## 1. national reproduction ---------------------------------------------------------------------------------------------
US_TOTAL <- 324412244
US_POP <- c(43644807, 39031553, 8817826, 2409053, 535416, 22000)   # BANDS in us_noise_hia_monte_carlo.py
nat <- rr_calc(MIDS, US_POP, US_TOTAL, RATES_US)
PUB_US <- c(HA = 12331314, HSD = 3339645, N_ihd = 11400, N_stroke = 1180, N_cm = 264, N_t2dm = 13574, N_cvd = 6330,
            YLD = 180797, YLL = 91781, DALY = 272578)
TOL_NAT <- c(HA = 1, HSD = 1, N_ihd = 50, N_stroke = 5, N_cm = 0.5, N_t2dm = 1, N_cvd = 5, YLD = 1, YLL = 1, DALY = 1)
NAT <- data.table(quantity = names(PUB_US), published = PUB_US, port = nat[names(PUB_US)])
NAT[, `:=`(diff = port - published, tol = TOL_NAT[quantity], match = abs(port - published) <= TOL_NAT[quantity])]
for (i in seq_len(nrow(NAT))) lg("NATIONAL CHECK %-9s published %12s  port %14s  diff %+10.2f  %s", NAT$quantity[i], fmt(NAT$published[i]),
                                 fmt(NAT$port[i], 2), NAT$diff[i], if (NAT$match[i]) "MATCH" else "MISMATCH")
lg("NATIONAL CHECK exposed >= 45 dB %s (paper 94.5 M); PAF IHD %.6f, CVD mortality %.6f", fmt(nat[["exposed45"]]), nat[["PAF_ihd"]], nat[["PAF_cvd"]])
stopifnot(all(NAT$match))
lg("NATIONAL CHECK passed: every quantity within rounding of Table 2 / Table S4")
flush_log()

## 2. Mississippi state row (Table S4) ------------------------------------------------------------------------------------
MS_TOTAL <- 2981835; MS_NTNEM <- c(301060, 195670, 40505, 9020, 794, 132)   # Seto & Huang 2023 Table 1
PUB_MS <- c(N_ihd = 62, N_stroke = 6, N_cm = 1, N_t2dm = 61, N_cvd = 29, HA = 66300, HSD = 17300, YLD = 960, YLL = 416, DALY = 1375, DALY_100k = 46.1)
a0 <- rr_calc(MIDS, MS_NTNEM, MS_TOTAL, RATES_US)
pop30_ms <- MS_TOTAL * FRAC30
IMPL <- sapply(names(OUTC), function(o) PUB_MS[[paste0("N_", o)]] / (a0[[paste0("PAF_", o)]] * pop30_ms / 1e5))
IMPL_LO <- sapply(names(OUTC), function(o) max(PUB_MS[[paste0("N_", o)]] - 0.5, 0) / (a0[[paste0("PAF_", o)]] * pop30_ms / 1e5))
IMPL_HI <- sapply(names(OUTC), function(o) (PUB_MS[[paste0("N_", o)]] + 0.5) / (a0[[paste0("PAF_", o)]] * pop30_ms / 1e5))
for (o in names(OUTC)) lg("MS implied rate %-6s %7.1f per 100,000 30+ (rounding range %.1f-%.1f; national %d)", o, IMPL[[o]], IMPL_LO[[o]], IMPL_HI[[o]], RATES_US[[o]])
lg("MS CVD mortality rate stated in text/S1.4 = 648; implied by Table S4 deaths (29) = %.1f (range %.1f-%.1f): %s",
   IMPL[["cvd"]], IMPL_LO[["cvd"]], IMPL_HI[["cvd"]], if (648 >= IMPL_LO[["cvd"]] && 648 <= IMPL_HI[["cvd"]]) "CONSISTENT" else "INCONSISTENT")
# tighter: deaths from YLL (YLL = deaths x 14.5; YLL rounded to 1)
cvd_from_yll <- function(y) y / DEF$remaining_le / (a0[["PAF_cvd"]] * pop30_ms / 1e5)
lg("MS CVD mortality rate implied by Table S4 YLL (416 / 14.5 = %.2f deaths) = %.1f (range %.1f-%.1f); national code rate 480; 648 %s",
   416 / 14.5, cvd_from_yll(416), cvd_from_yll(415.5), cvd_from_yll(416.5), if (648 >= cvd_from_yll(415.5) && 648 <= cvd_from_yll(416.5)) "CONSISTENT" else "INCONSISTENT")
lg("MS IHD incidence rate implied by Table S4 (62 cases) %.1f (range %.1f-%.1f) %s 648: the 648 stated as the MS CVD mortality rate fits the IHD row, not the deaths row",
   IMPL[["ihd"]], IMPL_LO[["ihd"]], IMPL_HI[["ihd"]], if (648 >= IMPL_LO[["ihd"]] && 648 <= IMPL_HI[["ihd"]]) "contains" else "does not contain")
IMPL[["cvd"]] <- cvd_from_yll(416)
RATES_R1 <- replace(RATES_US, "cvd", 648)
RATES_R2 <- IMPL
a2 <- rr_calc(MIDS, MS_NTNEM, MS_TOTAL, RATES_R2); a1 <- rr_calc(MIDS, MS_NTNEM, MS_TOTAL, RATES_R1)
MSR <- data.table(quantity = names(PUB_MS), published = PUB_MS)
MSR[, port_R2 := c(a2[c("N_ihd", "N_stroke", "N_cm", "N_t2dm", "N_cvd", "HA", "HSD", "YLD", "YLL", "DALY")], a2[["DALY"]] / MS_TOTAL * 1e5)]
MSR[, port_R1 := c(a1[c("N_ihd", "N_stroke", "N_cm", "N_t2dm", "N_cvd", "HA", "HSD", "YLD", "YLL", "DALY")], a1[["DALY"]] / MS_TOTAL * 1e5)]
MSR[, rel_diff_R2 := port_R2 / published - 1]
for (i in seq_len(nrow(MSR))) lg("MS ROW %-9s published %9s | port, implied MS rates (R2) %11s (%+.1f%%) | port, national rates + CVD 648 (R1) %11s",
                                 MSR$quantity[i], format(MSR$published[i], big.mark = ","), fmt(MSR$port_R2[i], 1), 100 * MSR$rel_diff_R2[i], fmt(MSR$port_R1[i], 1))
lg("MS ROW exposed >= 45: %.2f%% (Table S4 18.4%%); HA and HSD need no rates: HA %s vs 66.3K, HSD %s vs 17.3K", 100 * a0[["exposed45"]] / MS_TOTAL, fmt(a0[["HA"]]), fmt(a0[["HSD"]]))
MSR[, rates_note := "R2 = MS incidence rates back-calculated from Table S4 rounded cases (not published); R1 = national code rates + MS CVD mortality 648 (text)"]
wcsv(MSR, file.path(OD, "rr_replication_ms_row.csv"))
wcsv(cbind(NAT, note = "Table 2 / Table S4 national vs port of calc_burden() with the code's national bands and rates"), file.path(OD, "rr_replication_national.csv"))
flush_log()

## 3. Mississippi assignments ----------------------------------------------------------------------------------------------
# distribution builders: same code as 13_burden.R (dist_person, dist_unit_area, band_at), copied so 05 stays untouched
dist_person <- function(ly, variant = "point", shift = shname(REFSH[[ly]]), Jp = J) {
  X <- block_table(Jp, ly, shift, NULL, variant)[outside == FALSE & tot > 0]
  HA <- read_area(ly, area_file(ly, shift))[bin >= -1]
  HB <- bldg_rows(read_bldg(ly), shift, variant)[bin >= -1]
  h <- rbind(HB[GEOID20 %in% X[bsrc == "bldg", GEOID20], .(GEOID20, bin, w, l)], HA[GEOID20 %in% X[bsrc == "area_fallback", GEOID20], .(GEOID20, bin, w, l)])
  h <- h[, .(w = sum(w), l = sum(l)), by = .(GEOID20, bin)]
  h <- mrg(h, X[, .(GEOID20, tot)], "GEOID20")[, p := tot * w / sum(w), by = GEOID20]
  h[, .(L = round(fifelse(bin == -1, NA_real_, l / w), 6), p)][, .(p = sum(p)), by = L]
}
dist_unit_area <- function(ly, nch, Jp = J) {   # in-extent blocks only (as 07_assignments.R and 10_burden.R)
  HA <- read_area(ly, S0)[bin >= -1 & GEOID20 %in% Jp$GEOID20]
  inx <- mrg(HA[, .(M = sum(w)), by = GEOID20], Jp[, .(GEOID20, A)], "GEOID20", one_to_one = TRUE)[M >= 1e-3 * A, GEOID20]
  HA <- HA[GEOID20 %in% inx]; Jp <- Jp[GEOID20 %in% inx]; HA[, u := substr(GEOID20, 1, nch)]
  ua <- HA[, .(w = sum(w), l = sum(l)), by = .(u, bin)][, sh := w / sum(w), by = u]
  pu <- Jp[, .(people = sum(tot)), by = .(u = substr(GEOID20, 1, nch))]
  d <- mrg(ua, pu, "u")
  d[, .(L = round(fifelse(bin == -1, NA_real_, l / w), 6), p = people * sh)][, .(p = sum(p)), by = L]
}
BANDS <- c(45, 50, 60, 70, 80, 90, 100)
band_mid <- function(d) {   # their bands at the LAeq midpoint (90+ at 95)
  b <- findInterval(d$L + TOL, BANDS); b[b >= length(BANDS)] <- length(BANDS) - 1; b <- pmax(b, 1)
  Lb <- MIDS[b]; Lb[is.na(d$L)] <- NA_real_; data.table(L = Lb, p = d$p)[, .(p = sum(p)), by = L]
}
BM <- fread(inp(file.path(PRJ, "output/burden/burden_methods.csv")))

LAYERS <- c("combined_2020", "combined_2022")
RES <- list(); DIST <- list()
addr <- function(ly, key, label, d, family) {
  DIST[[paste(ly, key)]] <<- d; tot <- sum(d$p)
  for (rs in c("R1", "R2")) { b <- rr_calc(d$L, d$p, tot, if (rs == "R1") RATES_R1 else RATES_R2)
    RES[[length(RES) + 1]] <<- data.table(layer = ly, akey = key, assignment = label, family = family, rates = rs, t(b)) }
}
for (ly in LAYERS) {
  ref_sh <- shname(REFSH[[ly]]); HB <- read_bldg(ly)
  if (ly == "combined_2020") addr(ly, "a", "(a) NTNEM published MS row (Seto & Huang 2023), band midpoints", data.table(L = c(MIDS, NA_real_), p = c(MS_NTNEM, MS_TOTAL - sum(MS_NTNEM))), "a")
  bg <- dist_unit_area(ly, 12)
  addr(ly, "b", "(b) block-group area share, NTNEM bands at midpoints", band_mid(bg), "b")
  addr(ly, "c", "(c) block-group area share, exact 1 dB levels", bg, "c")
  bsa <- dist_person(ly, "point", ref_sh)
  addr(ly, "d", "(d) BSA point, reference shift, exact 1 dB levels", bsa, "d")
  addr(ly, "e", "(e) BSA point, reference shift, banded at midpoints", band_mid(bsa), "e")
  combos <- unique(HB[, .(shift, variant)])
  vers <- rbind(combos[shift == ref_sh & variant != "point"], combos[variant == "point" & shift != ref_sh])
  for (i in seq_len(nrow(vers))) { s <- vers$shift[i]; v <- vers$variant[i]; dv <- dist_person(ly, v, s)
    addr(ly, paste0("d:", v, ":", s), sprintf("(d) BSA %s %s, exact 1 dB levels", v, s), dv, "d version")
    addr(ly, paste0("e:", v, ":", s), sprintf("(e) BSA %s %s, banded at midpoints", v, s), band_mid(dv), "e version") }
  R <- rbindlist(RES)[layer == ly & rates == "R1"]
  # stop-checks against script 10 (same distributions => same people >= 45 dB)
  { for (pr in list(c("c", "block-group area share, 1 dB (NTNEM input, unbanded)"), c("d", "BSA point (reference shift)"), c(paste0("d:facade:", ref_sh), "BSA facade (reference shift)"))) {
      ref <- BM[layer == ly & pop == "all" & method == pr[2], exposed45]; got <- R[akey == pr[1], exposed45]
      stopifnot(length(ref) == 1, abs(got - ref) < 1e-6 * ref); lg("%s (%s) people >= 45 dB %s equals 10_burden.R", ly, pr[1], fmt(got)) } }
  lg("%s people in distribution: (c) %s, (d) %s (blocks %s); BSA versions %d", ly, fmt(R[akey == "c", total]), fmt(R[akey == "d", total]), fmt(sum(J$tot)), nrow(vers))
  for (i in seq_len(nrow(R))) with(R[i], lg("%-14s %-78s total %9s >=45 %9s | HA %8s | HSD %7s | PAF IHD %.5f str %.5f CM %.5f T2DM %.5f CVDm %.5f | IHD %6.1f deaths %5.1f | DALY %8.1f (%.1f/100k) [R1]",
    ly, assignment, fmt(total), fmt(exposed45), fmt(HA), fmt(HSD), PAF_ihd, PAF_stroke, PAF_cm, PAF_t2dm, PAF_cvd, N_ihd, N_cvd, DALY, 1e5 * DALY / total))
  flush_log()
}
B <- rbindlist(RES)
PC <- c("exposed45", "HA", "HSD", grep("^(N_|YLD|YLL|DALY|HA_)", names(B), value = TRUE))
for (k in PC) set(B, j = paste0(k, "_pp"), value = B[[k]] / B$total)        # per person: assignments with different totals compare
wcsv(B, file.path(OD, "rr_replication.csv"))

## 4. decomposition ----------------------------------------------------------------------------------------------------------
QQ <- c(exposed45 = "exposed45_pp", HA = "HA_pp", HSD = "HSD_pp", PAF_ihd = "PAF_ihd", PAF_stroke = "PAF_stroke", PAF_cm = "PAF_cm",
        PAF_t2dm = "PAF_t2dm", PAF_cvd = "PAF_cvd", DALY = "DALY_pp", HA_attr53 = "HA_attr53_pp", HA_den55 = "HA_den55_pp", DALY_attrHA = "DALY_attrHA_pp")
DEC <- list()
for (ly in LAYERS) for (rs in c("R1", "R2")) { b <- B[layer == ly & rates == rs]; g <- function(k, q) b[akey == k][[q]]
  dv <- b[family %in% c("d", "d version")]; ev <- b[family %in% c("e", "e version")]
  for (qn in names(QQ)) { q <- QQ[[qn]]
    row <- data.table(layer = ly, rates = rs, quantity = qn, b_over_d = g("b", q) / g("d", q), banding_b_over_c = g("b", q) / g("c", q), spatial_c_over_d = g("c", q) / g("d", q),
                      spatial_b_over_e = g("b", q) / g("e", q), banding_e_over_d = g("e", q) / g("d", q),
                      b_over_d_min = min(g("b", q) / dv[[q]]), b_over_d_max = max(g("b", q) / dv[[q]]),
                      spatial_c_over_d_min = min(g("c", q) / dv[[q]]), spatial_c_over_d_max = max(g("c", q) / dv[[q]]),
                      banding_e_over_d_min = min(ev[[q]] / dv[[q]]), banding_e_over_d_max = max(ev[[q]] / dv[[q]]))
    # symmetric two-factor split; versions: d and e of the same BSA version paired
    ev2 <- ev[match(sub("^e", "d", ev$akey), dv$akey)]
    row[, `:=`(banding_sym = sqrt(g("b", q) / g("c", q) * g("e", q) / g("d", q)), placement_sym = sqrt(g("c", q) / g("d", q) * g("b", q) / g("e", q)),
               interaction = (g("b", q) / g("c", q)) / (g("e", q) / g("d", q)),
               placement_sym_min = min(sqrt(g("c", q) / dv[[q]] * g("b", q) / ev2[[q]])), placement_sym_max = max(sqrt(g("c", q) / dv[[q]] * g("b", q) / ev2[[q]])),
               banding_sym_min = min(sqrt(g("b", q) / g("c", q) * ev2[[q]] / dv[[q]])), banding_sym_max = max(sqrt(g("b", q) / g("c", q) * ev2[[q]] / dv[[q]])),
               b_over_d_facade = g("b", q) / g(paste0("d:facade:", shname(REFSH[[ly]])), q),
               registration_d0_over_dref = g(paste0("d:point:", S0), q) / g("d", q))]
    if (ly == "combined_2020") row[, `:=`(a_over_d = g("a", q) / g("d", q), a_over_c = g("a", q) / g("c", q), a_over_b = g("a", q) / g("b", q),
                                          a_over_d_min = min(g("a", q) / dv[[q]]), a_over_d_max = max(g("a", q) / dv[[q]]))]
    DEC[[length(DEC) + 1]] <- row } }
DEC <- rbindlist(DEC, fill = TRUE)
stopifnot(all(abs(DEC$b_over_d - DEC$banding_b_over_c * DEC$spatial_c_over_d) < 1e-9 * DEC$b_over_d),
          all(abs(DEC$b_over_d - DEC$banding_sym * DEC$placement_sym) < 1e-9 * DEC$b_over_d))
wcsv(DEC, file.path(OD, "rr_replication_decomp.csv"))
for (i in which(DEC$rates == "R2" | !DEC$quantity == "DALY")) with(DEC[i], if (rates == "R1" || quantity == "DALY")
  lg("DECOMP %-14s %s %-10s their/BSA (b)/(d) x%.2f [BSA versions x%.2f-%.2f] = banding (b)/(c) x%.2f * spatial (c)/(d) x%.2f [x%.2f-%.2f] | other order: banding (e)/(d) x%.2f [x%.2f-%.2f], spatial (b)/(e) x%.2f%s",
     layer, rates, quantity, b_over_d, b_over_d_min, b_over_d_max, banding_b_over_c, spatial_c_over_d, spatial_c_over_d_min, spatial_c_over_d_max, banding_e_over_d, banding_e_over_d_min, banding_e_over_d_max, spatial_b_over_e,
     if (layer == "combined_2020") sprintf(" | published (a)/(d) x%.2f [x%.2f-%.2f] = (a)/(c) x%.2f * (c)/(d); data (a)/(b) x%.3f", a_over_d, a_over_d_min, a_over_d_max, a_over_c, a_over_b) else ""))
for (i in which(DEC$rates == "R2")) with(DEC[i], lg("DECOMP SYMMETRIC %-14s %-12s (b)/(d) x%.2f = banding x%.2f [x%.2f-%.2f] * placement x%.2f [x%.2f-%.2f]; interaction x%.2f; (b)/(d facade) x%.2f; registration (d shift 0)/(d reference) x%.2f",
     layer, quantity, b_over_d, banding_sym, banding_sym_min, banding_sym_max, placement_sym, placement_sym_min, placement_sym_max, interaction, b_over_d_facade, registration_d0_over_dref))

# Rojas-Rueda's Mississippi row re-expressed under each assignment (2020; R2 = implied MS rates; per person x their 2,981,835)
{ b <- B[layer == "combined_2020" & rates == "R2"]; ra <- b[akey == "a"]
  for (k in c("a", "b", "c", "d", "e")) { r <- b[akey == k]
    lg("MS ROW UNDER %-70s HA %7s (pub 66.3K) | HSD %7s (17.3K) | IHD %5.1f (62) | CVD deaths %5.1f (29) | DALY %7s (1,375) | %.1f/100k (46.1)",
       r$assignment, fmt(66300 * r$HA_pp / ra$HA_pp), fmt(17300 * r$HSD_pp / ra$HSD_pp), 62 * r$PAF_ihd / ra$PAF_ihd, 29 * r$PAF_cvd / ra$PAF_cvd,
       fmt(1375 * r$DALY_pp / ra$DALY_pp), 46.1 * r$DALY_pp / ra$DALY_pp)
    lg("MS ROW UNDER %-70s attributable HA above 53 dB Lden %7s | HA at Lden >= 55 %7s | DALY with attributable HA %7s", r$assignment,
       fmt(66300 * r$HA_attr53_pp / ra$HA_pp), fmt(66300 * r$HA_den55_pp / ra$HA_pp), fmt(1375 * r$DALY_attrHA_pp / ra$DALY_pp)) }
  dv <- b[family %in% c("d", "d version")]
  lg("MS ROW UNDER BSA exact, range over %d BSA versions: HA %s-%s | HSD %s-%s | IHD %.1f-%.1f | CVD deaths %.1f-%.1f | DALY %s-%s", nrow(dv),
     fmt(min(66300 * dv$HA_pp / ra$HA_pp)), fmt(max(66300 * dv$HA_pp / ra$HA_pp)), fmt(min(17300 * dv$HSD_pp / ra$HSD_pp)), fmt(max(17300 * dv$HSD_pp / ra$HSD_pp)),
     min(62 * dv$PAF_ihd / ra$PAF_ihd), max(62 * dv$PAF_ihd / ra$PAF_ihd), min(29 * dv$PAF_cvd / ra$PAF_cvd), max(29 * dv$PAF_cvd / ra$PAF_cvd),
     fmt(min(1375 * dv$DALY_pp / ra$DALY_pp)), fmt(max(1375 * dv$DALY_pp / ra$DALY_pp))) }
flush_log()

## 5. their Monte Carlo --------------------------------------------------------------------------------------------------------
rpert <- function(n, a, b, c) { al <- 1 + 4 * (b - a) / (c - a); be <- 1 + 4 * (c - b) / (c - a); a + rbeta(n, al, be) * (c - a) }
rlnrr <- function(n, r, lo, hi) exp(rnorm(n, log(r), (log(hi) - log(lo)) / (2 * 1.96)))
NI <- 10000
set.seed(42)   # their seed; R's generator, so draws differ from numpy's
DR <- data.table(rr_ihd = rlnrr(NI, 1.08, 1.01, 1.15), rr_stroke = rlnrr(NI, 1.025, 1.009, 1.041), rr_cm = rlnrr(NI, 1.04, 1.02, 1.07),
                 rr_cvd_mort = rlnrr(NI, 1.05, 1.02, 1.07), lden_offset = rpert(NI, 0, 3, 5), lnight_offset = rpert(NI, -11, -9, -7),
                 dw_annoyance = rpert(NI, 0.005, 0.011, 0.025), dw_sleep = rpert(NI, 0.006, 0.010, 0.07), dw_ihd = rpert(NI, 0.05, 0.08, 0.12),
                 dur_ihd = rpert(NI, 3, 5, 8), road_fraction = runif(NI, 0.6, 1.0), remaining_le = rpert(NI, 12, 14.5, 17))
P12 <- copy(names(DR))   # copy: data.table names are updated by reference when columns are added
set.seed(4213); DR[, assign_bsa := rbinom(NI, 1, 0.5)]   # 13th parameter, own seed so the 12 draws equal the 12-parameter run
MCQ <- c("HA", "HSD", "PAF_ihd", "PAF_cvd", "N_ihd", "YLD", "YLL", "DALY", "DALY_attrHA")
mc_one <- function(d, total, rates) { L <- d$L; p <- d$p
  t(sapply(seq_len(NI), function(i) { P <- DEF; for (k in P12) P[[k]] <- DR[[k]][i]
    rr_calc(L, p, total, rates, P)[MCQ] })) }
t0 <- Sys.time()
us <- mc_one(data.table(L = MIDS, p = US_POP), US_TOTAL, RATES_US)
lg("MC national (R generator, seed 42, %s draws): total DALYs median %s (2.5-97.5%% %s-%s), mean %s; published (numpy) median 245,486 (144,849-393,815), mean 252,260",
   fmt(NI), fmt(median(us[, "DALY"])), fmt(quantile(us[, "DALY"], .025)), fmt(quantile(us[, "DALY"], .975)), fmt(mean(us[, "DALY"])))
rho_us <- sapply(P12, function(k) cor(DR[[k]], us[, "DALY"], method = "spearman")^2)
lg("MC national squared Spearman (%%): %s (published S5b.4: road 32.1, DW annoy 29.8, DW sleep 13.6, Lden offset 10.7, RR CVD 8.1)", paste(sprintf("%s %.1f", P12, 100 * rho_us), collapse = "; "))
sobol1 <- function(x, y, nb = 50) { g <- if (length(unique(x)) <= 2) x else cut(x, unique(quantile(x, seq(0, 1, length.out = nb + 1))), include.lowest = TRUE)
  cm <- tapply(y, g, mean); n <- tapply(y, g, length); G <- sum(n > 0)
  max(0, sum(n * (cm - mean(y))^2) / length(y) / var(y) - (G - 1) / (length(y) - 1)) }
MC <- list(); VS <- list(); SCN <- list(); SHP <- list()
for (ly in LAYERS) { b <- B[layer == ly & rates == "R2"]; ref_sh <- shname(REFSH[[ly]])
  keys <- intersect(c("a", "b", "c", "d", "e"), b$akey); vkeys <- b[family == "d version", akey]
  out <- lapply(c(keys, vkeys), function(k) { d <- DIST[[paste(ly, k)]]; mc_one(d, sum(d$p), RATES_R2) }); names(out) <- c(keys, vkeys)
  pp <- function(k, q) out[[k]][, q] / if (grepl("^PAF", q)) 1 else b[akey == k, total]        # counts per person; PAFs as is
  M <- data.table(layer = ly, draw = seq_len(NI), DR)
  for (k in keys) for (q in MCQ) set(M, j = paste0(k, "_", q), value = pp(k, q))
  fk <- paste0("d:facade:", ref_sh); for (q in MCQ) set(M, j = paste0("dfac_", q), value = pp(fk, q))
  allv <- c("d", vkeys); set.seed(4214); vi <- sample.int(length(allv), NI, replace = TRUE)   # exposure side: one BSA version per draw
  M[, dmix_version := allv[vi]]
  for (q in MCQ) set(M, j = paste0("dmix_", q), value = vapply(seq_len(NI), function(i) pp(allv[vi[i]], q)[i], 0))
  MC[[ly]] <- M
  qs <- function(x) { u <- sum(!is.finite(x)); x <- x[is.finite(x)]   # PAF ratio undefined (0/0) where a drawn RR <= 1 gives PAF 0 on both sides
    sprintf("%.2f (%.2f-%.2f)%s", median(x), quantile(x, .025), quantile(x, .975), if (u) sprintf(" [%d draws undefined: RR <= 1]", u) else "") }
  for (q in c("HA", "HSD", "PAF_ihd", "PAF_cvd", "DALY", "DALY_attrHA")) {
    lg("MC %-14s ratio (b)/(d) %-11s median (2.5-97.5%%) %s; deterministic x%.2f%s | (b)/(d facade) %s | (b)/(d any BSA version) %s | (c)/(d any BSA version) %s", ly, q, qs(M[[paste0("b_", q)]] / M[[paste0("d_", q)]]),
       b[akey == "b"][[if (grepl("PAF", q)) q else paste0(q, "_pp")]] / b[akey == "d"][[if (grepl("PAF", q)) q else paste0(q, "_pp")]],
       if ("a" %in% keys) sprintf(" | (a)/(d) %s", qs(M[[paste0("a_", q)]] / M[[paste0("d_", q)]])) else "",
       qs(M[[paste0("b_", q)]] / M[[paste0("dfac_", q)]]), qs(M[[paste0("b_", q)]] / M[[paste0("dmix_", q)]]), qs(M[[paste0("c_", q)]] / M[[paste0("dmix_", q)]])) }
  # variance shares (kept for the record): each assignment alone (12 parameters), the log ratio, and assignment as a 13th parameter
  Y13 <- ifelse(M$assign_bsa == 1, M$d_DALY, M$b_DALY)
  ys <- list(`DALY (b)` = M$b_DALY, `DALY (d)` = M$d_DALY, `log ratio (b)/(d)` = log(M$b_DALY / M$d_DALY), `DALY, 13 parameters` = Y13)
  for (yn in names(ys)) { y <- ys[[yn]]; pars <- if (yn == "DALY, 13 parameters") c(P12, "assign_bsa") else P12
    VS[[length(VS) + 1]] <- data.table(layer = ly, outcome = yn, parameter = pars,
      spearman2 = sapply(pars, function(k) { r <- suppressWarnings(cor(M[[k]], y, method = "spearman")); if (is.na(r)) 0 else r^2 }),
      sobol_first = sapply(pars, function(k) sobol1(M[[k]], y))) }
  V <- rbindlist(VS)[layer == ly]
  for (yn in names(ys)) { v <- V[outcome == yn][order(-spearman2)]
    lg("MC %-14s variance shares, %-20s squared Spearman %%: %s | sum %.1f", ly, yn, paste(sprintf("%s %.1f", v$parameter, 100 * v$spearman2), collapse = "; "), 100 * sum(v$spearman2)) }
  # share of DALY variance a two-rule mixture would take, exactly, as a function of the probability p of the BSA rule
  for (alt in c("d", "dfac", "dmix")) { yb <- M$b_DALY; yd <- M[[paste0(alt, "_DALY")]]
    for (pr in seq(0.1, 0.9, 0.1)) { vb <- pr * (1 - pr) * (mean(yb) - mean(yd))^2
      SHP[[length(SHP) + 1]] <- data.table(layer = ly, rule_b = "(b) block-group bands", rule_bsa = c(d = "(d) BSA point", dfac = "(d) BSA facade", dmix = "(d) any BSA version")[[alt]],
        p_bsa = pr, share_first_order = vb / (vb + pr * var(yd) + (1 - pr) * var(yb))) } }
  sh <- rbindlist(SHP)[layer == ly]
  lg("MC %-14s share of per-person DALY variance from a (b) vs BSA mixture, exact, p = 0.1 / 0.5 / 0.9: point %.1f%% / %.1f%% / %.1f%%; facade %.1f%% / %.1f%% / %.1f%%; any BSA version %.1f%% / %.1f%% / %.1f%%", ly,
     100 * sh[rule_bsa == "(d) BSA point" & abs(p_bsa - 0.1) < 1e-9, share_first_order], 100 * sh[rule_bsa == "(d) BSA point" & abs(p_bsa - 0.5) < 1e-9, share_first_order], 100 * sh[rule_bsa == "(d) BSA point" & abs(p_bsa - 0.9) < 1e-9, share_first_order],
     100 * sh[rule_bsa == "(d) BSA facade" & abs(p_bsa - 0.1) < 1e-9, share_first_order], 100 * sh[rule_bsa == "(d) BSA facade" & abs(p_bsa - 0.5) < 1e-9, share_first_order], 100 * sh[rule_bsa == "(d) BSA facade" & abs(p_bsa - 0.9) < 1e-9, share_first_order],
     100 * sh[rule_bsa == "(d) any BSA version" & abs(p_bsa - 0.1) < 1e-9, share_first_order], 100 * sh[rule_bsa == "(d) any BSA version" & abs(p_bsa - 0.5) < 1e-9, share_first_order], 100 * sh[rule_bsa == "(d) any BSA version" & abs(p_bsa - 0.9) < 1e-9, share_first_order])
  # scenario table (their Mississippi row scale; 2020 only, where row (a) exists): deterministic DALYs per rule and the
  # 12-parameter 95% interval of the same rule (draws scaled by the deterministic per-person DALY of row (a))
  if ("a" %in% keys) { ra <- b[akey == "a"]; sc <- function(x) 1375 * x / ra$DALY_pp
    rules <- list(a = "(a) Published Mississippi row (NTNEM input)", b = "(b) Block-group area share, NTNEM bands", c = "(c) Block-group area share, exact 1 dB",
                  e = "(e) BSA point, NTNEM bands", d = "(d) BSA point, exact 1 dB", dfac = "(d) BSA facade, exact 1 dB", dmix = "(d) any BSA version, exact 1 dB")
    for (k in names(rules)) { det <- if (k == "dmix") NA_real_ else if (k == "dfac") b[akey == fk, DALY_pp] else b[akey == k, DALY_pp]
      deta <- if (k == "dmix") NA_real_ else if (k == "dfac") b[akey == fk, DALY_attrHA_pp] else b[akey == k, DALY_attrHA_pp]
      y <- M[[paste0(k, "_DALY")]]; ya <- M[[paste0(k, "_DALY_attrHA")]]
      SCN[[length(SCN) + 1]] <- data.table(layer = ly, rule_key = k, rule = rules[[k]], daly = sc(det), mc_median = sc(median(y)), mc_lo = sc(quantile(y, .025)), mc_hi = sc(quantile(y, .975)),
        daly_attrHA = sc(deta), mc_attrHA_lo = sc(quantile(ya, .025)), mc_attrHA_hi = sc(quantile(ya, .975))) }
    dv <- b[family %in% c("d", "d version")]; ev <- b[family %in% c("e", "e version")]
    det_all <- sc(c(b[akey %in% c("a", "b", "c"), DALY_pp], dv$DALY_pp, ev$DALY_pp))
    SCN[[length(SCN) + 1]] <- data.table(layer = ly, rule_key = "range", rule = sprintf("Range across assignment rules ((a), (b), (c), %d BSA versions exact and banded)", nrow(dv)),
      daly = NA_real_, mc_median = NA_real_, mc_lo = min(det_all), mc_hi = max(det_all), daly_attrHA = NA_real_, mc_attrHA_lo = NA_real_, mc_attrHA_hi = NA_real_)
    s2 <- rbindlist(SCN)[layer == ly]
    for (i in seq_len(nrow(s2))) with(s2[i], lg("SCENARIO %-14s %-80s DALYs %s | 12-parameter MC median %s (95%% %s-%s)", ly, rule, if (is.na(daly)) "-" else fmt(daly), if (is.na(mc_median)) "-" else fmt(mc_median), fmt(mc_lo), fmt(mc_hi)))
  }
  flush_log()
}
lg("MC runtime %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins")))
MC <- rbindlist(MC, fill = TRUE); wcsv(MC, file.path(OD, "rr_replication_mc.csv"))
wcsv(rbindlist(VS), file.path(OD, "rr_replication_mc_variance.csv"))
wcsv(rbindlist(SCN), file.path(OD, "rr_replication_scenarios.csv")); wcsv(rbindlist(SHP), file.path(OD, "rr_replication_share_by_p.csv"))

## 6. their 50-60 dB band caveat ----------------------------------------------------------------------------------------------
BC <- list()
for (ly in LAYERS) for (k in c("c", "d")) { d <- DIST[[paste(ly, k)]][!is.na(L) & L >= 50 & L < 60]; tot <- sum(DIST[[paste(ly, k)]]$p)
  for (o in c("ihd", "cvd")) { rr <- DEF[[OUTC[[o]]]]
    ex_exact <- sum(d$p * pmax(rr^((d$L + 3 - 53) / 10) - 1, 0)); ex_mid <- sum(d$p) * (rr^((55 + 3 - 53) / 10) - 1)
    # whole-PAF effect of banding only this band: other bands kept exact
    dd <- copy(DIST[[paste(ly, k)]]); dd[!is.na(L) & L >= 50 & L < 60, L := 55]
    full_exact <- rr_calc(DIST[[paste(ly, k)]]$L, DIST[[paste(ly, k)]]$p, tot, RATES_R2); full_b <- rr_calc(dd$L, dd$p, tot, RATES_R2)
    BC[[length(BC) + 1]] <- data.table(layer = ly, distribution = k, outcome = o, people_50_60 = sum(d$p), mean_laeq_in_band = sum(d$p * d$L) / sum(d$p),
      share_below_53_lden = sum(d$p[d$L + 3 <= 53]) / sum(d$p), excess_exact = ex_exact, excess_midpoint = ex_mid, band_overestimate = ex_mid / ex_exact - 1,
      paf_overestimate = full_b[[paste0("PAF_", o)]] / full_exact[[paste0("PAF_", o)]] - 1, daly_change = full_b[["DALY"]] / full_exact[["DALY"]] - 1) } }
BC <- rbindlist(BC); wcsv(BC, file.path(OD, "rr_replication_band5060.csv"))
for (i in seq_len(nrow(BC))) with(BC[i], lg("BAND 50-60 %-14s %s %-3s people %s, mean LAeq %.2f dB (Lden %.2f), share at Lden <= 53: %.1f%% | band excess risk at midpoint / exact = x%.2f (overestimate %+.0f%%; their text: 10-15%%) | whole PAF %+.1f%% | total DALYs %+.2f%%",
  layer, c(c = "BG area exact", d = "BSA exact")[distribution], outcome, fmt(people_50_60), mean_laeq_in_band, mean_laeq_in_band + 3, 100 * share_below_53_lden, 1 + band_overestimate, 100 * band_overestimate, 100 * paf_overestimate, 100 * daly_change))

## 7. counterfactual and Lden offset -------------------------------------------------------------------------------
CF <- list()
for (ly in LAYERS) { ref_sh <- shname(REFSH[[ly]]); dd <- list(b = DIST[[paste(ly, "b")]], c = DIST[[paste(ly, "c")]], d = DIST[[paste(ly, "d")]], dfac = DIST[[paste(ly, paste0("d:facade:", ref_sh))]])
  for (cf in 45:58) for (off in c(0, 1, 2, 3, 4, 5, 6.4)) { P <- DEF; P$counterfactual <- cf; P$lden_offset <- off
    v <- sapply(dd, function(d) rr_calc(d$L, d$p, sum(d$p), RATES_R2, P)[["PAF_ihd"]])
    CF[[length(CF) + 1]] <- data.table(layer = ly, counterfactual_lden = cf, lden_offset = off, paf_b = v[["b"]], paf_c = v[["c"]], paf_d = v[["d"]], paf_dfac = v[["dfac"]],
                                       b_over_d = v[["b"]] / v[["d"]], c_over_d = v[["c"]] / v[["d"]], b_over_dfac = v[["b"]] / v[["dfac"]]) } }
CF <- rbindlist(CF); wcsv(CF, file.path(OD, "rr_replication_cf_offset.csv"))
for (ly in LAYERS) for (off in c(0, 3, 6.4)) { x <- CF[layer == ly & lden_offset == off]
  lg("CF CURVE %-14s offset +%.1f: IHD PAF (b)/(d) by counterfactual 45/48/50/53/55/58 dB Lden x%.2f/%.2f/%.2f/%.2f/%.2f/%.2f | (c)/(d) x%.2f/%.2f/%.2f/%.2f/%.2f/%.2f | (b)/(d facade) x%.2f/%.2f/%.2f/%.2f/%.2f/%.2f", ly, off,
     x[counterfactual_lden == 45, b_over_d], x[counterfactual_lden == 48, b_over_d], x[counterfactual_lden == 50, b_over_d], x[counterfactual_lden == 53, b_over_d], x[counterfactual_lden == 55, b_over_d], x[counterfactual_lden == 58, b_over_d],
     x[counterfactual_lden == 45, c_over_d], x[counterfactual_lden == 48, c_over_d], x[counterfactual_lden == 50, c_over_d], x[counterfactual_lden == 53, c_over_d], x[counterfactual_lden == 55, c_over_d], x[counterfactual_lden == 58, c_over_d],
     x[counterfactual_lden == 45, b_over_dfac], x[counterfactual_lden == 48, b_over_dfac], x[counterfactual_lden == 50, b_over_dfac], x[counterfactual_lden == 53, b_over_dfac], x[counterfactual_lden == 55, b_over_dfac], x[counterfactual_lden == 58, b_over_dfac]) }

## 8. YLD / YLL split by outcome ---------------------------------------------------------------------------------
YS <- B[rates == "R2" & (akey %in% c("a", "b", "c", "d", "e") | akey == paste0("d:facade:", vapply(layer, function(l) shname(REFSH[[l]]), "")))]
YS <- YS[, c("layer", "akey", "assignment", "total", grep("^(YLD|YLL|DALY)", names(YS), value = TRUE)), with = FALSE]
YS <- YS[, c("layer", "akey", "assignment", grep("_pp$", names(YS), value = TRUE)), with = FALSE]
wcsv(YS, file.path(OD, "rr_replication_yld_yll.csv"))
for (i in seq_len(nrow(YS))) with(YS[i], lg("YLD/YLL %-14s %-60s per 100,000: YLD HA %.1f, HSD %.1f, IHD %.2f, stroke %.2f, CM %.2f, T2DM %.2f | YLL %.1f | DALY %.1f (attributable-HA DALY %.1f)",
  layer, assignment, 1e5 * YLD_ha_pp, 1e5 * YLD_hsd_pp, 1e5 * YLD_ihd_pp, 1e5 * YLD_stroke_pp, 1e5 * YLD_cm_pp, 1e5 * YLD_t2dm_pp, 1e5 * YLL_pp, 1e5 * DALY_pp, 1e5 * DALY_attrHA_pp))
end_log()
