# Tables 1-5 and S1-S18 as CSV in results/tables/, and the full-precision values quoted in the text in results/values/.
# Usage: Rscript R/14_tables.R (from the repository root; see README.md for the data folders)
suppressMessages({ library(data.table); library(here) })
P <- here(); R <- file.path(P, "output"); RES <- file.path(P, "results"); for (d in c("tables", "values")) dir.create(file.path(RES, d), FALSE, TRUE)
lg <- function(...) message(sprintf(...))
rd <- function(f) fread(file.path(R, f))
fmt_n <- function(x) ifelse(is.na(x), "", formatC(x, format = "d", big.mark = ","))
fmt_f <- function(x, d = 2) ifelse(is.na(x), "", formatC(x, format = "f", digits = d))
# results/tables/Table_1.csv ... Table_5.csv and Table_S01.csv ... Table_S18.csv
tab_path <- function(name) file.path(RES, "tables", if (grepl("^Table_S", name)) sprintf("Table_S%02d.csv", as.integer(sub("Table_S", "", name))) else paste0(name, ".csv"))
# writes the table as CSV (".panel" becomes a first column "panel"; NA written as empty); caption and notes document the table
write_table <- function(dt, name, od, caption, notes = character(), align = NULL) {
  dt <- copy(as.data.table(dt)); has_panel <- ".panel" %in% names(dt)
  pan <- if (has_panel) dt$.panel else rep("", nrow(dt)); if (has_panel) dt[, .panel := NULL]
  for (j in seq_len(ncol(dt))) { v <- as.character(dt[[j]]); v[is.na(v)] <- ""; set(dt, j = j, value = v) }
  fwrite(cbind(if (has_panel) data.table(panel = pan), dt), tab_path(name))
}
OD <- NULL
LAB <- c(road = "Road", rail = "Rail", aviation = "Aviation", combined = "All modes")
lab <- function(l) { s <- strsplit(l, "_")[[1]]; paste(LAB[s[1]], s[2]) }
pct <- function(x, d = 1) formatC(x, format = "f", digits = d)
rng <- function(lo, hi, d = 2) sprintf("%s to %s", fmt_f(lo, d), fmt_f(hi, d))
ORDER <- c("road_2022", "rail_2022", "aviation_2022", "combined_2022", "road_2020", "rail_2020", "aviation_2020", "combined_2020")

# ---- Table 1: registration
reg <- rd("summary/table_registration.csv"); v <- rd("summary/bsa_versions.csv")
p <- v[variant == "point"]; ref <- p[is_rs == TRUE, .(layer, ref55 = n55)]
sh <- merge(p[is_rs == FALSE], ref, by = "layer")[, .(lo = min(n55 / ref55), hi = max(n55 / ref55), n = .N), by = layer]
for (ly in c("road_2022", "combined_2022")) { a <- fread(file.path(R, sprintf("assign/assign_%s.csv", ly)))     # second source: 07_assignments.R assign file
  a <- a[pop == "all" & variant == "point" & unit == "person" & weight == "bw" & summary == "distribution" & floor == "none"]
  for (k in seq_len(nrow(p[layer == ly]))) { q <- p[layer == ly][k]; stopifnot(abs(a[shift == q$shift, n55] - q$n55) < 1e-6) } }
nsh <- sh[layer %in% ORDER, .(n = n[1]), by = .(av = grepl("aviation", layer))]
t1 <- merge(reg, sh, by = "layer")[layer %in% ORDER][order(match(layer, ORDER))]
ci <- function(e, l, h) ifelse(is.na(e), "None (no line source)", sprintf("%+.1f (%+.1f, %+.1f)", e, l, h))
T1 <- t1[, .(Layer = vapply(layer, lab, ""), `East offset, m (95% CI)` = ci(dx, dx_lo, dx_hi), `North offset, m (95% CI)` = ci(dy, dy_lo, dy_hi),
             `Reference shift, m (east, north)` = sprintf("(%+.1f, %+.1f)", ref_dx, ref_dy),
             `Other shifts: BSA count at or above 55 dB / count at reference shift` = rng(lo, hi))]
write_table(T1, "Table_1", OD, "Registration of the BTS raster layers against TIGER/Line roads and rails, and its effect on the BSA count at or above 55 dB LAeq,24h.",
  c(sprintf("Offsets are the displacement of the modelled noise peak from the TIGER/Line centre line, from cross-section profiles (95%% CI from bootstrap resamples of lines, R/04_registration.R). The reference shift rounds the offset to 2.5 m on each axis whose CI excludes 0. Aviation has no line source to register, so its reference shift is 0."),
    sprintf("Last column: range over the other point-sampled shifts (%d; %d for aviation). These are shift 0, the earlier offset from an interstate check and eight ring shifts of 15 and 30 m around the reference shift. All modes is the BTS combined road, rail and aviation layer.", nsh[av == FALSE, n], nsh[av == TRUE, n])),
  align = c("l", "r", "r", "r", "r"))
lg("Table 1: %d rows", nrow(T1))

# ---- Table 2: specification curve at >= 55 dB
sc <- rd("summary/specification_curve_55.csv")[group == "published use"]
t2 <- sc[, .(n = .N, inside = sum(in_noise_floor), med = median(pp55), lo = min(pp55), hi = max(pp55), b = b55[1], blo = lo55[1], bhi = hi55[1]), by = layer]
stopifnot(t2[layer == "road_2022", inside] == 1, t2[layer == "rail_2022", inside] == 3)                          # 06 log lines 69-70
fac2 <- v[variant == "facade" & is_rs == TRUE, .(layer, fac55 = n55)]
NT2 <- unique(fread(file.path(R, "assign/assign_road_2022.csv"))[pop == "all", people_total]); stopifnot(length(NT2) == 1)
t2 <- merge(t2, fac2, by = "layer")[, med_fac := med + 100 * (b - fac55) / NT2]
t2 <- t2[order(match(layer, ORDER))]
T2 <- t2[, .(Layer = vapply(layer, lab, ""), `BSA count (range over versions)` = sprintf("%s (%s to %s)", fmt_n(round(b)), fmt_n(round(blo)), fmt_n(round(bhi))),
             Specifications = n, `Inside BSA range` = inside, `Median difference from BSA point, pp` = sprintf("%+.2f", med), `Median difference from BSA facade, pp` = sprintf("%+.2f", med_fac), `Difference range (point), pp` = sprintf("%+.2f to %+.2f", lo, hi))]
write_table(T2, "Table_2", OD, "Published-use exposure-assignment specifications compared with BSA: residents counted at or above 55 dB LAeq,24h.",
  c("Specifications cross spatial unit (block, block group, tract, county), weighting (area, people even within block) and method. Methods are the NTNEM share at or above the threshold, the tract arithmetic mean of mapped cells (Letellier et al., 2023) and the county mean level (Tong et al., 2023), computed here as the arithmetic mean of mapped cells. Two more are a block-group value, the unit of Ardakani et al. (2026), computed here as the arithmetic mean of mapped cells with a 45 dB floor (our choice), and a tract people-weighted energy mean with a censored floor. Map as published (no registration shift), all residents.",
    "Difference: specification minus BSA (point or facade sampling, reference shift), in percentage points (pp) of Mississippi residents; BSA point and facade bracket the building-based counts. Inside BSA range: the specification's count lies within the range over BSA versions."),
  align = c("l", "r", "r", "r", "r", "r", "r"))
lg("Table 2: %d rows", nrow(T2))

# ---- Table 3: Rojas-Rueda 2026 pipeline, Mississippi row under each assignment (R2 = implied MS rates)
rr <- rd("burden/rr_replication.csv")[layer == "combined_2020" & rates == "R2"]
ra <- rr[akey == "a"]
row3 <- function(r) data.table(HA = 66300 * r$HA_pp / ra$HA_pp, HSD = 17300 * r$HSD_pp / ra$HSD_pp, IHD = 62 * r$PAF_ihd / ra$PAF_ihd,
                               CVD = 29 * r$PAF_cvd / ra$PAF_cvd, DALY = 1375 * r$DALY_pp / ra$DALY_pp, D100 = 46.1 * r$DALY_pp / ra$DALY_pp)
NAMES <- c(a = "(a) Published Mississippi row (NTNEM input, band midpoints)", b = "(b) Block-group area share, NTNEM bands at midpoints",
           c = "(c) Block-group area share, exact 1 dB levels", d = "(d) BSA point, exact 1 dB levels", e = "(e) BSA point, NTNEM bands at midpoints")
t3 <- rbindlist(lapply(names(NAMES), function(k) cbind(Assignment = NAMES[[k]], row3(rr[akey == k]))))
fk3 <- grep("^d:facade:", rr$akey, value = TRUE); stopifnot(length(fk3) == 1)
t3 <- rbind(t3, cbind(Assignment = "(d) BSA facade, exact 1 dB levels", row3(rr[akey == fk3])))
scn <- rd("burden/rr_replication_scenarios.csv")[layer == "combined_2020"]                                       # second source: 11_rr_replication.R scenario file
stopifnot(abs(t3$DALY[4] - scn[rule_key == "d", daly]) < 1e-6, abs(t3$DALY[2] - scn[rule_key == "b", daly]) < 1e-6, abs(t3$DALY[6] - scn[rule_key == "dfac", daly]) < 1e-6)
dv <- rr[family %in% c("d", "d version")]; dvr <- row3(dv)
T3 <- t3[, .(Assignment, `Highly annoyed residents` = fmt_n(round(HA)), `Highly sleep-disturbed residents` = fmt_n(round(HSD)), `IHD cases` = fmt_f(IHD, 1),
             `CVD deaths` = fmt_f(CVD, 1), DALYs = fmt_n(round(DALY)), `DALYs per 100,000` = fmt_f(D100, 1))]
T3 <- rbind(T3, data.table(Assignment = sprintf("(d) range over %d BSA versions", nrow(dv)),
  `Highly annoyed residents` = sprintf("%s to %s", fmt_n(round(min(dvr$HA))), fmt_n(round(max(dvr$HA)))),
  `Highly sleep-disturbed residents` = sprintf("%s to %s", fmt_n(round(min(dvr$HSD))), fmt_n(round(max(dvr$HSD)))),
  `IHD cases` = sprintf("%.1f to %.1f", min(dvr$IHD), max(dvr$IHD)), `CVD deaths` = sprintf("%.1f to %.1f", min(dvr$CVD), max(dvr$CVD)),
  DALYs = sprintf("%s to %s", fmt_n(round(min(dvr$DALY))), fmt_n(round(max(dvr$DALY)))),
  `DALYs per 100,000` = sprintf("%.1f to %.1f", min(dvr$D100), max(dvr$D100))))
write_table(T3, "Table_3", OD, "The Rojas-Rueda (2026) burden pipeline applied to Mississippi under five exposure assignments, BTS all modes 2020.",
  c("Rows (d): BSA point and BSA facade sampling bracket the building-based assignments (point, upper ratio; facade, lower ratio). Row (a) is the published Mississippi row (Rojas-Rueda, 2026, Table S4). Rows (b) to (e) are our assignments run through an R port of the published code. They are expressed per resident and scaled to the published row, so they differ from (a) only through the exposure distribution. The port reproduced the published national totals within rounding.",
    paste0("Mississippi incidence and mortality rates are not published, so rows use the rates implied by the published row (printed by R/11_rr_replication.R).",
   " Counts of people with high annoyance or high sleep disturbance do not depend on rates. IHD, ischemic heart disease; CVD, cardiovascular disease; DALYs, disability-adjusted life years.")),
  align = c("l", "r", "r", "r", "r", "r", "r"))
lg("Table 3: %d rows", nrow(T3))

# ---- Table 4: headline ratios with ranges
hl <- rd("summary/headline_ratios.csv")[order(match(layer, ORDER), threshold)]
stopifnot(all(abs(hl$ratio_headline - hl$bg_area_share / hl$bsa_point_ref) < 1e-9))
T4 <- hl[, .(.panel = vapply(layer, lab, ""), `Threshold (dB)` = threshold, `Block-group area share` = fmt_n(round(bg_area_share)), `BSA (point, reference shift)` = fmt_n(round(bsa_point_ref)),
             `Ratio, BSA facade to point (headline range)` = rng(ratio_point_facade_lo, ratio_point_facade_hi), `Ratio, BSA point` = fmt_f(ratio_headline),
             `Range over all BSA versions` = rng(ratio_all_versions_lo, ratio_all_versions_hi),
             `Both at shift 0` = fmt_f(ratio_matched_shift0), `Both at reference shift` = fmt_f(ratio_matched_ref),
             `Area share above every BSA version` = ifelse(direction_identified, "Yes", "No"))]
nv <- unique(hl$bsa_versions)
write_table(T4, "Table_4", OD, "Block-group area share divided by BSA: residents counted at or above each threshold, with the range over BSA versions and at matched registration shifts.",
  c(sprintf("Headline range: block-group area share on the map as published (shift 0) divided by BSA facade and by BSA point sampling, both at the reference shift. Range over all BSA versions: the same numerator divided by each of the %s BSA versions (building variants at the reference shift, point sampling at shift 0, the earlier offset and eight ring shifts). The nearest-building fallback version can give a larger ratio than point sampling (Table S10).", paste(nv, collapse = "/")),
    "Matched shifts: both counts on the map as published (shift 0), or both on the map moved by the reference shift. Last column: Yes where the area-share count exceeds the largest BSA version, so the sign of the difference does not depend on the BSA version."),
  align = c("r", "r", "r", "r", "r", "r", "r", "r", "r"))
lg("Table 4: %d rows; direction not identified in %d rows: %s", nrow(T4), sum(!hl$direction_identified), paste(hl[direction_identified == FALSE, sprintf("%s >= %d", layer, threshold)], collapse = ", "))

# ---- Table 5: strata, main text: differences in people and percentage points; ratios only where BSA >= 10
sm <- rd("summary/table_strata_main.csv")
sm <- sm[order(match(layer, ORDER), !grepl("^RUCA", stratum), stratum)]
n_empty <- sm[people == 0, .N]; stopifnot(all(sm[people == 0, grepl(" NA$", stratum)]))   # strata with no residents (RUCA or decile missing)
lg("Table 5: %d empty strata left out (no resident lacks a RUCA code or density decile)", n_empty)
sm <- sm[people > 0]
stl <- function(s) { s <- sub("^RUCA [0-9] ([a-z ]+) \\(RUCA ([0-9]+)-([0-9]+)\\)$", "\\1 (RUCA \\2 to \\3)", s); s <- sub("^RUCA [0-9] rural \\(RUCA 10\\)$", "rural (RUCA 10)", s)
  s <- sub("^density decile 0?([0-9]+)$", "density decile \\1", s); paste0(toupper(substr(s, 1, 1)), substring(s, 2)) }
T5 <- sm[, .(.panel = vapply(layer, lab, ""), Stratum = stl(stratum), Residents = fmt_n(people),
             `Difference at 55 dB (pp)` = sprintf("%s (%+.2f)", fmt_n(round(diff55)), diff_pp55), `Ratio, 55 dB` = fmt_f(ratio_shown55),
             `Difference at 65 dB (pp)` = sprintf("%s (%+.2f)", fmt_n(round(diff65)), diff_pp65), `Ratio, 65 dB` = fmt_f(ratio_shown65))]
write_table(T5, "Table_5", OD, "Difference between block-group area share and BSA by stratum: residents counted at or above 55 and 65 dB LAeq,24h, BTS 2022 road and all-modes layers.",
  c("Difference: residents counted at or above the threshold by block-group area share minus residents counted by BSA (point sampling, reference shift), and in parentheses the difference in percentage points (pp) of the stratum's residents. Ratio: area share divided by BSA, left empty where BSA counts fewer than 10 residents in the stratum.",
    "RUCA 2020 primary codes of the tract grouped as metropolitan (1 to 3), micropolitan (4 to 6), small town (7 to 9) and rural (10). Density deciles: block-group population density, decile 1 the least dense. Every resident has a RUCA code and a density decile."),
  align = c("l", "r", "r", "r", "r", "r"))
lg("Table 5: %d rows", nrow(T5))

# ---- Tables S1, S2: counts by method
cs <- rd("summary/table_counts_selected.csv")[pop == "all"]
av20 <- fread(file.path(R, "assign/assign_aviation_2020.csv"))[pop == "all" & variant == "point" & unit == "block_group" & weight == "area" & summary == "share"]
av20 <- unique(av20$people_valued); stopifnot(length(av20) == 1)
for (yr in c("2022", "2020")) {
  x <- cs[grepl(yr, layer)][order(match(layer, ORDER))]
  cell <- function(n, r) ifelse(is.na(n), "", sprintf("%s (%s)", fmt_n(round(n)), fmt_f(r, 2)))
  TS <- x[, .(.panel = vapply(layer, lab, ""), Method = sub(" (Ardakani 2026-type)", " (Ardakani 2026 unit)", label, fixed = TRUE), `At or above 45 dB` = cell(n45, x45), `At or above 55 dB` = cell(n55, x55), `At or above 65 dB` = cell(n65, x65),
              `Residents unvalued (%)` = if ("pct_unvalued" %in% names(x)) fmt_f(pct_unvalued, 1) else "")]
  b <- x[grepl("^BSA", label)]
  TS[grepl("^BSA", Method), `:=`(`At or above 45 dB` = sprintf("%s [%s to %s]", fmt_n(round(b$n45)), fmt_n(round(b$bsa_lo45)), fmt_n(round(b$bsa_hi45))),
                                 `At or above 55 dB` = sprintf("%s [%s to %s]", fmt_n(round(b$n55)), fmt_n(round(b$bsa_lo55)), fmt_n(round(b$bsa_hi55))),
                                 `At or above 65 dB` = sprintf("%s [%s to %s]", fmt_n(round(b$n65)), fmt_n(round(b$bsa_lo65)), fmt_n(round(b$bsa_hi65))))]
  nm <- if (yr == "2022") "Table_S1" else "Table_S2"
  write_table(TS, nm, OD, sprintf("Mississippi residents counted at or above 45, 55 and 65 dB LAeq,24h by exposure-assignment method, BTS %s layers.", yr),
    c("Cells: residents counted (count divided by the BSA count). BSA rows: BSA point sampling at the reference shift [range over BSA versions]. All other rows, people even within block included: map as published (shift 0).",
      "Residents unvalued: residents whose unit has no value under the method (censored-normal floor where the county fit is not identified). Counts are left empty where more than 10% of residents are unvalued.",
      paste0("Mean-based methods give every resident of a unit the unit value.", if (yr == "2020") sprintf(" Aviation 2020 uses the %s residents inside the 2020 aviation extent.", fmt_n(round(av20))) else "")),
    align = c("l", "r", "r", "r", "r"))
  lg("%s: %d rows", nm, nrow(TS)) }

# ---- Table S3: NTNEM replication
nb <- rd("burden/ntnem_bands.csv")
ms_tot <- unique(fread(file.path(R, "assign/assign_combined_2020.csv"))[pop == "all" & variant == "point" & unit == "block_group" & weight == "area" & summary == "share", people_total]); stopifnot(length(ms_tot) == 1)
TS3 <- nb[, .(`Band (dB LAeq,24h)` = sub("^total >= 45$", "Total at or above 45", gsub("-", " to ", band)), `Published NTNEM` = fmt_n(published), `This study` = fmt_n(round(ours)), `Ratio (this study / published)` = fmt_f(ratio, 3),
              `Share of residents, this study (%)` = fmt_f(pct_ours, 2), `Share of residents, published (%)` = fmt_f(pct_published, 2))]
write_table(TS3, "Table_S3", OD, "Replication of the NTNEM Mississippi row with block-group area share, BTS all modes 2020.",
  c(sprintf("Published: Seto and Huang (2023), Table 1, with ACS 2016 to 2020 people (2,981,835). This study: 2020 PL 94-171 block counts summed to block groups (%s), area share from exact 30 m cell coverage.", fmt_n(round(ms_tot)))),
  align = c("l", "r", "r", "r", "r", "r"))

# ---- Table S4: strata by RUCA (ratios only where BSA >= 10)
st <- rd("assign/strata_summary.csv")[grepl("RUCA [1-4]", stratum) & layer %in% ORDER[1:4]]
st <- st[order(match(layer, ORDER), stratum)]
rs10 <- function(r, b) fmt_f(ifelse(b >= 10, r, NA_real_))
TS4 <- st[, .(.panel = vapply(layer, lab, ""), `RUCA class` = { z <- sub("^RUCA [0-9] ", "", stratum); z <- gsub("([0-9])-([0-9])", "\\1 to \\2", z); paste0(toupper(substr(z, 1, 1)), substring(z, 2)) }, Residents = fmt_n(people),
              `At or above 45 dB` = rs10(ratio45, bsa45), `At or above 55 dB` = rs10(ratio55, bsa55), `At or above 65 dB` = rs10(ratio65, bsa65))]
write_table(TS4, "Table_S4", OD, "Block-group area share divided by BSA by rural-urban commuting area (RUCA) class of the tract, BTS 2022 layers.",
  c("RUCA 2020 primary codes grouped as metropolitan (1 to 3), micropolitan (4 to 6), small town (7 to 9) and rural (10). Empty cells: BSA counts fewer than 10 residents at that threshold in the class (differences in residents are in Table 5)."),
  align = c("l", "r", "r", "r", "r"))

# ---- Table S5: eta2 between units, with omega2
e <- rd("summary/F2_eta2.csv")[person_weighting == "bw"]
e <- e[order(match(layer, ORDER), match(unit, c("Block", "Block group", "Tract", "County")))]
TS5 <- dcast(e[, .(layer = vapply(layer, lab, ""), unit, v = sprintf("%s (%s to %s) [%s]", pct(pt), pct(lo), pct(hi), pct(omega2)))], layer ~ unit, value.var = "v")
TS5 <- TS5[order(match(layer, vapply(ORDER, lab, "")))][, .(Layer = layer, Block, `Block group` = `Block group`, Tract, County)]
write_table(TS5, "Table_S5", OD, "Share of person-level exposure variance (dB above 45, BSA) that lies between spatial units (eta squared, %).",
  c("BSA point sampling at the reference shift (range over BSA versions and registration shifts in parentheses) [omega squared, the same share corrected for the number of units, at the reference shift]. Eta squared is the between-unit sum of squares divided by the total, people-weighted."),
  align = c("l", "r", "r", "r", "r"))
pi_ <- rd("summary/eta2_prevalence_intensity.csv")[order(match(layer, ORDER), scale)]
TS5b <- pi_[, .(.panel = vapply(layer, lab, ""), Part = ifelse(scale == "ind45", "Prevalence: at or above 45 dB (0/1)", "Intensity: dB above 45 among residents at or above 45 dB"),
                Block = pct(eta2_block), `Block group` = pct(eta2_block_group), Tract = sprintf("%s [%s]", pct(eta2_tract), pct(omega2_tract)), County = sprintf("%s [%s]", pct(eta2_county), pct(omega2_county)))]
write_table(TS5b, "Table_S9", OD, "Between-unit share of person-level exposure variance split into prevalence and intensity (eta squared, %), BSA point sampling at the reference shift.",
  c("The dB-above-45 scale in Table S5 is zero for most residents. Prevalence: the 0/1 indicator of being at or above 45 dB. Intensity: dB above 45 among residents at or above 45 dB only. Omega squared in square brackets."),
  align = c("l", "r", "r", "r", "r"))

# ---- Table S6: Shapley decomposition within each layer (primary)
dl <- rd("summary/decomposition_shapley_by_layer.csv")
cellsh <- function(a, b) ifelse(is.na(a), "", sprintf("%s (%s)", pct(100 * a, 0), pct(100 * b, 0)))
w6 <- merge(dl[kind == "Shapley", .(layer, family, threshold, term, sh = share)], dl[kind == "total-order", .(layer, family, threshold, term, tot = share)], by = c("layer", "family", "threshold", "term"))
TS6 <- dcast(w6[, .(layer, family, threshold, term, v = cellsh(sh, tot))], layer + family + threshold ~ term, value.var = "v")
TS6 <- merge(TS6, dl[kind == "sd_pp", .(layer, family, threshold, sd = fmt_f(share, 2))], by = c("layer", "family", "threshold"))
TS6 <- TS6[order(match(layer, ORDER), -xtfrm(family), threshold)]
if (!"method" %in% names(TS6)) TS6[, method := ""]
TS6 <- TS6[, .(.panel = vapply(layer, lab, ""), Family = ifelse(family == "share", "Share", "Mean"), `Threshold (dB)` = threshold, `SD of difference (pp)` = sd,
               `Spatial unit` = unit, Weighting = weight, Method = method, `BSA version` = bsa)]
TS6[is.na(Method), Method := ""]
nX <- dl[kind == "sd_pp", .N]
write_table(TS6, "Table_S6", OD, "Shapley shares (%) of the variance in the difference from BSA of the count at or above each threshold, within each layer, over published-use options (total-order Sobol index in parentheses).",
  c("Difference: option minus BSA in percentage points (pp) of Mississippi residents at or above the threshold, on the map as published. Factors: spatial unit (block, block group, tract, county), weighting (area, people even within block), method (mean family only) and BSA version (18 versions labelled relative to the layer's reference shift: building variants, the earlier offset and eight ring shifts).",
    "Share family: share of residents at or above the threshold (NTNEM practice). Mean family: unit means applied to every resident; the arithmetic mean of mapped cells is left out at 45 dB, and the censored-floor energy mean is left out because more than 10% of residents are unvalued in some cells. Shapley shares sum to 100 within a row up to rounding; total-order indices include interactions and can sum to more than 100. Shares describe dispersion across this design, not the importance of a choice in practice."),
  align = c("l", "r", "r", "r", "r", "r", "r"))
lg("Table S6: %d rows (%d layer x family x threshold decompositions)", nrow(TS6), nX)

# ---- Table S7: Monte Carlo burden ratios (script 10)
mc <- rd("summary/burden_ratio_mc.csv")
ndraw <- unique(fread(file.path(R, "burden/burden_mc.csv"))[, .N, by = set]$N); stopifnot(length(ndraw) == 1)
TS7 <- dcast(mc[, .(set, input, q, lab)], set + input ~ q, value.var = "lab")
TS7 <- TS7[order(match(set, c("All modes 2022", "All modes 2020", "Sum of modes 2022", "Sum of modes 2020")), input)]
TS7 <- TS7[, .(.panel = set, Input = input, `Highly annoyed residents` = `Highly annoyed`, `Highly sleep-disturbed residents` = `Highly sleep-disturbed`, `Road IHD attributable fraction` = `Road IHD attributable fraction`)]
for (j in 3:5) set(TS7, j = j, value = gsub("\\((.*)-(.*)\\)", "(\\1 to \\2)", TS7[[j]]))
write_table(TS7, "Table_S7", OD, sprintf("Ratio of burden quantities, block-group area share to BSA: Monte Carlo median (2.5th to 97.5th percentile), %s draws per set.", fmt_n(ndraw)),
  c("Draws vary the within-band position (banded rows) and the IHD exposure-response source (van Kempen et al., 2018, or Minkin et al., 2025). They also vary the relative risk within its interval, the BSA version and registration shift, and the night offset per mode. Intervals are uncertainty in the ratio between assignment rules, not in burden. Sum of modes: road, rail and aviation layers each with its own exposure-response function, summed; people exposed to several modes are counted more than once. Table S11 sets these ratios next to those of the Rojas-Rueda port."),
  align = c("l", "r", "r", "r"))

# ---- Table S8: energy-mean bounds
fb <- rd("summary/floor_bounds_energy_mean.csv")[order(match(layer, ORDER))]
TS8 <- fb[, .(Layer = vapply(layer, lab, ""), `0 dB floor` = fmt_f(f0, 1), `45 dB floor` = fmt_f(f45, 1), `Uniform 35 to 45 dB` = fmt_f(unif, 1),
              `Censored normal` = fmt_f(cens, 1), `Mapped cells only` = fmt_f(excl, 1))]
write_table(TS8, "Table_S8", OD, "People-weighted energy-mean LAeq,24h (dB) for Mississippi under different values for the area below the 45 dB map floor (BSA).",
  c("The 0 dB and 45 dB floors bound the energy mean. Uniform 35 to 45 dB: each unmapped resident's level drawn uniformly between 35 and 45 dB (energy-mean expectation). Censored normal: county fits; empty where fits were unidentified. Mapped cells only is a different estimand (mean among people above the floor)."),
  align = c("l", "r", "r", "r", "r", "r"))

# ---- Table S10: sensitivity of the headline ratio
nrc <- grep("^ratio_nearroad", names(hl), value = TRUE)
TS10 <- hl[, c(list(.panel = vapply(layer, lab, ""), `Threshold (dB)` = threshold, Headline = fmt_f(ratio_headline),
                    `Fallback residents at 0 to at block area share` = rng(ratio_headline, ratio_fallback_bound_hi), `Fallback share of BSA count (%)` = pct(100 * fallback_share_of_bsa),
                    `Nearest-building fallback` = fmt_f(ratio_fbnear), `Block people by housing units` = fmt_f(ratio_hu)),
               if (length(nrc)) list(`Near-road cells excluded, 15 m (gap closed, %)` = ifelse(is.na(ratio_nearroad15), "", sprintf("%s (%s)", fmt_f(ratio_nearroad15), pct(100 * gap_closed_nearroad15, 0))),
                                     `Near-road cells excluded, 30 m (gap closed, %)` = ifelse(is.na(ratio_nearroad30), "", sprintf("%s (%s)", fmt_f(ratio_nearroad30), pct(100 * gap_closed_nearroad30, 0)))))]
write_table(TS10, "Table_S10", OD, "Sensitivity of the ratio block-group area share / BSA to fallback blocks, the block population and cells next to roads.",
  c("Headline as in Table 4. Fallback: residents of blocks with no residential building are placed on the block's area distribution in BSA; the bounds put them at no exposure (upper ratio) or on that distribution (headline). Nearest-building fallback: they take the value at the nearest residential building outside the block. Housing units: block-group residents re-allocated to blocks by 2020 housing-unit counts instead of the published block counts.",
    "Near-road cells excluded: the area share is recomputed after removing 30 m cells within 15 or 30 m of a TIGER/Line primary, secondary or local road (MTFCC S1100 to S1400), so area next to the road edge does not count; block groups entirely inside the buffer keep their unmasked share. Gap closed: share of the difference between area share and BSA that the exclusion removes. Road and all-modes layers only."),
  align = c("r", "r", "r", "r", "r", "r", "r", "r"))

# ---- Table S11: the two Monte Carlos side by side
rcn <- rd("summary/burden_mc_reconciled.csv")
rcn[, method := fifelse(grepl("^13", step), "Reconstruction", "Rojas-Rueda port")]
rcn <- rcn[order(method, set)]
st11 <- unique(rcn[, .(method, banding, conversion, ihd_erf, exposure_draws)])
# the notes below state these settings in words; stop if the source changes
stopifnot(setequal(st11[method == "Reconstruction", banding], c("uniform within band", "none")),
          all(grepl("diurnal profile \\(road \\+3.3 dB\\), night offset drawn", st11[method == "Reconstruction", conversion])),
          all(st11[method == "Reconstruction", ihd_erf] == "van Kempen 2018 (from 53 dB Lden) or Minkin 2025 (from 45 dB), equal probability"),
          all(st11[method == "Reconstruction", exposure_draws] == "BSA variant (point, bilinear, facade, regavg) and point ring shift"),
          all(st11[method == "Rojas-Rueda port", banding] == "midpoints"),
          all(st11[method == "Rojas-Rueda port", conversion] == "Lden = LAeq + PERT(0, 3, 5); Lnight = Lden + PERT(-11, -9, -7)"),
          all(st11[method == "Rojas-Rueda port", ihd_erf] == "RR 1.08 (log-normal) per 10 dB above 53 dB Lden"),
          setequal(st11[method == "Rojas-Rueda port", exposure_draws], c("none (fixed BSA version)", "BSA version and shift (19 versions)")))
TS11 <- rcn[, .(.panel = sprintf("%s, %s", method, tolower(set)), Contrast = contrast, Quantity = quantity, `Median (2.5th to 97.5th percentile)` = sprintf("%s (%s to %s)", fmt_f(med), fmt_f(lo), fmt_f(hi)))]
write_table(TS11, "Table_S11", OD, "Ratios of burden quantities between assignment rules from the two Monte Carlo analyses, with the settings that differ.",
  c("Reconstruction (R/10_burden.R): per-mode diurnal profiles and two IHD exposure-response sources. Rojas-Rueda port (R/11_rr_replication.R): port of the Rojas-Rueda (2026) code with its 12 parameters, now with the BSA version and registration shift drawn as well (any BSA version). The two differ in banding, the LAeq,24h to Lden conversion, the IHD exposure-response function and its threshold, which is why their ratios differ.",
    "Reconstruction settings: NTNEM bands drawn uniformly within each band, exact 1 dB levels not banded; LAeq,24h converted to Lden with per-mode diurnal profiles (road +3.3 dB) and the night offset drawn; IHD exposure-response from van Kempen et al. (2018), from 53 dB Lden, or Minkin et al. (2025), from 45 dB, with equal probability; each draw takes one BSA building rule (point, bilinear, facade or registration average) and one point-sampling ring shift.",
    "Rojas-Rueda port settings: band midpoints; Lden = LAeq,24h + PERT(0, 3, 5) dB and Lnight = Lden + PERT(-11, -9, -7) dB; IHD relative risk 1.08 (log-normal) per 10 dB above 53 dB Lden; BSA version fixed, except in rows marked any BSA version, where one of the 19 versions and its shift is drawn per draw."),
  align = c("l", "l", "r"))

# ---- Table S12: DALYs by assignment rule next to the 12-parameter interval, and the mixture share by p
sc2 <- scn[order(match(rule_key, c("range", "a", "b", "c", "e", "d", "dfac", "dmix")))]
TS12 <- sc2[, .(Rule = rule, `DALYs (deterministic)` = ifelse(is.na(mc_median), sprintf("%s to %s", fmt_n(round(mc_lo)), fmt_n(round(mc_hi))), fmt_n(round(daly))),
                `12-parameter Monte Carlo median (95% interval)` = ifelse(is.na(mc_median), "", sprintf("%s (%s to %s)", fmt_n(round(mc_median)), fmt_n(round(mc_lo)), fmt_n(round(mc_hi)))),
                `DALYs with attributable annoyance (95% interval)` = ifelse(is.na(daly_attrHA), "", sprintf("%s (%s to %s)", fmt_n(round(daly_attrHA)), fmt_n(round(mc_attrHA_lo)), fmt_n(round(mc_attrHA_hi)))))]
sp <- rd("burden/rr_replication_share_by_p.csv")[layer == "combined_2020"]
spl <- sp[abs(p_bsa - 0.1) < 1e-9 | abs(p_bsa - 0.5) < 1e-9 | abs(p_bsa - 0.9) < 1e-9, .(v = paste(sprintf("%.1f%%", 100 * share_first_order), collapse = " / ")), by = rule_bsa]
write_table(TS12, "Table_S12", OD, "DALYs for Mississippi under each exposure-assignment rule and the 12-parameter Monte Carlo interval of each rule, BTS all modes 2020 (scaled to the published row).",
  c("Range row: smallest to largest deterministic DALYs over rules (a), (b), (c) and every BSA version, exact and banded. Intervals: the 2.5th and 97.5th percentiles of the 12 published uncertain parameters, with the exposure distribution fixed (any BSA version: one BSA version drawn per draw). Attributable annoyance: highly annoyed residents above the counterfactual only (Table S14).",
    sprintf("Share of the per-person DALY variance that a mixture of rule (b) and a BSA rule would take, for a probability p of the BSA rule of 0.1 / 0.5 / 0.9: %s. The share depends on p, so it is not reported as a single number.", paste(sprintf("%s %s", spl$rule_bsa, spl$v), collapse = "; "))),
  align = c("l", "r", "r", "r"))

# ---- Table S13: IHD attributable-fraction ratio by counterfactual and Lden offset
cf <- rd("burden/rr_replication_cf_offset.csv")[layer == "combined_2020" & lden_offset %in% c(0, 3, 6.4) & counterfactual_lden %in% c(45, 48, 50, 53, 55, 58)]
TS13 <- dcast(cf[, .(off = sprintf("Lden = LAeq,24h + %s dB", format(lden_offset)), counterfactual_lden, v = sprintf("%s / %s / %s", fmt_f(b_over_d), fmt_f(c_over_d), fmt_f(b_over_dfac)))], off ~ counterfactual_lden, value.var = "v")
setnames(TS13, "off", "Offset"); setnames(TS13, setdiff(names(TS13), "Offset"), paste(setdiff(names(TS13), "Offset"), "dB"))
write_table(TS13, "Table_S13", OD, "Ratio of the IHD attributable fraction between assignment rules by counterfactual level (dB Lden) and LAeq,24h-to-Lden offset, BTS all modes 2020.",
  c("Cells: (b) block-group bands / (d) BSA point; (c) block-group exact 1 dB / (d); (b) / BSA facade. The published pipeline uses a 53 dB Lden counterfactual and Lden = LAeq,24h + 3 dB. All layers and offsets from 0 to 6.4 dB: output/burden/rr_replication_cf_offset.csv."),
  align = c("l", rep("r", ncol(TS13) - 1)))

# ---- Table S14: YLD and YLL per 100,000 by outcome, and attributable annoyance
yy <- rd("burden/rr_replication_yld_yll.csv")[layer == "combined_2020"]
yy[, k := ifelse(grepl("^d:facade", akey), "d facade", akey)]; yy[, assignment := sub(" dx[-+][0-9.]+_dy[-+][0-9.]+", ", reference shift", assignment)]; yy <- yy[order(match(k, c("a", "b", "c", "e", "d", "d facade")))]
f1e5 <- function(x, d = 1) fmt_f(1e5 * x, d)
rk14 <- setNames(scn$rule, scn$rule_key); yy[, rule := rk14[ifelse(k == "d facade", "dfac", k)]]; stopifnot(!anyNA(yy$rule))   # same rule names as Table S12
o14 <- list(`YLD annoyance` = list("YLD_ha_pp", 1), `YLD sleep disturbance` = list("YLD_hsd_pp", 1), `YLD IHD` = list("YLD_ihd_pp", 2), `YLD stroke` = list("YLD_stroke_pp", 2),
            `YLD cardiomyopathy` = list("YLD_cm_pp", 2), `YLD type 2 diabetes` = list("YLD_t2dm_pp", 2), YLL = list("YLL_pp", 1), DALYs = list("DALY_pp", 1), `DALYs, attributable annoyance` = list("DALY_attrHA_pp", 1))
cn14 <- c(a = "(a) Published row", b = "(b) Block group, bands", c = "(c) Block group, 1 dB", e = "(e) BSA point, bands", d = "(d) BSA point, 1 dB", `d facade` = "(d) BSA facade, 1 dB")[yy$k]
stopifnot(!anyNA(cn14))
TS14 <- rbindlist(lapply(names(o14), function(nm) as.data.table(c(list(Outcome = nm), setNames(as.list(f1e5(yy[[o14[[nm]][[1]]]], o14[[nm]][[2]])), cn14)))))
write_table(TS14, "Table_S14", OD, "Years lived with disability (YLD), years of life lost (YLL) and DALYs per 100,000 residents by outcome and exposure assignment, BTS all modes 2020 (Rojas-Rueda port, implied Mississippi rates).",
  c("Columns: assignment rules as in Table S12 (bands: NTNEM bands at midpoints; 1 dB: exact 1 dB levels); BSA at the reference shift. Per-person quantities lead because absolute Mississippi counts are small and its rates are back-calculated. Annoyance YLD in the published pipeline counts everyone highly annoyed at their level, including at the counterfactual; the last row counts only annoyance above the 53 dB Lden counterfactual."),
  align = c("l", rep("r", 6)))

# ---- Table S15: aviation with and without the airport and air-base block groups
av <- rd("summary/aviation_airport_bg.csv")[order(match(layer, ORDER), threshold)]
TS15 <- av[, .(.panel = vapply(layer, lab, ""), `Threshold (dB)` = threshold, `Area share` = fmt_n(round(bg_area_all)), `BSA [range over versions]` = sprintf("%s [%s to %s]", fmt_n(round(bsa_all)), fmt_n(round(bsa_range_lo)), fmt_n(round(bsa_range_hi))),
               Ratio = fmt_f(ratio_all), `Area share, without airport block groups` = fmt_n(round(bg_area_wo_airports)), `BSA, without` = fmt_n(round(bsa_wo_airports)), `Ratio, without` = fmt_f(ratio_wo_airports))]
write_table(TS15, "Table_S15", OD, "Aviation counts at or above 55 and 65 dB LAeq,24h with and without the three block groups that contain airport or air-base housing.",
  c(sprintf("Block groups left out: 280890301101, 280719503031 and 280470017032 (%s residents). Counts at 65 dB are small; ranges over BSA versions are given for that reason.", fmt_n(round(av$airport_bg_people[1])))),
  align = c("r", "r", "r", "r", "r", "r", "r"))

# ---- Tables S16, S17: synthetic-raster test of the registration estimator and pixel conventions
sy <- rd("registration/synthetic_test.csv")
TS16 <- sy[, .(County = ifelse(county == "28049", "Hinds", ifelse(county == "28047", "Harrison", county)), Grid = vapply(grid, lab, ""),
               `Grid origin mod 30 m (x, y)` = sprintf("(%.2f, %.2f)", grid_origin_x_mod30, grid_origin_y_mod30), `Value convention` = value_convention,
               `True shift (east, north), m` = sprintf("(%+.1f, %+.1f)", true_dx, true_dy), `Estimated, m` = sprintf("(%+.2f, %+.2f)", est_dx, est_dy), `Error, m` = sprintf("(%+.2f, %+.2f)", err_dx, err_dy), Stations = fmt_n(stations_kept))]
write_table(TS16, "Table_S16", OD, "Synthetic-raster test of the registration estimator: known shifts recovered from rasters built from TIGER/Line primary and secondary roads.",
  c("Each raster is a distance-decay surface (78 dB at the line, falling 15 dB per decade of distance beyond 4 m, empty below 45 dB) from the county's TIGER/Line S1100 and S1200 roads moved by the true shift, on the 30 m grid of the BTS road 2020 or rail 2020 layer. The estimator is the one used for the BTS layers. Upper-left cell corner: values stored at the cell's corner instead of its centre; the expected estimate is then the true shift plus half a cell (+15, -15), and the error is against that."),
  align = c("l", "l", "r", "l", "r", "r", "r", "r"))
px <- rd("registration/pixel_conventions.csv")[order(match(layer, ORDER))]
stopifnot(all(px$source_origin == px$ms_origin))                                       # one origin column: the layers keep the source grid
org <- function(o, i) formatC(as.numeric(strsplit(gsub("[()]", "", o), ",")[[1]])[i], format = "f", digits = 2, big.mark = ",")
TS17 <- px[, .(Layer = vapply(layer, lab, ""), `Source layer` = sprintf("%s (%s)", sub(".*[/:]", "", source_layer), source_type), `Convention, source` = source_area_or_point,
               `Convention, Mississippi layer` = ms_area_or_point, `Origin x, m` = vapply(source_origin, org, "", 1), `Origin y, m` = vapply(source_origin, org, "", 2))]
write_table(TS17, "Table_S17", OD, "Pixel conventions of the BTS source rasters and the Mississippi layers built from them.",
  c("Source layer: the Mississippi raster in the BTS download (2022: layer of the national FileGDB; earlier releases: state GeoTIFF). Convention: the AREA_OR_POINT tag as reported by GDAL; Area means a value describes the whole 30 m cell; the samplers read the value at the cell containing the point. Origin: upper-left corner of the grid in EPSG:5070, the same for the source and the Mississippi layer."),
  align = c("l", "l", "l", "l", "r", "r"))

# ---- Table S18: rank agreement, matched estimands, with the BSA noise floor
rk <- rd("rank/rank_stability.csv")[layer %in% c("road_2022", "combined_2022") & comparison %in% c("matched", "BSA noise floor")]
rk[, est := fifelse(summary == "sh55", "Share at or above 55 dB", fifelse(summary == "xmean", "Mean dB above 45", "Unit mean (same floor as BSA)"))]
r18 <- rk[, .(choices = sum(comparison == "matched"),
              tau = if (any(comparison == "matched")) rng(min(kendall[comparison == "matched"], na.rm = TRUE), max(kendall[comparison == "matched"], na.rm = TRUE)) else "",
              top = if (any(comparison == "matched")) rng(min(top_decile_agree[comparison == "matched"], na.rm = TRUE), max(top_decile_agree[comparison == "matched"], na.rm = TRUE)) else "",
              rbo_ = if (any(comparison == "matched")) rng(min(rbo[comparison == "matched"], na.rm = TRUE), max(rbo[comparison == "matched"], na.rm = TRUE), 3) else "",
              nf_tau = if (any(comparison == "BSA noise floor")) fmt_f(quantile(kendall[comparison == "BSA noise floor"], .05, na.rm = TRUE)) else "",
              nf_top = if (any(comparison == "BSA noise floor")) fmt_f(quantile(top_decile_agree[comparison == "BSA noise floor"], .05, na.rm = TRUE)) else ""), by = .(layer, unit, est)]
r18 <- r18[choices > 0][order(match(layer, ORDER), -xtfrm(unit), est)]
TS18 <- r18[, .(.panel = vapply(layer, lab, ""), Units = ifelse(unit == "tract", "Tracts", "Counties"), Estimand = est, Choices = choices, `Kendall tau-b` = tau, `Expected top-decile agreement` = top, RBO = rbo_,
                `BSA noise floor: tau-b, 5th percentile` = nf_tau, `BSA noise floor: top-decile, 5th percentile` = nf_top)]
write_table(TS18, "Table_S18", OD, "Agreement between unit rankings under published assignment choices and BSA ranked on the same estimand (range over choices), with the agreement between BSA versions (noise floor).",
  c("Each choice is compared with BSA (point sampling, reference shift) summarised the same way. Top-decile agreement and rank-biased overlap (RBO) are expectations over random ordering of tied units; RBO persistence p = 0.98 for tracts and 0.9 for counties (other p in output/rank/rank_stability.csv). Noise floor: 5th percentile over the other BSA versions compared with BSA point at the reference shift."),
  align = c("l", "l", "r", "r", "r", "r", "r", "r"))

# ---- full-precision values quoted in the text
VALUES <- c(headline_ratios = "summary/headline_ratios.csv", burden_scenarios = "burden/rr_replication_scenarios.csv",
            burden_decomposition = "burden/rr_replication_decomp.csv", burden_share_by_p = "burden/rr_replication_share_by_p.csv",
            burden_ratio_mc = "summary/burden_ratio_mc.csv", burden_mc_reconciled = "summary/burden_mc_reconciled.csv",
            shapley_by_layer = "summary/decomposition_shapley_by_layer.csv",
            levels_all_modes_2022 = "maps/levels_combined_2022.csv", levels_road_2022 = "maps/levels_road_2022.csv",
            block_groups_all_modes_2022 = "maps/bg_combined_2022.csv", block_groups_road_2022 = "maps/bg_road_2022.csv")
for (k in names(VALUES)) stopifnot(file.copy(file.path(R, VALUES[[k]]), file.path(RES, "values", paste0(k, ".csv")), overwrite = TRUE))
lg("done %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
