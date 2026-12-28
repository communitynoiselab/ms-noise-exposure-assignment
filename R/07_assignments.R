# People counted at or above each threshold and unit means under every assignment choice; strata; near-road counts.
# Usage: Rscript R/07_assignments.R (from the repository root; see README.md for the data folders)
source(here::here("R/functions.R"))
new_log("07_assignments")
OD <- file.path(PRJ, "output/assign")
J <- load_blocks()
LAYERS <- c(MAIN, SEC)
NTOT <- sum(J$tot)
lg("blocks %s, people %s; NPS L50 missing for %s blocks (%s people) -> cens floor used for them under nps", fmt(nrow(J)), fmt(NTOT),
   fmt(J[is.na(nps_l50_exist_areaw), .N]), fmt(J[is.na(nps_l50_exist_areaw), sum(tot)]))
lg("BSA comparator: unit = person, weighting = bw (residential footprint), variant = point, shift = reference shift from 04_registration.R, floor = none")

count_rows <- function(S, SH, meta) {
  a <- S[!is.na(value) & people > 0 & summary != "xmean", c(list(people_valued = sum(people), mean_arith = sum(people * value) / sum(people),
                                          mean_energy = 10 * log10(sum(people * 10^(value / 10)) / sum(people))),
                                     setNames(lapply(TH, function(t) sum(people[ge(value, t)])), paste0("n", TH))), by = .(summary, floor)]
  u <- S[people > 0, .(people_unvalued = sum(people[is.na(value)])), by = .(summary, floor)]
  a <- mrg(a, u, c("summary", "floor"), all.x = TRUE)
  b <- SH[people > 0, c(list(summary = "share", floor = "none", people_valued = sum(people), mean_arith = NA_real_, mean_energy = NA_real_),
                        setNames(lapply(TH, function(t) sum(people * get(paste0("sh", t)), na.rm = TRUE)), paste0("n", TH)),
                        list(people_unvalued = sum(people[is.na(sh45)])))]
  x <- S[summary == "xmean" & people > 0 & !is.na(value), .(summary = "xmean", floor = "none", people_valued = sum(people), mean_arith = sum(people * value) / sum(people),
                                                            mean_energy = NA_real_, people_unvalued = 0)]
  cbind(meta, rbind(a, b, x, use.names = TRUE, fill = TRUE))
}

# aviation common coverage: blocks inside the extent of all four aviation releases
common_out <- character()
{ for (ly in grep("^aviation", c(MAIN, SEC), value = TRUE)) { a <- read_area(ly, S0)[bin >= -1, .(m = sum(w)), by = GEOID20]
    d <- mrg(J[, .(GEOID20, A)], a, "GEOID20", all.x = TRUE); common_out <- union(common_out, d[is.na(m) | m < 1e-3 * A, GEOID20]) }
  lg("aviation common coverage: %s blocks (%s people) outside the extent of at least one aviation release", fmt(length(common_out)), fmt(J[GEOID20 %in% common_out, sum(tot)])) }
RUCA <- fread(inp(raw_file("usda_ruca/2020-rural-urban-commuting-area-codes-census-tracts.csv")), colClasses = list(character = c("TractFIPS20")), select = c("TractFIPS20", "PrimaryRUCA"))
RUCA <- unique(RUCA[substr(TractFIPS20, 1, 2) == "28"]); stopifnot(!anyDuplicated(RUCA$TractFIPS20))
RUCA[, ruca_class := fcase(PrimaryRUCA %in% 1:3, "1 metropolitan (RUCA 1-3)", PrimaryRUCA %in% 4:6, "2 micropolitan (RUCA 4-6)", PrimaryRUCA %in% 7:9, "3 small town (RUCA 7-9)", PrimaryRUCA == 10, "4 rural (RUCA 10)", default = NA_character_)]

# housing-unit re-allocation of block-group people (population version "hu")
JHU <- copy(J)[, tot := as.numeric(tot)]; JHU[, hu_bg := sum(housing20), by = bg][, tot_bg := sum(tot), by = bg]
JHU[hu_bg > 0, tot := tot_bg * housing20 / hu_bg]
lg("population version hu: block-group people re-allocated to blocks by 2020 housing units; block groups without housing units %s (%s people, block counts kept); people moved between blocks %s (%.1f%%); blocks with people but no housing units %s (%s people) set to 0",
   fmt(JHU[hu_bg == 0, uniqueN(bg)]), fmt(JHU[hu_bg == 0, sum(tot)]), fmt(sum(abs(JHU$tot - J$tot)) / 2), 100 * sum(abs(JHU$tot - J$tot)) / 2 / NTOT,
   fmt(J[tot > 0 & housing20 == 0 & JHU$hu_bg > 0, .N]), fmt(J[tot > 0 & housing20 == 0 & JHU$hu_bg > 0, sum(tot)]))
stopifnot(abs(sum(JHU$tot) - NTOT) < 1e-6 * NTOT); JHU[, c("hu_bg", "tot_bg") := NULL]
dir.create(OD, FALSE, TRUE); FITS <- list(); STR <- list()
for (ly in LAYERS) {
  t0 <- Sys.time(); HB <- read_bldg(ly); ref_sh <- shname(REFSH[[ly]]); isM <- ly %in% MAIN
  combos <- unique(HB[, .(variant, shift)])
  X0 <- block_table(J, ly, ref_sh, HB, "point"); fb_ids <- X0[bsrc == "area_fallback" & tot > 0, GEOID20]
  lg("%-14s reference shift %s | blocks outside extent %s (%s people); partly outside %s (%s people; their in-extent part stands for the block) | point BSA: buildings %s blocks, fallback %s blocks (%s people)",
     ly, ref_sh, fmt(X0[outside == TRUE, .N]), fmt(X0[outside == TRUE, sum(tot)]), fmt(X0[partly_outside == TRUE & tot > 0, .N]), fmt(X0[partly_outside == TRUE, sum(tot)]),
     fmt(X0[bsrc == "bldg", .N]), fmt(length(fb_ids)), fmt(X0[GEOID20 %in% fb_ids, sum(tot)]))
  pops <- list(all = J)
  Jn <- copy(J); Jn[GEOID20 %in% fb_ids, tot := 0]; pops$nofb <- Jn
  if (grepl("^aviation", ly) && length(common_out)) { Jc <- copy(J); Jc[GEOID20 %in% common_out, tot := 0]; pops$common <- Jc }
  pops$hu <- JHU
  R <- list(); SC <- list()
  for (ci in seq_len(nrow(combos))) {
    va <- combos$variant[ci]; sh <- combos$shift[ci]
    for (pv in names(pops)) {
      if (pv == "nofb" && !(va == "point" && sh %in% c(S0, ref_sh))) next
      if (pv %in% c("common", "hu") && !(va == "point" && sh %in% c(S0, ref_sh))) next
      Jp <- pops[[pv]]; X <- block_table(Jp, ly, sh, HB, va)
      area_shifted <- file.exists(file.path(HD, sprintf("area_%s_%s.csv.gz", ly, sh)))
      for (w in names(WTS)) {
        if (w %in% c("area", "pop") && !(va == "point" && area_shifted)) next
        D <- wblock(X, w); ff <- fit_by_county(D)
        if (pv == "all") FITS[[paste(ly, va, sh, w)]] <- ff[, `:=`(layer = ly, variant = va, shift = sh, weight = w)]
        fl <- floor_values(X[outside == FALSE], ff, if (w %in% c("bw", "bc")) "b" else "a")
        nn <- which(is.na(fl$nps$l)); if (length(nn)) { fl$nps$l[nn] <- fl$cens$l[nn]; fl$nps$e[nn] <- fl$cens$e[nn] }
        for (uk in names(UNITS)) {
          su <- summ_units(D, fl, w, uk)
          meta <- data.table(layer = ly, variant = va, shift = sh, pop = pv, unit = uk, weight = w)
          R[[length(R) + 1]] <- count_rows(su$S, su$SH, meta)
          if (pv == "all" && uk %in% c("tract", "county")) {
            full <- va == "point" && sh %in% c(S0, ref_sh)
            Sx <- rbind(su$S, melt(su$SH, id.vars = c("u", "people"), variable.name = "summary", value.name = "value")[, floor := "none"], use.names = TRUE)
            if (!full) Sx <- Sx[summary %in% c("xmean", "sh55")]
            if (!full && !(w == "bw")) Sx <- Sx[0]
            if (nrow(Sx)) SC[[length(SC) + 1]] <- Sx[, `:=`(layer = ly, variant = va, shift = sh, unit = uk, weight = w)]
          }
          if (uk == "state") {   # person level = state sums of the block distribution (no summary)
            cnt <- as.data.table(as.list(setNames(su$SH$people * unlist(su$SH[, paste0("sh", TH), with = FALSE]), paste0("n", TH))))
            for (f in c("none", FLOORS)) {
              v <- su$S[summary %in% c("emean", "amean") & floor == f]
              R[[length(R) + 1]] <- cbind(meta[, unit := "person"], data.table(summary = "distribution", floor = f, people_valued = su$SH$people,
                                                     mean_arith = if (f == "none") NA_real_ else v[summary == "amean", value], mean_energy = if (f == "none") NA_real_ else v[summary == "emean", value],
                                                     mean_excess = su$S[summary == "xmean", value]), cnt, people_unvalued = 0)
            }
          }
        }
      }
      # strata: block-group level, BSA vs block-group area share, at the reference shift, all people
      if (va == "point" && sh == ref_sh && pv == "all") {
        Xi <- X[outside == FALSE]
        bsa <- Xi[, c(list(people = sum(tot), land_m2 = 0), setNames(lapply(TH, function(t) sum(tot * get(paste0("bw_C", t)))), paste0("bsa", TH))), by = bg]
        ar <- X[outside == FALSE, c(list(M = sum(M)), setNames(lapply(TH, function(t) sum(get(paste0("C", t)))), paste0("a", TH))), by = bg]
        S3 <- mrg(bsa, ar, "bg", one_to_one = TRUE)
        for (t in TH) set(S3, j = paste0("bgshare", t), value = S3$people * S3[[paste0("a", t)]] / S3$M)
        land <- J[, .(land_km2 = sum(aland_m2) / 1e6), by = bg]   # land only
        S3 <- mrg(S3[, !c("land_m2"), with = FALSE], land, "bg", all.x = TRUE)
        S3[, tract := substr(bg, 1, 11)]; S3 <- mrg(S3, RUCA[, .(tract = TractFIPS20, ruca_class)], "tract", all.x = TRUE)
        S3[, density := people / land_km2][, layer := ly]
        STR[[ly]] <- S3
      }
    }
  }
  A <- rbindlist(R, use.names = TRUE, fill = TRUE)
  A[, is_reference := unit == "person" & weight == "bw" & variant == "point" & floor == "none" & shift == ref_sh]
  refs <- A[is_reference == TRUE, c("pop", paste0("n", TH), "mean_excess"), with = FALSE]; stopifnot(nrow(refs) == length(names(pops)), !anyDuplicated(refs$pop))
  setnames(refs, c("pop", paste0("ref", TH), "ref_excess"))
  A <- mrg(A, refs, "pop", all.x = TRUE)
  for (t in TH) set(A, j = paste0("ratio", t), value = A[[paste0("n", t)]] / A[[paste0("ref", t)]])
  A[, people_total := sum(J$tot)][, ref_shift := ref_sh]
  A[, is_reference := is_reference & pop == "all"]
  stopifnot(A[is_reference == TRUE, .N] == 1)
  wcsv(A, file.path(OD, sprintf("assign_%s.csv", ly)))
  wcsv(rbindlist(SC, use.names = TRUE), file.path(OD, sprintf("scores_%s.csv.gz", ly)))
  ref <- A[is_reference == TRUE]; pc <- function(n) 100 * n / NTOT
  lg("%-14s %4.0fs | BSA (person, bw, point, %s): >=45 %s (%.2f%%), >=55 %s (%.2f%%), >=65 %s (%.2f%%); mean dB above 45 %.3f",
     ly, as.numeric(difftime(Sys.time(), t0, units = "secs")), ref_sh, fmt(ref$n45), pc(ref$n45), fmt(ref$n55), pc(ref$n55), fmt(ref$n65), pc(ref$n65), ref$mean_excess)
  P <- A[unit == "person" & weight == "bw" & floor == "none" & pop == "all"]
  for (i in seq_len(nrow(P))) lg("   BSA variant %-9s %-16s >=45 x%.3f  >=55 x%.3f  >=65 x%.3f  (n55 %s)", P$variant[i], P$shift[i], P$ratio45[i], P$ratio55[i], P$ratio65[i], fmt(P$n55[i]))
  for (q in list(c("block_group", "area", "share", "none"), c("tract", "area", "share", "none"), c("county", "area", "share", "none"), c("tract", "area", "amean", "excl"),
                 c("county", "area", "amean", "excl"), c("block_group", "area", "amean", "f45"), c("tract", "area", "emean", "f0"), c("tract", "pop", "emean", "cens"),
                 c("person", "pop", "distribution", "none"), c("person", "bc", "distribution", "none"))) {
    for (pv in names(pops)) { r <- A[variant == "point" & shift == ref_sh & pop == pv & unit == q[1] & weight == q[2] & summary == q[3] & floor == q[4]]
      if (nrow(r)) lg("   %-6s %-11s %-4s %-12s %-5s >=45 %9s (x%.2f) >=55 %9s (x%.2f) >=65 %8s (x%.2f) unvalued %s", pv, q[1], q[2], q[3], q[4], fmt(r$n45), r$ratio45, fmt(r$n55), r$ratio55, fmt(r$n65), r$ratio65, fmt(r$people_unvalued)) }
  }
  flush_log(); gc()
}
F <- rbindlist(FITS); wcsv(F, file.path(OD, "cens_fits.csv"))
lg("censored fits: %d county fits; status: %s; mu median %.1f dB (IQR %.1f-%.1f) among identified", nrow(F), paste(F[, .N, by = status][, sprintf("%s %d", status, N)], collapse = "; "),
   median(F$mu, na.rm = TRUE), quantile(F$mu, .25, na.rm = TRUE), quantile(F$mu, .75, na.rm = TRUE))
lg("censored fits by mode: %s", paste(F[, .(pct_bad = 100 * mean(status != "interior")), by = .(mode = sub("_.*", "", layer))][, sprintf("%s %.1f%% unidentified/at bound/not converged", mode, pct_bad)], collapse = "; "))
if (length(STR)) {
  S3 <- rbindlist(STR, use.names = TRUE)
  for (ly in names(STR)) wcsv(STR[[ly]], file.path(OD, sprintf("strata_%s.csv", ly)))
  S3[, dens_decile := cut(density, quantile(density, seq(0, 1, .1), na.rm = TRUE), include.lowest = TRUE, labels = FALSE), by = layer]
  agg <- function(d, g) d[, c(list(people = sum(people)), lapply(.SD, sum)), by = c("layer", g), .SDcols = c(paste0("bsa", TH), paste0("bgshare", TH))]
  SS <- rbind(agg(S3, "ruca_class")[, stratum := paste("RUCA", ruca_class)][, ruca_class := NULL], agg(S3, "dens_decile")[, stratum := sprintf("density decile %02d", dens_decile)][, dens_decile := NULL])
  for (t in c(45, 55, 65)) set(SS, j = paste0("ratio", t), value = SS[[paste0("bgshare", t)]] / SS[[paste0("bsa", t)]])
  wcsv(SS, file.path(OD, "strata_summary.csv"))
  for (ly in intersect(c("combined_2020", "combined_2022", "road_2022"), unique(SS$layer))) { x <- SS[layer == ly][order(stratum)]
    for (i in seq_len(nrow(x))) lg("strata %-14s %-34s people %9s | BG area share / BSA: >=45 x%.2f >=55 x%.2f >=65 x%.2f (BSA n55 %s)", ly, x$stratum[i], fmt(x$people[i]), x$ratio45[i], x$ratio55[i], x$ratio65[i], fmt(x$bsa55[i])) }
}

## near-road-excluded block-group area share ----------------------------------------------------------------
NR <- list()
for (ly in intersect(LAYERS, c("road_2020", "road_2022", "combined_2020", "combined_2022"))) for (bm in c(15, 30)) {
  f <- file.path(HD, sprintf("nearroad_%s_b%02d.csv.gz", ly, bm)); if (!file.exists(f)) { lg("near-road %s %d m: no histogram (part C of 06_block_histograms.R not run)", ly, bm); next }
  H <- fread(inp1(f), colClasses = list(character = "GEOID20"))[bin >= -1]
  X0 <- block_table(J, ly, S0)[outside == FALSE]                     # in-extent blocks of the published map (as script 07 uses)
  h <- H[GEOID20 %in% X0$GEOID20, c(list(Mx = sum(w)), setNames(lapply(TH, function(t) sum(w[bin >= t])), paste0("Cx", TH))), by = GEOID20]
  X <- mrg(X0[, c("GEOID20", "bg", "tot", "M", paste0("C", TH)), with = FALSE], h, "GEOID20", all.x = TRUE, one_to_one = TRUE)
  for (k in c("Mx", paste0("Cx", TH))) set(X, which(is.na(X[[k]])), k, 0)
  G <- X[, c(list(people = sum(tot), M = sum(M), Mx = sum(Mx)), lapply(.SD, sum)), by = bg, .SDcols = c(paste0("C", TH), paste0("Cx", TH))]
  nob <- G[Mx <= 0 & people > 0]                                    # whole block group within the buffer: unmasked share kept (counted)
  row <- data.table(layer = ly, buffer_m = bm, people = sum(G$people), bg_all_masked = nrow(nob), people_all_masked = sum(nob$people),
                    cells_excluded_pct = 100 * (1 - sum(G$Mx) / sum(G$M)))
  for (t in TH) { a <- G[, sum(people * get(paste0("C", t)) / M)]; x <- G[, sum(people * fifelse(Mx > 0, get(paste0("Cx", t)) / pmax(Mx, 1e-12), get(paste0("C", t)) / M))]
    set(row, j = paste0("bgshare", t), value = a); set(row, j = paste0("nearroad_excl", t), value = x) }
  NR[[length(NR) + 1]] <- row
  lg("near-road %-14s %2d m: cells excluded %.2f%% of in-extent area; BG all within buffer %d (%s people, unmasked share kept) | BG area share >=55 %s -> %s; >=65 %s -> %s",
     ly, bm, row$cells_excluded_pct, row$bg_all_masked, fmt(row$people_all_masked), fmt(row$bgshare55), fmt(row$nearroad_excl55), fmt(row$bgshare65), fmt(row$nearroad_excl65))
}
if (length(NR)) wcsv(rbindlist(NR), file.path(OD, "nearroad_counts.csv"))
end_log()
