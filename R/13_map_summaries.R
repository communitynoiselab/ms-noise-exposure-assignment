# Counts per 1 dB level and per block group quoted in the text (Results 3.1, 3.2 and 3.4).
# Usage: Rscript R/13_map_summaries.R (from the repository root; see README.md for the data folders)
source(here::here("R/functions.R"))
new_log("13_map_summaries")
FD <- file.path(OUT, "maps"); dir.create(FD, FALSE, TRUE); WARN <- character()
wout <- function(dt, f) { f <- file.path(FD, f); fwrite(dt, paste0(f, ".tmp")); stopifnot(file.rename(paste0(f, ".tmp"), f))
  lg("wrote %s (%s rows)", basename(f), fmt(nrow(dt))) }
J <- load_blocks()
lg("blocks %s, people %s", fmt(nrow(J)), fmt(sum(J$tot)))
BV <- fread(inp(file.path(PRJ, "output/summary/bsa_versions.csv"))); TC <- fread(inp(file.path(PRJ, "output/summary/table_counts_selected.csv")))
LAYERS <- c("combined_2022", "road_2022", "rail_2022", "aviation_2022")   # all four are computed and checked against script 12
WRITE <- c("combined_2022", "road_2022")                                 # layers quoted in the text
for (ly in LAYERS) {
  rs <- REFSH[[ly]]; RS <- shname(rs); lg("== %s  reference shift %s", ly, RS)
  area_hist <- function(sh) { H <- read_area(ly, area_file(ly, sh))[bin >= -1 & GEOID20 %in% J$GEOID20, .(GEOID20, bin, w)]
    M <- H[, .(M = sum(w)), by = GEOID20]; M <- mrg(M, J[, .(GEOID20, A, tot, bg, tract, county)], "GEOID20", one_to_one = TRUE)
    M[, outside := M < 1e-3 * A]; list(H = H, M = M) }
  A0 <- area_hist(S0)
  in0 <- A0$M[outside == FALSE]
  lg("shift 0: blocks with area in extent %s; outside %s (people %s)", fmt(nrow(in0)), fmt(nrow(A0$M[outside == TRUE]) + nrow(J) - nrow(A0$M)),
     fmt(sum(J$tot) - sum(in0$tot)))
  H0 <- mrg(A0$H, in0[, .(GEOID20, M, tot, bg)], "GEOID20")
  # land per 1 dB level (all in-extent cells of the published map, km2)
  land <- A0$H[, .(value = sum(w) * 900 / 1e6), by = bin][, `:=`(method = "land_km2", version = "")]
  # people even within block
  blk <- H0[, .(value = sum(tot * w / M)), by = bin][, `:=`(method = "block_area", version = "")]
  # block-group area share (NTNEM input)
  bgM <- in0[, .(Mbg = sum(M), Pbg = sum(tot)), by = bg]
  bga <- mrg(H0[, .(w = sum(w)), by = .(bg, bin)], bgM, "bg")
  bgl <- bga[, .(value = sum(Pbg * w / Mbg)), by = bin][, `:=`(method = "bg_area", version = "")]
  # BSA versions
  HB <- read_bldg(ly)
  vers <- unique(HB[, .(shift, variant)])
  vers <- vers[(shift == RS & variant != "fbnear") | (variant == "point")]
  vers <- rbind(vers, if (any(HB$variant == "fbnear" & HB$shift == RS)) data.table(shift = RS, variant = "fbnear"))
  vers <- unique(vers); lg("BSA versions: %d", nrow(vers))
  BS <- list(); BGB <- NULL
  for (i in seq_len(nrow(vers))) {
    sh <- vers$shift[i]; va <- vers$variant[i]
    hb <- bldg_rows(HB, sh, va)[bin >= -1 & GEOID20 %in% J$GEOID20, .(GEOID20, bin, w)]
    hb <- hb[, .(w = sum(w)), by = .(GEOID20, bin)]
    Ash <- if (sh == S0) A0 else area_hist(sh)
    inb <- Ash$M[outside == FALSE]
    Mb <- hb[, .(Mb = sum(w)), by = GEOID20]
    X <- mrg(inb[, .(GEOID20, M, tot, bg)], Mb, "GEOID20", all.x = TRUE); X[is.na(Mb), Mb := 0]
    hbx <- mrg(hb, X[Mb > 0, .(GEOID20, Mb, tot, bg)], "GEOID20")
    fb <- mrg(Ash$H, X[Mb == 0, .(GEOID20, M, tot, bg)], "GEOID20")
    d <- rbind(hbx[, .(bg, bin, p = tot * w / Mb)], fb[, .(bg, bin, p = tot * w / M)])
    BS[[i]] <- d[, .(value = sum(p)), by = bin][, `:=`(method = "bsa", version = paste(va, sh))]
    is_main <- va == "point" && sh == RS
    if (is_main) { BGB <- d[bin >= 55, .(bsa55 = sum(p)), by = bg]; BGB65 <- d[bin >= 65, .(bsa65 = sum(p)), by = bg]
      lg("BSA main (point %s): fallback blocks %s (people %s)", sh, fmt(nrow(X[Mb == 0])), fmt(sum(X[Mb == 0]$tot))) }
    # check against bsa_versions.csv from 12_summary.R
    { ref <- BV[layer == ly & variant == va & shift == sh]
      if (nrow(ref) == 1) { got <- sapply(TH, function(t) BS[[i]][bin >= t, sum(value)]); want <- unlist(ref[, paste0("n", TH), with = FALSE])
        dif <- max(abs(got / want - 1), na.rm = TRUE); lg("check %-10s %s: max rel diff vs bsa_versions.csv %.2e", va, sh, dif)
        if (dif > 1e-6) WARN <- c(WARN, sprintf("%s %s %s differs from bsa_versions.csv by %.2e", ly, va, sh, dif)) }
      else lg("check %-10s %s: not in bsa_versions.csv", va, sh) }
  }
  L <- rbind(land, blk, bgl, rbindlist(BS))
  setcolorder(L, c("method", "version", "bin", "value")); L[, layer := ly]
  # checks against table_counts_selected.csv
  {
    n55 <- bgl[bin >= 55, sum(value)]; tc <- TC[layer == ly & pop == "all" & grepl("^Block group, area share \\(NTNEM", label), n55]
    lg("check bg area share >= 55: %s vs table_counts_selected %s (rel diff %.2e)", fmt(n55), fmt(tc), n55 / tc - 1)
    if (abs(n55 / tc - 1) > 1e-6) WARN <- c(WARN, sprintf("%s bg area share n55 %.1f vs %.1f", ly, n55, tc))
    for (t in c(45, 55, 65)) { nb <- blk[bin >= t, sum(value)]; tb <- TC[layer == ly & pop == "all" & label == "People even within block"][[paste0("n", t)]]
      lg("check people even within block >= %d: %s vs table_counts_selected %s (rel diff %.2e)", t, fmt(nb), fmt(tb), nb / tb - 1)
      if (abs(nb / tb - 1) > 1e-6) WARN <- c(WARN, sprintf("%s block area n%d %.1f vs %.1f", ly, t, nb, tb)) }
  }
  for (t in c(45, 55, 65)) lg("people >= %d dB: BSA main %s | bg area %s | block area %s", t, fmt(L[method == "bsa" & version == paste("point", RS) & bin >= t, sum(value)]),
                             fmt(bgl[bin >= t, sum(value)]), fmt(blk[bin >= t, sum(value)]))
  # block-group table for maps
  bg55 <- bga[bin >= 55, .(bgarea55 = sum(Pbg * w / Mbg)), by = bg]; bg65 <- bga[bin >= 65, .(bgarea65 = sum(Pbg * w / Mbg)), by = bg]
  BG <- mrg(bgM[, .(bg, people = Pbg, M_cells = Mbg)], bg55, "bg", all.x = TRUE); BG <- mrg(BG, bg65, "bg", all.x = TRUE)
  BG <- mrg(BG, BGB, "bg", all.x = TRUE); BG <- mrg(BG, BGB65, "bg", all.x = TRUE)
  for (k in c("bgarea55", "bgarea65", "bsa55", "bsa65")) set(BG, which(is.na(BG[[k]])), k, 0)
  BG[, `:=`(over55 = bgarea55 - bsa55, layer = ly)]
  lg("block groups %s; sum over55 %s; BGs with over55 > 0: %s, < 0: %s", fmt(nrow(BG)), fmt(sum(BG$over55)), fmt(BG[over55 > 0.5, .N]), fmt(BG[over55 < -0.5, .N]))
  if (ly %in% WRITE) { wout(L, sprintf("levels_%s.csv", ly)); wout(BG, sprintf("bg_%s.csv", ly)) }
}
lg("warnings: %d", length(WARN)); if (length(WARN)) lg("  %s", WARN)
end_log()
