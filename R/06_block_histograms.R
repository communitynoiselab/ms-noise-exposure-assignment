# Per-block 1 dB histograms: area weighting, building-sampled versions and shifts, near-road exclusion.
# Usage: Rscript R/06_block_histograms.R (from the repository root; see README.md for the data folders)
source(here::here("R/functions.R"))
suppressMessages({ library(sf); library(terra); library(exactextractr) })
new_log("06_block_histograms")
OD <- file.path(PRJ, "output/block_hist")
BD <- file.path(PRJ, "output/buildings")
dir.create(OD, recursive = TRUE, showWarnings = FALSE)
terraOptions(progress = 0, memfrac = 0.5)
stopifnot(!is.null(REFSH), all(c(MAIN, SEC) %in% names(REFSH)))
lg("reference shifts (04_registration.R; value read at point + shift): %s", paste(sprintf("%s (%+.1f, %+.1f)", names(REFSH), sapply(REFSH, `[`, 1), sapply(REFSH, `[`, 2)), collapse = "; "))
lg("earlier interstate-check offsets kept as a sensitivity shift: %s", paste(sprintf("%s (%+.1f, %+.1f)", names(OFF_OLD), sapply(OFF_OLD, `[`, 1), sapply(OFF_OLD, `[`, 2)), collapse = "; "))

# ---- inputs ----
J <- fread(inp(prep_file("ms_blocks_2020.csv.gz")), colClasses = list(character = c("GEOID20", "tract", "county")), select = c("GEOID20", "county", "tot", "area_m2"))
bz <- inp(raw_file("census_blocks_2020/tl_2020_28_tabblock20.zip"))
B <- st_read(file.path("/vsizip", bz, "tl_2020_28_tabblock20.shp"), quiet = TRUE)[, "GEOID20"]
B <- st_transform(B, 5070); stopifnot(st_crs(B) == st_crs(5070), nrow(B) == 112241)
stopifnot(uniqueN(B$GEOID20) == nrow(B), setequal(B$GEOID20, J$GEOID20))
lg("blocks %s, people %s", fmt(nrow(B)), fmt(sum(J$tot)))
BL <- fread(inp(prep_file("ms_res_buildings.csv.gz")), colClasses = list(character = "GEOID20"))
RA <- fread(inp(file.path(BD, "res_attrs.csv.gz")), colClasses = list(character = "GEOID20"))
stopifnot(nrow(RA) == nrow(BL), identical(RA$GEOID20, BL$GEOID20))
BL[, prim_occ := RA$prim_occ]
UN <- fread(inp(file.path(BD, "unclassified.csv.gz")), colClasses = list(character = "GEOID20"))[GEOID20 %in% J$GEOID20]
FN <- fread(inp(file.path(BD, "fallback_nearest.csv.gz")), colClasses = list(character = c("GEOID20", "nearest_block")))[GEOID20 %in% J$GEOID20]
stopifnot(!anyNA(BL[, .(GEOID20, x, y, fp_m2)]), all(BL$GEOID20 %in% J$GEOID20), uniqueN(FN$GEOID20) == nrow(FN))
MFAM <- "Multi - Family Dwelling"
lg("residential buildings %s in %s blocks; multi-family (%s) %s; Unclassified %s (50-600 m2: %s); fallback blocks with a nearest building %s",
   fmt(nrow(BL)), fmt(uniqueN(BL$GEOID20)), MFAM, fmt(BL[prim_occ == MFAM, .N]), fmt(nrow(UN)), fmt(UN[fp_m2 >= 50 & fp_m2 <= 600, .N]), fmt(nrow(FN)))
stopifnot(BL[prim_occ == MFAM, .N] > 0)
MF <- fread(inp(prep_file("noise_layers_manifest.csv"))); MF[, layer := sprintf("%s_%d", mode, release)]
stopifnot(all(c(MAIN, SEC) %in% MF$layer))

hfun <- function(df) {
  v <- df$value; cf <- df$coverage_fraction; ok <- !is.na(v)
  out <- data.frame(bin = c(-2L, -1L), w = c(0, sum(cf[!ok])), e = 0, l = c(if (any(ok)) max(v[ok]) else NA_real_, 0))
  if (any(ok)) { a <- rowsum(cbind(cf[ok], cf[ok] * 10^(v[ok] / 10), cf[ok] * v[ok]), floor(v[ok]))
    out <- rbind(out, data.frame(bin = as.integer(rownames(a)), w = a[, 1], e = a[, 2], l = a[, 3])) }
  out
}
area_hist <- function(r, key, s) {
  t0 <- Sys.time()
  rr <- if (all(s == 0)) r else shift(r, dx = -s[1], dy = -s[2])
  H <- as.data.table(exact_extract(rr, B, fun = hfun, summarize_df = TRUE, append_cols = "GEOID20", progress = FALSE))
  H <- H[bin != -1L | w > 0]
  stopifnot(H[bin >= 0, all(bin >= 45 & bin <= 125)])
  cov <- H[bin >= -1, .(w_in = sum(w)), by = GEOID20]
  cov <- merge(J[, .(GEOID20, A = area_m2 / 900, tot)], cov, by = "GEOID20", all.x = TRUE)[is.na(w_in), w_in := 0]
  cov[, frac := w_in / A]
  lg("  area %-14s %-16s %4.0fs | rows %s | blocks wholly outside extent (<0.1%%) %s (%s people) | partly outside %s (%s people) | frac > 1.001: %d",
     key, shname(s), as.numeric(difftime(Sys.time(), t0, units = "secs")), fmt(nrow(H)), fmt(cov[frac < 1e-3, .N]), fmt(cov[frac < 1e-3, sum(tot)]),
     fmt(cov[frac >= 1e-3 & frac < 0.999, .N]), fmt(cov[frac >= 1e-3 & frac < 0.999, sum(tot)]), cov[frac > 1.001, .N])
  stopifnot(cov[frac > 1.001, .N] == 0)
  H[, `:=`(layer = key, shift = shname(s))]
  H
}

# ---- building sampling ----
val_at <- function(r, X, Y) { cell <- cellFromXY(r, cbind(X, Y)); v <- rep(NA_real_, length(cell)); ok <- !is.na(cell); v[ok] <- r[cell[ok]][, 1]; list(v = v, inext = ok) }
E40 <- 10^4.0
bilinear_db <- function(r, X, Y) {   # energy interpolation between the 4 nearest cell centres; NA -> 40 dB
  e <- ext(r); rs <- res(r); cxf <- (X - e[1]) / rs[1] - 0.5; cyf <- (e[4] - Y) / rs[2] - 0.5
  c0 <- floor(cxf); r0 <- floor(cyf); fx <- cxf - c0; fy <- cyf - r0
  g <- function(cc, rr) { ok <- cc >= 0 & rr >= 0 & cc < ncol(r) & rr < nrow(r); v <- rep(NA_real_, length(cc)); v[ok] <- r[cellFromRowCol(r, rr[ok] + 1, cc[ok] + 1)][, 1]; ifelse(is.na(v), E40, 10^(v / 10)) }
  E <- (1 - fx) * (1 - fy) * g(c0, r0) + fx * (1 - fy) * g(c0 + 1, r0) + (1 - fx) * fy * g(c0, r0 + 1) + fx * fy * g(c0 + 1, r0 + 1)
  L <- 10 * log10(E); L[L < 45] <- NA_real_; L
}
ANG16 <- seq(0, 2 * pi, length.out = 17)[-17]; ANG8 <- seq(0, 2 * pi, length.out = 9)[-9]
facade_db <- function(r, X, Y, fp) {   # highest cell value within sqrt(fp/pi) + 3 m
  rad <- sqrt(fp / pi) + 3; best <- val_at(r, X, Y)$v
  for (a in ANG16) { v <- val_at(r, X + rad * cos(a), Y + rad * sin(a))$v; best <- pmax(best, v, na.rm = TRUE) }
  for (a in ANG8) { v <- val_at(r, X + rad / 2 * cos(a), Y + rad / 2 * sin(a))$v; best <- pmax(best, v, na.rm = TRUE) }
  best
}
binrows <- function(G, fp, v, inext, variant, s) {
  X <- data.table(GEOID20 = G, fp = fp, v = v, inext = inext)
  X[, bin := fifelse(inext, fifelse(is.na(v), -1L, as.integer(floor(v))), -3L)]
  h <- X[, .(w = sum(fp), n = .N, e = sum(fp * fifelse(is.na(v), 0, 10^(v / 10))), l = sum(fp * fifelse(is.na(v), 0, v)),
             en = sum(fifelse(is.na(v), 0, 10^(v / 10))), ln = sum(fifelse(is.na(v), 0, v))), by = .(GEOID20, bin)]
  lg("  bldg %-14s %-9s %-16s | buildings %s, outside extent %s; below 45 dB %.1f%% of footprint; >= 55 dB %.2f%%; >= 65 dB %.3f%%",
     KEY, variant, shname(s), fmt(nrow(X)), fmt(X[inext == FALSE, .N]), 100 * X[bin == -1L, sum(fp)] / sum(X$fp), 100 * X[bin >= 55, sum(fp)] / sum(X$fp), 100 * X[bin >= 65, sum(fp)] / sum(X$fp))
  h[, `:=`(shift = shname(s), variant = variant)]
}

UNs <- UN[fp_m2 >= 50 & fp_m2 <= 600]
for (KEY in c(MAIN, SEC)) {
  f <- noise_file(KEY); r <- rast(inp(f)); stopifnot(crs(r, describe = TRUE)$code == "5070", st_crs(B) == st_crs(crs(r)))
  ref <- REFSH[[KEY]]; isM <- KEY %in% MAIN
  shifts_a <- unique(list(c(0, 0), ref, OFF_OLD[[KEY]]))
  for (s in shifts_a) wcsv(area_hist(r, KEY, s), file.path(OD, sprintf("area_%s_%s.csv.gz", KEY, shname(s))))
  HB <- list()
  pt_shifts <- unique(c(list(c(0, 0), ref, OFF_OLD[[KEY]]), if (isM) lapply(RING, function(d) ref + d)))
  for (s in pt_shifts) { a <- val_at(r, BL$x + s[1], BL$y + s[2]); HB[[length(HB) + 1]] <- binrows(BL$GEOID20, BL$fp_m2, a$v, a$inext, "point", s) }
  if (isM) {
    for (s in unique(list(c(0, 0), ref))) {
      inx <- val_at(r, BL$x + s[1], BL$y + s[2])$inext
      HB[[length(HB) + 1]] <- binrows(BL$GEOID20, BL$fp_m2, bilinear_db(r, BL$x + s[1], BL$y + s[2]), inx, "bilinear", s)
      HB[[length(HB) + 1]] <- binrows(BL$GEOID20, BL$fp_m2, facade_db(r, BL$x + s[1], BL$y + s[2], BL$fp_m2), inx, "facade", s)
      for (uv in c("unc_all", "unc_size")) { U <- if (uv == "unc_all") UN else UNs
        G <- c(BL$GEOID20, U$GEOID20); a <- val_at(r, c(BL$x, U$x) + s[1], c(BL$y, U$y) + s[2])
        HB[[length(HB) + 1]] <- binrows(G, c(BL$fp_m2, U$fp_m2), a$v, a$inext, uv, s) }
      if (nrow(FN)) { a <- val_at(r, FN$x + s[1], FN$y + s[2]); HB[[length(HB) + 1]] <- binrows(FN$GEOID20, rep(1, nrow(FN)), a$v, a$inext, "fbnear", s) }
    }
    # registration-averaged: energy mean over the reference shift and its ring (NA -> 40 dB)
    sh9 <- c(list(ref), lapply(RING, function(d) ref + d)); Esum <- 0; inx <- val_at(r, BL$x + ref[1], BL$y + ref[2])$inext
    for (s in sh9) { v <- val_at(r, BL$x + s[1], BL$y + s[2])$v; Esum <- Esum + ifelse(is.na(v), E40, 10^(v / 10)) }
    Lr <- 10 * log10(Esum / length(sh9)); Lr[Lr < 45] <- NA_real_
    HB[[length(HB) + 1]] <- binrows(BL$GEOID20, BL$fp_m2, Lr, inx, "regavg", ref)
    a <- val_at(r, BL$x + ref[1], BL$y + ref[2])
    for (m in c(4, 10)) HB[[length(HB) + 1]] <- binrows(BL$GEOID20, BL$fp_m2 * fifelse(BL$prim_occ %in% MFAM, m, 1), a$v, a$inext, paste0("mf", m), ref)
  }
  HB <- rbindlist(HB); HB[, layer := KEY]
  stopifnot(HB[variant == "point", uniqueN(shift)] == length(pt_shifts))
  wcsv(HB, file.path(OD, sprintf("bldg_%s.csv.gz", KEY))); flush_log(); rm(r, HB); gc()
}

## (C) near-road exclusion ------------------------------------------------------------------------------------------------
NR_LAYERS <- c("road_2020", "road_2022", "combined_2020", "combined_2022")
NR_BUF <- c(15, 30)
hfun_nr <- function(df) { keep <- is.na(df$value) | df$value != -999; hfun(df[keep, , drop = FALSE]) }   # -999 = cell within the buffer
LNR <- list()
for (KEY in NR_LAYERS) {
  f <- noise_file(KEY); r <- rast(inp(f)); stopifnot(crs(r, describe = TRUE)$code == "5070")
  yr <- if (as.integer(sub(".*_", "", KEY)) <= 2020) 2020L else 2022L
  if (is.null(LNR[[as.character(yr)]])) {
    zs <- list.files(raw_file("census_tiger/roads", yr), sprintf("^tl_%d_28\\d{3}_roads\\.zip$", yr), full.names = TRUE)
    L <- do.call(rbind, lapply(zs, function(z) { x <- st_read(file.path("/vsizip", z), quiet = TRUE); x[x$MTFCC %in% c("S1100", "S1200", "S1400"), "MTFCC"] }))
    L <- st_transform(L, 5070); stopifnot(st_crs(L) == st_crs(5070))
    lg("part C: TIGER %d S1100-S1400 centre lines %s from %d county files", yr, fmt(nrow(L)), length(zs))
    LNR[[as.character(yr)]] <- L
  }
  L <- LNR[[as.character(yr)]]
  for (bm in NR_BUF) {
    t0 <- Sys.time()
    P <- vect(st_buffer(st_geometry(L), bm))
    mk <- rasterize(P, r, field = 1, background = 0, touches = FALSE)     # 1 = cell centre within bm of a centre line
    rm_ <- ifel(mk == 1, -999, r)
    H <- as.data.table(exact_extract(rm_, B, fun = hfun_nr, summarize_df = TRUE, append_cols = "GEOID20", progress = FALSE))
    H <- H[bin != -1L | w > 0]; stopifnot(H[bin >= 0, all(bin >= 45 & bin <= 125)])
    lg("  near-road %-14s %2d m %4.0fs | rows %s | cells within the buffer among cells with a value: %.2f%%", KEY, bm,
       as.numeric(difftime(Sys.time(), t0, units = "secs")), fmt(nrow(H)), 100 * global((mk == 1) & !is.na(r), "sum", na.rm = TRUE)[[1]] / global(!is.na(r), "sum", na.rm = TRUE)[[1]])
    H[, `:=`(layer = KEY, shift = S0, buffer_m = bm)]
    wcsv(H, file.path(OD, sprintf("nearroad_%s_b%02d.csv.gz", KEY, bm))); flush_log(); rm(mk, rm_); gc()
  }
  rm(r); gc()
}
end_log()
