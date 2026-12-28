# Registration of each BTS layer against TIGER roads and rails; synthetic-raster test; pixel conventions.
# Usage: Rscript R/04_registration.R (from the repository root; see README.md for the data folders)
source(here::here("R/functions.R"))
suppressMessages({ library(sf); library(terra); library(MASS) })
new_log("04_registration")
OD <- file.path(PRJ, "output/registration")
dir.create(OD, FALSE, TRUE); terraOptions(progress = 0, memfrac = 0.5)
RAW <- RAW_DIR
MF <- fread(inp(prep_file("noise_layers_manifest.csv"))); MF[, layer := sprintf("%s_%d", mode, release)]

read_lines <- function(yr) {
  zs <- list.files(file.path(RAW, "census_tiger/roads", yr), sprintf("^tl_%d_28\\d{3}_roads\\.zip$", yr), full.names = TRUE)
  L <- do.call(rbind, lapply(zs, function(z) { x <- st_read(file.path("/vsizip", z), quiet = TRUE); x[x$MTFCC %in% c("S1100", "S1200"), c("LINEARID", "MTFCC")] }))
  lg("TIGER %d county roads: %d files; primary/secondary lines %s", yr, length(zs), fmt(nrow(L)))
  L <- st_transform(L, 5070)
  rz <- file.path(RAW, "census_tiger/roads", yr, sprintf("tl_%d_us_rails.zip", yr)); inp(rz)
  R <- st_read(file.path("/vsizip", rz), quiet = TRUE)
  R <- st_transform(R, 5070)
  box <- st_as_sfc(st_bbox(L)); R <- R[lengths(st_intersects(R, box)) > 0, ]
  R <- data.frame(LINEARID = paste0("rail", seq_len(nrow(R))), MTFCC = "rail", geometry = st_geometry(R)) |> st_as_sf()
  lg("TIGER %d rail lines in the road bounding box: %s", yr, fmt(nrow(R)))
  rbind(L, R)
}

stations <- function(L, step = 150, half = 60, min_end = 75) {
  L <- st_cast(st_segmentize(L, 10), "LINESTRING", warn = FALSE)
  xy <- as.data.table(st_coordinates(L)); setnames(xy, c("x", "y", "lid")); xy[, id := L$LINEARID[lid]][, cls := L$MTFCC[lid]]
  xy[, s := c(0, cumsum(sqrt(diff(x)^2 + diff(y)^2))), by = lid]
  out <- xy[, { len <- max(s); if (len < 2 * min_end) NULL else {
    st <- seq(min_end, len - min_end, by = step)
    px <- approx(s, x, st)$y; py <- approx(s, y, st)$y
    ax <- approx(s, x, st - half)$y; ay <- approx(s, y, st - half)$y; bx <- approx(s, x, st + half)$y; by_ <- approx(s, y, st + half)$y
    a1 <- atan2(py - ay, px - ax); a2 <- atan2(by_ - py, bx - px); bend <- abs(((a2 - a1 + pi) %% (2 * pi)) - pi) * 180 / pi
    th <- atan2(by_ - ay, bx - ax)
    .(id = id[1], cls = cls[1], x = px, y = py, nx = -sin(th), ny = cos(th), bend = bend) } }, by = lid]
  out[bend < 3]
}

TT <- seq(-90, 90, 3)
bilin_energy <- function(r, X, Y) {   # bilinear interpolation of 10^(L/10) from cell centres; NA (< 45 dB) taken as 45 dB
  e <- ext(r); rs <- res(r)
  cxf <- (X - e[1]) / rs[1] - 0.5; cyf <- (e[4] - Y) / rs[2] - 0.5
  c0 <- floor(cxf); r0 <- floor(cyf); fx <- cxf - c0; fy <- cyf - r0
  get <- function(cc, rr) { ok <- cc >= 0 & rr >= 0 & cc < ncol(r) & rr < nrow(r); v <- rep(NA_real_, length(cc))
    v[ok] <- r[cellFromRowCol(r, rr[ok] + 1, cc[ok] + 1)][, 1]; ifelse(is.na(v), 10^4.5, 10^(v / 10)) }
  (1 - fx) * (1 - fy) * get(c0, r0) + fx * (1 - fy) * get(c0 + 1, r0) + (1 - fx) * fy * get(c0, r0 + 1) + fx * fy * get(c0 + 1, r0 + 1)
}
peaks <- function(r, S) {
  n <- nrow(S); X <- outer(S$x, TT * 0, "+") + outer(S$nx, TT); Y <- outer(S$y, TT * 0, "+") + outer(S$ny, TT)
  E <- matrix(bilin_energy(r, as.vector(X), as.vector(Y)), n, length(TT))
  im <- max.col(E, ties.method = "first"); pk <- 10 * log10(E[cbind(seq_len(n), im)])
  p <- vapply(seq_len(n), function(i) { w <- which(abs(TT - TT[im[i]]) <= 24); e <- E[i, w] - min(E[i, w]); sum(TT[w] * e) / sum(e) }, 0)
  ends <- 10 * log10(pmax(E[, 1], E[, length(TT)]))
  S[, `:=`(peak_db = pk, p = p, contrast = pk - ends)]
  S[, keep := peak_db >= 55 & contrast >= 5 & abs(p) <= 60 & is.finite(p)]
  S
}
fit_d <- function(S) {
  f <- suppressWarnings(rlm(p ~ 0 + nx + ny, data = S, maxit = 50)); co <- coef(f)
  ns <- S[abs(nx) > 0.94]; ew <- S[abs(ny) > 0.94]
  c(dx = unname(co["nx"]), dy = unname(co["ny"]), dx_ns = if (nrow(ns) > 20) median(ns$p / ns$nx) else NA_real_,
    dy_ew = if (nrow(ew) > 20) median(ew$p / ew$ny) else NA_real_, n = nrow(S), n_ns = nrow(ns), n_ew = nrow(ew))
}

LAYERS_R <- c(sprintf("road_%d", c(2016, 2018, 2020, 2022)), sprintf("combined_%d", c(2020, 2022)), sprintf("rail_%d", c(2020, 2022)))
SL <- list(); RES <- list(); LN <- list()
set.seed(20261227)
for (ly in LAYERS_R) {
  yr <- as.integer(sub(".*_", "", ly)); ty <- if (yr <= 2020) 2020L else 2022L
  if (is.null(LN[[as.character(ty)]])) { L <- read_lines(ty); LN[[as.character(ty)]] <- list(L = L, S = stations(L)) }
  S0s <- copy(LN[[as.character(ty)]]$S)
  src <- if (grepl("^rail", ly)) "rail" else c("S1100", "S1200")
  S0s <- S0s[cls %in% src]
  if (nrow(S0s) > 40000) S0s <- S0s[sort(sample.int(.N, 40000))]
  r <- rast(inp(noise_file(ly))); stopifnot(crs(r, describe = TRUE)$code == "5070")
  t0 <- Sys.time(); S <- peaks(r, S0s); K <- S[keep == TRUE]
  est <- fit_d(K)
  NBOOT <- 300; lg("%s: %d bootstrap resamples of lines", ly, NBOOT)
  bt <- replicate(NBOOT, { ids <- unique(K$id); b <- sample(ids, length(ids), TRUE)
    KB <- K[data.table(id = b), on = "id", allow.cartesian = TRUE]; fit_d(KB)[c("dx", "dy", "dx_ns", "dy_ew")] })
  ci <- apply(bt, 1, quantile, c(.025, .975), na.rm = TRUE)
  e <- ext(r); org <- c(e[1] %% 30, e[3] %% 30)
  RES[[ly]] <- data.table(layer = ly, source = paste(src, collapse = "+"), stations = nrow(S), stations_kept = nrow(K), lines_kept = uniqueN(K$id),
                          dx = est["dx"], dx_lo = ci[1, "dx"], dx_hi = ci[2, "dx"], dy = est["dy"], dy_lo = ci[1, "dy"], dy_hi = ci[2, "dy"],
                          dx_ns = est["dx_ns"], dx_ns_lo = ci[1, "dx_ns"], dx_ns_hi = ci[2, "dx_ns"], n_ns = est["n_ns"],
                          dy_ew = est["dy_ew"], dy_ew_lo = ci[1, "dy_ew"], dy_ew_hi = ci[2, "dy_ew"], n_ew = est["n_ew"],
                          origin_x_mod30 = org[1], origin_y_mod30 = org[2],
                          old_dx = if (!is.null(OFF_OLD[[ly]])) OFF_OLD[[ly]][1] else NA_real_, old_dy = if (!is.null(OFF_OLD[[ly]])) OFF_OLD[[ly]][2] else NA_real_)
  SL[[ly]] <- K[, .(layer = ly, id, cls, x = round(x, 1), y = round(y, 1), nx = round(nx, 4), ny = round(ny, 4), peak_db = round(peak_db, 2), p = round(p, 2))]
  with(RES[[ly]], lg("%-14s stations %s, kept %s (%s lines) %3.0fs | d = (%+.1f [%+.1f, %+.1f], %+.1f [%+.1f, %+.1f]) m | N-S only dx %+.1f [%+.1f, %+.1f] (n %d) | E-W only dy %+.1f [%+.1f, %+.1f] (n %d) | grid origin mod 30 (%.2f, %.2f) | old method (%+.1f, %+.1f)",
     ly, fmt(stations), fmt(stations_kept), fmt(lines_kept), as.numeric(difftime(Sys.time(), t0, units = "secs")), dx, dx_lo, dx_hi, dy, dy_lo, dy_hi, dx_ns, dx_ns_lo, dx_ns_hi, n_ns, dy_ew, dy_ew_lo, dy_ew_hi, n_ew,
     origin_x_mod30, origin_y_mod30, old_dx, old_dy))
  flush_log(); rm(r); gc()
}
RG <- rbindlist(RES)

## grid-phase test: offset - grid origin (mod 30, wrapped to (-15, 15]) constant across grids? -----------------------------------
wrap <- function(v) ((v + 15) %% 30) - 15
RG[, `:=`(phase_x = wrap(dx - origin_x_mod30), phase_y = wrap(dy - origin_y_mod30))]
lg("grid-phase test: offset minus grid origin, wrapped to (-15, 15] m: x %s; y %s",
   paste(sprintf("%s %+.1f", RG$layer, RG$phase_x), collapse = ", "), paste(sprintf("%s %+.1f", RG$layer, RG$phase_y), collapse = ", "))

## 4. building co-registration with TIGER ----------------------------------------------------------------------------------
CO <- list()
sz <- inp(file.path(RAW, "usa_structures/Deliverable20250606MS.zip")); SG <- file.path("/vsizip", sz, "MS_Structures.gdb")
cty_b <- c("28049", "28047", "28033")
for (cf in cty_b) {
  rz <- file.path(RAW, "census_tiger/roads/2020", sprintf("tl_2020_%s_roads.zip", cf))
  RD <- st_transform(st_read(file.path("/vsizip", rz), quiet = TRUE), 5070); RD <- RD[RD$MTFCC %in% c("S1100", "S1200", "S1400"), ]
  bb <- st_as_text(st_as_sfc(st_bbox(st_transform(RD, 4326))))
  F <- st_read(SG, layer = "MS_Structures", wkt_filter = bb, quiet = TRUE)
  F <- st_transform(F[, "OCC_CLS"], 5070); F <- F[lengths(st_intersects(F, st_as_sfc(st_bbox(RD)))) > 0, ]
  Fg <- st_geometry(F); rl <- st_geometry(RD)
  if (length(Fg) > 30000) Fg <- Fg[sort(sample.int(length(Fg), 30000))]   # random 30,000 footprints per county (seeded)
  for (ax in c("x", "y")) for (s in seq(-10, 10, 2)) {
    g <- Fg + if (ax == "x") c(s, 0) else c(0, s); st_crs(g) <- 5070
    CO[[length(CO) + 1]] <- data.table(county = cf, axis = ax, shift_m = s, footprints = length(g), crossing_road = sum(lengths(st_intersects(g, rl)) > 0))
  }
  x <- rbindlist(CO)[county == cf]
  lg("building co-registration %s: %s footprints; footprints crossing a road centre line by shift: x %s | y %s", cf, fmt(length(Fg)),
     paste(sprintf("%+d:%d", x[axis == "x", shift_m], x[axis == "x", crossing_road]), collapse = " "), paste(sprintf("%+d:%d", x[axis == "y", shift_m], x[axis == "y", crossing_road]), collapse = " "))
  flush_log()
}
CO <- rbindlist(CO)

## choice of reference shift per layer ---------------------------------------------------------------------------------------
# rule: the layer's estimated offset (rounded to 2.5 m) becomes its reference shift when its 95% interval excludes 0 on
# that axis; otherwise 0 on that axis. Layers without an estimate take the layer on the same grid: rail 2020 -> combined
# 2020 (rail estimate itself if its intervals are tighter); aviation 2016-2020 -> no line source and grids of their own:
# shift 0 (logged); aviation 2022 -> shift 0 too: road and rail on the same grid have different displacements, so the
# displacement belongs to the source model, not the grid, and aviation (no line source) cannot borrow another mode's.
# Combined layers take the road estimate (road lines); their rail part may sit on the rail displacement (caveat).
r25 <- function(v) round(v / 2.5) * 2.5
RG[, `:=`(ref_dx = fifelse(dx_lo > 0 | dx_hi < 0, r25(dx), 0), ref_dy = fifelse(dy_lo > 0 | dy_hi < 0, r25(dy), 0))]
CH <- data.table(layer = c(MAIN, SEC))
CH <- merge(CH, RG[, .(layer, ref_dx, ref_dy, est_from = layer)], by = "layer", all.x = TRUE)
same_grid <- c(rail_2022 = "rail_2022", combined_2022 = "combined_2022", rail_2020 = "rail_2020")   # aviation: none (the displacement differs by source on one grid: road vs rail)
for (k in names(same_grid)) if (k %in% CH$layer && is.na(CH[layer == k, ref_dx]) && same_grid[[k]] %in% RG$layer)
  CH[layer == k, `:=`(ref_dx = RG[layer == same_grid[[k]], ref_dx], ref_dy = RG[layer == same_grid[[k]], ref_dy], est_from = same_grid[[k]])]
CH[is.na(ref_dx), `:=`(ref_dx = 0, ref_dy = 0, est_from = "none (no line source on this grid): shift 0")]
for (i in seq_len(nrow(CH))) lg("reference shift %-14s (%+.1f, %+.1f) m  [from %s]", CH$layer[i], CH$ref_dx[i], CH$ref_dy[i], CH$est_from[i])
{
  wcsv(merge(CH, RG[, !c("ref_dx", "ref_dy"), with = FALSE], by = "layer", all.x = TRUE), file.path(OD, "registration_offsets.csv"))
  wcsv(rbindlist(SL), file.path(OD, "registration_stations.csv.gz"))
  wcsv(CO, file.path(OD, "building_coregistration.csv"))
}

## 6. synthetic-raster test of the estimator --------------------------------------------------------------------------------
# truth d: the synthetic raster is the profile around the TIGER lines moved by +d (value for a location read at location + d,
# the convention of script 06), so the estimator should return d.
SYN_OFF <- list(c(0, 0), c(10, -5), c(-12.5, 7.5), c(20, 10), c(3.7, -8.2), c(0, -27.5))
syn_db <- function(dist) { v <- 78 - 15 * log10(pmax(dist, 4) / 4); v[v < 45] <- NA_real_; v }
SY <- list()
cty_s <- c("28049", "28047")
grids <- MF[layer %in% c("road_2020", "rail_2020")]
for (cf in cty_s) {
  rz <- file.path(RAW, "census_tiger/roads/2020", sprintf("tl_2020_%s_roads.zip", cf))
  Lc <- st_transform(st_read(file.path("/vsizip", rz), quiet = TRUE), 5070); Lc <- Lc[Lc$MTFCC %in% c("S1100", "S1200"), c("LINEARID", "MTFCC")]
  Sc <- stations(Lc); bb <- st_bbox(Lc)
  for (g in seq_len(nrow(grids))) {
    org <- c(grids$xmin[g], grids$ymax[g])
    x0 <- org[1] + floor((bb[["xmin"]] - 300 - org[1]) / 30) * 30; y1 <- org[2] - floor((org[2] - bb[["ymax"]] - 300) / 30) * 30
    nc <- ceiling((bb[["xmax"]] + 300 - x0) / 30); nr <- ceiling((y1 - bb[["ymin"]] + 300) / 30)
    tmpl <- rast(nrows = nr, ncols = nc, xmin = x0, xmax = x0 + nc * 30, ymin = y1 - nr * 30, ymax = y1, crs = "EPSG:5070")
    cases <- c(lapply(SYN_OFF, function(d) list(d = d, conv = "cell centre")), list(list(d = c(0, 0), conv = "upper-left cell corner")))
    for (cs in cases) {
      d <- cs$d
      # corner convention: the value stored for a cell is the one at its upper-left corner (centre + (-15, +15)), i.e. the
      # surface is read 15 m west and north of the centre: the lines appear moved by (+15, -15)
      sh <- if (cs$conv == "cell centre") d else d + c(15, -15)
      Ls <- st_geometry(Lc) + sh; st_crs(Ls) <- 5070
      rs <- app(distance(tmpl, vect(Ls)), syn_db)
      S <- peaks(rs, copy(Sc)); K <- S[keep == TRUE]; est <- fit_d(K)
      SY[[length(SY) + 1]] <- data.table(county = cf, grid = grids$layer[g], grid_origin_x_mod30 = org[1] %% 30, grid_origin_y_mod30 = org[2] %% 30,
                                         value_convention = cs$conv, true_dx = d[1], true_dy = d[2], stations_kept = nrow(K), est_dx = est[["dx"]], est_dy = est[["dy"]],
                                         err_dx = est[["dx"]] - sh[1], err_dy = est[["dy"]] - sh[2])
      with(SY[[length(SY)]], lg("synthetic %s %-9s grid (origin mod 30 %.2f, %.2f) %-22s true (%+.1f, %+.1f): estimated (%+.2f, %+.2f) from %s stations; error vs %s (%+.2f, %+.2f) m",
        county, grid, grid_origin_x_mod30, grid_origin_y_mod30, value_convention, true_dx, true_dy, est_dx, est_dy, fmt(stations_kept),
        if (value_convention == "cell centre") "truth" else "truth + half cell (+15, -15)", err_dx, err_dy))
    }
    flush_log()
  }
}
SY <- rbindlist(SY)
lg("synthetic test summary (cell-centre cases, %d): |error| x median %.2f m, max %.2f m; y median %.2f m, max %.2f m", SY[value_convention == "cell centre", .N],
   SY[value_convention == "cell centre", median(abs(err_dx))], SY[value_convention == "cell centre", max(abs(err_dx))],
   SY[value_convention == "cell centre", median(abs(err_dy))], SY[value_convention == "cell centre", max(abs(err_dy))])

## 7. pixel conventions ------------------------------------------------------------------------------------------------------
gi <- function(src) { x <- tryCatch(sf::gdal_utils("info", src, quiet = TRUE), error = function(e) "")
  aop <- regmatches(x, regexpr("AREA_OR_POINT=[A-Za-z]+", x)); org <- regmatches(x, regexpr("Origin = [(][^)]*[)]", x))
  c(area_or_point = if (length(aop)) sub("AREA_OR_POINT=", "", aop) else "not set", origin = if (length(org)) sub("Origin = ", "", org) else "") }
PX <- rbindlist(lapply(c(MAIN, SEC), function(ly) { m <- MF[layer == ly]
  z <- list.files(file.path(RAW, "bts_noise"), paste0("^", m$source_zip, "$"), recursive = TRUE, full.names = TRUE)[1]
  src <- if (m$source_type == "GeoTIFF") file.path("/vsizip", z, m$source_layer) else
    sprintf("OpenFileGDB:%s:%s", file.path("/vsizip", z, sub(":.*", "", m$source_layer)), sub(".*:", "", m$source_layer))
  a <- gi(src); b <- gi(noise_file(ly))
  if (a[["origin"]] == "") a[["area_or_point"]] <- "not readable by GDAL here (01_noise_layers.R decoder)"
  data.table(layer = ly, source_zip = m$source_zip, source_layer = m$source_layer, source_type = m$source_type, manifest_origin = sprintf("(%.6f, %.6f)", m$xmin, m$ymax), source_area_or_point = a[["area_or_point"]],
             source_origin = a[["origin"]], ms_area_or_point = b[["area_or_point"]], ms_origin = b[["origin"]]) }))
for (i in seq_len(nrow(PX))) with(PX[i], lg("pixel convention %-14s source %s (%s): AREA_OR_POINT %s, origin %s | Mississippi layer: AREA_OR_POINT %s, origin %s",
                                           layer, source_layer, source_type, source_area_or_point, source_origin, ms_area_or_point, ms_origin))
{ wcsv(SY, file.path(OD, "synthetic_test.csv")); wcsv(PX, file.path(OD, "pixel_conventions.csv")) }
end_log()
