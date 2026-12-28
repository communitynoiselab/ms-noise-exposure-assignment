# Per block: NPS summer daytime L50 (area and building weighted) and distance to primary/secondary roads.
# Usage: Rscript R/03_block_covariates.R (from the repository root; see README.md for the data folders)
suppressMessages({ library(here); library(data.table); library(sf); library(terra); library(exactextractr) })
RAW <- Sys.getenv("MSNOISE_RAW", here("data/raw"))
OB <- Sys.getenv("MSNOISE_PREPARED", here("output/prepared"))
lg <- function(...) message(sprintf(...))
inp <- function(f) f
fmt <- function(x) format(x, big.mark = ",", scientific = FALSE)
write_out <- function(dt, out) { tmp <- sub("(\\.csv(\\.gz)?)$", ".tmp\\1", out); fwrite(dt, tmp); stopifnot(file.rename(tmp, out)); lg("wrote  %s (%s rows, %d columns)", basename(out), fmt(nrow(dt)), ncol(dt)) }

# ---- blocks: geometry (raw) + people (script 02) ----
J <- fread(inp(file.path(OB, "ms_blocks_2020.csv.gz")), colClasses = list(character = c("GEOID20", "tract", "county")))
stopifnot(nrow(J) == 112241, sum(J$tot) == 2961279)
B <- st_read(file.path("/vsizip", inp(file.path(RAW, "census_blocks_2020/tl_2020_28_tabblock20.zip")), "tl_2020_28_tabblock20.shp"), quiet = TRUE)[, c("GEOID20", "INTPTLAT20", "INTPTLON20")]
B <- B[match(J$GEOID20, B$GEOID20), ]; stopifnot(identical(B$GEOID20, J$GEOID20))
lg("blocks %s, people %s", fmt(nrow(J)), fmt(sum(J$tot)))

# ---- distances ----
rz <- list.files(file.path(RAW, "census_tiger/roads/2020"), "^tl_2020_\\d{5}_roads\\.zip$", full.names = TRUE)
rfips <- sub("^tl_2020_(\\d{5})_roads\\.zip$", "\\1", basename(rz))
lg("road files: %d counties (MS %d; AL %d; AR %d; LA %d; TN %d)", length(rz), sum(substr(rfips, 1, 2) == "28"), sum(substr(rfips, 1, 2) == "01"),
   sum(substr(rfips, 1, 2) == "05"), sum(substr(rfips, 1, 2) == "22"), sum(substr(rfips, 1, 2) == "47"))
RD <- do.call(rbind, lapply(rz, function(z) { x <- st_read(file.path("/vsizip", z, sub("\\.zip$", ".shp", basename(z))), quiet = TRUE)
  x[x$MTFCC %in% c("S1100", "S1200"), c("LINEARID", "FULLNAME", "RTTYP", "MTFCC")] }))
RD <- st_transform(RD, 5070); RD <- RD[!duplicated(RD$LINEARID) | TRUE, ]
lg("road segments kept (S1100/S1200): %s (interstate RTTYP I: %s; S1100: %s; S1200: %s); duplicated LINEARID across county files: %s (harmless for distances)",
   fmt(nrow(RD)), fmt(sum(RD$RTTYP == "I" & RD$MTFCC == "S1100", na.rm = TRUE)), fmt(sum(RD$MTFCC == "S1100")), fmt(sum(RD$MTFCC == "S1200")), fmt(sum(duplicated(RD$LINEARID))))
lg("interstate-coded segments by MTFCC: %s", paste(RD[RD$RTTYP %in% "I", ]$MTFCC |> table() |> (\(t) sprintf("%s %d", names(t), t))(), collapse = "; "))
prz <- inp(file.path(RAW, "census_tiger/roads/2020/tl_2020_us_primaryroads.zip"))
PRN <- st_transform(st_read(file.path("/vsizip", prz, "tl_2020_us_primaryroads.shp"), quiet = TRUE), 5070)
lg("national primary roads: %s segments; MTFCC %s; RTTYP I %s", fmt(nrow(PRN)), paste(names(table(PRN$MTFCC)), table(PRN$MTFCC), collapse = "; "), fmt(sum(PRN$RTTYP %in% "I")))
CTY <- st_read(file.path("/vsizip", inp(file.path(RAW, "census_tiger/counties/tl_2020_us_county.zip")), "tl_2020_us_county.shp"), quiet = TRUE)
COV <- st_union(st_transform(CTY[CTY$GEOID %in% rfips, ], 5070))
stopifnot(all(rfips %in% CTY$GEOID))
COVB <- st_cast(st_boundary(COV), "MULTILINESTRING")
OUTC <- st_transform(CTY[!CTY$GEOID %in% rfips, "GEOID"], 5070) # counties whose roads are not loaded
# a distance can be cut only if a county without loaded roads lies within the distance found (open water beyond the
# coverage edge holds no road): check that exactly for points where the coverage edge is nearer than the road found
cut_flag <- function(p, d, e) { fl <- rep(FALSE, length(d)); cand <- which(d > e)
  if (length(cand)) fl[cand] <- lengths(st_intersects(st_buffer(p[cand, ], d[cand]), OUTC)) > 0; fl }
PRN <- PRN[PRN$MTFCC == "S1100", c("LINEARID", "FULLNAME", "RTTYP", "MTFCC")]
targets <- list(prim_sec = rbind(PRN, RD[RD$MTFCC == "S1200", ]))
EDGE <- c(prim_sec = TRUE) # TRUE: target layer limited to the road-coverage area
nearest_dist <- function(pts, tg) { i <- st_nearest_feature(pts, tg); as.numeric(st_distance(pts, tg[i, ], by_element = TRUE)) }
pts_block <- st_transform(st_as_sf(J[, .(GEOID20, lon = intptlon, lat = intptlat)], coords = c("lon", "lat"), crs = 4269), 5070)
stopifnot(st_crs(pts_block) == st_crs(RD))
DB <- data.table(GEOID20 = J$GEOID20); edge_b <- as.numeric(st_distance(pts_block, COVB))
for (k in names(targets)) {
  d <- nearest_dist(pts_block, targets[[k]]); set(DB, j = sprintf("dist_%s_m", k), value = round(d, 1))
  fl <- if (!EDGE[[k]]) rep(FALSE, length(d)) else cut_flag(pts_block, d, edge_b)
  if (EDGE[[k]]) lg("  %s: blocks with the coverage edge nearer than the road found %d; of these with a county lacking road files within that distance (flagged) %d", k, sum(d > edge_b), sum(fl))
  set(DB, j = sprintf("dist_%s_flag", k), value = fifelse(fl, "nearest road may lie outside the MS + adjacent-county road files", ""))
  lg("distance block internal point -> %-10s median %6.0f m, p95 %7.0f m, max %7.0f m; blocks flagged (nearest road may lie outside the loaded files) %d", k, median(d), quantile(d, .95), max(d), sum(fl)) }

# ---- NPS geospatial sound model (summer daytime L50 dBA, 270 m) ----
NPSF <- c(nps_l50_exist = "CONUS_L50dBA_sumDay_exi.tif")
B5 <- st_transform(B, 5070); RB <- fread(inp(file.path(OB, "ms_res_buildings.csv.gz")), colClasses = list(character = "GEOID20"))
NPB <- data.table(GEOID20 = J$GEOID20)
for (k in names(NPSF)) {
  r <- rast(inp(file.path(RAW, "nps_sound_model", NPSF[[k]])))
  pr <- crs(r, proj = TRUE); lg("NPS %s: %d x %d cells, %g m; CRS %s", k, nrow(r), ncol(r), res(r)[1], pr)
  stopifnot(grepl("+proj=aea", pr, fixed = TRUE), grepl("+lat_0=23", pr, fixed = TRUE), grepl("+lon_0=-96", pr, fixed = TRUE),
            grepl("+lat_1=29.5", pr, fixed = TRUE), grepl("+lat_2=45.5", pr, fixed = TRUE), grepl("+x_0=0 ", pr, fixed = TRUE), grepl("+y_0=0 ", pr, fixed = TRUE),
            grepl("+datum=NAD83|+ellps=GRS80", pr))
  crs(r) <- "EPSG:5070" # same Albers parameters (checked above): relabel, no resampling
  r <- crop(r, ext(vect(st_buffer(st_as_sfc(st_bbox(B5)), 2000))), snap = "out")
  v <- values(r, mat = FALSE)
  lg("NPS %s: MS window %s cells, NA %s; range %.1f-%.1f dB (median %.1f)", k, fmt(length(v)), fmt(sum(is.na(v))), min(v, na.rm = TRUE), max(v, na.rm = TRUE), median(v, na.rm = TRUE))
  energy <- k == "nps_l50_exist"
  ff <- function(df) { ok <- !is.na(df$value); if (!any(ok)) return(NA_real_); w <- df$coverage_fraction[ok]; x <- df$value[ok]
    if (energy) 10 * log10(sum(w * 10^(x / 10)) / sum(w)) else sum(w * x) / sum(w) }
  a <- exact_extract(r, B5, fun = ff, summarize_df = TRUE, progress = FALSE)
  cl <- cellFromXY(r, cbind(RB$x, RB$y)); bv <- rep(NA_real_, nrow(RB)); bv[!is.na(cl)] <- r[cl[!is.na(cl)]][, 1]
  W <- RB[, .(GEOID20, fp_m2, v = bv)][!is.na(v), .(b = if (energy) 10 * log10(sum(fp_m2 * 10^(v / 10)) / sum(fp_m2)) else sum(fp_m2 * v) / sum(fp_m2)), by = GEOID20]
  set(NPB, j = paste0(k, "_areaw"), value = round(a, 3))
  bb2 <- W$b[match(NPB$GEOID20, W$GEOID20)]; src <- fifelse(!is.na(bb2), "residential buildings", fifelse(is.na(a), "no value", "area fallback: no residential building with a value"))
  set(NPB, j = paste0(k, "_bldw"), value = round(fifelse(is.na(bb2), a, bb2), 3)); set(NPB, j = paste0(k, "_bldw_source"), value = src)
  lg("NPS %s per block: no area value %d blocks (%s people); building-weighted %s blocks, area fallback %s, no value %s; building points with no value %s",
     k, sum(is.na(a)), fmt(sum(J$tot[is.na(a)])), fmt(sum(src == "residential buildings")), fmt(sum(src == "area fallback: no residential building with a value")),
     fmt(sum(src == "no value")), fmt(sum(is.na(bv))))
}
JB <- merge(DB, NPB, by = "GEOID20"); stopifnot(nrow(JB) == nrow(J), uniqueN(JB$GEOID20) == nrow(J))
write_out(JB, file.path(OB, "ms_block_covariates.csv.gz"))
