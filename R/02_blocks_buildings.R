# 2020 blocks with PL 94-171 people, and USA Structures residential building points per block.
# Usage: Rscript R/02_blocks_buildings.R (from the repository root; see README.md for the data folders)
suppressMessages({ library(here); library(data.table); library(jsonlite); library(sf) })
RAW <- Sys.getenv("MSNOISE_RAW", here("data/raw"))
OD_B <- Sys.getenv("MSNOISE_PREPARED", here("output/prepared"))
dir.create(OD_B, showWarnings = FALSE, recursive = TRUE)
lg <- function(...) message(sprintf(...))
inp <- function(f) f
fmt <- function(x) format(x, big.mark = ",", scientific = FALSE)
write_gz <- function(dt, out) { tmp <- sub("\\.csv\\.gz$", ".tmp.csv.gz", out); fwrite(dt, tmp); stopifnot(file.rename(tmp, out)); lg("wrote  %s (%s rows, %d columns)", basename(out), fmt(nrow(dt)), ncol(dt)) }

# ---- (1) blocks ----
bz <- inp(file.path(RAW, "census_blocks_2020/tl_2020_28_tabblock20.zip"))
B <- st_read(file.path("/vsizip", bz, "tl_2020_28_tabblock20.shp"), quiet = TRUE)
lg("blocks read: %s; CRS %s; POP20 total %s", fmt(nrow(B)), st_crs(B)$input, fmt(sum(B$POP20)))
stopifnot(nrow(B) == 112241, sum(B$POP20) == 2961279, uniqueN(B$GEOID20) == nrow(B), all(nchar(B$GEOID20) == 15), all(st_is_valid(B)))
B <- st_transform(B, 5070); stopifnot(st_crs(B) == st_crs(5070))
B$area_m2 <- as.numeric(st_area(B))
r_area <- B$area_m2 / (B$ALAND20 + B$AWATER20)
lg("block area (EPSG:5070) / (ALAND20 + AWATER20): median %.5f, p1 %.4f, p99 %.4f", median(r_area), quantile(r_area, .01), quantile(r_area, .99))

# ---- P2 ----
pf <- list.files(file.path(RAW, "census_decennial_2020/pl_p2_blocks_ms"), "^P2_blocks_28[0-9]{3}\\.json$", full.names = TRUE)
other <- setdiff(list.files(file.path(RAW, "census_decennial_2020/pl_p2_blocks_ms")), basename(pf))
lg("P2 county files: %d (not used: %s)", length(pf), paste(other, collapse = ", "))
stopifnot(length(pf) == 82)
VARS <- c(tot = "P2_001N", hisp = "P2_002N", nonhisp = "P2_003N", nhwhite = "P2_005N", nhblack = "P2_006N", nhaian = "P2_007N",
          nhasian = "P2_008N", nhnhpi = "P2_009N", nhsor = "P2_010N", nhtwo = "P2_011N")
dupcols <- 0L
P <- rbindlist(lapply(pf, function(f) {
  d <- fromJSON(f); h <- d[1, ]; dupcols <<- dupcols + sum(duplicated(h))
  g <- function(v) d[-1, match(v, h)] # first match: P2_blocks_28001.json repeats GEO_ID
  dt <- data.table(GEOID20 = paste0(g("state"), g("county"), g("tract"), g("block")), geo_id = g("GEO_ID"))
  for (k in names(VARS)) set(dt, j = k, value = as.integer(g(VARS[[k]])))
  dt }))
lg("P2 rows %s; duplicated header names across files %d (GEO_ID twice in P2_blocks_28001.json; first copy used)", fmt(nrow(P)), dupcols)
stopifnot(uniqueN(P$GEOID20) == nrow(P), all(P$geo_id == paste0("1000000US", P$GEOID20)), !anyNA(P[, names(VARS), with = FALSE]))
P[, geo_id := NULL]
P[, nhother := nhnhpi + nhsor + nhtwo]
lg("P2 checks: hisp + nonhisp = total in %s of %s blocks; NH White+Black+AIAN+Asian+other = nonhisp in %s blocks",
   fmt(P[hisp + nonhisp == tot, .N]), fmt(nrow(P)), fmt(P[nhwhite + nhblack + nhaian + nhasian + nhother == nonhisp, .N]))
stopifnot(P[hisp + nonhisp != tot, .N] == 0, P[nhwhite + nhblack + nhaian + nhasian + nhother != nonhisp, .N] == 0)
lg("P2 totals: people %s; Hispanic %s; NH White %s; NH Black %s; NH Asian %s; NH AIAN %s; NH other/multiple %s",
   fmt(sum(P$tot)), fmt(sum(P$hisp)), fmt(sum(P$nhwhite)), fmt(sum(P$nhblack)), fmt(sum(P$nhasian)), fmt(sum(P$nhaian)), fmt(sum(P$nhother)))

# join
BA <- as.data.table(st_drop_geometry(B))[, .(GEOID20, county = paste0(STATEFP20, COUNTYFP20), tract = paste0(STATEFP20, COUNTYFP20, TRACTCE20),
                                             ur20 = UR20, aland_m2 = ALAND20, awater_m2 = AWATER20, area_m2, intptlat = as.numeric(INTPTLAT20),
                                             intptlon = as.numeric(INTPTLON20), pop20 = POP20, housing20 = HOUSING20)]
n0 <- nrow(BA); J <- merge(BA, P, by = "GEOID20", all = TRUE)
lg("join blocks x P2: %s blocks, %s P2 rows -> %s rows; blocks without P2 %d; P2 without block %d",
   fmt(n0), fmt(nrow(P)), fmt(nrow(J)), J[is.na(tot), .N], J[is.na(pop20), .N])
stopifnot(nrow(J) == 112241, J[is.na(tot) | is.na(pop20), .N] == 0, J[pop20 != tot, .N] == 0, sum(J$tot) == 2961279)
J[, `:=`(flag_zero_pop = tot == 0, flag_water_only = aland_m2 == 0)]
lg("flags: zero-population blocks %s (kept); water-only blocks (ALAND20 = 0) %s, of which with people %d; blocks with any water %s",
   fmt(J[flag_zero_pop == TRUE, .N]), fmt(J[flag_water_only == TRUE, .N]), J[flag_water_only == TRUE & tot > 0, .N], fmt(J[awater_m2 > 0, .N]))
lg("people in blocks with any water area: %s; people-weighted mean water share of block area %.4f",
   fmt(J[awater_m2 > 0, sum(tot)]), J[, sum(tot * awater_m2 / (aland_m2 + awater_m2)) / sum(tot)])
lg("tracts %d, counties %d", uniqueN(J$tract), uniqueN(J$county))
setcolorder(J, c("GEOID20", "tract", "county")); setkey(J, GEOID20)
write_gz(J, file.path(OD_B, "ms_blocks_2020.csv.gz"))

# ---- residential buildings ----
# FEMA/ORNL USA Structures: residential footprints (OCC_CLS = Residential), one point on surface per footprint, with its area
sz <- inp(file.path(RAW, "usa_structures/Deliverable20250606MS.zip"))
SG <- file.path("/vsizip", sz, "MS_Structures.gdb")
q <- "SELECT OCC_CLS, PRIM_OCC, PROD_DATE, SOURCE FROM MS_Structures"
S0 <- st_read(SG, query = q, quiet = TRUE)
lg("USA Structures: %s footprints; OCC_CLS: %s", fmt(nrow(S0)), paste(names(table(S0$OCC_CLS)), table(S0$OCC_CLS), sep = " ", collapse = "; "))
S0 <- S0[S0$OCC_CLS %in% "Residential", ]
lg("residential footprints %s; PRIM_OCC: %s; production year: %s; source: %s", fmt(nrow(S0)),
   paste(names(table(S0$PRIM_OCC)), table(S0$PRIM_OCC), sep = " ", collapse = "; "),
   paste(names(table(substr(as.character(S0$PROD_DATE), 1, 4))), table(substr(as.character(S0$PROD_DATE), 1, 4)), sep = " ", collapse = "; "),
   paste(names(table(S0$SOURCE, useNA = "ifany")), table(S0$SOURCE, useNA = "ifany"), sep = " ", collapse = "; "))
S0 <- st_transform(S0, 5070); stopifnot(st_crs(S0) == st_crs(5070))
S0$fp_m2 <- as.numeric(st_area(S0))
P0 <- suppressWarnings(st_point_on_surface(st_make_valid(S0["fp_m2"])))
BB <- st_read(file.path("/vsizip", bz, "tl_2020_28_tabblock20.shp"), quiet = TRUE)[, "GEOID20"]
BB <- st_transform(BB[BB$GEOID20 %in% J$GEOID20, ], 5070); stopifnot(st_crs(BB) == st_crs(P0))
n0 <- nrow(P0); P0$bid <- seq_len(n0); P0 <- st_join(P0, BB, join = st_intersects, left = TRUE); n1 <- nrow(P0)
P0 <- P0[!duplicated(P0$bid), ]
lg("residential buildings x blocks: %s points -> %s rows (points on a shared block edge kept once, first block: %s); points in no %sblock: %s (not used; outside %s)", fmt(n0), fmt(n1),
   fmt(n1 - n0), "Mississippi ", fmt(sum(is.na(P0$GEOID20))), "the state's 2020 blocks")
stopifnot(nrow(P0) == n0)
P0 <- P0[!is.na(P0$GEOID20), ]; XY <- st_coordinates(P0)
# residential building points (EPSG:5070)
write_gz(data.table(GEOID20 = P0$GEOID20, x = round(XY[, 1], 2), y = round(XY[, 2], 2), fp_m2 = round(P0$fp_m2, 2)),
         file.path(OD_B, "ms_res_buildings.csv.gz"))

