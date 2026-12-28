# USA Structures attributes, Unclassified footprints and nearest residential building for blocks without one.
# Usage: Rscript R/05_building_variants.R (from the repository root; see README.md for the data folders)
source(here::here("R/functions.R"))
suppressMessages({ library(sf) })
new_log("05_building_variants")
OD <- file.path(PRJ, "output/buildings")
dir.create(OD, FALSE, TRUE)
RAW <- RAW_DIR
J <- fread(inp(prep_file("ms_blocks_2020.csv.gz")), colClasses = list(character = c("GEOID20", "tract", "county")),
           select = c("GEOID20", "tract", "county", "ur20", "aland_m2", "area_m2", "intptlat", "intptlon", "tot"))
stopifnot(nrow(J) == 112241, uniqueN(J$GEOID20) == nrow(J))
RB <- fread(inp(prep_file("ms_res_buildings.csv.gz")), colClasses = list(character = "GEOID20"))
bz <- inp(file.path(RAW, "census_blocks_2020/tl_2020_28_tabblock20.zip"))
BB <- st_transform(st_read(file.path("/vsizip", bz, "tl_2020_28_tabblock20.shp"), quiet = TRUE)[, "GEOID20"], 5070)
BB <- BB[BB$GEOID20 %in% J$GEOID20, ]
sz <- inp(file.path(RAW, "usa_structures/Deliverable20250606MS.zip")); SG <- file.path("/vsizip", sz, "MS_Structures.gdb")
q <- "SELECT OCC_CLS, PRIM_OCC, PROD_DATE FROM MS_Structures"
S <- st_read(SG, query = q, quiet = TRUE)
lg("USA Structures footprints read %s; OCC_CLS: %s", fmt(nrow(S)), paste(names(table(S$OCC_CLS)), table(S$OCC_CLS), sep = " ", collapse = "; "))

points_in_blocks <- function(P) {   # script 02 construction
  P <- st_transform(P, 5070); stopifnot(st_crs(P) == st_crs(5070))
  P$fp_m2 <- as.numeric(st_area(P))
  Q <- suppressWarnings(st_point_on_surface(st_make_valid(P[, c("fp_m2", "PRIM_OCC", "PROD_DATE")])))
  n0 <- nrow(Q); Q$bid <- seq_len(n0); Q <- st_join(Q, BB, join = st_intersects, left = TRUE); Q <- Q[!duplicated(Q$bid), ]; stopifnot(nrow(Q) == n0)
  xy <- st_coordinates(Q)
  data.table(GEOID20 = Q$GEOID20, x = round(xy[, 1], 2), y = round(xy[, 2], 2), fp_m2 = round(Q$fp_m2, 2), prim_occ = Q$PRIM_OCC,
             prod_year = as.integer(substr(as.character(Q$PROD_DATE), 1, 4)))[!is.na(GEOID20)]
}
## 1. residential with attributes ------------------------------------------------------------------------------------------
R <- points_in_blocks(S[S$OCC_CLS %in% "Residential", ])
lg("residential points in blocks %s (ms_res_buildings %s)", fmt(nrow(R)), fmt(nrow(RB)))
stopifnot(nrow(R) == nrow(RB), identical(R$GEOID20, RB$GEOID20), max(abs(R$x - RB$x)) < 0.011, max(abs(R$y - RB$y)) < 0.011, max(abs(R$fp_m2 - RB$fp_m2)) < 0.011)
lg("residential rows identical to ms_res_buildings (GEOID20 order; x, y, fp within 0.01)")
lg("residential PRIM_OCC: %s", paste(names(table(R$prim_occ)), table(R$prim_occ), sep = " ", collapse = "; "))
lg("residential production year: %s", paste(names(table(R$prod_year, useNA = "ifany")), table(R$prod_year, useNA = "ifany"), sep = " ", collapse = "; "))
wcsv(R[, .(GEOID20, x, y, fp_m2, prim_occ, prod_year)], file.path(OD, "res_attrs.csv.gz"))
## 2. unclassified -----------------------------------------------------------------------------------------------------------
U <- points_in_blocks(S[S$OCC_CLS %in% "Unclassified", ])
lg("unclassified points in blocks %s; footprint m2 quantiles 5/25/50/75/95%%: %s; house-sized 50-600 m2: %s (%.1f%%)", fmt(nrow(U)),
   paste(round(quantile(U$fp_m2, c(.05, .25, .5, .75, .95))), collapse = "/"), fmt(U[fp_m2 >= 50 & fp_m2 <= 600, .N]), 100 * U[, mean(fp_m2 >= 50 & fp_m2 <= 600)])
wcsv(U[, .(GEOID20, x, y, fp_m2, prod_year)], file.path(OD, "unclassified.csv.gz"))
rm(S); invisible(gc())
## 3. fallback blocks: nearest residential building -------------------------------------------------------------------------
nb <- RB[, .N, by = GEOID20]
FB <- J[tot > 0 & !GEOID20 %in% nb$GEOID20]
lg("fallback blocks (people, no residential building) %s, people %s", fmt(nrow(FB)), fmt(sum(FB$tot)))
fp <- st_transform(st_as_sf(FB, coords = c("intptlon", "intptlat"), crs = 4269), 5070)
rp <- st_as_sf(RB, coords = c("x", "y"), crs = 5070)
nn <- st_nearest_feature(fp, rp); d <- as.numeric(st_distance(fp, rp[nn, ], by_element = TRUE))
FN <- data.table(GEOID20 = FB$GEOID20, x = RB$x[nn], y = RB$y[nn], fp_m2 = RB$fp_m2[nn], nearest_block = RB$GEOID20[nn], dist_m = round(d, 1))
lg("fallback nearest residential building: distance quantiles 25/50/75/95%% %s m", paste(round(quantile(FN$dist_m, c(.25, .5, .75, .95))), collapse = "/"))
wcsv(FN, file.path(OD, "fallback_nearest.csv.gz"))
## 4. description ------------------------------------------------------------------------------------------------------------
CV <- fread(inp(prep_file("ms_block_covariates.csv.gz")), colClasses = list(character = "GEOID20"), select = c("GEOID20", "dist_prim_sec_m"))
uc <- U[, .(n_unc = .N, n_unc_house = sum(fp_m2 >= 50 & fp_m2 <= 600)), by = GEOID20]
D <- merge(J, CV, by = "GEOID20", all.x = TRUE); stopifnot(nrow(D) == nrow(J))
D <- merge(D, uc, by = "GEOID20", all.x = TRUE); stopifnot(nrow(D) == nrow(J)); D[is.na(n_unc), `:=`(n_unc = 0L, n_unc_house = 0L)]
D[, fallback := GEOID20 %in% FB$GEOID20]
desc <- D[tot > 0, .(blocks = .N, people = sum(tot), median_people = as.numeric(median(tot)), median_land_km2 = median(aland_m2) / 1e6, pct_urban = 100 * mean(ur20 == "U"),
                     median_dist_primsec_m = median(dist_prim_sec_m, na.rm = TRUE), pct_within_100m_primsec = 100 * mean(dist_prim_sec_m <= 100, na.rm = TRUE),
                     pct_with_unclassified = 100 * mean(n_unc > 0), pct_with_unc_house = 100 * mean(n_unc_house > 0)), by = fallback]
for (i in seq_len(nrow(desc))) with(desc[i], lg("%-17s blocks %s people %s | median people %.0f | median land %.3f km2 | urban %.1f%% | median distance to primary/secondary road %.0f m (within 100 m: %.1f%%) | with Unclassified footprints %.1f%% (house-sized %.1f%%)",
   if (fallback) "fallback blocks" else "blocks w/ res bldg", fmt(blocks), fmt(people), median_people, median_land_km2, pct_urban, median_dist_primsec_m, pct_within_100m_primsec, pct_with_unclassified, pct_with_unc_house))
wcsv(D[fallback == TRUE, .(GEOID20, tot, aland_m2, ur20, dist_prim_sec_m, n_unc, n_unc_house)][FN[, .(GEOID20, nearest_dist_m = dist_m)], on = "GEOID20"], file.path(OD, "fallback_blocks.csv"))
end_log()
