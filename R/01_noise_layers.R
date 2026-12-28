# Mississippi BTS noise rasters (road, rail, aviation, all modes; releases 2016-2022) on their native 30 m grids.
# Usage: Rscript R/01_noise_layers.R (from the repository root; see README.md for the data folders)
suppressMessages({ library(here); library(data.table); library(sf); library(terra) })
RAW <- Sys.getenv("MSNOISE_RAW", here("data/raw")); ZD <- file.path(RAW, "bts_noise/conus_2016_2022")
PREP <- Sys.getenv("MSNOISE_PREPARED", here("output/prepared")); OD <- file.path(PREP, "noise")
dir.create(OD, showWarnings = FALSE, recursive = TRUE)
lg <- function(...) message(sprintf(...))
terraOptions(progress = 0, memfrac = 0.5)

# ---- layer list (one row per BTS zip) ----
L <- data.table(zip = c("CONUS_road_noise_2016.zip", "CONUS_aviation_noise_2016.zip", "CONUS_road_and_aviation_noise_2016.zip",
                        "CONUS_road_noise_2018.zip", "CONUS_rail_noise_2018.zip", "CONUS_aviation_noise_2018.zip", "CONUS_rail_road_and_aviation_noise_2018.zip",
                        "CONUS_road_noise_2020.zip", "CONUS_rail_noise_2020.zip", "CONUS_aviation_noise_2020.zip", "CONUS_rail_road_and_aviation_noise_2020.zip",
                        "CONUS_road_noise_2022.zip", "CONUS_rail_noise_2022.zip", "CONUS_aviation_noise_2022.zip", "CONUS_rail_road_and_aviation_noise_2022.zip"))
L[, release := as.integer(sub(".*_(\\d{4})\\.zip$", "\\1", zip))]
L[, mode := fcase(grepl("_road_noise_", zip), "road", grepl("_rail_noise_", zip), "rail", grepl("_aviation_noise_", zip) & !grepl("road", zip), "aviation", default = "combined")]
L[, modes_included := fcase(mode != "combined", mode, release == 2016, "road+aviation", default = "road+rail+aviation")]
L[, note := fcase(mode == "rail" & release == 2018, "passenger rail only",
                  mode == "road" & release == 2022, "road modelled with 2023 traffic",
                  mode == "combined" & release == 2016, "no rail layer in 2016 release",
                  mode == "combined" & release == 2018, "rail part = passenger rail only",
                  default = "")]
stopifnot(nrow(L) == 15, uniqueN(L[, .(mode, release)]) == 15, all(file.exists(file.path(ZD, L$zip))))

src_of <- function(z) {
  zp <- file.path(ZD, z); ls <- system2("unzip", c("-Z1", shQuote(zp)), stdout = TRUE)
  tif <- grep("State_rasters/MS_[^/]*\\.tif$", ls, value = TRUE); tif <- tif[!grepl("/\\._", tif)]
  if (length(tif) == 1) return(list(type = "GeoTIFF", src = sprintf("/vsizip/%s/%s", zp, tif), inner = tif))
  gdb <- unique(sub("(\\.gdb)/.*$", "\\1", grep("\\.gdb/", ls, value = TRUE))); stopifnot(length(gdb) == 1)
  base <- sprintf("/vsizip/%s/%s", zp, gdb)
  info <- system2("gdalinfo", shQuote(base), stdout = TRUE)
  sub <- unique(regmatches(info, regexpr("MS_[A-Za-z_]*noise[A-Za-z_0-9]*", info))); stopifnot(length(sub) == 1)
  list(type = "FileGDB raster", src = sprintf("OpenFileGDB:%s:%s", base, sub), inner = paste0(gdb, ":", sub))
}

# ---- CRS: BTS uses ESRI:102039 (USGS Albers); assert identical parameters to EPSG:5070 ----
p_bts <- "+proj=aea +lat_0=23 +lon_0=-96 +lat_1=29.5 +lat_2=45.5 +x_0=0 +y_0=0 +datum=NAD83 +units=m +no_defs"
norm_p <- function(p) paste(sort(setdiff(strsplit(trimws(p), " +")[[1]], c("+type=crs", "+ellps=GRS80", "+towgs84=0,0,0,0,0,0,0", "+towgs84=0,0,0"))), collapse = " ")
stopifnot(norm_p(crs("EPSG:5070", proj = TRUE)) == norm_p(p_bts))

# ---- read, check, write each layer ----
M <- list(); R <- list()
for (i in seq_len(nrow(L))) {
  z <- L$zip[i]; s <- src_of(z)
  r <- rast(s$src)
  lg("== %s  [%s %d; modes %s]  %s: %s", z, L$mode[i], L$release[i], L$modes_included[i], s$type, s$inner)
  stopifnot(norm_p(crs(r, proj = TRUE)) == norm_p(p_bts), all(abs(res(r) - 30) < 1e-6))
  crs(r) <- "EPSG:5070"
  o <- origin(r); e <- ext(r)
  lg("grid   %d x %d cells; res %.9f; origin (%.4f, %.4f); extent x %.1f-%.1f, y %.1f-%.1f; x0 mod 30 = %.3f, y0 mod 30 = %.3f",
     ncol(r), nrow(r), res(r)[1], o[1], o[2], e$xmin, e$xmax, e$ymin, e$ymax, xmin(r) %% 30, ymax(r) %% 30)
  v <- values(r, mat = FALSE)
  nn <- sum(!is.na(v)); vv <- v[!is.na(v)]
  q <- quantile(vv, c(0, .5, .99, 1))
  lg("values non-NA %s of %s cells (%.2f%%); min %.2f median %.2f p99 %.2f max %.2f", format(nn, big.mark = ","), format(length(v), big.mark = ","),
     100 * nn / length(v), q[1], q[2], q[3], q[4])
  k <- c(lt45 = sum(vv < 45 - 1e-4), ge50 = sum(vv >= 50), ge55 = sum(vv >= 55), ge60 = sum(vv >= 60), ge65 = sum(vv >= 65), ge70 = sum(vv >= 70),
         gt90 = sum(vv > 90), gt100 = sum(vv > 100), nonfinite = sum(!is.finite(vv)))
  lg("counts cells <45 dB: %d (rule: none expected); >=50: %s; >=55: %s; >=60: %s; >=65: %s; >=70: %s; >90: %d; >100: %d (flagged, kept); non-finite: %d",
     k["lt45"], format(k["ge50"], big.mark = ","), format(k["ge55"], big.mark = ","), format(k["ge60"], big.mark = ","), format(k["ge65"], big.mark = ","),
     format(k["ge70"], big.mark = ","), k["gt90"], k["gt100"], k["nonfinite"])
  if (k["lt45"] > 0 || k["nonfinite"] > 0) lg("WARNING values below 45 dB or non-finite present in %s", z)
  rm(v, vv); gc(verbose = FALSE)
  fn <- sprintf("ms_noise_%s_%d.tif", L$mode[i], L$release[i]); tmp <- file.path(OD, paste0(".tmp_", fn)); out <- file.path(OD, fn)
  names(r) <- sprintf("noise_%s_%d", L$mode[i], L$release[i])
  writeRaster(r, tmp, overwrite = TRUE, datatype = "FLT4S", NAflag = NaN, filetype = "GTiff",
              gdal = c("COMPRESS=DEFLATE", "PREDICTOR=3", "TILED=YES", "BIGTIFF=IF_SAFER"))
  r2 <- rast(tmp); stopifnot(all(dim(r2) == dim(r)), all.equal(as.vector(ext(r2)), as.vector(ext(r))))
  chk <- global(abs(r2 - r) > 0, "sum", na.rm = TRUE)[1, 1]; nn2 <- global(!is.na(r2), "sum")[1, 1]
  stopifnot(chk == 0, nn2 == nn); stopifnot(file.rename(tmp, out))
  lg("wrote  %s (non-NA %s)", fn, format(nn2, big.mark = ","))
  M[[i]] <- data.table(file = file.path("noise", fn), mode = L$mode[i], release = L$release[i], modes_included = L$modes_included[i],
                       note = L$note[i], source_zip = z, source_layer = s$inner, source_type = s$type, ncol = ncol(r), nrow = nrow(r),
                       xmin = e$xmin, ymax = e$ymax, res = res(r)[1], crs = "EPSG:5070 (BTS ESRI:102039, same parameters)",
                       n_cells = ncell(r), n_ge45 = nn, n_ge55 = k[["ge55"]], n_ge65 = k[["ge65"]], n_gt90 = k[["gt90"]], n_gt100 = k[["gt100"]],
                       min_db = q[[1]], median_db = q[[2]], max_db = q[[4]], na_meaning = "below 45 dB or not modelled (not missing)")
}
MF <- rbindlist(M)

# ---- manifest ----
mf <- file.path(PREP, "noise_layers_manifest.csv"); fwrite(MF, paste0(mf, ".tmp")); stopifnot(file.rename(paste0(mf, ".tmp"), mf))
lg("wrote  noise_layers_manifest.csv (%d layers)", nrow(MF))
