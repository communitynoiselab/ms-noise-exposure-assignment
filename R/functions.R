# Shared definitions: data folders, block-histogram readers, per-block summaries, below-45 dB floors, unit aggregation.
# Usage: sourced by R/04_registration.R to R/13_map_summaries.R.
suppressMessages({ library(here); library(data.table) })
PRJ <- here()
RAW_DIR <- Sys.getenv("MSNOISE_RAW", file.path(PRJ, "data/raw"))                 # public downloads (README.md, Data)
PREP_DIR <- Sys.getenv("MSNOISE_PREPARED", file.path(PRJ, "output/prepared"))    # outputs of R/01-03
OUT <- file.path(PRJ, "output")
HD <- file.path(OUT, "block_hist")
raw_file <- function(...) file.path(RAW_DIR, ...)
prep_file <- function(name) { f <- file.path(PREP_DIR, name); stopifnot(file.exists(f)); f }
noise_file <- function(layer) prep_file(file.path("noise", sprintf("ms_noise_%s.tif", layer)))
TH <- c(45, 50, 55, 60, 65, 70)
MAIN <- c("road_2020", "rail_2020", "aviation_2020", "combined_2020", "road_2022", "rail_2022", "aviation_2022", "combined_2022")
SEC <- c("road_2016", "aviation_2016", "road_2018", "aviation_2018")
# OFF_OLD: an earlier offset per layer (shift maximising nearest-cell values on interstates), kept as a sensitivity shift.
# REFSH: reference shift per layer from R/04_registration.R.
OFF_OLD <- list(road_2016 = c(25, 2.5), aviation_2016 = c(25, 2.5), road_2018 = c(25, 0), aviation_2018 = c(25, 0),
            road_2020 = c(25, 2.5), aviation_2020 = c(25, 2.5), combined_2020 = c(25, -12.5), rail_2020 = c(25, -12.5),
            road_2022 = c(12.5, -7.5), rail_2022 = c(12.5, -7.5), aviation_2022 = c(12.5, -7.5), combined_2022 = c(12.5, -7.5))
REGF <- file.path(OUT, "registration/registration_offsets.csv")
REFSH <- if (file.exists(REGF)) { .r <- fread(REGF); setNames(lapply(seq_len(nrow(.r)), function(i) c(.r$ref_dx[i], .r$ref_dy[i])), .r$layer) } else NULL
RING <- list(c(15, 0), c(-15, 0), c(0, 15), c(0, -15), c(30, 0), c(-30, 0), c(0, 30), c(0, -30))
shname <- function(s) sprintf("dx%+05.1f_dy%+05.1f", s[1], s[2])
S0 <- shname(c(0, 0))
FLOORS <- c("f0", "f45", "unif", "cens", "nps", "excl")
UNITS <- c(block = 15, block_group = 12, tract = 11, county = 5, state = 2)
K10 <- log(10) / 10
E_UNIF <- (10^4.5 - 10^3.5) / (10 * K10)            # mean of 10^(L/10) for L ~ U(35, 45)
TOL <- 1e-9                                          # threshold comparisons: value >= T - TOL (a unit mean of exactly 45 dB
ge <- function(v, t) !is.na(v) & v >= t - TOL        # can come out as 44.999999999 in floating point)

# console messages only
new_log <- function(name) message(sprintf("# %s  %s", name, format(Sys.time())))
lg <- function(...) message(sprintf(...))
flush_log <- function() invisible()
end_log <- function() lg("done %s", format(Sys.time()))
rel <- function(f) sub(paste0(PRJ, "/"), "", f, fixed = TRUE)
inp <- function(f) f
inp1 <- function(f) f
fmt <- function(x, d = 0) formatC(x, format = "f", digits = d, big.mark = ",")
wcsv <- function(dt, out) { dir.create(dirname(out), FALSE, TRUE); tmp <- sub("(\\.csv(\\.gz)?)$", ".tmp\\1", out); fwrite(dt, tmp)
  stopifnot(file.rename(tmp, out)); lg("wrote  %s (%s rows)", rel(out), fmt(nrow(dt))) }

load_blocks <- function() {
  J <- fread(prep_file("ms_blocks_2020.csv.gz"), colClasses = list(character = c("GEOID20", "tract", "county")),
             select = c("GEOID20", "tract", "county", "tot", "area_m2", "aland_m2", "housing20"))
  NPS <- fread(prep_file("ms_block_covariates.csv.gz"), colClasses = list(character = "GEOID20"),
               select = c("GEOID20", "nps_l50_exist_areaw", "nps_l50_exist_bldw"))
  J <- merge(J, NPS, by = "GEOID20", all.x = TRUE); stopifnot(nrow(J) == 112241, uniqueN(J$GEOID20) == nrow(J))
  J[, `:=`(bg = substr(GEOID20, 1, 12), A = area_m2 / 900)]
  setkey(J, GEOID20); J
}
# per-block sufficient statistics under one weighting, from a long histogram (bin, w, e, l):
# M = in-extent mass, B = below-45 mass, E = energy sum over mapped bins, L = dB sum over mapped bins, C_T = mass >= T,
# Q = sum over mapped bins of w * (bin mean)^2 + w/12 (for variances)
block_suff <- function(H, wcol = "w", ecol = "e", lcol = "l") {
  h <- H[bin >= -1, .(GEOID20, bin, w = get(wcol), e = get(ecol), l = get(lcol))]
  out <- h[, c(list(M = sum(w), B = sum(w[bin == -1]), E = sum(e[bin >= 45]), L = sum(l[bin >= 45]),
                    Q = sum(fifelse(bin >= 45 & w > 0, l^2 / pmax(w, 1e-300) + w / 12, 0))),
               setNames(lapply(TH, function(t) sum(w[bin >= t])), paste0("C", TH))), by = GEOID20]
  setkey(out, GEOID20); out
}
read_area <- function(layer, shift = S0) fread(inp1(file.path(HD, sprintf("area_%s_%s.csv.gz", layer, shift))), colClasses = list(character = "GEOID20"))
# area histogram used for a shift: its own if extracted (0, reference, old offset); for the ring shifts (buildings only) the
# reference-shift area, so fallback blocks of a ring-shift BSA version are read at the reference shift
area_file <- function(layer, shift) { fa <- file.path(HD, sprintf("area_%s_%s.csv.gz", layer, shift)); if (file.exists(fa)) shift else shname(REFSH[[layer]]) }
.CACHE <- new.env()
read_bldg <- function(layer) {   # cached: the building file of the last layer read stays in memory
  if (!identical(.CACHE$bldg_key, layer)) { .CACHE$bldg <- fread(inp1(file.path(HD, sprintf("bldg_%s.csv.gz", layer))), colClasses = list(character = "GEOID20")); .CACHE$bldg_key <- layer }
  .CACHE$bldg
}
# merge with key checks: y unique on `by`; x unique too for 1:1; row count kept for all.x
mrg <- function(x, y, by, all.x = FALSE, one_to_one = FALSE) {
  stopifnot(!anyDuplicated(as.data.frame(y)[, by, drop = FALSE]))
  if (one_to_one) stopifnot(!anyDuplicated(as.data.frame(x)[, by, drop = FALSE]))
  n0 <- nrow(x); out <- merge(x, y, by = by, all.x = all.x)
  if (all.x) stopifnot(nrow(out) == n0) else stopifnot(nrow(out) <= n0)
  out
}
# BSA variants (R/06_block_histograms.R); "fbnear" = point rows plus nearest-building rows for fallback blocks
VARIANTS <- c("point", "bilinear", "facade", "regavg", "unc_all", "unc_size", "mf4", "mf10", "fbnear")
bldg_rows <- function(HB, shift, variant) {
  sh_ <- shift; va_ <- variant
  if (va_ == "fbnear") HB[HB$shift == sh_ & HB$variant %in% c("point", "fbnear")] else HB[HB$shift == sh_ & HB$variant == va_]
}

# block table for a layer x shift: fractions under area / building footprint / building count weighting, people,
# fallback flags and block max. Area for buildings-only (ring) shifts: the reference-shift area histogram (area_file).
block_table <- function(J, layer, shift = S0, HB = NULL, variant = "point") {
  key <- paste(layer, shift, variant, nrow(J), sum(J$tot), sum(J$tot * (seq_len(nrow(J)) %% 997)))   # population signature
  if (!is.null(.CACHE$bt[[key]])) return(copy(.CACHE$bt[[key]]))
  if (is.null(.CACHE$bt) || !all(startsWith(names(.CACHE$bt), paste0(layer, " ")))) .CACHE$bt <- list()
  HA <- read_area(layer, area_file(layer, shift))
  if (is.null(HB)) HB <- read_bldg(layer)
  HB <- bldg_rows(HB, shift, variant); stopifnot(nrow(HB) > 0)
  a <- block_suff(HA); mx <- HA[bin == -2, .(GEOID20, maxv = l)]
  bw <- block_suff(HB); bc <- block_suff(HB, "n", "en", "ln")
  X <- mrg(J[, .(GEOID20, bg, tract, county, tot, A, nps_a = nps_l50_exist_areaw, nps_b = nps_l50_exist_bldw)], a, "GEOID20", all.x = TRUE, one_to_one = TRUE)
  for (k in c("M", "B", "E", "L", "Q", paste0("C", TH))) set(X, which(is.na(X[[k]])), k, 0)
  X <- mrg(X, mx, "GEOID20", all.x = TRUE)
  X[, outside := M < 1e-3 * A][, partly_outside := !outside & M < 0.999 * A]
  nm <- c("M", "B", "E", "L", "Q", paste0("C", TH))
  for (pre in c("bw", "bc")) {
    d <- get(pre); setnames(d, nm, paste0(pre, "_", nm)); X <- mrg(X, d, "GEOID20", all.x = TRUE)
    for (k in paste0(pre, "_", nm)) set(X, which(is.na(X[[k]])), k, 0)
  }
  # fallback: no building with an in-extent value -> area fractions (flag)
  X[, bsrc := fifelse(outside, "outside", fifelse(bw_M > 0, "bldg", "area_fallback"))]
  ib <- which(X$bsrc == "bldg"); ia <- which(X$bsrc == "area_fallback"); io <- which(X$outside)
  for (pre in c("bw", "bc")) { den <- X[[paste0(pre, "_M")]]
    for (k in nm) { kk <- paste0(pre, "_", k); v <- X[[kk]]; v[ib] <- v[ib] / den[ib]; v[ia] <- X[[k]][ia] / X$M[ia]; v[io] <- 0; set(X, j = kk, value = v) } }
  # area fractions per block (people spread evenly over the block; partly-outside blocks: the in-extent part stands for the block)
  for (k in nm) set(X, j = paste0("pa_", k), value = fifelse(X$M > 0, X[[k]] / X$M, 0))
  X[, layer := layer][, shift := shift][, variant := variant]
  setkey(X, GEOID20); .CACHE$bt[[key]] <- copy(X); X
}

# expected dB and energy for the below-45 part, per block, under each floor; cens needs county fits (mu, sd)
trunc_moments <- function(mu, sd, c = 45) {
  a <- (c - mu) / sd; Pa <- pnorm(a)
  m1 <- mu - sd * dnorm(a) / Pa
  m2 <- sd^2 * (1 - a * dnorm(a) / Pa - (dnorm(a) / Pa)^2) + m1^2
  en <- exp(K10 * mu + K10^2 * sd^2 / 2) * pnorm((c - mu - K10 * sd^2) / sd) / Pa
  list(m1 = m1, m2 = m2, en = en)
}
floor_values <- function(X, fits, wt) {    # wt: "a" (area/pop) or "b" (buildings) for the NPS source and the fit used
  nps <- if (wt == "b") fifelse(is.na(X$nps_b), X$nps_a, X$nps_b) else X$nps_a
  nps <- pmin(nps, 45)
  f <- cens_usable(fits)[match(X$county, fits$county)]
  tm <- trunc_moments(f$mu, f$sd)
  list(f0 = list(l = 0, l2 = 0, e = 1), f45 = list(l = 45, l2 = 45^2, e = 10^4.5),
       unif = list(l = 40, l2 = 40^2 + 100 / 12, e = E_UNIF), cens = list(l = tm$m1, l2 = tm$m2, e = tm$en),
       nps = list(l = nps, l2 = nps^2, e = 10^(nps / 10)))
}

# ---- unit aggregation ----
SUFF <- c("M", "B", "E", "L", "Q", paste0("C", TH))
WTS <- c(area = "", pop = "pa_", bw = "bw_", bc = "bc_")
# block-level weighted sufficient statistics for one weighting (area: raw cells; others: people x fractions)
wblock <- function(X, w) {
  p <- WTS[[w]]; D <- X[outside == FALSE, .(GEOID20, bg, tract, county, tot, maxv)]
  for (k in SUFF) set(D, j = k, value = if (w == "area") X[outside == FALSE][[k]] else X[outside == FALSE]$tot * X[outside == FALSE][[paste0(p, k)]])
  D
}
fit_by_county <- function(D) {   # counties with no mass >= 45 dB are unidentified (NA); fits at a box bound flagged
  B <- D[, c(list(m45 = sum(B)), lapply(.SD, sum)), by = county, .SDcols = c("M", paste0("C", TH))]
  rbindlist(lapply(seq_len(nrow(B)), function(i) { b <- B[i]
    m <- c(b$m45, b$C45 - b$C50, b$C50 - b$C55, b$C55 - b$C60, b$C60 - b$C65, b$C65 - b$C70, b$C70)
    if (b$M <= 0 || b$C45 <= 1e-9 * b$M) return(data.table(county = b$county, mu = NA_real_, sd = NA_real_, conv = NA_integer_, sh_lt45 = if (b$M > 0) b$m45 / b$M else NA_real_,
                                                       status = "unidentified (no mass >= 45 dB)"))
    lo <- c(-Inf, 45, 50, 55, 60, 65, 70); hi <- c(45, 50, 55, 60, 65, 70, Inf); ok <- m > 0
    nll <- function(q) { pr <- pmax(pnorm(hi[ok], q[1], exp(q[2])) - pnorm(lo[ok], q[1], exp(q[2])), 1e-300); -sum(m[ok] * log(pr)) / sum(m) }
    o <- optim(c(38, log(6)), nll, method = "L-BFGS-B", lower = c(0, log(2)), upper = c(55, log(25)), control = list(maxit = 5000, factr = 1e5))
    sdv <- exp(o$par[2]); atb <- o$par[1] < 1e-4 || o$par[1] > 55 - 1e-4 || sdv < 2 + 1e-4 || sdv > 25 - 1e-3
    data.table(county = b$county, mu = o$par[1], sd = sdv, conv = o$convergence, sh_lt45 = b$m45 / b$M,
               status = fifelse(atb, "at a box bound", fifelse(o$convergence != 0, "not converged", "interior"))) }))
}
# censored floor uses interior fits only: unidentified, at-a-bound and not-converged fits leave their county's people unvalued
# under "cens"
cens_usable <- function(ff) { ff <- copy(ff); ff[status != "interior", `:=`(mu = NA_real_, sd = NA_real_)]; ff }
summ_units <- function(D, fl, w, ukey) {
  D <- copy(D); D[, u := substr(GEOID20, 1, UNITS[[ukey]])]
  for (f in setdiff(FLOORS, "excl")) { set(D, j = paste0("Bl_", f), value = D$B * fl[[f]]$l); set(D, j = paste0("Be_", f), value = D$B * fl[[f]]$e) }
  cols <- c(SUFF, grep("^B[le]_", names(D), value = TRUE))
  U <- D[, c(list(people = sum(tot), maxv = if (w == "area") suppressWarnings(max(maxv, na.rm = TRUE)) else suppressWarnings(max(maxv[tot > 0], na.rm = TRUE))),
             lapply(.SD, sum)), by = u, .SDcols = cols]
  U[!is.finite(maxv), maxv := NA_real_]
  out <- list()
  for (f in setdiff(FLOORS, "excl")) {
    out[[length(out) + 1]] <- U[, .(u, people, summary = "emean", floor = f, value = 10 * log10((E + get(paste0("Be_", f))) / M))]
    # f45: written as 45 + mean dB above 45 so a unit with no mapped area is exactly 45
    out[[length(out) + 1]] <- if (f == "f45") U[, .(u, people, summary = "amean", floor = f, value = 45 + (L - 45 * (M - B)) / M)] else
      U[, .(u, people, summary = "amean", floor = f, value = (L + get(paste0("Bl_", f))) / M)]
  }
  out[[length(out) + 1]] <- U[, .(u, people, summary = "emean", floor = "excl", value = fifelse(M - B > 1e-9, 10 * log10(E / (M - B)), NA_real_))]
  out[[length(out) + 1]] <- U[, .(u, people, summary = "amean", floor = "excl", value = fifelse(M - B > 1e-9, L / (M - B), NA_real_))]
  out[[length(out) + 1]] <- U[, .(u, people, summary = "max", floor = "none", value = maxv)]
  out[[length(out) + 1]] <- U[, .(u, people, summary = "xmean", floor = "none", value = (L - 45 * (M - B)) / M)]   # mean dB above 45 (floor-free)
  S <- rbindlist(out)
  SH <- U[, c(list(u = u, people = people), setNames(lapply(TH, function(t) get(paste0("C", t)) / M), paste0("sh", TH)))]
  list(S = S, SH = SH)
}
