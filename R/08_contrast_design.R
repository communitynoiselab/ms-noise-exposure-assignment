# Between-unit share of person-level exposure variance, calibration, power and Monte Carlo design check.
# Usage: Rscript R/08_contrast_design.R (from the repository root; see README.md for the data folders)
source(here::here("R/functions.R"))
suppressMessages(library(mgcv))
new_log("08_contrast_design")
OD <- file.path(PRJ, "output/design")
J <- load_blocks()
LAYERS <- MAIN
UK <- c("block", "block_group", "tract", "county")
zq <- (qnorm(0.975) + qnorm(0.8))^2
KNOT <- 49.4

frame <- function(ly, variant = "point", shift = NULL, wt = "bw") {   # person-level frame: block x bin, people p, bin-mean level lb
  if (is.null(shift)) shift <- shname(REFSH[[ly]])
  X <- block_table(J, ly, shift, NULL, variant)[outside == FALSE & tot > 0]
  HA <- read_area(ly, area_file(ly, shift))[bin >= -1]
  if (wt == "bw") { HB <- bldg_rows(read_bldg(ly), shift, variant)[bin >= -1]
    h <- rbind(HB[GEOID20 %in% X[bsrc == "bldg", GEOID20], .(GEOID20, bin, w, l)], HA[GEOID20 %in% X[bsrc == "area_fallback", GEOID20], .(GEOID20, bin, w, l)])
  } else h <- HA[GEOID20 %in% X$GEOID20, .(GEOID20, bin, w, l)]
  h <- h[, .(w = sum(w), l = sum(l)), by = .(GEOID20, bin)]
  h <- mrg(h, X[, .(GEOID20, tot)], "GEOID20")[, p := tot * w / sum(w), by = GEOID20]
  stopifnot(abs(sum(h$p) - sum(X$tot)) < 1e-6 * sum(X$tot))
  h[, lb := fifelse(bin == -1, NA_real_, l / w)][, .(GEOID20, bin, p, lb)]
}
scales <- function(F, q999 = NULL) {   # per-row mean and second moment on each scale
  ab <- F$bin >= 45; lb <- F$lb
  ex <- fifelse(ab, lb - 45, 0); ex2 <- fifelse(ab, ex^2 + 1 / 12, 0)
  kn <- fifelse(ab & lb > KNOT, lb - KNOT, 0); kn2 <- fifelse(ab & lb > KNOT, kn^2 + 1 / 12, 0)
  i55 <- as.numeric(F$bin >= 55)
  lu <- fifelse(ab, lb, 40); lu2 <- fifelse(ab, lb^2 + 1 / 12, 40^2 + 100 / 12)
  if (is.null(q999)) { o <- order(ex); cp <- cumsum(F$p[o]) / sum(F$p); q999 <- ex[o][which(cp >= 0.999)[1]] }
  rb <- pmin(ex, q999); rb2 <- fifelse(ex > q999, q999^2, ex2)
  i45 <- as.numeric(ab)
  list(excess = list(m = ex, m2 = ex2), ind55 = list(m = i55, m2 = i55), knot49 = list(m = kn, m2 = kn2), robust = list(m = rb, m2 = rb2), L_unif = list(m = lu, m2 = lu2),
       ind45 = list(m = i45, m2 = i45), intensity = list(m = ex, m2 = ex2, sub = ab), q999 = q999)
}
eta2 <- function(F, sc) {
  out <- list()
  for (s in c("excess", "ind55", "knot49", "robust", "L_unif", "ind45", "intensity")) {
    k <- if (is.null(sc[[s]]$sub)) rep(TRUE, nrow(F)) else sc[[s]]$sub      # intensity: people at or above 45 dB only
    p <- F$p[k]; m <- sc[[s]]$m[k]; N <- sum(p); mu <- sum(p * m) / N; vt <- sum(p * sc[[s]]$m2[k]) / N - mu^2
    row <- data.table(scale = s, people = N, mean = mu, var_total = vt)
    for (u in UK) { g <- substr(F$GEOID20[k], 1, UNITS[[u]]); a <- data.table(g, p = p, m = p * m)[, .(p = sum(p), m = sum(m)), by = g][, m := m / p]
      ssb <- sum(a$p * (a$m - mu)^2); sst <- N * vt; K <- nrow(a); msw <- (sst - ssb) / (N - K)
      set(row, j = paste0("eta2_", u), value = 100 * ssb / sst)
      set(row, j = paste0("omega2_", u), value = 100 * (ssb - (K - 1) * msw) / (sst + msw))
      set(row, j = paste0("units_", u), value = K) }
    out[[s]] <- row
  }
  rbindlist(out)
}

RUCA <- fread(inp(raw_file("usda_ruca/2020-rural-urban-commuting-area-codes-census-tracts.csv")), colClasses = list(character = "TractFIPS20"), select = c("TractFIPS20", "PrimaryRUCA"))
RUCA <- unique(RUCA[substr(TractFIPS20, 1, 2) == "28"]); stopifnot(!anyDuplicated(RUCA$TractFIPS20))
RUCA[, rc := factor(fcase(PrimaryRUCA %in% 1:3, "metro", PrimaryRUCA %in% 4:6, "micro", PrimaryRUCA %in% 7:9, "small", default = "rural"))]
TC <- J[, .(people = sum(tot), area_km2 = sum(A) * 900 / 1e6), by = tract][, ldens := log((people + 1) / area_km2)]
TC <- mrg(TC, RUCA[, .(tract = TractFIPS20, rc)], "tract", all.x = TRUE); TC[is.na(rc), rc := "rural"]

ZKEY <- list(c("block_group", "area", "share55", "none"), c("tract", "area", "share55", "none"), c("tract", "area", "amean", "excl"), c("tract", "area", "emean", "f0"),
             c("tract", "pop", "xmean", "none"), c("tract", "bw", "xmean", "none"), c("county", "area", "amean", "excl"), c("county", "area", "share55", "none"),
             c("county", "pop", "xmean", "none"), c("block_group", "area", "amean", "f45"))
VD <- list(); DA <- list(); CC <- list(); PG <- list(); FR_keep <- list()
for (ly in LAYERS) {
  ref_sh <- shname(REFSH[[ly]]); HB <- read_bldg(ly)
  ## 1. eta squared under variants and shifts
  pv <- unique(HB[variant %in% c("point", "bilinear", "facade", "regavg"), .(variant, shift)])
  F0 <- frame(ly, "point", ref_sh); sc0 <- scales(F0); FR_keep[[ly]] <- F0
  for (i in seq_len(nrow(pv))) { F <- if (pv$variant[i] == "point" && pv$shift[i] == ref_sh) F0 else frame(ly, pv$variant[i], pv$shift[i])
    VD[[length(VD) + 1]] <- eta2(F, scales(F))[, `:=`(layer = ly, variant = pv$variant[i], shift = pv$shift[i], person_weighting = "bw", is_ref_shift = pv$shift[i] == ref_sh)] }
  Fp <- frame(ly, "point", ref_sh, "pop"); VD[[length(VD) + 1]] <- eta2(Fp, scales(Fp))[, `:=`(layer = ly, variant = "none", shift = ref_sh, person_weighting = "pop", is_ref_shift = TRUE)]
  r <- rbindlist(VD)[layer == ly & variant == "point" & shift == ref_sh & person_weighting == "bw"]
  for (s in r$scale) with(r[scale == s], lg("%-14s eta2 %-9s (BSA point, %s): people %s, mean %.4f, SD %.3f | block %.1f%%, block group %.1f%%, tract %.1f%%, county %.1f%% | omega2 block %.1f%%, block group %.1f%%, tract %.1f%%, county %.1f%%",
                                            ly, s, ref_sh, fmt(people), mean, sqrt(var_total), eta2_block, eta2_block_group, eta2_tract, eta2_county, omega2_block, omega2_block_group, omega2_tract, omega2_county))
  rr <- rbindlist(VD)[layer == ly & scale == "excess" & person_weighting == "bw"]
  lg("%-14s eta2 excess across BSA variants and shifts (%d): tract %.1f-%.1f%%, county %.1f-%.1f%%, block %.1f-%.1f%%", ly, nrow(rr),
     min(rr$eta2_tract), max(rr$eta2_tract), min(rr$eta2_county), max(rr$eta2_county), min(rr$eta2_block), max(rr$eta2_block))

  ## 2. assignments Z vs X (point BSA, reference shift)
  N <- sum(F0$p); xm <- sc0$excess$m; xlu <- sc0$L_unif$m
  for (w in names(WTS)) {
    Xa <- block_table(J, ly, ref_sh, HB, "point"); D <- wblock(Xa, w); ff <- fit_by_county(D)
    fl <- floor_values(Xa[outside == FALSE], ff, if (w %in% c("bw", "bc")) "b" else "a")
    nn <- which(is.na(fl$nps$l)); if (length(nn)) { fl$nps$l[nn] <- fl$cens$l[nn]; fl$nps$e[nn] <- fl$cens$e[nn] }
    for (u in UK) {
      su <- summ_units(D, fl, w, u)
      Z <- rbind(su$S, su$SH[, .(u, people, summary = "share55", floor = "none", value = sh55)], use.names = TRUE)[people > 0]
      g <- substr(F0$GEOID20, 1, UNITS[[u]])
      for (scale in c("excess", "L_unif")) {
        m <- if (scale == "excess") xm else xlu; m2 <- if (scale == "excess") sc0$excess$m2 else sc0$L_unif$m2
        xu <- data.table(u = g, p = F0$p, s1 = F0$p * m, s2 = F0$p * m2)[, .(pu = sum(p), s1 = sum(s1), s2 = sum(s2)), by = u]
        ZZ <- mrg(Z, xu, "u")
        res <- ZZ[, { ok <- !is.na(value); n <- sum(pu[ok]); z <- value[ok]
          mz <- sum(pu[ok] * z) / n; mx <- sum(s1[ok]) / n; vx <- sum(s2[ok]) / n - mx^2; vz <- sum(pu[ok] * (z - mz)^2) / n
          cxz <- sum((s1[ok] - pu[ok] * mx) * (z - mz)) / n
          .(people_used = n, people_dropped = sum(people[!ok]), units = sum(ok), var_x = vx, var_z = vz, cov_xz = cxz, r2 = cxz^2 / (vz * vx)) }, by = .(summary, floor)]
        res[, lambda := fifelse((scale == "excess" & summary == "xmean") | (scale == "L_unif" & summary %in% c("emean", "amean")), cov_xz / var_z, NA_real_)]
        res[, `:=`(layer = ly, unit = u, weight = w, scale = scale)]
        for (rr_ in c(1.03, 1.05, 1.08)) set(res, j = sprintf("events_rr%.2f", rr_), value = zq / ((log(rr_) / 10)^2 * res$r2 * res$var_x))
        # partial R2 after tract RUCA class + log density (tract and county Z only)
        if (scale == "excess" && u %in% c("tract", "county")) {
          xt <- data.table(tract = substr(F0$GEOID20, 1, 11), p = F0$p, s1 = F0$p * m)[, .(p = sum(p), xbar = sum(s1) / sum(p)), by = tract]
          xt <- mrg(xt, TC[, .(tract, rc, ldens)], "tract", all.x = TRUE); xt[, u := substr(tract, 1, UNITS[[u]])]
          vx_tot <- sum(F0$p * sc0$excess$m2) / N - (sum(F0$p * m) / N)^2
          pr <- rbindlist(lapply(split(Z, by = c("summary", "floor")), function(zz) {
            d <- mrg(xt, zz[, .(u, z = value)], "u", all.x = TRUE)[!is.na(z)]
            if (nrow(d) < 10 || sd(d$z) == 0) return(data.table(summary = zz$summary[1], floor = zz$floor[1], partial_r2 = NA_real_))
            fo <- if (uniqueN(d$rc) > 1) ~ rc + ldens else ~ ldens
            fx <- lm(update(fo, xbar ~ .), d, weights = p); fz <- lm(update(fo, z ~ .), d, weights = p)
            n <- sum(d$p); rx <- d$xbar - fitted(fx); rz <- d$z - fitted(fz)
            vbx <- sum(d$p * (d$xbar - sum(d$p * d$xbar) / n)^2) / n; vrx <- (vx_tot - vbx) + sum(d$p * rx^2) / n
            data.table(summary = zz$summary[1], floor = zz$floor[1], partial_r2 = (sum(d$p * rx * rz) / n)^2 / (vrx * sum(d$p * rz^2) / n)) }))
          res <- mrg(res, pr, c("summary", "floor"), all.x = TRUE)
        } else res[, partial_r2 := NA_real_]
        DA[[length(DA) + 1]] <- res
        ## 3-4. calibration curves and power for key Z
        if (scale == "excess") for (q in Filter(function(q) q[1] == u && q[2] == w, ZKEY)) {
          zz <- mrg(Z[summary == q[3] & floor == q[4]], xu, "u")[!is.na(value)]; if (nrow(zz) < 10) next
          zz[, xbar := s1 / pu]; k <- min(10, uniqueN(zz$value) - 1)
          if (k >= 3) { gm <- gam(xbar ~ s(value, k = k), weights = pu / mean(pu), data = zz)
            gr <- data.table(value = quantile(zz$value, seq(0.01, 0.99, length.out = 50), names = FALSE))
            CC[[length(CC) + 1]] <- gr[, `:=`(fit = predict(gm, gr), layer = ly, unit = u, weight = w, summary = q[3], floor = q[4])] }
          rz <- res[summary == q[3] & floor == q[4]]; K <- nrow(zz); bZ <- (log(1.05) / 10) * rz$cov_xz / rz$var_z
          for (D_ in c(1e4, 5e4, 1e5, 5e5, 1e6, 1e8)) for (t2 in c(0, 0.005, 0.02, 0.05)) {
            nc <- bZ^2 * K * rz$var_z / (t2 + K / D_)
            PG[[length(PG) + 1]] <- data.table(layer = ly, unit = u, weight = w, summary = q[3], floor = q[4], K = K, events = D_, tau2 = t2,
                                               power = pnorm(sqrt(nc) - qnorm(0.975)) + pnorm(-sqrt(nc) - qnorm(0.975))) }
        }
      }
    }
  }
  # person-level comparators: X itself and people spread evenly within the block (pop)
  vx <- sum(F0$p * sc0$excess$m2) / N - (sum(F0$p * xm) / N)^2
  for (D_ in c(1e4, 5e4, 1e5, 5e5, 1e6, 1e8)) { nc <- (log(1.05) / 10)^2 * vx * D_
    PG[[length(PG) + 1]] <- data.table(layer = ly, unit = "person", weight = "bw", summary = "BSA", floor = "none", K = NA_integer_, events = D_, tau2 = 0, power = pnorm(sqrt(nc) - qnorm(0.975)) + pnorm(-sqrt(nc) - qnorm(0.975))) }
  d <- rbindlist(DA)[layer == ly & scale == "excess"]; ref_ev <- zq / ((log(1.05) / 10)^2 * vx)
  lg("   events for 80%% power at RR 1.05 per 10 dB with person-level X (excess, Var %.4f): %s", vx, fmt(ref_ev))
  for (q in ZKEY) { r <- d[unit == q[1] & weight == q[2] & summary == q[3] & floor == q[4]]; if (!nrow(r)) next
    lg("   Z = %-11s %-4s %-7s %-4s R2 %.4f | partial R2 (RUCA, density) %s | lambda %s | events for RR 1.05: %s (x%.1f) | people dropped %s", q[1], q[2], q[3], q[4], r$r2,
       if (is.na(r$partial_r2)) "-" else sprintf("%.4f", r$partial_r2), if (is.na(r$lambda)) "- (other scale)" else sprintf("%.3f", r$lambda), fmt(r$events_rr1.05), r$events_rr1.05 / ref_ev, fmt(r$people_dropped)) }
  pg <- rbindlist(PG)[layer == ly & events == 1e8 & unit %in% c("tract", "county")]
  for (k in seq_len(nrow(pg))) if (pg$tau2[k] > 0) lg("   power ceiling (D -> infinity) %-6s %-4s %-7s %-4s K %d tau2 %.3f: %.3f", pg$unit[k], pg$weight[k], pg$summary[k], pg$floor[k], pg$K[k], pg$tau2[k], pg$power[k])
  flush_log()
}
wcsv(rbindlist(VD), file.path(OD, "variance_decomp.csv"))
DA <- rbindlist(DA, fill = TRUE); setcolorder(DA, c("layer", "scale", "unit", "weight", "summary", "floor")); wcsv(DA, file.path(OD, "design_assign.csv"))
wcsv(rbindlist(CC), file.path(OD, "calibration_curves.csv")); wcsv(rbindlist(PG), file.path(OD, "power_grid.csv"))
chk <- DA[scale == "excess" & summary == "xmean" & weight == "bw"]
lg("check: lambda for unit means of X (xmean, bw) = %.6f-%.6f (1 by construction)", min(chk$lambda, na.rm = TRUE), max(chk$lambda, na.rm = TRUE))

## 5. Monte Carlo check ------------------------------------------------------------------------------------------------
SIM_LAYERS <- c("road_2022", "combined_2022")
NREP <- 200; NCOH <- 300000; P0 <- 0.05
ZSET <- list(c("block", "pop", "xmean", "none"), c("tract", "bw", "xmean", "none"), c("tract", "pop", "xmean", "none"), c("tract", "area", "xmean", "none"), c("tract", "area", "emean", "f0"),
             c("tract", "area", "amean", "excl"), c("county", "pop", "xmean", "none"), c("county", "area", "amean", "excl"))
SIM <- list()
for (ly in SIM_LAYERS) {
  fr <- FR_keep[[ly]]; ref_sh <- shname(REFSH[[ly]])
  zt <- list()
  for (q in ZSET) { Xa <- block_table(J, ly, ref_sh, NULL, "point"); D <- wblock(Xa, q[2]); ff <- fit_by_county(D)
    fl <- floor_values(Xa[outside == FALSE], ff, if (q[2] %in% c("bw", "bc")) "b" else "a")
    su <- summ_units(D, fl, q[2], q[1]); z <- su$S[summary == q[3] & floor == q[4], .(u, value)]
    zt[[paste(q, collapse = "|")]] <- z$value[match(substr(fr$GEOID20, 1, UNITS[[q[1]]]), z$u)] }
  set.seed(20261227)
  for (rr in c(1.05, 1.08)) {
    beta <- log(rr) / 10
    for (rep in seq_len(NREP)) {
      i <- sample.int(nrow(fr), NCOH, replace = TRUE, prob = fr$p)
      x <- fifelse(fr$bin[i] >= 45, fr$bin[i] + runif(NCOH) - 45, 0)          # uniform within the 1 dB bin
      y <- rbinom(NCOH, 1, P0 * exp(beta * (x - mean(x))))
      fitb <- function(z) { ok <- !is.na(z); f <- glm.fit(cbind(1, z[ok]), y[ok], family = poisson()); se <- sqrt(diag(chol2inv(f$qr$qr[1:2, 1:2])))[2]
        c(b = unname(f$coefficients[2]), se = unname(se)) }
      out <- rbind(data.table(z = "person-level X (BSA)", t(fitb(x))), rbindlist(lapply(names(zt), function(k) data.table(z = k, t(fitb(zt[[k]][i]))))))
      SIM[[length(SIM) + 1]] <- out[, `:=`(layer = ly, rr = rr, rep = rep, events = sum(y))]
    }
    rr_ <- rr; s <- rbindlist(SIM)[layer == ly & abs(rr - rr_) < 1e-9, .(slope_ratio = mean(b) / beta, mcse_slope_ratio = sd(b) / beta / sqrt(.N), power = mean(abs(b / se) > qnorm(0.975)),
                                                                       mcse_power = sqrt(mean(abs(b / se) > qnorm(0.975)) * (1 - mean(abs(b / se) > qnorm(0.975))) / .N), events = mean(events)), by = z]
    for (k in seq_len(nrow(s))) lg("   sim %-13s RR %.2f | %-30s slope ratio %.3f (MCSE %.3f)%s | power %.2f (MCSE %.2f) | mean events %s", ly, rr, s$z[k], s$slope_ratio[k], s$mcse_slope_ratio[k],
                                   if (!isTRUE(s$mcse_slope_ratio[k] <= 0.25)) " UNINFORMATIVE" else "", s$power[k], s$mcse_power[k], fmt(s$events[k]))
    flush_log()
  }
}
wcsv(rbindlist(SIM), file.path(OD, "design_sim.csv"))
end_log()
