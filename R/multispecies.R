# Multi-species JABBA3 (prototype)
#
# S species states (Pella-Tomlinson, annual) linked through the fishery:
#
#   harvest      log H[s,f,t] = lqE[s,f] + eta[f,t] + nu[s,f,t]
#                eta[f,t] ~ RW(sd_eta[f])   latent log effective effort of fleet f (common to its species;
#                                           the relative F trend of the fleet when effort is not observed)
#   effort       where available (any gears and years): log E_obs[f,t] ~ N(a_f + eta[f,t] - creep_f (t - 1), sd_E)
#                nu[s,f,t] ~ N(0, sd_nu[f]) species deviations about that trend
#                (the "Robin Hood" penalty of Punt et al. 2011, eq. 3, as random effects)
#   catch        Z[s,t] = sum_f H[s,f,t];  C[s,f,t] = K_s P[s,t] (H[s,f,t]/Z[s,t]) (1 - exp(-Z[s,t]))
#                observed catch = sum of C over any set of species and fleets (species catch, fleet totals,
#                unsorted mixed-species catch), lognormal with sdc
#   process      log P[s,t+1] = log(P e^-Z + r/(m-1) P_L (1 - P_L^(m-1))) + e[s,t+1], P_L = P[s, t - lag_s]
#                e[,t] ~ MVN(0, D R D); AR(1): e[s,t] = rho_s e[s,t-1] + innovation with marginal SD sigma_s
#                R = I ("none"), exchangeable ("common") or unstructured ("full")
#   indices      log I[i,t] ~ N(log(q_i sum_{s in i} K_s P[s,t]), SE^2 + sd_i^2)  (species or group index)
#
# Units: catch and K are scaled internally by the mean observed catch (all observations).

#--------------------------------------------------------------------------------------------------
#' Data for multi-species JABBA3
#'
#' @param catch data frame with `year`, `fleet`, `species` and `catch` (and optionally `se`, log-scale).
#'   `species` is a species name or the name of a group in `groups` (catch not sorted by species);
#'   `fleet` may be `NA` (catch of all fleets of the species).
#' @param effort data frame with `year`, `fleet`, `effort`, optionally `series` (several effort series per fleet, e.g.
#'   nominal effort and catch/standardised CPUE, each with its own scale and creep) and `se`; fleets without effort get only the common
#'   trend `eta` (the relative F trend shared by the species of the fleet). Missing years are
#'   interpolated on the log scale.
#' @param indices data frame with `year`, `species`, `index`, `name` and optionally `se` (log-scale).
#'   `species` may name a group in `groups`: a species-combined index of the summed biomass.
#' @param groups named list of species vectors for mixed catch.
#' @param fleets.species optional logical matrix species x fleets of the combinations that are fished;
#'   default: those that appear in the catch.
#' @return a `jb3ms_data` list.
#' @export
jb3ms_data <- function(catch, effort = NULL, indices = NULL, groups = list(), species = NULL, fleets = NULL,
                       years = NULL, fleets.species = NULL){
  catch <- as.data.frame(catch)
  if(is.null(catch$fleet)) catch$fleet <- NA
  species <- species %||% setdiff(unique(c(catch$species, indices$species, unlist(groups))), c(names(groups), NA))
  fleets <- fleets %||% sort(unique(stats::na.omit(c(catch$fleet, effort$fleet))))
  years <- years %||% seq(min(catch$year), max(catch$year))
  S <- length(species); Fl <- length(fleets); N <- length(years)
  bad <- setdiff(unique(catch$species), c(species, names(groups)))
  if(length(bad)) stop("catch species not in species or groups: ", paste(bad, collapse = ", "), call. = FALSE)
  # fished combinations
  if(is.null(fleets.species)){
    fs <- matrix(FALSE, S, Fl, dimnames = list(species, fleets))
    for(k in seq_len(nrow(catch))){
      ss <- if(catch$species[k] %in% names(groups)) groups[[catch$species[k]]] else catch$species[k]
      ff <- if(is.na(catch$fleet[k])) fleets else catch$fleet[k]
      fs[ss, ff] <- fs[ss, ff] | (catch$catch[k] > 0)
    }
  } else fs <- fleets.species[species, fleets, drop = FALSE]
  # log effort (relative to its mean), interpolated
  lE <- matrix(0, Fl, N, dimnames = list(fleets, years)); hasE <- stats::setNames(rep(FALSE, Fl), fleets)
  Eobs <- data.frame(f = integer(0), t = integer(0), logE = numeric(0), se = numeric(0), k = integer(0))
  Eseries <- character(0); Eseries_f <- integer(0)
  if(!is.null(effort)){
    effort <- as.data.frame(effort); if(is.null(effort[["se"]])) effort[["se"]] <- NA   # [[ ]]: no partial match to "series"
    if(is.null(effort$series)) effort$series <- effort$fleet          # several effort series per fleet: own scale and creep
    for(f in intersect(fleets, unique(effort$fleet))){
      first <- TRUE
      for(sr in unique(effort$series[effort$fleet == f])){
        d <- effort[effort$fleet == f & effort$series == sr & !is.na(effort$effort) & effort$effort > 0 & effort$year %in% years, ]
        if(nrow(d) < 2) next
        if(first){ le <- stats::approx(d$year, log(d$effort), xout = years, rule = 2)$y   # covariate (eta = "none" only)
          lE[f, ] <- le - mean(le); hasE[f] <- TRUE; first <- FALSE }
        Eseries <- c(Eseries, sr); Eseries_f <- c(Eseries_f, match(f, fleets))
        Eobs <- rbind(Eobs, data.frame(f = match(f, fleets), t = match(d$year, years), logE = log(d$effort), se = d[["se"]], k = length(Eseries)))
      }
    }
  }
  # catch observations: one row per observation, cells (s, f) summed
  catch <- catch[catch$year %in% years & !is.na(catch$catch) & catch$catch > 0, ]
  cells <- lapply(seq_len(nrow(catch)), function(k){
    ss <- if(catch$species[k] %in% names(groups)) match(groups[[catch$species[k]]], species) else match(catch$species[k], species)
    ff <- if(is.na(catch$fleet[k])) seq_len(Fl) else match(catch$fleet[k], fleets)
    g <- expand.grid(s = ss, f = ff); g[fs[cbind(g$s, g$f)], , drop = FALSE]
  })
  if(!is.null(indices)){
    indices <- as.data.frame(indices)
    indices <- indices[indices$year %in% years & !is.na(indices$index) & indices$index > 0, ]
    if(is.null(indices$name)) indices$name <- paste0(indices$species, ".I")
    if(is.null(indices$se)) indices$se <- NA
  }
  structure(list(species = species, fleets = fleets, years = years, S = S, Fl = Fl, N = N, fs = fs,
                 lE = lE, hasE = hasE, Eobs = Eobs, Eseries = Eseries, Eseries_f = Eseries_f, catch = catch, cells = cells, indices = indices, groups = groups),
            class = "jb3ms_data")
}

#--------------------------------------------------------------------------------------------------
#' Priors for multi-species JABBA3
#'
#' Each entry is c(median, log.sd, on) or a matrix with one such row per species (rows named by species).
#' `K = NA` sets the median to 8 x the maximum species catch (from the species catch, or the
#' group catch shared equally where only mixed catch is known).
#' @export
jb3ms_priors <- function(data, r = c(0.4, 0.5, 1), K = c(NA, 1, 1), bkinit = c(0.9, 0.25, 1),
                         sdb = c(0.1, 0.5, 1), sd.nu = c(0.2, 0.5, 1), sd.eta = c(0.2, 0.5, 1),
                         sdi = c(0.1, 1, 0), m = 2){
  sp <- data$species
  bysp <- function(x){ x <- if(is.matrix(x)){ if(is.null(rownames(x))) x[rep(seq_len(nrow(x)), length.out = length(sp)), , drop = FALSE] else x[sp, , drop = FALSE] }
    else matrix(x, length(sp), 3, byrow = TRUE)
    rownames(x) <- sp; x }
  K <- bysp(K)
  if(anyNA(K[, 1])){ mc <- .ms_maxcatch(data); K[is.na(K[, 1]), 1] <- 8*mc[is.na(K[, 1])] }
  list(r = bysp(r), K = K, bkinit = bysp(bkinit), sdb = bysp(sdb), sd.nu = sd.nu, sd.eta = sd.eta, sdi = sdi,
       m = stats::setNames(rep(m, length.out = length(sp)), sp))
}

# max annual catch by species: species catch where known, else mixed catch shared equally among the group
.ms_maxcatch <- function(data){
  ct <- data$catch; S <- data$S
  tot <- matrix(0, S, data$N)
  for(k in seq_len(nrow(ct))){
    cl <- data$cells[[k]]; if(!nrow(cl)) next
    ss <- unique(cl$s); t <- match(ct$year[k], data$years)
    tot[ss, t] <- tot[ss, t] + ct$catch[k]/length(ss)
  }
  stats::setNames(apply(tot, 1, max), data$species)
}

#--------------------------------------------------------------------------------------------------
#' Model settings for multi-species JABBA3
#'
#' @param pe.corr process-error correlation among species: "none", "common" (one correlation) or "full".
#' @param eta common fleet trend: "rw" (random walk) or "none".
#' @param nu species deviations about the fleet trend (TRUE) or none (F proportional to q x effort x trend).
#' @param sdc log-scale SD of the catch observations (where `se` is not given).
#' @param se.index log-scale SE of index values where `se` is missing.
#' @param sdi.fix fix the extra index SD instead of estimating it: `NULL` (estimate, see `sdi.est`), one value for
#'   all indices, or a named vector by index name (others estimated). 0 = use the given `se` alone.
#' @param lag production lag in years (recycled over species; JABBA3 protocol: first age with maturity >= 0.5).
#' @param rho AR(1) persistence of the process deviations (recycled over species; e.g. [jb3_rho_gt()]).
#' @param effort use the effort observations (FALSE: the fleet trends are informed by catch and indices only).
#' @param effort.sd log-scale SD of the effort observations where `se` is missing, or "estimate".
#' @param effort.creep annual effort creep (increase in fishing power per unit nominal effort): a number, "estimate", or a
#'   vector named by effort series (NA = estimate; with two series of one fleet only their difference is identified, so
#'   fix the standardised series at 0). Formerly: a number
#'   (default 0, recycled over fleets) or "estimate".
#' @param q.prior priors on index catchability in absolute units (index = q x biomass, e.g. swept-area
#'   surveys): `NULL` (q free), a vector `c(median, logsd)` for all indices, or a matrix with one row per
#'   index (row names = index names; unnamed rows in index order). `logsd = 0` fixes q at the median.
#' @param nu.form species deviations about the fleet trend: "iid" (independent each year) or "rw"
#'   (random walk: a smoothly drifting catchability ratio, e.g. a fleet moving to deeper water).
#' @param nu.mu prior mean of the species deviations (expert input on catchability change): `NULL` (0),
#'   a named list of numeric vectors by species (one value per year, applied to all fleets of that
#'   species), or an array species x fleets x years. Deviations are centred on it.
#' @param q.ratio priors on catchability ratios between indices (vessel or gear changes, e.g. from
#'   calibration experiments or a state-space index comparison): a data frame with `num`, `den`
#'   (index names), `median` (q_num/q_den) and `logsd`.
#' @export
jb3ms_model <- function(pe.corr = c("none", "common", "full"), eta = c("rw", "none"), nu = TRUE,
                        sdc = 0.1, se.index = 0.2, sdi.est = TRUE, sdi.fix = NULL, P.bound = c(0.02, 1.3),
                        effort = TRUE, effort.sd = 0.1, effort.creep = 0, lag = 0, rho = 0, q.prior = NULL, q.ratio = NULL,
                        nu.form = c("iid", "rw"), nu.mu = NULL){
  if(!(identical(effort.sd, "estimate") || is.numeric(effort.sd))) stop("effort.sd: a number or \"estimate\"", call. = FALSE)
  if(is.logical(effort.creep) && all(is.na(effort.creep))) effort.creep <- stats::setNames(as.numeric(effort.creep), names(effort.creep))
  if(!(identical(effort.creep, "estimate") || is.numeric(effort.creep))) stop("effort.creep: a number, \"estimate\" or a named vector", call. = FALSE)
  list(pe.corr = match.arg(pe.corr), eta = match.arg(eta), nu = isTRUE(nu), sdc = sdc, se.index = se.index,
       sdi.est = isTRUE(sdi.est), sdi.fix = sdi.fix, P.bound = P.bound, effort = isTRUE(effort), effort.sd = effort.sd, effort.creep = effort.creep,
       lag = lag, rho = rho, q.prior = q.prior, q.ratio = q.ratio, nu.form = match.arg(nu.form), nu.mu = nu.mu)
}

#--------------------------------------------------------------------------------------------------
.ms_setup <- function(data, priors, model){
  S <- data$S; Fl <- data$Fl; N <- data$N
  ct <- data$catch
  muC <- mean(ct$catch)
  # flattened catch cells
  ncell <- vapply(data$cells, nrow, 1L)
  keep <- ncell > 0; ct <- ct[keep, , drop = FALSE]; cells <- data$cells[keep]; ncell <- ncell[keep]
  cs <- unlist(lapply(cells, `[[`, "s")); cf <- unlist(lapply(cells, `[[`, "f"))
  ck <- rep(seq_along(cells), ncell)
  csd <- if(!is.null(ct$se)) ifelse(is.na(ct$se), model$sdc, ct$se) else rep(model$sdc, nrow(ct))
  # indices
  ix <- data$indices
  if(is.null(ix) || !nrow(ix)){ nI <- 0L; ix <- data.frame(year = integer(0), species = character(0), index = numeric(0), name = character(0), se = numeric(0)) }
  inames <- unique(ix$name); nI <- length(inames)
  # index membership: a species, or a group (species-combined index of the summed biomass)
  Imem <- matrix(0, max(nI, 1), S)
  if(nI) for(i in seq_len(nI)){ sp_i <- ix$species[match(inames[i], ix$name)]
    mem <- if(sp_i %in% names(data$groups)) data$groups[[sp_i]] else sp_i
    if(!all(mem %in% data$species)) stop("index species not in species or groups: ", sp_i, call. = FALSE)
    Imem[i, match(mem, data$species)] <- 1 }
  isp <- if(nI) apply(Imem[seq_len(nI), , drop = FALSE], 1, function(z) which(z > 0)[1]) else integer(0)
  ise <- ifelse(is.na(ix$se), model$se.index, ix$se)
  # index catchability priors (absolute units -> internal scale: I = q K muC P)
  qpr <- matrix(c(0, 1, 0), max(nI, 1), 3, byrow = TRUE)
  if(nI && !is.null(model$q.prior)){
    qp <- model$q.prior; if(is.null(dim(qp))) qp <- matrix(qp, nI, 2, byrow = TRUE)
    qp <- as.matrix(qp); if(!is.null(rownames(qp))) qp <- qp[match(inames, rownames(qp)), , drop = FALSE]
    use <- !is.na(qp[, 1])
    qpr[use, ] <- cbind(log(qp[use, 1]*muC), qp[use, 2], 1)
  }
  numu <- array(0, c(S, Fl, N))
  if(!is.null(model$nu.mu)){ m0 <- model$nu.mu
    if(is.list(m0)) for(sp in names(m0)){ k <- match(sp, data$species); if(is.na(k)) stop("nu.mu: unknown species ", sp, call. = FALSE)
      v <- rep(m0[[sp]], length.out = N); for(f in seq_len(Fl)) numu[k, f, ] <- v }
    else numu[] <- m0 }
  qr <- matrix(0, 1, 4); nqr <- 0L
  if(nI && !is.null(model$q.ratio)){ r0 <- as.data.frame(model$q.ratio)
    a <- match(r0$num, inames); b <- match(r0$den, inames)
    if(anyNA(c(a, b))) stop("q.ratio: unknown index names", call. = FALSE)
    qr <- cbind(a, b, log(r0$median), r0$logsd); nqr <- nrow(qr) }
  # fished cells
  fsi <- which(data$fs, arr.ind = TRUE)
  jmat <- matrix(0L, S, Fl); jmat[fsi] <- seq_len(nrow(fsi))
  Eo <- if(model$effort && model$eta == "rw") data$Eobs else data$Eobs[0, ]
  nK <- max(length(data$Eseries), 1); ec <- model$effort.creep          # creep: number, "estimate", or named by series (NA = estimate)
  creep.est <- rep(identical(ec, "estimate"), nK); creep0 <- rep(0, nK)
  if(is.numeric(ec)){ v <- if(!is.null(names(ec))) ec[match(data$Eseries, names(ec))] else rep(ec, length.out = nK)
    if(length(v) < nK) v <- rep(0, nK); creep.est <- is.na(v); creep0 <- ifelse(is.na(v), 0, v) }
  esd.fix <- if(is.numeric(model$effort.sd)) model$effort.sd else 0.1
  dat <- list(S = S, Fl = Fl, N = N, lE = if(model$effort) data$lE else 0*data$lE,
              nE = nrow(Eo), E_f = Eo$f, E_t = Eo$t, E_k = Eo$k, nK = max(length(data$Eseries), 1),
              logEobs = Eo$logE, E_se = ifelse(is.na(Eo$se), esd.fix, Eo$se),
              est.sdE = identical(model$effort.sd, "estimate"),
              nC = nrow(ct), logCobs = log(ct$catch/muC), Csd = csd, C_t = match(ct$year, data$years),
              cell_k = ck, cell_s = cs, cell_f = cf, cell_j = jmat[cbind(cs, cf)],
              nI = nI, logIobs = log(ix$index), I_t = match(ix$year, data$years), I_i = match(ix$name, inames),
              I_se2 = ise^2, I_s = isp, Imem = Imem, q.pr = qpr, nqr = nqr, qr = qr, numu = numu, nu.rw = identical(model$nu.form, "rw"),
              fs_s = fsi[, 1], fs_f = fsi[, 2], nfs = nrow(fsi),
              r.pr = priors$r, K.pr = cbind(priors$K[, 1]/muC, priors$K[, 2:3, drop = FALSE]), bk.pr = priors$bkinit,
              sdb.pr = priors$sdb, nu.pr = priors$sd.nu, eta.pr = priors$sd.eta, sdi.pr = priors$sdi,
              m = priors$m, lag_s = as.integer(round(rep(model$lag, length.out = S))), rho_s = rep(model$rho, length.out = S),
              pe.corr = model$pe.corr, est.eta = model$eta == "rw", est.nu = model$nu,
              P.bound = model$P.bound)
  # parameters and starting values
  init <- .ms_inits(dat, data)
  par <- list(logK = log(dat$K.pr[, 1]), logr = log(dat$r.pr[, 1]), lbk = log(dat$bk.pr[, 1]),
              logsdb = log(dat$sdb.pr[, 1]),
              lqE = init$lqE, logsd_eta = rep(log(dat$eta.pr[1]), Fl), logsd_nu = rep(log(dat$nu.pr[1]), Fl),
              logq = init$logq, logsdi = rep(log(0.1), max(nI, 1)),
              logaE = init$logaE, creepE = creep0,
              logsdE = log(esd.fix),
              tcor = if(model$pe.corr == "full") rep(0, S*(S - 1)/2) else 0,
              logP = init$logP, eta = init$eta, nu = numu)
  map <- list()
  lq <- matrix(NA, S, Fl); lq[fsi] <- seq_len(nrow(fsi)); map$lqE <- factor(lq)
  par$lqE[is.na(lq)] <- 0
  nuix <- array(NA, c(S, Fl, N)); for(j in seq_len(nrow(fsi))) nuix[fsi[j, 1], fsi[j, 2], ] <- (j - 1)*N + seq_len(N)
  if(!model$nu){ map$nu <- factor(rep(NA, S*Fl*N)); map$logsd_nu <- factor(rep(NA, Fl)) } else map$nu <- factor(nuix)
  usedf <- sort(unique(fsi[, 2]))
  if(model$eta == "none"){ map$eta <- factor(rep(NA, Fl*N)); map$logsd_eta <- factor(rep(NA, Fl)) } else {
    ex <- matrix(NA, Fl, N); ex[usedf, ] <- seq_len(length(usedf)*N); map$eta <- factor(ex)
    sx <- rep(NA, Fl); sx[usedf] <- seq_along(usedf); map$logsd_eta <- factor(sx) }
  if(model$nu){ sx <- rep(NA, Fl); sx[usedf] <- seq_along(usedf); map$logsd_nu <- factor(sx) }
  ek <- sort(unique(dat$E_k)); ef <- ek; ax <- rep(NA, nK); ax[ek] <- seq_along(ek)
  map$logaE <- factor(ax)
  cx <- rep(NA, nK); ce <- intersect(ek, which(creep.est)); cx[ce] <- seq_along(ce); map$creepE <- factor(cx)
  if(!dat$est.sdE || !length(ef)) map$logsdE <- factor(NA)
  qfix <- nI > 0 & dat$q.pr[seq_len(max(nI, 1)), 3] == 1 & dat$q.pr[seq_len(max(nI, 1)), 2] == 0
  if(any(qfix)){ par$logq[qfix] <- dat$q.pr[qfix, 1]; qx <- seq_len(nI); qx[qfix] <- NA; map$logq <- factor(qx)
    dat$q.pr[qfix, 3] <- 0 }
  if(nI == 0){ map$logq <- factor(NA); map$logsdi <- factor(NA) }
  else if(!model$sdi.est) map$logsdi <- factor(rep(NA, nI))
  if(nI > 0 && !is.null(model$sdi.fix)){ sf <- model$sdi.fix
    fx <- if(is.null(names(sf))) rep(sf, length.out = nI) else sf[match(inames, names(sf))]
    sx <- if(model$sdi.est) seq_len(nI) else rep(NA, nI)
    sx[!is.na(fx)] <- NA; par$logsdi[!is.na(fx)] <- log(pmax(fx[!is.na(fx)], 1e-4))
    map$logsdi <- factor(sx) }
  if(model$pe.corr == "none" || S == 1) map$tcor <- factor(rep(NA, length(par$tcor)))
  for(nm in c("logr", "logK", "lbk", "logsdb")){                     # parameters fixed at the prior median (on = 0)
    pr <- switch(nm, logr = dat$r.pr, logK = dat$K.pr, lbk = dat$bk.pr, logsdb = dat$sdb.pr)
    if(any(pr[, 3] == 0) && all(pr[, 3] == 0)) map[[nm]] <- factor(rep(NA, S))
  }
  random <- c("logP", if(model$eta == "rw") "eta", if(model$nu) "nu")
  list(dat = dat, par = par, map = map, random = random, muC = muC, inames = inames)
}

# deterministic starting values: species catch (groups shared equally) at the prior K, r, bkinit
.ms_inits <- function(dat, data){
  S <- dat$S; Fl <- dat$Fl; N <- dat$N
  Cs <- matrix(0, S, N); Csf <- array(0, c(S, Fl, N))
  for(k in seq_len(dat$nC)){
    w <- dat$cell_k == k; n <- sum(w); t <- dat$C_t[k]
    for(j in which(w)){ Csf[dat$cell_s[j], dat$cell_f[j], t] <- Csf[dat$cell_s[j], dat$cell_f[j], t] + exp(dat$logCobs[k])/n }
  }
  Cs <- apply(Csf, c(1, 3), sum)
  logP <- matrix(0, S, N); lqE <- matrix(0, S, Fl)
  eta0 <- matrix(0, Fl, N); logaE <- rep(0, dat$nK)
  for(f in unique(dat$E_f)){ ks <- unique(dat$E_k[dat$E_f == f]); w <- dat$E_k == ks[1]
    le <- stats::approx(dat$E_t[w], dat$logEobs[w], xout = seq_len(N), rule = 2)$y
    eta0[f, ] <- le - le[1]; logaE[ks[1]] <- le[1]
    for(k in ks[-1]){ w2 <- dat$E_k == k; logaE[k] <- mean(dat$logEobs[w2] - eta0[f, dat$E_t[w2]]) } }
  base <- if(dat$est.eta) eta0 else dat$lE
  for(s in seq_len(S)){
    K <- dat$K.pr[s, 1]; r <- dat$r.pr[s, 1]; m <- dat$m[s]
    for(it in 1:15){
      P <- numeric(N); P[1] <- dat$bk.pr[s, 1]
      for(t in 2:N) P[t] <- max(P[t-1] + r/(m - 1)*P[t-1]*(1 - P[t-1]^(m - 1)) - Cs[s, t-1]/K, 0.05)
      if(mean(P <= 0.051) < 0.1) break; K <- 1.5*K
    }
    logP[s, ] <- log(P)
    for(f in seq_len(Fl)){
      c <- Csf[s, f, ]; ok <- c > 0
      if(any(ok)) lqE[s, f] <- mean(log(pmin(c[ok]/(K*P[ok]), 0.9)) - base[f, ok])
    }
  }
  logq <- if(dat$nI) vapply(seq_len(dat$nI), function(i){ w <- dat$I_i == i
    Bt <- colSums(dat$Imem[i, ]*dat$K.pr[, 1]*exp(logP))
    mean(dat$logIobs[w] - log(Bt[dat$I_t[w]])) }, 0) else 0
  list(logP = logP, lqE = lqE, logq = logq, logaE = logaE, eta = eta0)
}

# correlation matrix (R) and its lower Cholesky factor (Lr), element by element (AD-safe)
# "common": exchangeable correlation rho in (-1/(S-1), 1); "full": R = Lr Lr' with Lr the row-normalised
# lower-triangular matrix of the unconstrained parameters (unit diagonal before normalising)
.ms_corr <- function(tcor, S, type){
  R <- RTMB::AD(matrix(0, S, S)); Lr <- RTMB::AD(matrix(0, S, S))
  if(type == "common"){
    lo <- -1/(S - 1); rho <- lo + (1 - lo)/(1 + exp(-tcor[1]))
    for(i in 1:S) for(j in 1:S) R[i, j] <- if(i == j) 1 + 0*rho else rho
    for(j in 1:S){                                          # Cholesky by loops
      sjj <- R[j, j]; if(j > 1) for(k in 1:(j - 1)) sjj <- sjj - Lr[j, k]^2
      Lr[j, j] <- sqrt(sjj)
      if(j < S) for(i in (j + 1):S){ sij <- R[i, j]; if(j > 1) for(k in 1:(j - 1)) sij <- sij - Lr[i, k]*Lr[j, k]
        Lr[i, j] <- sij/Lr[j, j] }
    }
  } else {
    k <- 0
    for(i in 1:S){ Lr[i, i] <- 1 + 0*tcor[1]; if(i > 1) for(j in 1:(i - 1)){ k <- k + 1; Lr[i, j] <- tcor[k] } }
    for(i in 1:S){ ss <- 0*tcor[1]; for(j in 1:i) ss <- ss + Lr[i, j]^2
      for(j in 1:i) Lr[i, j] <- Lr[i, j]/sqrt(ss) }
    for(i in 1:S) for(j in 1:S){ rij <- 0*tcor[1]; for(k in 1:min(i, j)) rij <- rij + Lr[i, k]*Lr[j, k]; R[i, j] <- rij }
  }
  list(R = R, L = Lr)
}

# log density of x ~ MVN(0, D R D) with D = diag(sd), from the Cholesky factor L of R (forward substitution)
.ms_dmvn <- function(x, sd, L){
  S <- length(sd); z <- 0*x
  for(i in 1:S){ zi <- x[i]/sd[i]; if(i > 1) for(k in 1:(i - 1)) zi <- zi - L[i, k]*z[k]; z[i] <- zi/L[i, i] }
  ld <- 0*sd[1]; for(i in 1:S) ld <- ld + log(sd[i]) + log(L[i, i])
  -0.5*S*log(2*pi) - ld - 0.5*sum(z^2)
}

#--------------------------------------------------------------------------------------------------
jb3ms_nll <- function(par, dat){
  RTMB::getAll(par, dat, warn = FALSE)
  logCobs <- RTMB::OBS(logCobs)
  dn <- RTMB::dnorm; smax <- .smax; smin <- .smin
  nll <- 0
  K <- exp(logK); r <- exp(logr); sdb <- exp(logsdb)
  nll <- nll - sum(r.pr[, 3]*dn(logr, log(r.pr[, 1]), r.pr[, 2], TRUE)) - sum(K.pr[, 3]*dn(logK, log(K.pr[, 1]), K.pr[, 2], TRUE)) -
    sum(bk.pr[, 3]*dn(lbk, log(bk.pr[, 1]), bk.pr[, 2], TRUE)) - sum(sdb.pr[, 3]*dn(logsdb, log(sdb.pr[, 1]), sdb.pr[, 2], TRUE))
  #--- harvest rates
  P <- exp(logP)
  # harvest rate of each fished (species, fleet) cell j: row j of Hc
  Hc <- RTMB::AD(matrix(0, nfs, N))
  Z <- RTMB::AD(matrix(0, S, N))
  for(j in seq_len(nfs)){ s <- fs_s[j]; f <- fs_f[j]
    Hc[j, ] <- exp(lqE[s, f] + (if(est.eta) eta[f, ] else lE[f, ]) + nu[s, f, ])
    Z[s, ] <- Z[s, ] + Hc[j, ] }
  Z <- smin(Z, 5, 1e-4)
  surv <- exp(-Z)
  # random effects of the harvest
  if(est.eta){ sde <- exp(logsd_eta)
    for(f in unique(fs_f)){ nll <- nll - dn(eta[f, 1], 0, sde[f], TRUE) - sum(dn(eta[f, -1], eta[f, -N], sde[f], TRUE)) }
    if(eta.pr[3] == 1) nll <- nll - sum(dn(logsd_eta[unique(fs_f)], log(eta.pr[1]), eta.pr[2], TRUE)) }
  if(nE > 0){                                                # effort observations of the latent effective effort
    logEobs <- RTMB::OBS(logEobs)
    sdE <- if(est.sdE) sqrt(exp(2*logsdE) + E_se^2) else E_se
    Emu <- RTMB::AD(numeric(nE))
    for(o in seq_len(nE)) Emu[o] <- logaE[E_k[o]] + eta[E_f[o], E_t[o]] - creepE[E_k[o]]*(E_t[o] - 1)
    nll <- nll - sum(dn(logEobs, Emu, sdE, TRUE))
    if(est.sdE) nll <- nll - dn(logsdE, log(0.1), 1, TRUE)
  }
  if(est.nu){ sdn <- exp(logsd_nu)
    for(j in seq_len(nfs)){ dv <- nu[fs_s[j], fs_f[j], ] - numu[fs_s[j], fs_f[j], ]
      if(nu.rw) nll <- nll - dn(dv[1], 0, sdn[fs_f[j]], TRUE) - sum(dn(dv[-1], dv[-N], sdn[fs_f[j]], TRUE))
      else nll <- nll - sum(dn(dv, 0, sdn[fs_f[j]], TRUE)) }
    if(nu.pr[3] == 1) nll <- nll - sum(dn(logsd_nu[unique(fs_f)], log(nu.pr[1]), nu.pr[2], TRUE)) }
  #--- predicted catch by cell and the catch likelihood
  Cfrac <- (1 - surv)/Z                                   # catch per unit H and biomass
  Ccell <- RTMB::AD(numeric(length(logCobs)))
  for(j in seq_along(cell_k)){ k <- cell_k[j]; s <- cell_s[j]; t <- C_t[k]
    Ccell[k] <- Ccell[k] + K[s]*P[s, t]*Hc[cell_j[j], t]*Cfrac[s, t] }
  nll <- nll - sum(dn(logCobs, log(Ccell + 1e-10), Csd, TRUE))
  #--- process equation (species correlated)
  mu <- RTMB::AD(matrix(0, S, N))
  for(s in seq_len(S)){
    ms <- m[s]
    mu[s, 1] <- lbk[s]
    Pl <- P[s, pmax(seq_len(N - 1) - lag_s[s], 1)]
    prod <- r[s]/(ms - 1)*Pl*(1 - Pl^(ms - 1))
    mu[s, -1] <- log(smax(P[s, -N]*surv[s, -N] + prod, 0.001, 1e-7))
  }
  nll <- nll - sum(dn(logP[, 1], mu[, 1], sdb, TRUE))
  dev <- logP[, -1, drop = FALSE] - mu[, -1, drop = FALSE]
  # AR(1): innovations w_t = d_t - rho d_{t-1} with SD sigma sqrt(1 - rho^2) (first transition: marginal SD)
  inn <- dev; sdi_t <- RTMB::AD(matrix(0, S, N - 1))
  for(s in seq_len(S)){ sdi_t[s, ] <- sdb[s]
    if(rho_s[s] > 0 && N > 2){ inn[s, -1] <- dev[s, -1] - rho_s[s]*dev[s, -(N - 1)]; sdi_t[s, -1] <- sdb[s]*sqrt(1 - rho_s[s]^2) } }
  if(pe.corr == "none" || S == 1){
    for(s in seq_len(S)) nll <- nll - sum(dn(inn[s, ], 0, sdi_t[s, ], TRUE))
  } else {
    cr <- .ms_corr(tcor, S, pe.corr)
    for(t in seq_len(N - 1)) nll <- nll - .ms_dmvn(inn[, t], sdi_t[, t], cr$L)
  }
  # soft bounds on P (JABBA)
  pen <- smin(logP - log(P.bound[1]), 0, 1e-4) + smax(logP - log(P.bound[2]), 0, 1e-4)
  nll <- nll + 500*sum(pen^2)
  #--- indices
  if(nI > 0){
    logIobs <- RTMB::OBS(logIobs)
    q <- exp(logq); sdi <- exp(logsdi)
    nll <- nll - sum(q.pr[, 3]*dn(logq, q.pr[, 1], pmax(q.pr[, 2], 1e-6), TRUE))
    if(nqr > 0) for(k in seq_len(nqr)) nll <- nll - dn(logq[qr[k, 1]] - logq[qr[k, 2]], qr[k, 3], qr[k, 4], TRUE)
    if(sdi.pr[3] == 1) nll <- nll - sum(dn(logsdi, log(sdi.pr[1]), sdi.pr[2], TRUE))
    else nll <- nll - sum(0.001*(-2*logsdi) - 0.001*exp(-2*logsdi))         # JABBA gamma(0.001, 0.001) on 1/sdi^2
    Ihat <- RTMB::AD(numeric(length(logIobs)))
    KP <- P*K                                             # biomass by species and year (scaled)
    for(o in seq_along(logIobs)){ i <- I_i[o]; mem <- which(Imem[i, ] > 0)
      Ihat[o] <- logq[i] + log(sum(KP[mem, I_t[o]])) }
    nll <- nll - sum(dn(logIobs, Ihat, sqrt(I_se2 + sdi[I_i]^2), TRUE))
    RTMB::REPORT(Ihat)
  }
  #--- derived
  BmsyK <- m^(-1/(m - 1)); Hmsy <- r/(m - 1)*(1 - 1/m); MSY <- BmsyK*K*Hmsy
  BBmsy <- P/BmsyK; h <- 1 - surv; HHmsy <- h/Hmsy
  Cs <- K*P*h
  RTMB::REPORT(P); RTMB::REPORT(Hc); RTMB::REPORT(Z); RTMB::REPORT(Ccell); RTMB::REPORT(dev)
  RTMB::ADREPORT(BBmsy); RTMB::ADREPORT(HHmsy); RTMB::ADREPORT(MSY); RTMB::ADREPORT(K); RTMB::ADREPORT(r)
  RTMB::ADREPORT(Cs)
  if(pe.corr != "none" && S > 1){ Rm <- .ms_corr(tcor, S, pe.corr)$R; RTMB::REPORT(Rm) }
  nll
}

#--------------------------------------------------------------------------------------------------
#' Fit multi-species JABBA3
#'
#' @param data [jb3ms_data()].
#' @param priors [jb3ms_priors()].
#' @param model [jb3ms_model()].
#' @param sdreport compute standard errors (delta method).
#' @return a `jb3ms` fit.
#' @export
jabba3_ms <- function(data, priors = jb3ms_priors(data), model = jb3ms_model(), sdreport = TRUE,
                      control = list(eval.max = 2000, iter.max = 2000), silent = TRUE, nstart = 1, jitter = 0.5, seed = 1){
  st <- .ms_setup(data, priors, model)
  dat <- st$dat
  f <- function(p) jb3ms_nll(p, dat)
  obj <- RTMB::MakeADFun(f, st$par, map = st$map, random = st$random, silent = silent)
  p0 <- obj$par; full0 <- obj$env$par
  fit1 <- function(start){
    obj$env$last.par.best <- full0; obj$env$value.best <- Inf        # inner problem restarts from the initial random effects
    o <- try(suppressWarnings(stats::nlminb(start, obj$fn, obj$gr, control = control)), silent = TRUE)
    if(inherits(o, "try-error") || !is.finite(o$objective)) return(NULL)
    o$maxgrad <- max(abs(obj$gr(o$par))); o }
  opt <- fit1(p0); best.full <- obj$env$last.par.best
  if(nstart > 1){                                            # jittered starts for K and r; keep the best well-converged fit
    set.seed(seed); jj <- names(p0) %in% c("logK", "logr")
    for(k in 2:nstart){ s0 <- p0; s0[jj] <- s0[jj] + stats::runif(sum(jj), -jitter, jitter)
      o <- fit1(s0); if(is.null(o)) next
      better <- is.null(opt) || (o$maxgrad < 1 && (opt$maxgrad >= 1 || o$objective < opt$objective - 1e-6))
      if(better){ opt <- o; best.full <- obj$env$last.par.best } }
  }
  if(is.null(opt)) stop("optimisation failed from all starts", call. = FALSE)
  if(nstart > 1){ obj$env$last.par.best <- best.full; obj$env$value.best <- Inf; obj$fn(opt$par)
    obj$env$last.par.best <- obj$env$last.par; obj$env$value.best <- opt$objective }
  # Newton steps for a tighter optimum (as jabba3)
  for(k in 1:3){ g <- obj$gr(opt$par); h <- try(stats::optimHess(opt$par, obj$fn, obj$gr), silent = TRUE)
    if(inherits(h, "try-error")) break
    st2 <- try(solve(h, g), silent = TRUE); if(inherits(st2, "try-error")) break
    p2 <- opt$par - st2; f2 <- obj$fn(p2); if(is.finite(f2) && f2 <= opt$objective){ opt$par <- p2; opt$objective <- f2 } else break }
  obj$fn(opt$par); obj$env$last.par.best <- obj$env$last.par; obj$env$value.best <- opt$objective
  grad <- max(abs(obj$gr(opt$par)))
  rep <- obj$report(obj$env$last.par.best)
  sdr <- if(sdreport) try(RTMB::sdreport(obj), silent = TRUE) else NULL
  conv <- opt$convergence == 0 && grad < 1e-2 && (!sdreport || (!inherits(sdr, "try-error") && isTRUE(sdr$pdHess)))
  structure(list(data = data, priors = priors, model = model, setup = st, obj = obj, opt = opt, report = rep, sdrep = sdr,
                 converged = conv, maxgrad = grad), class = "jb3ms")
}

#' @export
print.jb3ms <- function(x, ...){
  cat("Multi-species JABBA3:", x$data$S, "species,", x$data$Fl, "fleets,", min(x$data$years), "-", max(x$data$years), "\n")
  cat("  coupling: q x effort", if(x$model$eta == "rw") "+ common fleet trend (RW)", if(x$model$nu) "+ species deviations",
      "; process-error correlation:", x$model$pe.corr, "\n")
  cat("  converged:", x$converged, " max|grad|:", signif(x$maxgrad, 3), " nll:", round(x$opt$objective, 2), "\n")
  print(round(jb3ms_status(x), 3))
  invisible(x)
}

#' Time series of a multi-species fit
#'
#' @return long data frame with `species`, `year`, `qname` (B/Bmsy, H/Hmsy, catch), `est`, `lo`, `hi`.
#' @export
jb3ms_ts <- function(fit){
  d <- fit$data; S <- d$S; N <- d$N
  sm <- if(!is.null(fit$sdrep) && !inherits(fit$sdrep, "try-error")) summary(fit$sdrep, "report") else NULL
  get <- function(nm, scale = 1){
    if(!is.null(sm) && nm %in% rownames(sm)){ x <- sm[rownames(sm) == nm, , drop = FALSE]
      est <- x[, 1]; se <- x[, 2]; lo <- exp(log(est) - 1.96*se/est); hi <- exp(log(est) + 1.96*se/est) }
    else { est <- c(switch(nm, BBmsy = fit$report$P/(fit$priors$m^(-1/(fit$priors$m - 1))), NA)); lo <- hi <- NA }
    data.frame(species = rep(d$species, N), year = rep(d$years, each = S), qname = nm, est = est*scale, lo = lo*scale, hi = hi*scale)
  }
  out <- rbind(get("BBmsy"), get("HHmsy"), get("Cs", fit$setup$muC))
  out$qname <- c(BBmsy = "B/Bmsy", HHmsy = "H/Hmsy", Cs = "Catch")[out$qname]
  out
}

#' Index catchabilities of a multi-species fit, in absolute units (index = q x biomass)
#' @export
jb3ms_q <- function(fit){
  lp <- fit$obj$env$last.par.best; st <- fit$setup
  lq <- if(any(names(lp) == "logq")) lp[names(lp) == "logq"] else st$par$logq
  if(length(lq) < st$dat$nI){ lq <- st$par$logq; lq[!is.na(st$map$logq)] <- lp[names(lp) == "logq"] }
  stats::setNames(exp(lq)/st$muC, st$inames)
}

#' Terminal status and reference points of a multi-species fit
#' @export
jb3ms_status <- function(fit){
  ts <- jb3ms_ts(fit); y <- max(fit$data$years)
  b <- ts[ts$year == y & ts$qname == "B/Bmsy", ]; h <- ts[ts$year == y & ts$qname == "H/Hmsy", ]
  rp <- fit$report; muC <- fit$setup$muC
  K <- exp(fit$obj$env$last.par.best[names(fit$obj$env$last.par.best) == "logK"])*muC
  r <- exp(fit$obj$env$last.par.best[names(fit$obj$env$last.par.best) == "logr"])
  m <- fit$priors$m; MSY <- m^(-1/(m - 1))*K*r/(m - 1)*(1 - 1/m)
  data.frame(BBmsy = b$est, HHmsy = h$est, K = K, r = r, MSY = MSY, row.names = fit$data$species)
}

#' Estimated harvest components: q by species and fleet, common fleet trends, species deviations
#' @export
jb3ms_harvest <- function(fit){
  p <- fit$obj$env$parList(par = fit$obj$env$last.par.best)
  d <- fit$data
  q <- exp(p$lqE); q[!d$fs] <- NA; dimnames(q) <- list(d$species, d$fleets)
  eta <- p$eta; dimnames(eta) <- list(d$fleets, d$years)
  list(qE = q, eta = eta, sd.eta = stats::setNames(exp(p$logsd_eta), d$fleets), sd.nu = stats::setNames(exp(p$logsd_nu), d$fleets),
       Hc = fit$report$Hc, cells = which(d$fs, arr.ind = TRUE), corr = fit$report$Rm)
}

#' Plot multi-species trajectories
#' @param truth optional data frame with `species`, `year`, `qname`, `value` to overlay.
#' @export
jbplot_ms <- function(fit, quantities = c("B/Bmsy", "H/Hmsy"), truth = NULL){
  ts <- jb3ms_ts(fit); ts <- ts[ts$qname %in% quantities, ]
  p <- ggplot2::ggplot(ts, ggplot2::aes(.data$year, .data$est)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lo, ymax = .data$hi), fill = "grey80") +
    ggplot2::geom_line(linewidth = 0.7) + ggplot2::geom_hline(yintercept = 1, linetype = 2) +
    ggplot2::facet_grid(qname ~ species, scales = "free_y") + ggplot2::labs(x = "Year", y = NULL) + ggplot2::theme_bw()
  if(!is.null(truth)) p <- p + ggplot2::geom_line(data = truth[truth$qname %in% quantities, ],
                                                  ggplot2::aes(.data$year, .data$value), colour = "red", linetype = 2)
  p
}
