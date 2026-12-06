# RTMB engine: setup, objective, starting values

# Build the data list, parameters, map and random effects
jb3_setup <- function(data, priors, model, peels = 0, index.peels = 0, prior.only = FALSE, nc = FALSE){
  N <- length(data$years); nI <- ncol(data$I); ns <- as.integer(model$nseason %||% 1L)
  if(peels > 0){                                  # retrospective: drop the last `peels` years of all data
    keep <- seq_len(N - peels)
    data$years <- data$years[keep]; data$catch <- data$catch[keep]
    if(!is.null(data$catch.obs)) data$catch.obs <- data$catch.obs[keep]
    data$I <- data$I[keep, , drop = FALSE]; data$SE <- data$SE[keep, , drop = FALSE]; N <- length(keep)
    if(!is.null(data$catch.se)) data$catch.se <- data$catch.se[keep]
    if(!is.null(data$A)){ data$A <- data$A[keep, , drop = FALSE]; data$A.SE <- data$A.SE[keep, , drop = FALSE] }
    if(!is.null(data$catch.season)) data$catch.season <- data$catch.season[keep, , drop = FALSE]
    if(!is.null(data$iobs)) data$iobs <- data$iobs[data$iobs$year %in% data$years, , drop = FALSE]
  }
  Ny <- N
  if(ns == 1 && !isTRUE(data$seasonal.index)){                # annual model: as JABBA
    sst <- list(ns = 1L, N = Ny, Ny = Ny, stepyear = seq_len(Ny), stepseason = rep(1L, Ny), share = rep(1, Ny),
                allocF = rep(FALSE, Ny), w = 1, yr1 = seq_len(Ny))
    I <- data$I; SEm <- data$SE
  } else {
    if(isTRUE(nc)) stop("the non-centred parameterisation is not available with seasons", call. = FALSE)
    sst <- .season_steps(data, model, data$years); I <- sst$I; SEm <- sst$SE; N <- sst$N
  }
  if(index.peels > 0) I[sst$stepyear > Ny - index.peels, ] <- NA   # hindcast: drop index values only
  mucatch <- mean(data$catch, na.rm = TRUE)
  cobs <- if(is.null(data$catch.obs)) rep(TRUE, Ny) else as.logical(data$catch.obs)
  cmiss <- which(!cobs); nmiss <- length(cmiss)
  if(nmiss > 0 && isTRUE(nc)) stop("the non-centred parameterisation is not available with missing catch", call. = FALSE)
  if(nmiss > 0 && N > Ny) stop("missing catch (catch.gaps = \"estimate\") is not yet available with seasons", call. = FALSE)
  ok <- which(!is.na(I), arr.ind = TRUE); ok <- ok[order(ok[, 1], ok[, 2]), , drop = FALSE]
  if(nI > 0 && !nrow(ok)) stop("no index observations left", call. = FALSE)
  sets.q <- model$sets.q %||% seq_len(nI); sets.var <- model$sets.var %||% seq_len(nI)
  if(nI == 0){ sets.q <- sets.var <- 1L }                 # catch-only: one dummy q and sdi (mapped off)
  nq <- length(unique(sets.q)); nvar <- length(unique(sets.var))
  # base observation variance (JABBA conventions) and SPiCT-type relative weights
  hasse <- colSums(!is.na(SEm)) > 0
  semin <- model$se.min %||% NULL
  SE2 <- W <- matrix(1, N, max(nI, 1))
  for(i in seq_len(nI)){
    if(hasse[i]){ s <- SEm[, i]; s[is.na(s)] <- model$se.na
      SE2[, i] <- s^2 + (semin %||% 0.001)^2
      # SPiCT form: the se are multipliers of sdi (SPiCT stdevfacI), used as given; missing = 1
      W[, i] <- if(model$obs.error == "spict") ifelse(is.na(SEm[, i]), 1, SEm[, i]) else s/mean(s[!is.na(I[, i])])
    } else SE2[, i] <- (semin %||% 0.1)^2
  }
  # priors (K and q on the catch-scaled internal units)
  mC <- priors$maxC.value %||% NA; if(!is.finite(mC)) mC <- .max_catch(data, priors$maxC %||% "max")
  K.pr <- priors$K; if(is.na(K.pr[1])) K.pr[1] <- 8*mC
  km <- priors$K.max %||% c(NA, NA, 0)
  Kmax.pr <- if(km[3] == 1) c(log(km[1]*mC/mucatch), km[2], 1) else c(0, 1, 0)
  q.pr <- if(is.null(priors$q)) matrix(c(1, 1, 0), nq, 3, byrow = TRUE) else {
    x <- priors$q; if(nrow(x) == 1 && nq > 1) x <- x[rep(1, nq), , drop = FALSE]
    if(nrow(x) != nq) stop("q priors: one row per catchability group (", nq, ")", call. = FALSE); x[, 1] <- x[, 1]*mucatch; x }
  st <- priors$status
  # Selex curves
  eb.on <- !is.null(model$ebsb)
  if(eb.on){
    nc <- length(model$ebsb); ebm <- rbind(do.call(rbind, model$ebsb), SB = c(1, 1, 1, 0, 1))
    ei <- model$ebsb.index %||% rep(1, nI)
    if(is.character(ei)) ei <- match(ei, names(model$ebsb), nomatch = 0)
    ei <- rep(ei, length.out = nI); ei[ei == 0] <- nc + 1
    ec <- model$ebsb.catch; if(is.character(ec)) ec <- stats::setNames(match(ec, names(model$ebsb)), names(ec))
    if(anyNA(ec)) stop("ebsb.catch: curve name(s) not found in ebsb", call. = FALSE)
    if(length(ec) > 1){                                   # removal curve by year (e.g. a change in selectivity)
      if(!is.null(names(ec)) && all(as.character(data$years) %in% names(ec))) ec <- ec[as.character(data$years)] else
        if(length(ec) >= Ny) ec <- ec[seq_len(Ny)] else stop("ebsb.catch by year: one curve per model year (", Ny, ")", call. = FALSE)
    }
    ec <- rep(ec, length.out = Ny)[sst$stepyear]           # by model step
  } else { ebm <- matrix(c(1, 1, 1, 0, 1), 1); ei <- rep(1, nI); ec <- rep(1, N) }
  fi <- if(nrow(ok)) min(ok[, 1]) else 1L
  ax <- .aux_setup(data, model, priors, Ny)
  dat <- list(
    N = N, TC = pmax(ifelse(cobs, data$catch/mucatch, 1), 1e-8),
    nmiss = nmiss, miss_t = if(nmiss) as.integer(cmiss) else 1L, rw_t = .frw_steps(cobs, .frw_mode(model), if(nrow(ok)) as.integer(sst$stepyear[fi]) else 1L),
    sdf.pr = priors$sdf %||% c(0.3, 1, 0), cobs = as.integer(cobs), logIobs = log(I[ok]), obs_t = ok[, 1], obs_i = ok[, 2],
    SE2 = SE2, W = W, nI = nI, nq = nq, nvar = nvar, sets.q = as.integer(factor(sets.q)), sets.var = as.integer(factor(sets.var)),
    lagidx = pmax(seq_len(N) - as.integer(round(model$lag*ns)), 1), lag0 = as.integer(round(model$lag*ns)), stI = if(model$start == "index") fi else 1L,
    pew = .pe_ramp(model$pe.ramp, data$years[sst$stepyear]),
    ns = ns, Ny = Ny, stepyear = as.integer(sst$stepyear), stepseason = as.integer(sst$stepseason), yr1 = as.integer(sst$yr1),
    cshare = sst$share, allocF = as.integer(sst$allocF), gfac = sst$w[sst$stepseason]/ns,
    r.pr = priors$r, K.pr = c(K.pr[1]/mucatch, K.pr[2:3]), Kmax.pr = Kmax.pr, bk.pr = priors$bkinit, sdb.pr = .sdb_prior_model(priors, model$m),
    sdb.ig = priors$sdb.type == "igamma", ig.ab = as.numeric(priors$igamma %||% c(0.001, 0.001)), q.pr = q.pr, m.pr = priors$m, mu.m = model$m, kd.pr = .kdyn_prior_model(priors, model$m),
    sdi.pr = .sdi_prior(priors$sdi, nvar),
    est.m = priors$m[3] == 1, est.sdb = is.null(model$sdb.fixed), sdb.fix = model$sdb.fixed %||% 0.1,
    rw = isTRUE(model$rw), rw.scale = model$rw.scale %||% 1,
    rho.fix = model$rho, est.rho = priors$rho[3] == 1, rho.pr = priors$rho,
    dyn = model$sdb.form == "dyn", est.k = model$sdb.form == "dyn" && priors$kdyn[3] == 1, xlim = model$xlim,
    biascor = isTRUE(model$biascor), spict = model$obs.error == "spict",
    catch.err = isTRUE(model$catch.error), sdc = .sdc_vec(model$sdc, data$catch.se, Ny), q.uniform = isTRUE(model$q.uniform),
    est.sdc = isTRUE(model$catch.error) && isTRUE(model$sdc.est), sdc.pr = priors$sdc %||% c(0.1, 1, 0),
    eb.on = eb.on, ebm = ebm, ebci = as.integer(ei), ebcc = as.integer(ec), eb.rem = eb.on && isTRUE(model$ebsb.removal),
    nst = if(is.null(st)) 0L else nrow(st), st.t = if(is.null(st)) 1L else match(st$year, data$years),
    st.type = if(is.null(st)) "BK" else as.character(st$type), st.pr = if(is.null(st)) matrix(1, 1, 2) else cbind(st$median, st$log.sd),
    P.bound = model$P.bound, K.bound = model$K.bound/mucatch, sdi.bound = model$sdi.bound, est.sdi = .sdi_est(model$sdi.est, nvar),
    sdb.max = if(is.null(model$sdb.max)) -1 else model$sdb.max,
    prior.only = isTRUE(prior.only), nc = isTRUE(nc)
  )
  dat <- c(dat, ax)
  if(dat$nst > 0){
    if(any(st$year[!is.na(st$year)] > max(data$years) + peels)) stop("status prior years outside the data years", call. = FALSE)
    dat$st.t[is.na(st$year)] <- N                          # NA year: terminal year of the fit
    if(any(is.na(dat$st.t))){
      if(peels > 0){ k <- !is.na(dat$st.t); dat$nst <- sum(k); dat$st.t <- if(any(k)) dat$st.t[k] else 1L
        dat$st.type <- if(any(k)) dat$st.type[k] else "BK"; dat$st.pr <- if(any(k)) dat$st.pr[k, , drop = FALSE] else matrix(1, 1, 2) }
      else stop("status prior years outside the data years", call. = FALSE)
    }
  }
  dat$msy.guess <- .guess_msy(data)/mucatch
  dat$maxC.int <- mC/mucatch                       # max catch (internal units) for the r-based plausibility bound
  dat$sdc.rel <- dat$sdc/(model$sdc[1] %||% 0.1)
  inits <- model$inits %||% (if(priors$K[3] != 1) "best" else "prior")
  warm <- if(is.list(inits)) inits else NULL
  if(!is.null(warm)) inits <- "warm"
  par <- jb3_inits(dat, start = if(identical(inits, "spict")) "spict" else "prior")
  if(!is.null(warm)) par <- .warm_par(par, warm, mucatch)
  map <- list()
  if(!dat$est.m) map$logm <- factor(NA)
  if(!dat$est.sdb) map$logsdb <- factor(NA)
  if(!dat$est.k) map$tk <- factor(NA)
  if(!dat$est.rho) map$trho <- factor(NA)
  if(!dat$catch.err) map$cdev <- factor(rep(NA, Ny)) else if(nmiss > 0) map$cdev <- factor(ifelse(cobs, seq_len(Ny), NA))
  if(nmiss == 0){ map$lH <- factor(NA); if(length(dat$rw_t) == 0) map$logsdf <- factor(NA) }
  if(!dat$est.sdc) map$logsdc <- factor(NA)
  if(nI == 0 || dat$prior.only){ map$logq <- factor(rep(NA, nq)); map$logsdi <- factor(rep(NA, nvar)) }
  if(nI > 0 && !all(dat$est.sdi == 1)){ e <- dat$est.sdi == 1                       # per variance group: input SEs only where FALSE
    map$logsdi <- factor(ifelse(e, cumsum(e), NA)); par$logsdi[!e] <- log(1e-4) }
  map$logqA <- factor(ifelse(dat$est.qA & !dat$prior.only, seq_along(dat$est.qA), NA))
  map$logsdA <- factor(ifelse(dat$est.sdA & !dat$prior.only, seq_along(dat$est.sdA), NA))
  if(!dat$est.creep) map$creep <- factor(NA)
  if(dat$nc){ par$zP <- rep(0, N); par$logP <- NULL }
  random <- c(if(dat$nc) "zP" else "logP", if(dat$catch.err) "cdev", if(nmiss > 0) "lH")
  list(dat = dat, par = par, map = map, random = random, mucatch = mucatch, years = data$years, obs = ok, nseason = ns, start = inits,
       index.names = colnames(data$I), data = data)
}

# starting values from a deterministic trajectory at the prior medians
# warm start from a previous fit (jb3_warmup()): parameters of the same length are taken over, the states (logP) and
# catch deviations are extended by their last value / zero when the series is longer, and K and q are rescaled to the
# internal catch units of the new data (catch / mean catch)
.warm_par <- function(par, warm, mucatch){
  w <- warm$par; s <- log((warm$mucatch %||% mucatch)/mucatch)
  for(nm in intersect(names(par), names(w))){
    v <- as.numeric(w[[nm]]); n <- length(par[[nm]])
    if(!all(is.finite(v))) next
    if(nm == "logK") v <- v + s
    if(nm == "logq") v <- v - s
    if(length(v) == n) par[[nm]] <- v
    else if(nm %in% c("logP", "cdev") && length(v) < n && length(v) > 0)
      par[[nm]] <- c(v, rep(if(nm == "logP") v[length(v)] else 0, n - length(v)))
  }
  par
}

#' Warm-start values from a JABBA3 fit
#'
#' Returns the parameter values at the mode of \code{fit} for \code{jb3_model(inits = )}: a refit to updated data
#' (e.g. one more year in an MSE, or a retrospective peel) then starts from the previous mode with a single optimiser
#' start instead of the multi-start search. Used by \code{jabba3.sa()}.
#' @param fit a \code{jabba3()} fit (RTMB engine)
#' @return list(par, mucatch) to pass as \code{model$inits}
#' @export
jb3_warmup <- function(fit){
  o <- fit$obj; if(is.null(o)) stop("jb3_warmup() needs a fit with the RTMB object", call. = FALSE)
  o$fn(fit$opt$par)
  list(par = o$env$parList(fit$opt$par, o$env$last.par.best), mucatch = fit$mucatch)
}

# start = "prior": prior medians (K = K prior median, r = r prior median, bkinit = bkinit prior median)
# start = "spict": as spict::check.inp(): K = 4 x max catch, MSY from spict's guess.m() (regression of catch on catch/index;
#   mean catch if the fit is poor), r = MSY m / (K Bmsy/K), bkinit 0.8
jb3_inits <- function(dat, jitter = 0, start = "prior", Kmult = 4){
  N <- dat$N; m <- dat$mu.m
  if(identical(start, "spict")){
    K <- Kmult*max(dat$TC[dat$cobs == 1]); r <- min(max((dat$msy.guess %||% mean(dat$TC))*m/(K*dat$BmsyK0), 0.01), 2); bk <- 0.8
  } else {
    K <- dat$K.pr[1]; r <- dat$r.pr[1]; bk <- min(max(dat$bk.pr[1], 0.05), 1.2)
  }
  K <- K*exp(jitter*stats::rnorm(1, 0, 0.3)); if(dat$Kmax.pr[3] == 1) K <- min(K, 0.8*exp(dat$Kmax.pr[1])); r <- r*exp(jitter*stats::rnorm(1, 0, 0.2))
  rem <- function(p, t) if(dat$eb.rem) .rho_curve(p, dat$ebm[dat$ebcc[t], ]) else 1
  TC <- dat$TC
  if(dat$nmiss > 0){ o <- which(dat$cobs == 1)
    TC[dat$miss_t] <- if(length(o) > 1) stats::approx(o, dat$TC[o], xout = dat$miss_t, rule = 2)$y else dat$TC[o][1] }
  for(k in 1:15){
    P <- numeric(N); P[1] <- bk
    Cst <- TC[dat$stepyear]*dat$cshare
    for(t in 2:N){ Pl <- P[dat$lagidx[t - 1]]; P[t] <- max(P[t-1] + dat$gfac[t-1]*r/(m - 1)*Pl*(1 - Pl^(m - 1)) - Cst[t-1]/(K*rem(P[t-1], t - 1)), 0.02) }
    if(mean(P <= 0.021) < 0.1) break
    K <- K*1.5
  }
  rho <- function(i) if(dat$eb.on) .rho_curve(P[dat$obs_t], dat$ebm[dat$ebci[i], ]) else 1
  lq <- vapply(seq_len(dat$nq), function(j){
    w <- dat$sets.q[dat$obs_i] == j; if(!any(w)) return(log(1e-3))
    mean(dat$logIobs[w] - log(P[dat$obs_t[w]]*K*(if(dat$eb.on) .rho_curve(P[dat$obs_t[w]], dat$ebm[dat$ebci[dat$obs_i[w][1]], ]) else 1)))
  }, 0)
  Pa0 <- P[dat$yr1]; H0 <- TC/(K*Pa0)
  lqA <- vapply(seq_len(max(dat$nA, 1)), function(i){
    if(dat$nA == 0 || !dat$est.qA[i]) return(log(dat$qA.fix[i] %||% 1))
    w <- dat$aobs_i == i; tt <- dat$aobs_t[w]
    x <- .aux_x(dat$atype[i], H0[tt], Pa0[tt], Pa0[tt]/dat$BmsyK0, H0[tt]/(r/(m - 1)*(1 - 1/m)))
    if(dat$atype[i] == 1) mean(log(x) - dat$logAobs[w] - (tt - dat$at0[i])*log(1 + dat$creep.fix)) else mean(dat$logAobs[w] - log(x))
  }, 0)
  sdb0 <- if(dat$sdb.ig){ if(dat$ig.ab[1] >= 1) sqrt(dat$ig.ab[2]/dat$ig.ab[1]) else 0.1 } else dat$sdb.pr[1]
  k0 <- min(max((dat$kd.pr[1] + 0.5)/2.5, 0.05), 0.95)
  lapply(list(logK = log(K), logr = log(r), logq = lq, lbk = log(bk), logm = log(m),
       logsdb = log(if(dat$est.sdb) sdb0 else dat$sdb.fix), logsdi = rep(log(0.2), dat$nvar), tk = stats::qlogis(k0), trho = stats::qlogis(min(max((if(dat$est.rho) dat$rho.pr[1] else dat$rho.fix)/0.99, 0.01), 0.99)),
       logP = log(P), cdev = rep(0, dat$Ny), logqA = lqA, logsdA = log(dat$sdA.fix), creep = dat$creep.fix,
       lH = if(dat$nmiss > 0) log(pmin(H0[dat$miss_t], 0.9)) else 0, logsdf = log(if(dat$sdf.pr[3] == 1) dat$sdf.pr[1] else 0.3),
       logsdc = log(if(isTRUE(dat$sdc.pr[3] == 1)) dat$sdc.pr[1] else 0.1)), unname)
}

# Negative log posterior (RTMB)
jb3_nll <- function(par, dat){
  RTMB::getAll(par, dat, warn = FALSE)
  dnorm <- RTMB::dnorm
  if(length(logIobs)) logIobs <- RTMB::OBS(logIobs)
  smax <- .smax; smin <- .smin; clamp <- .clamp; lclamp <- .lclamp
  nll <- 0
  #--- parameters and priors (log scale; lognormal priors = normal on the log)
  K <- exp(logK); r <- exp(logr); q <- exp(logq); bk <- exp(lbk)
  if(r.pr[3] == 1) nll <- nll - dnorm(logr, log(r.pr[1]), r.pr[2], TRUE)
  if(K.pr[3] == 1) nll <- nll - dnorm(logK, log(K.pr[1]), K.pr[2], TRUE)
  if(Kmax.pr[3] == 1) nll <- nll + 0.5*(smax(logK - Kmax.pr[1], 0, 1e-4)/Kmax.pr[2])^2        # soft upper prior on K
  if(bk.pr[3] == 1) nll <- nll - dnorm(lbk, log(bk.pr[1]), bk.pr[2], TRUE)
  for(j in seq_len(nq)) if(q.pr[j, 3] == 1) nll <- nll - dnorm(logq[j], log(q.pr[j, 1]), q.pr[j, 2], TRUE)
  if(q.uniform) nll <- nll - sum(logq)
  if(est.m){ m <- exp(logm); nll <- nll - dnorm(logm, log(m.pr[1]), m.pr[2], TRUE) } else m <- mu.m
  sdb <- exp(logsdb)
  if(est.sdb){
    if(sdb.ig) nll <- nll - (ig.ab[1]*(-2*logsdb) - ig.ab[2]*exp(-2*logsdb))   # gamma(a, b) on 1/sdb^2 + Jacobian (JABBA igamma)
    else if(sdb.pr[3] == 1) nll <- nll - dnorm(logsdb, log(sdb.pr[1]), sdb.pr[2], TRUE)
  }
  sdi <- exp(logsdi)
  if(spict) nll <- nll - sum(sdi.pr[, 3]*dnorm(logsdi, log(sdi.pr[, 1]), sdi.pr[, 2], TRUE))
  else nll <- nll - sum(est.sdi*(0.001*(-2*logsdi) - 0.001*exp(-2*logsdi)))   # JABBA: gamma(0.001, 0.001) on 1/sdi^2 (only where sdi is estimated)
  if(dyn){
    if(est.k){ pk <- 1/(1 + exp(-tk)); kdyn <- -0.5 + 2.5*pk
      nll <- nll - dnorm(kdyn, kd.pr[1], kd.pr[2], TRUE) - log(2.5*pk*(1 - pk)) } else kdyn <- kd.pr[1]
  } else kdyn <- 0
  #--- catch
  if(est.sdc){                                       # estimated catch SD (SPiCT sdc), year-specific multipliers (stdevfacC)
    sdc <- exp(logsdc)*sdc.rel
    if(sdc.pr[3] == 1) nll <- nll - dnorm(logsdc, log(sdc.pr[1]), sdc.pr[2], TRUE)
  }
  if(catch.err){ estC <- TC*exp(cdev); nll <- nll - sum(dnorm(cdev, 0, sdc, TRUE)) } else estC <- TC
  # step catch: annual catch x within-year share (fixed shares; equal-F years are reset below from the states)
  estCS <- estC[stepyear]*cshare
  #--- reference points and states
  BmsyK <- m^(-1/(m - 1)); Hmsy <- r/(m - 1)*(1 - 1/m)
  rhof <- function(p, c) ebm[c, 1] + (ebm[c, 2] - ebm[c, 1])*(1 - exp(-ebm[c, 3]*(clamp(p, ebm[c, 4], ebm[c, 5], 1e-4) - ebm[c, 4])))/
    (1 - exp(-ebm[c, 3]*(ebm[c, 5] - ebm[c, 4])))
  if(est.rho){ prho <- 1/(1 + exp(-trho)); rho <- 0.99*prho
    nll <- nll - dnorm(rho, rho.pr[1], rho.pr[2], TRUE) - log(0.99*prho*(1 - prho)) } else rho <- rho.fix
  # seasons: per-step AR(1) coefficient and variance factor (sum of a year's step deviations has variance sdb_t^2)
  rhos <- if(ns > 1 && !rw && (est.rho || rho.fix > 0)) rho^(1/ns) else rho
  vf <- if(ns == 1) 1 else if(rw || !(est.rho || rho.fix > 0)) ns else .season_vfac(ns, rhos)
  if(nc){
    # non-centred: standard normal innovations zP; the states follow from the process equation (same model as centred)
    sdf1 <- if(dyn) sdb*lclamp(bk/BmsyK, xlim[1], xlim[2])^(-kdyn) else sdb
    logP <- 0*zP
    logP[1] <- lbk + sqrt(if(stI > 1) 1e-4 else (sdf1*pew[1])^2 + 1e-8)*zP[1]
    dprev <- 0*lbk
    if(N > 1) for(t in 2:N){
      Pp <- exp(logP[t - 1]); Pl <- exp(logP[lagidx[t - 1]])
      remt <- if(eb.rem) rhof(Pp, ebcc[t - 1]) else 1
      pm <- log(smax(Pp + gfac[t - 1]*r/(m - 1)*Pl*(1 - Pl^(m - 1)) - estCS[t - 1]/(K*remt), 0.001, 1e-7))
      sdp <- (if(dyn) sdb*lclamp(Pp/BmsyK, xlim[1], xlim[2])^(-kdyn) else sdb)*pew[t]
      vt <- if(t < stI) 1e-4 + 0*sdb else sdp^2/vf
      mut <- if(biascor) pm - 0.5*vt else pm
      dt <- if(t == 2 || (!rw && !(est.rho || rho.fix > 0))) sqrt(vt)*zP[t] else
        if(rw) dprev + (rw.scale*sqrt(vt) + 1e-8)*zP[t] else rhos*dprev + sqrt(vt*(1 - rhos^2) + 1e-8)*zP[t]
      logP[t] <- mut + dt; dprev <- dt
    }
    nll <- nll - sum(dnorm(zP, 0, 1, TRUE))
  }
  P <- exp(logP); BBmsy <- P/BmsyK
  # removal curve by step; reference points with the current (last-year) selectivity
  if(eb.rem){ rem <- rhof(P, ebcc); rem.msy <- rhof(BmsyK, ebcc[N]) } else { rem <- 1 + 0*P; rem.msy <- 1 }
  # years without catch (annual model only): harvest rate H_t = exp(lH) (random walk), catch = H_t K P_t rem_t
  sdf <- exp(logsdf)
  if(nmiss > 0){
    estC[miss_t] <- smin(exp(lH), 0.95, 1e-4)*K*P[miss_t]*rem[miss_t]
    lHt <- log(estC/(K*P*rem))
    nll <- nll - sum(dnorm(lHt[rw_t], lHt[rw_t - 1], sdf, TRUE))
    if(sdf.pr[3] == 1) nll <- nll - dnorm(logsdf, log(sdf.pr[1]), sdf.pr[2], TRUE)
    estCS <- estC[stepyear]*cshare
  }
  # full F random walk (frw.all = TRUE) when every year has catch: log harvest rate H_y = C_y/(K P_y rem_y), with the
  # estimated catch (catch error) and the biomass at the start of the year (first season with nseason > 1)
  if(nmiss == 0 && length(rw_t) > 0){
    Py <- P[yr1]; ry <- rem[yr1]
    lHt <- log(estC/(K*Py*ry))
    nll <- nll - sum(dnorm(lHt[rw_t], lHt[rw_t - 1], sdf, TRUE))
    if(sdf.pr[3] == 1) nll <- nll - dnorm(logsdf, log(sdf.pr[1]), sdf.pr[2], TRUE)
  }
  # equal-F allocation of annual catch: constant harvest fraction h_y within the year.
  # allocF = 1 (default "F"): sequential (Markov): h_y and the seasonal shares come from a deterministic projection of the
  #   biomass through the year from the state at the start of the year (fixed-point iterations so that the seasonal
  #   catches add up to the annual catch); each step's catch depends only on the start-of-year state.
  # allocF = 2 ("Fstate", legacy): shares proportional to the states of all seasons of the year (not Markov; for comparison).
  if(ns > 1 && sum(allocF) > 0) for(y in which(allocF > 0)){
    ii <- (y - 1)*ns + seq_len(ns)
    if(allocF[y] == 2){ ebi <- P[ii]*rem[ii]; estCS[ii] <- estC[y]*ebi/sum(ebi) } else {
      P0 <- P[ii[1]]
      remf <- function(p) if(eb.rem) rhof(p, ebcc[ii[1]]) else 1 + 0*p
      h <- estC[y]/(K*ns*P0*remf(P0))
      for(k in 1:4){
        Pt <- P0; eb <- 0*P[ii]
        for(s in seq_len(ns)){ ebs <- Pt*remf(Pt); eb[s] <- ebs
          Pt <- smax(Pt + gfac[ii[s]]*r/(m - 1)*Pt*(1 - Pt^(m - 1)) - h*ebs, 0.001, 1e-7) }
        h <- estC[y]/(K*sum(eb))
      }
      estCS[ii] <- estC[y]*eb/sum(eb)
    }
  }
  MSY <- BmsyK*K*Hmsy*rem.msy
  #--- process variance (v[t] applies to the transition into year t)
  if(dyn){ sdt <- sdb*lclamp(BBmsy, xlim[1], xlim[2])^(-kdyn); sd1 <- sdb*lclamp(bk/BmsyK, xlim[1], xlim[2])^(-kdyn) }
  else { sdt <- sdb + 0*P; sd1 <- sdb }
  sd1 <- sd1*pew[1]; if(N > 1) sdt[1:(N - 1)] <- sdt[1:(N - 1)]*pew[2:N]   # process-error ramp (pe.ramp): SD of the transition into t
  v <- 0*P
  v[1] <- if(stI > 1) 1e-4 else sd1^2
  if(N > 1) v[2:N] <- sdt[1:(N - 1)]^2/vf
  tt <- seq_len(N); if(stI > 1) v[tt < stI] <- 1e-4
  #--- process equation
  Pl <- P[lagidx[-N]]
  Pmean <- c(lbk, log(smax(P[-N] + gfac[-N]*r/(m - 1)*Pl*(1 - Pl^(m - 1)) - estCS[-N]/(K*rem[-N]), 0.001, 1e-7)))
  mu <- Pmean; if(biascor) mu[-1] <- Pmean[-1] - 0.5*v[-1]
  if(nc){
    # process likelihood already on zP
  } else if(rw){
    # random walk in the process deviations: d_t ~ N(d_{t-1}, (rw.scale sdb_t)^2), first transition N(0, v_2)
    d <- logP - mu
    nll <- nll - dnorm(logP[1], mu[1], sqrt(v[1]), TRUE)
    if(N > 1) nll <- nll - dnorm(d[2], 0, sqrt(v[2]), TRUE)
    if(N > 2) nll <- nll - sum(dnorm(d[3:N], d[2:(N - 1)], rw.scale*sqrt(v[3:N]) + 1e-8, TRUE))
  } else if(est.rho || rho.fix > 0){
    # AR(1) process deviations with marginal SD sdb_t: d_t ~ N(rho d_{t-1}, v_t (1 - rho^2)), first transition N(0, v_2)
    d <- logP - mu
    nll <- nll - dnorm(logP[1], mu[1], sqrt(v[1]), TRUE)
    if(N > 1) nll <- nll - dnorm(d[2], 0, sqrt(v[2]), TRUE)
    if(N > 2) nll <- nll - sum(dnorm(d[3:N], rhos*d[2:(N - 1)], sqrt(v[3:N]*(1 - rhos^2) + 1e-8), TRUE))
  } else nll <- nll - sum(dnorm(logP, mu, sqrt(v), TRUE))
  procdev <- logP - Pmean
  #--- soft penalties (JABBA)
  penB <- smin(logP - log(P.bound[1]), 0, 1e-4) + smax(logP - log(P.bound[2]), 0, 1e-4)
  nll <- nll + 500*sum(penB^2)
  penK <- smin(logK - log(K.bound[1]), 0, 1e-4) + smax(logK - log(K.bound[2]), 0, 1e-4)
  nll <- nll + 500*penK^2
  if(!spict) nll <- nll + 500*sum(smax(logsdi - log(sdi.bound), 0, 1e-4)^2)
  if(sdb.max > 0) nll <- nll + 500*smax(logsdb - log(sdb.max), 0, 1e-4)^2
  # step quantities (suffix S) and annual quantities (start-of-year biomass; annual harvest rate = catch / mean EB)
  PS <- P; BBmsyS <- BBmsy; remS <- rem; procdevS <- procdev; sdtS <- sdt
  HS <- estCS/(K*P*rem)
  if(ns > 1){
    EBm <- 0*estC
    for(s in seq_len(ns)) EBm <- EBm + (P*rem)[yr1 + s - 1]/ns
    pda <- 0*estC
    for(s in seq_len(ns)) pda <- pda + procdev[yr1 + s - 1]
    P <- PS[yr1]; BBmsy <- BBmsyS[yr1]; rem <- remS[yr1]; sdt <- sdtS[yr1]; procdev <- pda
    H <- estC/(K*EBm)
  } else H <- estC/(K*P*rem)
  HHmsy <- H/Hmsy
  #--- status priors
  if(nst > 0) for(s in seq_len(nst)){
    x <- if(st.type[s] == "BK") P[st.t[s]] else if(st.type[s] == "BBmsy") BBmsy[st.t[s]] else HHmsy[st.t[s]]
    nll <- nll - dnorm(log(x), log(st.pr[s, 1]), st.pr[s, 2], TRUE)
  }
  #--- observation equation (indices)
  nobs <- length(obs_t)
  if(nobs > 0){
    ebi <- 0*logP[obs_t] + 1
    if(eb.on) for(i in seq_len(nI)){ w <- which(obs_i == i); if(length(w)) ebi[w] <- rhof(PS[obs_t[w]], ebci[i]) }
    Imean <- logq[sets.q[obs_i]] + logP[obs_t] + logK + log(ebi)
    sdI <- if(spict) sdi[sets.var[obs_i]]*W[cbind(obs_t, obs_i)] else sqrt(SE2[cbind(obs_t, obs_i)] + sdi[sets.var[obs_i]]^2)
    if(!prior.only) nll <- nll - sum(dnorm(logIobs, Imean, sdI, TRUE))
  } else { Imean <- numeric(0); sdI <- numeric(0) }
  #--- auxiliary data (effort, F, F/Fmsy, B/Bmsy, B/K, Z)
  sdA <- exp(logsdA)
  if(nA > 0){
    Amean <- 0*logP[aobs_t]
    for(i in seq_len(nA)){
      w <- which(aobs_i == i); tt <- aobs_t[w]
      x <- if(atype[i] == 1) H[tt] else if(atype[i] == 2) -log(1 - smin(H[tt], 0.99, 1e-4)) else if(atype[i] == 3) HHmsy[tt] else
        if(atype[i] == 4) BBmsy[tt] else if(atype[i] == 5) P[tt] else smax(1 - (1 - Hmsy)*(1 - H[tt]), 0.001, 1e-6)
      Amean[w] <- if(atype[i] == 1) log(x) - logqA[i] - (tt - at0[i])*log(1 + creep) else logqA[i] + log(x)   # effort: E = F / (q (1 + creep)^(t - t0))
    }
    sdAo <- sqrt(ASE2 + sdA[aobs_i]^2)
    if(est.creep) nll <- nll - dnorm(creep, creep.pr[1], creep.pr[2], TRUE)
    if(!prior.only){
      nll <- nll - sum(dnorm(logAobs, Amean, sdAo, TRUE))
      for(i in seq_len(nA)) if(est.sdA[i]) nll <- nll - (0.001*(-2*logsdA[i]) - 0.001*exp(-2*logsdA[i])) +
        500*smax(logsdA[i] - log(sdi.bound), 0, 1e-4)^2
    }
  } else { Amean <- numeric(0); sdAo <- numeric(0) }
  #--- outputs
  logB <- log(P) + logK; logBBmsy <- log(BBmsy); logFFmsy <- log(HHmsy); logF <- log(H)
  logBmsy <- log(BmsyK) + logK; logFmsy <- log(Hmsy); logMSY <- log(MSY); logbk <- lbk
  RTMB::ADREPORT(logB); RTMB::ADREPORT(logBBmsy); RTMB::ADREPORT(logFFmsy); RTMB::ADREPORT(logF)
  if(nobs > 0) RTMB::ADREPORT(Imean)
  if(nA > 0){ RTMB::ADREPORT(Amean); RTMB::ADREPORT(logqA); RTMB::ADREPORT(logsdA) }
  if(est.creep) RTMB::ADREPORT(creep)
  if(nc) RTMB::ADREPORT(logP)
  RTMB::ADREPORT(logK); RTMB::ADREPORT(logr); RTMB::ADREPORT(logBmsy); RTMB::ADREPORT(logFmsy); RTMB::ADREPORT(logMSY)
  RTMB::ADREPORT(logbk); RTMB::ADREPORT(logsdb); RTMB::ADREPORT(logsdi); RTMB::ADREPORT(logq); RTMB::ADREPORT(procdev)
  if(est.m) RTMB::ADREPORT(logm)
  if(est.k) RTMB::ADREPORT(kdyn)
  if(est.rho) RTMB::ADREPORT(rho)
  if(catch.err || nmiss > 0) RTMB::ADREPORT(estC)
  if(nmiss > 0 || length(rw_t) > 0) RTMB::ADREPORT(logsdf)
  if(est.sdc) RTMB::ADREPORT(logsdc)
  sdc.est <- if(est.sdc) exp(logsdc) else sdc[1]; RTMB::REPORT(sdc.est)
  RTMB::REPORT(K); RTMB::REPORT(r); RTMB::REPORT(q); RTMB::REPORT(bk); RTMB::REPORT(m); RTMB::REPORT(sdb); RTMB::REPORT(sdi)
  RTMB::REPORT(kdyn); RTMB::REPORT(rho); RTMB::REPORT(BmsyK); RTMB::REPORT(Hmsy); RTMB::REPORT(MSY); RTMB::REPORT(P); RTMB::REPORT(BBmsy)
  RTMB::REPORT(sdf); RTMB::REPORT(H); RTMB::REPORT(HHmsy); RTMB::REPORT(estC); RTMB::REPORT(Pmean); RTMB::REPORT(procdev); RTMB::REPORT(sdt)
  RTMB::REPORT(PS); RTMB::REPORT(BBmsyS); RTMB::REPORT(remS); RTMB::REPORT(procdevS); RTMB::REPORT(sdtS); RTMB::REPORT(HS); RTMB::REPORT(estCS)
  RTMB::REPORT(rhos); RTMB::REPORT(vf)
  RTMB::REPORT(v); RTMB::REPORT(rem); RTMB::REPORT(rem.msy); RTMB::REPORT(Imean); RTMB::REPORT(sdI)
  qA <- exp(logqA)
  RTMB::REPORT(Amean); RTMB::REPORT(sdAo); RTMB::REPORT(qA); RTMB::REPORT(sdA); RTMB::REPORT(creep); RTMB::REPORT(mu); RTMB::REPORT(logP)
  nll
}

# steps t (2..Ny) whose harvest-rate increment enters the F random walk:
#   "gaps"  only increments involving a year without catch (JABBA-like, catch-conditioned otherwise)
#   "index" from the first index year to the end (and gaps): catch-conditioned before the indices, SPiCT-like after
#   "all"   all steps (SPiCT-like)
# The walk acts on log H_y = estimated catch / (K P_y); with "index" or "all" it applies also when every year has catch.
.frw_steps <- function(cobs, mode = "gaps", fy = 1L){
  N <- length(cobs); if(N < 2) return(integer(0))
  t <- 2:N; gap <- t[!cobs[t] | !cobs[t - 1]]
  as.integer(switch(mode, all = t, index = sort(unique(c(gap, t[t - 1 >= fy]))), gap))
}
# F random-walk mode: model$frw ("gaps", "index", "all"); legacy frw.all = TRUE -> "all"
.frw_mode <- function(model){
  m <- model$frw %||% (if(isTRUE(model$frw.all)) "all" else "gaps")
  match.arg(m, c("gaps", "index", "all"))
}

# year-specific catch SD (log scale): data$catch.se (from jb3_data(catch.se =), NA = model sdc) or a vector sdc in the model
.sdc_vec <- function(sdc, cse, N){
  v <- if(length(sdc) == N) sdc else rep(sdc[1], N)
  if(!is.null(cse)){ cse <- rep(cse, length.out = N); v[is.finite(cse) & cse > 0] <- cse[is.finite(cse) & cse > 0] }
  pmax(v, 1e-4)
}

# auxiliary data setup: observation vectors, types, catchability / SD / creep switches
.aux_setup <- function(data, model, priors, N){
  A <- data$A; tcode <- c(effort = 1L, f = 2L, ffmsy = 3L, bbmsy = 4L, bk = 5L, z = 6L)
  cr <- model$effort.creep %||% 0; est.creep <- identical(cr, "estimate")
  creep.pr <- priors$creep %||% c(0.02, 0.02)
  BmsyK0 <- model$BmsyK
  base <- list(nA = 0L, logAobs = numeric(0), aobs_t = integer(0), aobs_i = integer(0), ASE2 = numeric(0), atype = 1L,
               at0 = 1L, est.qA = FALSE, qA.fix = 1, est.sdA = FALSE, sdA.fix = 0.2, creep.fix = if(est.creep) as.numeric(creep.pr[1]) else as.numeric(cr),
               est.creep = FALSE, creep.pr = as.numeric(creep.pr[1:2]), BmsyK0 = BmsyK0,
               aux.names = character(0))
  if(is.null(A) || !ncol(A)) return(base)
  nA <- ncol(A); tp <- tcode[data$A.type]
  ok <- which(!is.na(A), arr.ind = TRUE); ok <- ok[order(ok[, 2], ok[, 1]), , drop = FALSE]
  hasse <- colSums(!is.na(data$A.SE)) > 0
  semin <- model$aux.se.min
  ase2 <- vapply(seq_len(nrow(ok)), function(k){ t <- ok[k, 1]; i <- ok[k, 2]
    if(hasse[i]){ s <- data$A.SE[t, i]; if(is.na(s)) s <- model$se.na; s^2 + (semin %||% 0.001)^2 } else (semin %||% 0.1)^2 }, 0)
  aq <- model$aux.q
  qfix <- if(is.null(aq)) ifelse(tp %in% c(1L, 6L), NA, 1) else rep(as.numeric(aq), length.out = nA)
  asd <- model$aux.sd
  sdfix <- if(is.null(asd)) rep(NA_real_, nA) else rep(as.numeric(asd), length.out = nA)
  base$nA <- nA; base$logAobs <- log(A[ok]); base$aobs_t <- as.integer(ok[, 1]); base$aobs_i <- as.integer(ok[, 2])
  base$ASE2 <- ase2; base$atype <- as.integer(tp)
  base$at0 <- vapply(seq_len(nA), function(i) as.integer(min(which(!is.na(A[, i])))), 1L)
  base$est.qA <- is.na(qfix); base$qA.fix <- ifelse(is.na(qfix), 1, qfix)
  base$est.sdA <- is.na(sdfix); base$sdA.fix <- ifelse(is.na(sdfix), 0.2, pmax(sdfix, 1e-4))
  base$est.creep <- est.creep && any(tp == 1L)
  base$aux.names <- colnames(A)
  base
}

.aux_x <- function(type, H, P, BBmsy, HHmsy) switch(type, H, -log(1 - pmin(H, 0.99)), HHmsy, BBmsy, P, pmax(1 - (1 - 0.1)*(1 - H), 0.001))

# sdi prior as an nvar x 3 matrix (median, log.sd, on): one prior for all variance groups, or one per group
.sdi_prior <- function(x, nvar){
  nvar <- max(nvar, 1)
  m <- if(is.matrix(x)) x else matrix(rep(as.numeric(x), each = nvar), nvar, 3)
  if(nrow(m) == 1 && nvar > 1) m <- m[rep(1, nvar), , drop = FALSE]
  if(nrow(m) != nvar) stop("the sdi prior has ", nrow(m), " rows but the model has ", nvar, " observation-variance groups (sets.var)", call. = FALSE)
  m[m[, 3] != 1, 1:2] <- 1                       # unused priors: finite placeholders
  unname(m)
}

# MSY guess as spict::guess.m(): Schaefer regression of catch on catch/index (first index, overlapping years);
# MSY = -a^2/(4 b); mean catch if MSY <= 0 or R^2 < 0.3
.guess_msy <- function(data){
  C <- data$catch; mc <- mean(C, na.rm = TRUE)
  if(is.null(data$I) || ncol(data$I) == 0) return(mc)
  z <- data$I[, 1]; ok <- is.finite(C) & is.finite(z) & z > 0
  if(sum(ok) < 3) return(mc)
  y <- C[ok]; z <- z[ok]; x <- y/z
  fit <- tryCatch(stats::lm(z ~ x), error = function(e) NULL); if(is.null(fit)) return(mc)
  a <- stats::coef(fit)[1]; b <- stats::coef(fit)[2]; msy <- -0.25*a^2/b
  if(!is.finite(msy) || msy <= 0 || summary(fit)$r.squared < 0.3) mc else unname(msy)
}

# r-based plausibility bound on K (multiple of max catch): 95th percentile of K/max catch in 72 ICES stocks
.kmax_r <- function(r) 7.6*r^-0.587

# process-error ramp (as the SS3 recruitment-deviation bias ramp): SD multiplier w_t by model step, linear from wmin at
# year y1 to 1 at year y2 (w = wmin before y1, 1 from y2); NULL = 1 in all steps
.pe_ramp <- function(ramp, years){
  if(is.null(ramp)) return(rep(1, length(years)))
  y1 <- ramp[1]; y2 <- ramp[2]; wmin <- if(length(ramp) > 2) ramp[3] else 0.01
  pmin(1, pmax(wmin, wmin + (1 - wmin)*(years - y1)/(y2 - y1)))
}

# sdi.est: TRUE/FALSE for all indices, or one logical per variance group (sets.var; default one group per index)
.sdi_est <- function(x, nvar){
  if(is.null(x)) x <- TRUE
  if(length(x) == 1) x <- rep(x, nvar)
  if(length(x) != nvar) stop("sdi.est: give one value or one per variance group (", nvar, ")", call. = FALSE)
  as.numeric(as.logical(x))
}
