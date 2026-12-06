# JABBA3 as the estimator of a management procedure in FLR's mse package: jabba3.sa() (est step) and jabba3.hcr()
# (hcr step), following the structure of FLicc's flicc.sa() / lbi.hcr().
#
# mp() passes only `stk` and `idx` to the est step and only `stk` and `ind` to the hcr step, so jabba3.sa() returns the
# fits (one per iteration) as attr(stk, "jabba3"); jabba3.hcr() runs the short-term forecast from them.

#' JABBA3 estimator for mse::mp()
#'
#' An \code{est} method for \code{mse::mp()} that fits JABBA3 to the observed catch and abundance indices of every
#' iteration and returns the estimated biomass-dynamic stock, status indicators and the fits.
#'
#' Catch is taken from \code{catch(stk)} (summed over units, seasons and areas), indices from \code{idx}: an
#' \code{FLIndices} of \code{FLIndexBiomass} (the log-scale SE in \code{index.var} is used as the observation SE) or of
#' age-structured \code{FLIndex}, which are summed to biomass with \code{catch.wt} (numbers if \code{catch.wt} is
#' missing). The indices are produced by the OEM, e.g. \code{mse::sampling.oem()} or the length-based
#' \code{FLRef::sampling.lfd.oem()} combined with an index block. Each iteration is fitted at the posterior mode
#' (\code{se = FALSE, osa = FALSE}).
#'
#' @param stk observed \code{FLStock} passed by \code{mp()}
#' @param idx observed \code{FLIndices} passed by \code{mp()}
#' @param args \code{mp()} arguments (uses \code{it}, \code{ay}, \code{dy}, \code{y0})
#' @param tracking \code{mp()} tracking object
#' @param priors \code{NULL} (default, \code{jb3_priors(data)}), a list of arguments passed to \code{jb3_priors()}
#'   together with the data of the iteration (e.g. \code{list(r = c(0.3, 0.4), K = "half6")}), a function of the
#'   \code{jb3_data()} object, or a fixed \code{jb3_priors()} object
#' @param model \code{jb3_model()} object
#' @param indices names (or positions) of the indices in \code{idx} to use (default all)
#' @param start first year of the assessment (default \code{args$y0}, the first year of \code{stk})
#' @param nyrs if not \code{NULL}, only the last \code{nyrs} years up to \code{dy} are used
#' @param catch.se optional log-scale SE of the catch (see \code{jb3_data()})
#' @param ndraws 0 (default): the forecast in \code{jabba3.hcr()} uses the mode only; > 0: MVN draws at the mode
#'   (\code{jb3_draws()}, needs the joint precision, slower) for a precautionary rule across draws
#' @param nstart number of optimiser starts per fit
#' @param inits starting values when \code{model$inits} is \code{NULL}: \code{"best"} (default, \code{jabba3()}'s
#'   multi-start with a K profile, about 1 s per fit) or \code{"prior"} (one start from the prior medians, about 0.1 s,
#'   but can settle in the wrong K mode: blackspot seabream B/Bmsy 0.69 instead of 0.12, objective +5) or
#'   \code{"spict"}. Fits that do not converge are refitted with \code{"best"}.
#' @param warmup warm starts: \code{"auto"} (default) tunes each iteration once with \code{inits} (the multi-start search)
#'   on the data of the first management year and then starts every later fit from the tuning fit's mode with a single
#'   optimiser start (the tuned values are passed on to later years through \code{mp()}'s est args); a list with one
#'   \code{jb3_warmup()} result (or fit) per iteration from an external tuning on the current data; \code{"none"}: every
#'   fit uses \code{inits}. Fits that do not converge from the warm start are refitted with \code{"best"}.
#' @param warmup.update if \code{TRUE}, the warm start is updated to the latest converged fit each year; \code{FALSE}
#'   (default) keeps the tuning fit's values
#' @param sdb.fixed if \code{TRUE}, the process error SD is fixed at the median of its prior (the life-history
#'   \code{"fishlife"} prior of \code{jb3_priors()}, for the model shape) instead of estimated: fewer parameters and
#'   more stable fits across MSE years; a numeric value fixes it at that value
#' @param drop.nonconv if \code{TRUE} (default) fits with convergence tier \code{"fail"} are not used
#' @param keep.fits keep the fits in \code{attr(stk, "jabba3")} for \code{jabba3.hcr()} (default \code{TRUE})
#' @param verbose print one line per iteration
#' @param ... passed to \code{jabba3()}
#' @return list(stk, ind, tracking): \code{stk} a biomass-dynamic \code{FLStock} (biomass in \code{stock.n} and
#'   \code{stock}, catch, harvest rate F = C/B in \code{harvest}; iterations = MP iterations; absolute units) with the fits
#'   in \code{attr(stk, "jabba3")}; \code{ind} an \code{FLQuants} with \code{B.Bmsy}, \code{F.Fmsy}, \code{Bmsy},
#'   \code{Fmsy}, \code{MSY} and \code{K} (NA for unusable iterations). Tracking adds \code{conv.est} (1 = used, 0 = not
#'   converged, NA = error), \code{maxgrad.est}, \code{r.est}, \code{K.est}, \code{sdb.est}.
#' @seealso \code{\link{jabba3.hcr}()}, \code{\link{jb3_FLStockR}()}
#' @examples
#' \dontrun{
#' ctrl <- mse::mpCtrl(list(
#'   est = mse::mseCtrl(method = jabba3.sa, args = list(model = jb3_model(shape = "pella", BmsyK = 0.4),
#'                                                     priors = list(r = c(0.25, 0.3), K = "half6"))),
#'   hcr = mse::mseCtrl(method = jabba3.hcr, args = list(ftgt = 1, btrigger = 0.5))))
#' run <- mse::mp(om, oem, ctrl = ctrl, args = list(iy = 2025, fy = 2045, y0 = 1980, it = 10))
#' }
#' @export
jabba3.sa <- function(stk, idx, args, tracking, priors = NULL, model = jb3_model(), indices = NULL, start = NULL,
                      nyrs = NULL, catch.se = NULL, ndraws = 0, nstart = 1, inits = c("best", "prior", "spict"),
                      warmup = "auto", warmup.update = FALSE, sdb.fixed = FALSE, drop.nonconv = TRUE, keep.fits = TRUE, verbose = FALSE, ...){
  inits <- match.arg(inits)
  if(is.null(model$inits)) model$inits <- inits
  wl <- if(is.list(warmup)) lapply(warmup, function(w) if(inherits(w, "jabba3")) jb3_warmup(w) else w) else NULL
  if(!is.null(wl) && length(wl) < args$it) wl <- rep(wl, length.out = args$it)
  .need("FLCore", "jabba3.sa() needs FLCore"); .need("mse", "jabba3.sa() needs mse")
  it <- args$it; ay <- args$ay; dy <- as.numeric(args$dy)
  y1 <- start %||% args$y0 %||% as.numeric(dimnames(stk)$year[1])
  if(!is.null(nyrs)) y1 <- max(as.numeric(y1), dy - nyrs + 1)
  yrs <- as.character(seq(as.numeric(y1), dy))

  # --- catch (all units, seasons, areas) and indices -------------------------------------------------------------------
  C <- FLCore::catch(stk)
  C <- FLCore::areaSums(FLCore::seasonSums(FLCore::unitSums(C)))[, yrs]
  if(is.null(idx) || length(idx) == 0) idx <- list()
  if(!is.null(indices)) idx <- idx[indices]
  idx <- lapply(idx, .jb3_biomass_index)
  if(length(idx) && is.null(names(idx))) names(idx) <- paste0("index", seq_along(idx))
  ni <- dim(C)[6]
  if(ni != it) C <- FLCore::propagate(C[, , , , , 1], it)

  # --- fit each iteration -----------------------------------------------------------------------------------------------
  fit_one <- function(i){
    ci <- FLCore::iter(C, min(i, ni))
    ii <- lapply(idx, function(x){
      x <- FLCore::iter(x, min(i, dim(FLCore::index(x))[6]))
      y <- intersect(dimnames(FLCore::index(x))$year, yrs)
      x[, y] })
    ii <- ii[vapply(ii, function(x) any(is.finite(FLCore::index(x)) & FLCore::index(x) > 0), TRUE)]
    d <- tryCatch(suppressWarnings(jb3_data(ci, if(length(ii)) FLCore::FLIndices(ii) else NULL, catch.se = catch.se,
                                            stock = paste0("iter", i))), error = function(e) e)
    if(inherits(d, "error")) return(list(ok = FALSE, msg = conditionMessage(d)))
    pr <- tryCatch({
      if(is.null(priors)) jb3_priors(d)
      else if(is.function(priors)) priors(d)
      else if(inherits(priors, "jb3priors")) priors
      else do.call(jb3_priors, c(list(data = d), priors))
    }, error = function(e) e)
    if(inherits(pr, "error")) return(list(ok = FALSE, msg = conditionMessage(pr)))
    if(is.numeric(sdb.fixed)) model$sdb.fixed <- sdb.fixed
    else if(isTRUE(sdb.fixed)) model$sdb.fixed <- unname(.sdb_prior_model(pr, model$m)[1])
    mi <- model
    if(!is.null(wl) && !is.null(wl[[i]])) mi$inits <- wl[[i]]
    eng <- if(ncol(d$I) == 0) "nuts" else "rtmb"
    if(eng == "nuts") return(list(ok = FALSE, msg = "no index: catch-only fits are not supported in jabba3.sa()"))
    f <- tryCatch(suppressMessages(suppressWarnings(jabba3(d, pr, mi, engine = "rtmb", se = FALSE, osa = FALSE,
                                                           nstart = nstart, ...))), error = function(e) e)
    tier <- if(inherits(f, "error")) "fail" else f$convergence$tier %||% "fail"
    if(!tier %in% c("ok", "warning") && !identical(mi$inits, "best")){
      m2 <- mi; m2$inits <- "best"
      f2 <- tryCatch(suppressMessages(suppressWarnings(jabba3(d, pr, m2, engine = "rtmb", se = FALSE, osa = FALSE,
                                                              nstart = max(nstart, 2), ...))), error = function(e) e)
      if(!inherits(f2, "error")){ f <- f2; tier <- f$convergence$tier %||% "fail" }
    }
    if(inherits(f, "error")) return(list(ok = FALSE, msg = conditionMessage(f)))
    # draws for the forecast: the mode (one draw), or MVN draws at the mode
    dr <- if(ndraws > 0) tryCatch(jb3_draws(f, ndraws, seed = as.integer(ay)*100L + i), error = function(e) NULL) else NULL
    if(is.null(dr)) dr <- .derive(f, matrix(f$obj$env$last.par.best, nrow = 1))
    f$draws <- dr
    list(ok = TRUE, fit = f, tier = tier, maxgrad = f$convergence$maxgrad %||% NA_real_)
  }
  res <- lapply(seq_len(it), function(i){
    r <- fit_one(i)
    if(verbose) cat("jabba3.sa ay", ay, "iter", i, ":", if(r$ok) r$tier else paste("error:", r$msg), "\n")
    r })

  ok <- vapply(res, `[[`, TRUE, "ok")
  tier <- vapply(res, function(r) if(r$ok) r$tier else NA_character_, "")
  use <- ok & (!drop.nonconv | tier %in% c("ok", "warning"))
  if(!any(use)) warning("jabba3.sa(): no usable fit at ay = ", ay, call. = FALSE)

  # --- outputs -----------------------------------------------------------------------------------------------------
  ny <- length(yrs)
  mat <- function(q) vapply(seq_len(it), function(i){
    if(!use[i]) return(rep(NA_real_, ny))
    f <- res[[i]]$fit; v <- f$ts$est[f$ts$quant == q]; y <- f$years
    as.numeric(v)[match(as.numeric(yrs), y)] }, numeric(ny))
  par1 <- function(nm, tab = "refpts") vapply(seq_len(it), function(i)
    if(use[i]) as.numeric(res[[i]]$fit[[tab]][nm, "est"]) else NA_real_, 0)
  flq <- function(x) FLCore::FLQuant(array(x, dim = c(1, ny, 1, 1, 1, it)), dimnames = list(age = "all", year = yrs, iter = seq_len(it)))
  flc <- function(v) flq(rep(v, each = ny))
  B <- mat("B"); H <- mat("F"); Cest <- mat("Catch")
  Bmsy <- par1("Bmsy"); Fmsy <- par1("Fmsy"); MSY <- par1("MSY"); K <- par1("K")

  ind <- FLCore::FLQuants(B.Bmsy = flq(mat("B/Bmsy")), F.Fmsy = flq(mat("F/Fmsy")), Bmsy = flc(Bmsy), Fmsy = flc(Fmsy),
                          MSY = flc(MSY), K = flc(K))

  # biomass-dynamic FLStock (as jb3_FLStockR(), absolute units), observed catch where the fit is unusable
  Cobs <- matrix(as.numeric(C), ny, ni)[, pmin(seq_len(it), ni), drop = FALSE]
  Cest[!is.finite(Cest)] <- Cobs[!is.finite(Cest)]
  q1 <- function(x) FLCore::FLQuant(array(x, dim = c(1, ny, 1, 1, 1, it)), dimnames = list(age = "1", year = yrs, iter = seq_len(it)))
  one <- function(v) FLCore::FLQuant(v, dimnames = list(age = "1", year = yrs))
  out <- FLCore::FLStock(stock.n = q1(B), catch.n = q1(Cest), landings.n = q1(Cest), discards.n = one(0),
                         stock.wt = one(1), catch.wt = one(1), landings.wt = one(1), discards.wt = one(1),
                         mat = one(1), m = one(1e-4), harvest = q1(H), m.spwn = one(0), harvest.spwn = one(0),
                         name = FLCore::name(stk))
  FLCore::units(FLCore::harvest(out)) <- "hr"
  FLCore::catch(out) <- FLCore::computeCatch(out); FLCore::landings(out) <- FLCore::computeLandings(out)
  FLCore::discards(out) <- FLCore::computeDiscards(out); FLCore::stock(out) <- FLCore::computeStock(out)
  out@range[c("minfbar", "maxfbar")] <- 1
  if(keep.fits) attr(out, "jabba3") <- lapply(seq_len(it), function(i) if(use[i]) res[[i]]$fit else NULL)

  # --- tracking --------------------------------------------------------------------------------------------------------
  conv <- ifelse(!ok, NA_real_, as.numeric(use))
  mg <- vapply(res, function(r) if(r$ok) as.numeric(r$maxgrad) else NA_real_, 0)
  mse::track(tracking, "conv.est", as.character(ay)) <- conv
  mse::track(tracking, "maxgrad.est", as.character(ay)) <- mg
  mse::track(tracking, "r.est", as.character(ay)) <- par1("r", "pars")
  mse::track(tracking, "K.est", as.character(ay)) <- K
  mse::track(tracking, "sdb.est", as.character(ay)) <- par1("sdb", "pars")

  # warm starts for later years (passed back to the est args by mp())
  wout <- NULL
  if(identical(warmup, "auto") || (is.list(warmup) && warmup.update))
    wout <- lapply(seq_len(it), function(i){
      if(use[i]) tryCatch(jb3_warmup(res[[i]]$fit), error = function(e) NULL) else if(!is.null(wl)) wl[[i]] else NULL })

  list(stk = out, ind = ind, tracking = tracking, args = if(!is.null(wout)) list(warmup = wout) else NULL)
}

# FLIndex (age) -> FLIndexBiomass; FLIndexBiomass unchanged
.jb3_biomass_index <- function(x){
  if(methods::is(x, "FLIndexBiomass")) return(x)
  if(!methods::is(x, "FLIndex")) stop("idx must hold FLIndexBiomass or FLIndex objects", call. = FALSE)
  w <- FLCore::catch.wt(x)
  ix <- if(all(is.finite(w)) && any(w > 0)) FLCore::quantSums(FLCore::index(x)*w) else FLCore::quantSums(FLCore::index(x))
  out <- FLCore::FLIndexBiomass(index = ix, name = FLCore::name(x))
  FLCore::index.var(out)[] <- NA
  out
}

#' Hockey-stick harvest control rule on JABBA3 fits for mse::mp()
#'
#' The \code{hcr} method paired with \code{\link{jabba3.sa}()}: for every iteration it projects the fit from the last
#' data year through the intermediate years (\code{jb3_fwd()}) and applies the hockey-stick rule of \code{jb3_hcr()} to
#' B/Bmsy at the start of the TAC year: F/Fmsy = \code{ftgt} above \code{btrigger}, decreasing linearly to \code{fmin}
#' at \code{bclose}. The TAC is the catch at that F, C = F x B (JABBA3's harvest rate on the start-of-year exploitable
#' biomass). With draws (\code{jabba3.sa(ndraws > 0)}), F_adv is the mean of the rule over the draws (precautionary) and
#' the TAC the \code{tac.quantile} quantile of the catch draws at F_adv (default the median; e.g. 0.35 for a
#' precautionary buffer). Iterations without a usable fit keep the previous TAC (or the last observed catch).
#'
#' @param stk the \code{FLStock} returned by \code{jabba3.sa()} (with \code{attr(stk, "jabba3")})
#' @param ind indicators from \code{jabba3.sa()} (not used)
#' @param args \code{mp()} arguments (uses \code{ay}, \code{dy}, \code{iy}, \code{mys}, \code{management_lag})
#' @param tracking \code{mp()} tracking object
#' @param ftgt target F/Fmsy
#' @param btrigger B/Bmsy below which F is reduced
#' @param bclose B/Bmsy at which F reaches \code{fmin}
#' @param fmin minimum F/Fmsy
#' @param tac.quantile quantile of the catch draws at F_adv taken as the TAC (default 0.5; needs
#'   \code{jabba3.sa(ndraws > 0)} to have an effect)
#' @param imp.catch catch in the intermediate years between the last data year and the TAC year: \code{"Csq"} (default,
#'   the last observed catch) or \code{"TAC"} (the previous TAC, from tracking; falls back to \code{"Csq"})
#' @param procerr process error in the forecast (\code{"none"}, default, deterministic production; see \code{jb3_fwd()})
#' @param dlow,dupp optional limits on the change in TAC relative to the previous TAC (e.g. 0.85, 1.15)
#' @param bpa B/Bmsy (in the TAC year) below which the TAC limits are not applied (default \code{NULL}: always applied),
#'   so that the rule can cut the TAC freely when the stock is estimated below Bpa
#' @param initial TAC (or catch) before the first management year, needed with \code{dlow}/\code{dupp}; default the
#'   last observed catch
#' @param ... unused
#' @return list(ctrl, tracking): \code{fwdControl} on catch in the management years; tracking adds \code{metric.hcr}
#'   (B/Bmsy in the TAC year), \code{decision.hcr} (F_adv/Fmsy), \code{rule.hcr} (1 below \code{bclose}, 2 between
#'   \code{bclose} and \code{btrigger}, 3 above) and \code{tac.hcr}
#' @export
jabba3.hcr <- function(stk, ind, args, tracking, ftgt = 1, btrigger = 0.5, bclose = 0, fmin = 0.001,
                       tac.quantile = 0.5, imp.catch = c("Csq", "TAC"), procerr = "none", dlow = NULL, dupp = NULL, bpa = NULL, initial = NULL, ...){
  .need("FLasher", "jabba3.hcr() needs FLasher"); .need("mse", "jabba3.hcr() needs mse")
  imp.catch <- match.arg(imp.catch)
  ay <- as.numeric(args$ay); dy <- as.numeric(args$dy); it <- args$it
  mys <- args$mys %||% (ay + (args$management_lag %||% 1))
  fits <- attr(stk, "jabba3")
  if(is.null(fits)) stop("jabba3.hcr(): attr(stk, 'jabba3') is missing; use jabba3.sa(keep.fits = TRUE)", call. = FALSE)
  tacy <- min(mys); nimp <- tacy - dy - 1
  if(nimp < 0) stop("jabba3.hcr(): the TAC year must be after the last data year", call. = FALSE)

  cobs <- as.numeric(FLCore::iter(FLCore::catch(stk)[, as.character(dy)], seq_len(it)))
  # previous TAC from tracking (the hcr decision of the last management year)
  prev <- tryCatch({
    tr <- as.data.frame(tracking)
    tr <- tr[tr$metric == "tac.hcr" & as.numeric(as.character(tr$year)) == ay - (args$frq %||% 1), , drop = FALSE]
    pv <- as.numeric(tr$data[order(as.numeric(as.character(tr$iter)))])
    if(length(pv) == it && all(is.finite(pv))) pv else NULL }, error = function(e) NULL)
  base <- prev %||% (if(!is.null(initial)) rep(as.numeric(initial), length.out = it) else cobs)

  met <- fadv <- tac <- rep(NA_real_, it)
  for(i in seq_len(it)){
    f <- fits[[i]]
    if(is.null(f)) next
    ic <- if(imp.catch == "TAC" && !is.null(prev)) prev[i] else cobs[i]
    cc <- data.frame(year = max(f$years) + seq_len(nimp + 1), value = ftgt, quant = "Fmsy", stringsAsFactors = FALSE)
    if(nimp > 0){ cc$value[seq_len(nimp)] <- ic; cc$quant[seq_len(nimp)] <- "Catch" }
    pj <- tryCatch(jb3_fwd(f, list(Ftgt = cc), procerr = procerr), error = function(e) NULL)
    if(is.null(pj)) next
    b <- pj$iter[[1]]$`B/Bmsy`[, nimp + 1]
    fa <- mean(.hockey(b, ftgt, btrigger, bclose, fmin))
    cc$value[nimp + 1] <- fa
    pa <- tryCatch(jb3_fwd(f, list(Fadv = cc), procerr = procerr), error = function(e) NULL)
    if(is.null(pa)) next
    met[i] <- stats::median(b); fadv[i] <- fa; tac[i] <- stats::quantile(pa$iter[[1]]$Catch[, nimp + 1], tac.quantile, names = FALSE)
  }
  # no usable fit: keep the previous TAC / last observed catch
  bad <- !is.finite(tac)
  tac[bad] <- base[bad]

  lim <- if(is.null(bpa)) rep(TRUE, it) else !bad & is.finite(met) & met >= bpa
  if(!is.null(dupp)) tac[lim] <- pmin(tac, base*dupp)[lim]
  if(!is.null(dlow)) tac[lim] <- pmax(tac, base*dlow)[lim]

  mse::track(tracking, "metric.hcr", as.character(ay)) <- met
  mse::track(tracking, "decision.hcr", as.character(ay)) <- fadv
  mse::track(tracking, "rule.hcr", as.character(ay)) <- ifelse(met <= bclose, 1, ifelse(met < btrigger, 2, 3))
  mse::track(tracking, "tac.hcr", as.character(ay)) <- tac

  ctrl <- FLasher::fwdControl(lapply(mys, function(y) list(quant = "catch", value = tac, year = y)))
  list(ctrl = ctrl, tracking = tracking)
}
