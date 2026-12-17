# Print, summary and FLR conversion

#' @export
print.jabba3 <- function(x, ...){
  cv <- x$convergence
  st <- x$ts[x$ts$quant %in% c("B/Bmsy", "F/Fmsy") & x$ts$year == max(x$years), ]
  cat("JABBA3 fit:", x$run, "(", x$stock, ")  engine:", x$engine,
      if(!is.null(x$draws)) paste0(" + ", nrow(x$draws$B), " ", x$draws$type, " draws") else "", "\n")
  cat("  model:", x$model$shape, if(x$model$lag > 0) paste0("+ lag ", x$model$lag) else "",
      if(x$model$sdb.form == "dyn") "+ dynamic sdb" else "", if(!is.null(x$model$ebsb)) "+ Selex" else "", "\n")
  if(identical(x$engine, "jags")) cat(sprintf("  JABBA (JAGS) fit converted with jabba2jabba3(): %d posterior draws; min Geweke p %.3f; refit with update()\n",
                                              nrow(x$draws$B %||% matrix(0, 0, 0)), cv$geweke.min %||% NA)) else
  cat(sprintf("  convergence: %s (max gradient %.1e, Newton decrement %.1e)%s\n", cv$tier, cv$maxgrad, cv$decrement,
              if(!is.null(x$nuts)) sprintf("; NUTS Rhat max %.3f, ESS min %.0f, divergent %d", x$nuts$rhat.max, x$nuts$ess.min, x$nuts$divergent) else ""))
  p <- x$pars[, c("est", "lci", "uci")]; rp <- x$refpts[c("Bmsy", "Fmsy", "MSY"), c("est", "lci", "uci")]
  cat("  estimates (", if(x$engine %in% c("nuts", "jags")) "posterior median, 95% CrI" else "mode, 95% CI", "):\n", sep = "")
  print(signif(rbind(p, rp), 3))
  cat(sprintf("  status %d: B/Bmsy %.2f (%.2f-%.2f), F/Fmsy %.2f (%.2f-%.2f)\n", max(x$years),
              st$est[st$quant == "B/Bmsy"], st$lci[st$quant == "B/Bmsy"], st$uci[st$quant == "B/Bmsy"],
              st$est[st$quant == "F/Fmsy"], st$lci[st$quant == "F/Fmsy"], st$uci[st$quant == "F/Fmsy"]))
  if(!is.null(x$steps)) cat("  workflow steps:", paste(names(x$steps), collapse = " -> "), "\n")
  invisible(x)
}

#' @export
summary.jabba3 <- function(object, ...){
  out <- list(run = object$run, pars = object$pars, refpts = object$refpts, convergence = jb3_convergence(object),
              diags = if(!is.null(object$osa)) jb3_diags(object) else NULL,
              status = object$ts[object$ts$year == max(object$years) & object$ts$quant %in% c("B", "F", "B/Bmsy", "F/Fmsy", "B/K"), ])
  class(out) <- "summary.jabba3"; out
}

#' @export
print.summary.jabba3 <- function(x, ...){
  cat("JABBA3 summary:", x$run, "\n\nConvergence (", attr(x$convergence, "tier"), ")\n", sep = ""); print(x$convergence[, 1:3], row.names = FALSE)
  cat("\nParameters\n"); print(signif(x$pars[, c("est", "lci", "uci")], 3))
  cat("\nReference points\n"); print(signif(x$refpts[, c("est", "lci", "uci")], 3))
  cat("\nTerminal status\n"); print(x$status[, c("quant", "est", "lci", "uci")], row.names = FALSE, digits = 3)
  if(!is.null(x$diags)){ cat("\nResidual diagnostics (OSA)\n"); print(x$diags, row.names = FALSE, digits = 3) }
  invisible(x)
}

#' @export
print.jb3retro <- function(x, ...){ cat("JABBA3 retrospective,", length(x$fits) - 1, "peels. Mohn's rho:\n"); print(x$rho, row.names = FALSE, digits = 3); invisible(x) }
#' @export
print.jb3hindcast <- function(x, ...){ cat("JABBA3 hindcast,", x$n, "peels. MASE:\n"); print(x$mase, row.names = FALSE, digits = 3); invisible(x) }
#' @export
print.jb3proj <- function(x, ...){
  cat("JABBA3 projections:", nrow(x$scenarios), "scenarios\n")
  y <- max(x$ts$year); print(x$ts[x$ts$year == y & x$ts$quant == "B/Bmsy", c("scenario", "year", "est", "lci", "uci", "p.above")], row.names = FALSE, digits = 3)
  invisible(x)
}

#' FLR outputs
#'
#' Trajectories as \code{FLQuants} (iterations = draws when the fit has them, otherwise the mode) and reference points as
#' \code{FLPar}, for use with ggplotFL, FLRef and mse.
#' @param fit a \code{jabba3} fit
#' @param draws use the draws (TRUE when available)
#' @return \code{jb3_flqs()}: FLQuants stock (B/Bmsy), harvest (F/Fmsy), biomass, F, catch; \code{jb3_flpar()}: FLPar
#' @export
jb3_flqs <- function(fit, draws = !is.null(fit$draws)){
  .need("FLCore", "FLR outputs need FLCore")
  yrs <- fit$years
  mk <- function(q){
    x <- if(draws) t(fit$draws[[q]]) else matrix(fit$ts$est[fit$ts$quant == q], ncol = 1)
    FLCore::FLQuant(array(x, dim = c(1, length(yrs), 1, 1, 1, ncol(x))), dimnames = list(age = "all", year = yrs, iter = seq_len(ncol(x))))
  }
  FLCore::FLQuants(stock = mk("B/Bmsy"), harvest = mk("F/Fmsy"), biomass = mk("B"), F = mk("F"), catch = mk("Catch"))
}

#' @rdname jb3_flqs
#' @export
jb3_flpar <- function(fit){
  .need("FLCore", "FLR outputs need FLCore")
  rp <- fit$refpts; p <- fit$pars
  FLCore::FLPar(c(K = rp["K", "est"], r = p["r", "est"], m = p["m", "est"], Bmsy = rp["Bmsy", "est"], Fmsy = rp["Fmsy", "est"],
                  MSY = rp["MSY", "est"], BmsyK = rp["BmsyK", "est"], sdb = p["sdb", "est"],
                  B.Bmsy = utils::tail(fit$ts$est[fit$ts$quant == "B/Bmsy"], 1),
                  F.Fmsy = utils::tail(fit$ts$est[fit$ts$quant == "F/Fmsy"], 1)))
}

# Biomass-dynamic FLStockR (one "age") from year x iter matrices of biomass, harvest rate and catch, with refpts as
# FLRef::jabba2FLStockR() (desc "spm", so that FLRef::fwd2type1() and plotAdvice(type = "spm") read it as relative)
.jb3_flstockr <- function(B, H, C, yrs, name, rp, rel, bthr, blim){
  B <- as.matrix(B); H <- as.matrix(H); C <- as.matrix(C)
  ny <- length(yrs); ni <- ncol(B)
  flq <- function(x) FLCore::FLQuant(array(x, dim = c(1, ny, 1, 1, 1, ni)), dimnames = list(age = "1", year = yrs, iter = seq_len(ni)))
  one <- function(v) FLCore::FLQuant(v, dimnames = list(age = "1", year = yrs))
  stk <- FLCore::FLStock(stock.n = flq(B), catch.n = flq(C), landings.n = flq(C), discards.n = one(0),
                         stock.wt = one(1), catch.wt = one(1), landings.wt = one(1), discards.wt = one(1),
                         mat = one(1), m = one(1e-4), harvest = flq(H), m.spwn = one(0), harvest.spwn = one(0), name = name)
  FLCore::units(FLCore::harvest(stk)) <- "hr"
  FLCore::catch(stk) <- FLCore::computeCatch(stk); FLCore::landings(stk) <- FLCore::computeLandings(stk)
  FLCore::discards(stk) <- FLCore::computeDiscards(stk); FLCore::stock(stk) <- FLCore::computeStock(stk)
  stk <- FLCore::FLStockR(stk)
  bm <- if(rel) 1 else rp["Bmsy", "est"]; fm <- if(rel) 1 else rp["Fmsy", "est"]
  stk@refpts <- FLCore::FLPar(Fmsy = fm, Bmsy = bm, MSY = rp["MSY", "est"], Bthr = bthr*bm, Blim = blim*bm,
                              B0 = if(rel) rp["K", "est"]/rp["Bmsy", "est"] else rp["K", "est"])
  stk@desc <- "spm"
  stk
}

#' Convert a JABBA3 fit to an FLStockR
#'
#' Biomass-dynamic FLStockR (one "age"), as \code{FLRef::jabba2FLStockR()}: \code{stock} and \code{ssb()} are the biomass,
#' \code{catch} the (estimated) catch and \code{harvest} the harvest rate F = C/B; iterations are the posterior (NUTS) or
#' MVN draws, or the point estimates. The \code{refpts} slot holds Fmsy, Bmsy, MSY, Bthr, Blim, B0 (= K); by default
#' everything is relative to Bmsy and Fmsy (Fmsy = Bmsy = 1). \code{desc} is "spm", as in FLRef, so that
#' \code{FLRef::fwd2type1()} reports relative quantities. Use with \code{FLRef::plotAdvice()}, \code{ggplotFL} and
#' \code{mse}; for forecasts see \code{\link{jb3_fwd2FLStocks}()}.
#' @param fit a \code{jabba3} fit
#' @param bthr,blim biomass threshold and limit as fractions of Bmsy (defaults 0.5 and 0.3, SPiCT benchmark defaults)
#' @param rel relative units, B/Bmsy and F/Fmsy (default; advice from surplus production models is given in relative
#'   terms); \code{FALSE} for absolute biomass and harvest rate
#' @param draws use the fit's draws as iterations (default if present); \code{ndraws} > 0 generates MVN draws otherwise
#' @param ndraws number of MVN draws to generate when the fit has none (0: point estimates)
#' @return FLStockR
#' @examples
#' \dontrun{
#' stk <- jb3_FLStockR(fit, ndraws = 500)
#' FLRef::plotAdvice(stk, type = "spm") + ggplot2::facet_wrap(~qname, ncol = 1, scales = "free_y")   # B/Bmsy, F/Fmsy, catch
#' FLRef::plotAdvice(jb3_FLStockR(fit, rel = FALSE, ndraws = 500), type = "spm")                  # absolute
#' }
#' @export
jb3_FLStockR <- function(fit, bthr = 0.5, blim = 0.3, rel = TRUE, draws = !is.null(fit$draws), ndraws = 0){
  .need("FLCore", "jb3_FLStockR() needs FLCore")
  dr <- if(draws) fit$draws else if(ndraws > 0) jb3_draws(fit, ndraws) else NULL
  get <- function(q) if(!is.null(dr)) t(dr[[q]]) else matrix(fit$ts$est[fit$ts$quant == q], ncol = 1)
  .jb3_flstockr(get(if(rel) "B/Bmsy" else "B"), get(if(rel) "F/Fmsy" else "F"), get("Catch"), fit$years,
                fit$stock %||% "stock", fit$refpts, rel, bthr, blim)
}

#' Convert JABBA3 forecasts to FLStocks
#'
#' One FLStockR per forecast scenario of \code{\link{jb3_fwd}()} or \code{\link{jb3_project}()}, with the projection
#' draws as iterations, as the forecast step of the FLRef protocol in the GFCM JABBA guides (\code{fw_jabba_ctrl()},
#' then \code{FLRef::jabba2FLStockR()} for each scenario). The result goes to \code{FLRef::fwd2type1()} for the table of
#' fishing opportunities and, together with the assessment from \code{\link{jb3_FLStockR}()}, to
#' \code{FLRef::plotAdvice()}. \code{\link{jb3_fwdtable}()} gives the same table directly from the forecast.
#'
#' The stocks cover the projection years only (from the year after the last assessment year), as the forecast runs in
#' the FLRef protocol; the biomass in the first projection year is the one-step-ahead prediction from the assessment.
#' @param proj a \code{jb3proj} from \code{jb3_fwd()} or \code{jb3_project()}
#' @param bthr,blim biomass threshold (Bpa) and limit as fractions of Bmsy
#' @param rel relative units (B/Bmsy, F/Fmsy; default) or absolute biomass and harvest rate (then use
#'   \code{FLRef::fwd2type1(..., rel = FALSE)}, as FLRef reads "spm" stocks as relative)
#' @param stock stock name (default the run name of the forecast)
#' @return FLStocks named by scenario
#' @examples
#' \dontrun{
#' csq <- mean(tail(fit$data$catch$catch, 3))
#' fc <- list(Fmsy = data.frame(year = 2025:2028, value = c(csq, csq, 1, 1), quant = c("Catch", "Catch", "Fmsy", "Fmsy")),
#'            F0   = data.frame(year = 2025:2028, value = c(csq, csq, 0.001, 0.001), quant = c("Catch", "Catch", "Fmsy", "Fmsy")))
#' stf   <- jb3_fwd(fit, fc)
#' fstks <- jb3_fwd2FLStocks(stf)
#' FLRef::fwd2type1(fstks, eval.yrs = 2027, osa = TRUE)     # = jb3_fwdtable(stf, eval.yr = 2027)
#' stk   <- jb3_FLStockR(fit, ndraws = 1000)
#' FLRef::plotAdvice(FLCore::FLStocks(c(FLCore::FLStocks(Assessment = stk), fstks)), type = "spm")
#' }
#' @export
jb3_fwd2FLStocks <- function(proj, bthr = 0.5, blim = 0.3, rel = TRUE, stock = NULL){
  .need("FLCore", "jb3_fwd2FLStocks() needs FLCore")
  if(!inherits(proj, "jb3proj")) stop("proj must be a forecast from jb3_fwd() or jb3_project()", call. = FALSE)
  rp <- proj$refpts
  if(is.null(rp) || !all(c("Bmsy", "Fmsy", "MSY", "K") %in% rownames(rp)))
    stop("the forecast carries no reference points (Bmsy, Fmsy, MSY, K)", call. = FALSE)
  name <- stock %||% proj$run %||% "stock"
  stks <- lapply(proj$iter, function(it)
    .jb3_flstockr(t(it[[if(rel) "B/Bmsy" else "B"]]), t(it[[if(rel) "F/Fmsy" else "F"]]), t(it$Catch), it$years,
                  name, rp, rel, bthr, blim))
  FLCore::FLStocks(stks)
}
