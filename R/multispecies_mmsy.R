# Multi-species MSY (MMSY) and effort optimisers for jabba3_ms() fits
#
# Controls are fleet effort multipliers lambda_f relative to the recent effort (mean harvest rate of the last
# `nyears` years): H[s,f](lambda) = Hbar[s,f] * lambda_f, Z_s = sum_f H[s,f].
# Equilibrium of the jabba3_ms() state equation P = P e^-Z + r/(m-1) P (1 - P^(m-1)):
#   1 - e^-Z = r/(m-1) (1 - P^(m-1))  =>  P* = (1 - (m-1)(1 - e^-Z)/r)^(1/(m-1))   (0 if negative)
#   Y_s = K_s P* (1 - e^-Z_s);  fleet yields Y_sf = Y_s H_sf / Z_s
# Single-species references: Hmsy_s = r/(m-1)(1-1/m) (harvest fraction), Bmsy/K = m^(-1/(m-1)).

# recent harvest rates by species x fleet (fished cells) and the population parameters of a fit
.ms_eqpars <- function(fit, nyears = 3){
  d <- fit$data; S <- d$S; Fl <- d$Fl; N <- d$N
  p <- fit$obj$env$parList(par = fit$obj$env$last.par.best)
  Hc <- fit$report$Hc
  cells <- which(d$fs, arr.ind = TRUE)
  yy <- max(1, N - nyears + 1):N
  Hbar <- matrix(0, S, Fl, dimnames = list(d$species, d$fleets))
  for(j in seq_len(nrow(cells))) Hbar[cells[j, 1], cells[j, 2]] <- exp(mean(log(Hc[j, yy])))
  list(K = exp(p$logK)*fit$setup$muC, r = exp(p$logr), m = fit$priors$m, Hbar = Hbar, species = d$species, fleets = d$fleets)
}

.ms_eq <- function(ep, lambda){
  H <- sweep(ep$Hbar, 2, lambda, `*`); Z <- rowSums(H); h <- 1 - exp(-Z)
  x <- 1 - (ep$m - 1)*h/ep$r; P <- ifelse(x > 0, pmax(x, 0)^(1/(ep$m - 1)), 0)
  Y <- ep$K*P*h
  BmsyK <- ep$m^(-1/(ep$m - 1)); Hmsy <- ep$r/(ep$m - 1)*(1 - 1/ep$m); MSY <- BmsyK*ep$K*Hmsy
  Yf <- sweep(H/pmax(Z, 1e-12), 1, Y, `*`)
  list(Y = Y, Yf = Yf, BBmsy = P/BmsyK, HHmsy = h/Hmsy, MSY = MSY, YMSY = Y/MSY, Z = Z)
}

#' Equilibrium yield and status of each species for fleet effort multipliers
#'
#' @param fit a [jabba3_ms()] fit.
#' @param lambda effort multipliers relative to recent effort: a vector (one per fleet), or a matrix
#'   with one row per effort scenario and one column per fleet.
#' @param nyears recent years averaged for the harvest rate per unit effort.
#' @return data frame with one row per scenario and species: effort multipliers, equilibrium yield,
#'   B/Bmsy, H/Hmsy, yield / single-species MSY.
#' @export
jb3ms_eqyield <- function(fit, lambda = 1, nyears = 3){
  ep <- .ms_eqpars(fit, nyears)
  L <- if(is.matrix(lambda)) lambda else matrix(rep(lambda, length.out = length(ep$fleets)), 1)
  colnames(L) <- ep$fleets
  do.call(rbind, lapply(seq_len(nrow(L)), function(i){
    e <- .ms_eq(ep, L[i, ])
    cbind(scenario = i, as.data.frame(t(L[i, ])), species = ep$species, yield = e$Y, BBmsy = e$BBmsy, HHmsy = e$HHmsy,
          YMSY = e$YMSY, MSY = e$MSY, row.names = NULL)
  }))
}

#' Multi-species MSY and effort optimisers
#'
#' Finds fleet effort multipliers (relative to recent effort) that maximise an objective over the
#' species' equilibrium yields, given the estimated population parameters.
#'
#' @param fit a [jabba3_ms()] fit.
#' @param objective
#'   * `"mmsy"`: maximise total yield (sum over species);
#'   * `"value"`: maximise sum of `price` x yield;
#'   * `"constrained"`: maximise total (or value) yield subject to B/Bmsy >= `bmin` for every species
#'     (or the species in `protect`);
#'   * `"pgy"`: pretty good yield: maximise total yield subject to every species' yield >= `pgy` x its MSY
#'     with B/Bmsy >= 1 (the upper "pretty good yield" range of Hilborn 2010 / Rindorf et al. 2017);
#'   * `"min_emsy"`: the largest common multiplier (all fleets scaled together) that keeps every species at
#'     B/Bmsy >= `bmin` (weakest-stock rule).
#' @param fleets fleets whose effort is optimised (others kept at `lambda.fixed`, default 1).
#' @param price named price per unit catch by species (for `"value"`).
#' @param bmin minimum B/Bmsy for `"constrained"` and `"min_emsy"`.
#' @param protect species the B/Bmsy constraint applies to (default all).
#' @param pgy fraction of single-species MSY for `"pgy"`.
#' @param lower,upper bounds of the multipliers.
#' @param nstart random starts.
#' @return list with `lambda` (multipliers by fleet), `table` (species yields and status at the optimum),
#'   `total` (total yield and value), `objective` and `current` (the same at lambda = 1).
#' @export
jb3ms_mmsy <- function(fit, objective = c("mmsy", "value", "constrained", "pgy", "min_emsy"), fleets = NULL,
                       price = NULL, bmin = 1, protect = NULL, pgy = 0.8, lower = 0, upper = 5, nstart = 10,
                       nyears = 3, lambda.fixed = 1, seed = 1){
  objective <- match.arg(objective)
  ep <- .ms_eqpars(fit, nyears)
  fl <- ep$fleets; nF <- length(fl); sp <- ep$species
  fleets <- fleets %||% fl; free <- fl %in% fleets
  base <- stats::setNames(rep(lambda.fixed, length.out = nF), fl)
  price <- if(is.null(price)) stats::setNames(rep(1, length(sp)), sp) else price[sp]
  prot <- if(is.null(protect)) rep(TRUE, length(sp)) else sp %in% protect
  full <- function(x){ l <- base; l[free] <- x; l }
  pen <- function(e){
    p <- 0
    if(objective %in% c("constrained", "min_emsy")) p <- p + sum(pmax(bmin - e$BBmsy[prot], 0)^2)
    if(objective == "pgy") p <- p + sum(pmax(pgy - e$YMSY, 0)^2) + sum(pmax(1 - e$BBmsy, 0)^2)
    p
  }
  val <- function(e) if(objective %in% c("value") || (objective == "constrained" && !all(price == 1))) sum(price*e$Y) else sum(e$Y)
  if(objective == "min_emsy"){
    f1 <- function(a) min(.ms_eq(ep, full(rep(a, sum(free))))$BBmsy[prot]) - bmin
    a <- if(f1(upper) >= 0) upper else if(f1(lower + 1e-8) < 0) lower else stats::uniroot(f1, c(lower + 1e-8, upper))$root
    lam <- full(rep(a, sum(free)))
  } else {
    scale <- max(1, sum(ep$K))
    fn <- function(x){ e <- .ms_eq(ep, full(x)); -val(e)/scale + 1e4*pen(e) }
    set.seed(seed)
    starts <- rbind(rep(1, sum(free)), matrix(stats::runif(nstart*sum(free), lower, min(upper, 3)), nstart))
    best <- NULL
    for(i in seq_len(nrow(starts))){
      o <- try(stats::optim(starts[i, ], fn, method = "L-BFGS-B", lower = lower, upper = upper), silent = TRUE)
      if(!inherits(o, "try-error") && (is.null(best) || o$value < best$value)) best <- o
    }
    lam <- full(best$par)
  }
  e <- .ms_eq(ep, lam); e0 <- .ms_eq(ep, base*0 + 1)
  tab <- function(e) data.frame(species = sp, yield = e$Y, MSY = e$MSY, YMSY = e$YMSY, BBmsy = e$BBmsy, HHmsy = e$HHmsy, row.names = NULL)
  out <- list(objective = objective, lambda = lam, table = tab(e), total = c(yield = sum(e$Y), value = sum(price*e$Y)),
              fleet.yield = e$Yf, current = list(table = tab(e0), total = c(yield = sum(e0$Y), value = sum(price*e0$Y))),
              feasible = pen(e) < 1e-6)
  class(out) <- "jb3mmsy"
  out
}

#' @export
print.jb3mmsy <- function(x, ...){
  cat("Multi-species optimum:", x$objective, if(!x$feasible) "(constraints not met)", "\n")
  cat("Effort multipliers (relative to recent):\n"); print(round(x$lambda, 3))
  cat("Total equilibrium yield:", round(x$total["yield"], 1), " (recent effort:", round(x$current$total["yield"], 1), ")\n")
  t <- x$table; t[, -1] <- round(t[, -1], 3); print(t, row.names = FALSE)
  invisible(x)
}

#' Equilibrium yield and status along a common effort multiplier (all fleets, or one fleet)
#' @export
jbplot_ms_eq <- function(fit, fleet = NULL, lambda = seq(0, 3, by = 0.02), nyears = 3){
  ep <- .ms_eqpars(fit, nyears); fl <- ep$fleets
  L <- if(is.null(fleet)) matrix(lambda, length(lambda), length(fl)) else { M <- matrix(1, length(lambda), length(fl)); M[, match(fleet, fl)] <- lambda; M }
  eq <- jb3ms_eqyield(fit, L, nyears); eq$lambda <- lambda[eq$scenario]
  tot <- stats::aggregate(yield ~ lambda, eq, sum); tot$species <- "Total"
  d <- rbind(eq[, c("lambda", "species", "yield")], tot[, c("lambda", "species", "yield")])
  ggplot2::ggplot(d, ggplot2::aes(.data$lambda, .data$yield, colour = .data$species)) + ggplot2::geom_line(linewidth = 0.8) +
    ggplot2::geom_vline(xintercept = 1, linetype = 2) +
    ggplot2::labs(x = paste("Effort multiplier", if(is.null(fleet)) "(all fleets)" else paste0("(", fleet, ")")), y = "Equilibrium yield", colour = NULL) +
    ggplot2::theme_bw()
}

#' Aggregated (species-combined) status relative to multi-species MSY
#'
#' Sums biomass and catch over species and compares them with the multi-species MSY point, i.e. the
#' common effort multiplier that maximises total equilibrium yield (all fleets scaled together).
#' This gives a "combined stock" view of a multi-species fit that can be set beside the species
#' statuses and beside a species-combined (aggregated) assessment.
#'
#' @param fit a [jabba3_ms()] fit.
#' @param nyears recent years averaged for the harvest rate per unit effort.
#' @return list with `ts` (by year: total biomass B, total catch C, B/B_MMSY, H/H_MMSY where H = C/B,
#'   and the species B/Bmsy), and `ref` (MMSY, B_MMSY, H_MMSY, effort multiplier at MMSY, and the
#'   species B/Bmsy at MMSY).
#' @export
jb3ms_aggregate <- function(fit, nyears = 3){
  ep <- .ms_eqpars(fit, nyears)
  sp <- ep$species
  tot <- function(a) sum(.ms_eq(ep, rep(a, length(ep$fleets)))$Y)
  grid <- seq(0, 10, by = 0.01)
  a0 <- grid[which.max(sapply(grid, tot))]
  a <- stats::optimize(tot, c(max(0, a0 - 0.01), a0 + 0.01), maximum = TRUE)$maximum
  e <- .ms_eq(ep, rep(a, length(ep$fleets)))
  BmsyK <- ep$m^(-1/(ep$m - 1))
  Bmmsy <- sum(e$BBmsy*BmsyK*ep$K); MMSY <- sum(e$Y)
  ts <- jb3ms_ts(fit)
  b <- ts[ts$qname == "B/Bmsy", ]; cc <- ts[ts$qname == "Catch", ]
  B <- tapply(b$est*BmsyK[match(b$species, sp)]*ep$K[match(b$species, sp)], b$year, sum)
  C <- tapply(cc$est, cc$year, sum)
  out <- data.frame(year = as.numeric(names(B)), B = as.numeric(B), C = as.numeric(C))
  out$BBmmsy <- out$B/Bmmsy
  out$HHmmsy <- (out$C/out$B)/(MMSY/Bmmsy)
  for(s in sp) out[[paste0("BBmsy_", s)]] <- b$est[b$species == s]
  list(ts = out, ref = list(MMSY = MMSY, Bmmsy = Bmmsy, Hmmsy = MMSY/Bmmsy, lambda = a,
                            BBmsy_at_mmsy = stats::setNames(e$BBmsy, sp), MSY = stats::setNames(e$MSY, sp)))
}

#' Multi-species production curve
#'
#' Equilibrium yield against equilibrium biomass along a common effort multiplier, for each species and
#' for the species total, with the estimated trajectory of total biomass and catch on top.
#' @param fit a [jabba3_ms()] fit.
#' @param lambda effort multipliers (relative to recent effort) that trace the curves.
#' @param nyears recent years averaged for the harvest rate per unit effort.
#' @export
jbplot_ms_production <- function(fit, lambda = seq(0, 6, by = 0.02), nyears = 3){
  ep <- .ms_eqpars(fit, nyears); BmsyK <- ep$m^(-1/(ep$m - 1))
  eq <- do.call(rbind, lapply(lambda, function(a){ e <- .ms_eq(ep, rep(a, length(ep$fleets)))
    data.frame(lambda = a, species = ep$species, B = e$BBmsy*BmsyK*ep$K, Y = e$Y) }))
  tot <- stats::aggregate(cbind(B, Y) ~ lambda, eq, sum); tot$species <- "Total"
  d <- rbind(eq, tot[, names(eq)])
  ag <- jb3ms_aggregate(fit, nyears)
  ggplot2::ggplot(d, ggplot2::aes(.data$B, .data$Y, colour = .data$species)) +
    ggplot2::geom_line(linewidth = 0.8) +
    ggplot2::geom_path(data = ag$ts, ggplot2::aes(.data$B, .data$C), colour = "grey40", inherit.aes = FALSE) +
    ggplot2::geom_point(data = ag$ts[nrow(ag$ts), ], ggplot2::aes(.data$B, .data$C), colour = "black", size = 2, inherit.aes = FALSE) +
    ggplot2::annotate("point", x = ag$ref$Bmmsy, y = ag$ref$MMSY, colour = "black", shape = 4, size = 3) +
    ggplot2::labs(x = "Equilibrium biomass", y = "Equilibrium yield / catch", colour = NULL) +
    ggplot2::theme_bw()
}
