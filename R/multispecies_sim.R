#' Simulate a multi-species surplus production fishery with shared effort
#'
#' Self-test operating model for [jabba3_ms()]: Pella-Tomlinson species states, fleet effort with
#' a common efficiency trend (creep) and species deviations, correlated process error, catch by
#' species and fleet, one index per species (by default).
#'
#' @return list with `catch` (year, fleet, species, catch, catch_true), `effort`, `indices`, `truth`
#'   (species, year, qname, value) and `pars`.
#' @export
jb3ms_sim <- function(species = c("A", "B", "C"), fleets = c("F1", "F2"), years = 1980:2024,
                      r = c(0.8, 0.4, 0.2), K = c(1000, 3000, 2000), m = 2, bk = 1,
                      qE = matrix(c(0.25, 0.10, 0.05, 0.10, 0.20, 0.12), 3), sdb = 0.1, pe.rho = 0.5,
                      sd.eta = 0.05, sd.nu = 0.1, creep = 0.01, sdc = 0.05, sdI = 0.2,
                      effort = NULL, seed = 1){
  set.seed(seed)
  S <- length(species); Fl <- length(fleets); N <- length(years)
  r <- rep(r, length.out = S); K <- rep(K, length.out = S); m <- rep(m, length.out = S)
  dimnames(qE) <- list(species, fleets)
  if(is.null(effort)){                                   # develop - peak - reduce
    tt <- seq(0, 1, length.out = N)
    effort <- sapply(seq_len(Fl), function(f) (0.2 + 1.8*plogis((tt - 0.3 - 0.1*f)*12) - 0.6*plogis((tt - 0.75)*15))*
                       exp(stats::rnorm(N, 0, 0.1)))
  }
  effort <- matrix(effort, N, Fl, dimnames = list(years, fleets))
  eta <- apply(matrix(stats::rnorm(N*Fl, creep, sd.eta), N, Fl), 2, cumsum)
  Rm <- diag(1 - pe.rho, S) + pe.rho; L <- t(chol(Rm*outer(rep(sdb, S), rep(sdb, S))))
  P <- matrix(NA, S, N); P[, 1] <- bk; H <- array(0, c(S, Fl, N)); C <- array(0, c(S, Fl, N))
  for(t in seq_len(N)){
    for(f in seq_len(Fl)) H[, f, t] <- qE[, f]*effort[t, f]*exp(eta[t, f] + stats::rnorm(S, 0, sd.nu))
    Z <- rowSums(matrix(H[, , t], S))
    for(f in seq_len(Fl)) C[, f, t] <- K*P[, t]*H[, f, t]/Z*(1 - exp(-Z))
    if(t < N) P[, t + 1] <- pmax(P[, t]*exp(-Z) + r/(m - 1)*P[, t]*(1 - P[, t]^(m - 1)), 0.01)*exp(L %*% stats::rnorm(S))
  }
  BmsyK <- m^(-1/(m - 1)); Hmsy <- r/(m - 1)*(1 - 1/m)
  Ztot <- apply(H, c(1, 3), sum)
  truth <- rbind(data.frame(species = rep(species, N), year = rep(years, each = S), qname = "B/Bmsy", value = c(P/BmsyK)),
                 data.frame(species = rep(species, N), year = rep(years, each = S), qname = "H/Hmsy", value = c((1 - exp(-Ztot))/Hmsy)))
  ct <- expand.grid(s = seq_len(S), f = seq_len(Fl), t = seq_len(N))
  catch <- data.frame(year = years[ct$t], fleet = fleets[ct$f], species = species[ct$s], catch_true = C[cbind(ct$s, ct$f, ct$t)])
  catch$catch <- catch$catch_true*exp(stats::rnorm(nrow(catch), -sdc^2/2, sdc))
  ix <- expand.grid(s = seq_len(S), t = seq_len(N))
  indices <- data.frame(year = years[ix$t], species = species[ix$s], name = paste0(species[ix$s], ".cpue"),
                        index = (K[ix$s]*P[cbind(ix$s, ix$t)])*exp(stats::rnorm(nrow(ix), -sdI^2/2, sdI)), se = sdI)
  ef <- data.frame(year = rep(years, Fl), fleet = rep(fleets, each = N), effort = c(effort))
  list(catch = catch, effort = ef, indices = indices, truth = truth,
       pars = list(r = r, K = K, m = m, qE = qE, eta = eta, P = P, H = H))
}
