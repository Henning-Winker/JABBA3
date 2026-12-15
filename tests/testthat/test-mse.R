test_that("jabba3.sa() and jabba3.hcr() work as mse est/hcr steps", {
  skip_on_cran()
  skip_if_not_installed("FLCore"); skip_if_not_installed("FLasher"); skip_if_not_installed("mse")
  skip_if_not_installed("data.table")
  suppressPackageStartupMessages({ library(FLCore); library(mse) })
  data(iccat, package = "JABBA3")
  bet <- iccat$bet
  yrs <- bet$catch$year; it <- 2
  # observed stock: catch only (biomass-dynamic, one age), two iterations
  cq <- FLQuant(bet$catch[, 2], dimnames = list(age = "all", year = yrs))
  stk <- FLStock(catch.n = propagate(FLQuant(bet$catch[, 2], dimnames = list(age = "1", year = yrs)), it))
  catch(stk) <- propagate(cq, it)
  idx <- FLIndices(lapply(c("JR2_early", "JR2_late"), function(nm){
    x <- FLIndexBiomass(index = propagate(FLQuant(bet$cpue[[nm]], dimnames = list(age = "all", year = yrs)), it))
    index.var(x)[] <- 0.2; x }))
  names(idx) <- c("early", "late")
  ay <- max(yrs) + 1
  args <- list(it = it, ay = ay, dy = max(yrs), y0 = min(yrs), iy = ay, frq = 1, management_lag = 1, mys = ay + 1)
  tracking <- data.table::CJ(biol = "stock", metric = "conv.est", year = as.character(c(ay - 1, ay)), iter = seq_len(it),
                             data = as.numeric(NA), sorted = FALSE)
  est <- jabba3.sa(stk, idx, args, tracking, model = jb3_model(shape = "fox"), priors = list(r = c(0.2, 0.5)))
  expect_s4_class(est$stk, "FLStock")
  expect_equal(dim(est$stk)[6], it)
  expect_true(all(c("B.Bmsy", "F.Fmsy", "Bmsy", "Fmsy", "MSY", "K") %in% names(est$ind)))
  expect_length(attr(est$stk, "jabba3"), it)
  bb <- c(est$ind$B.Bmsy[, ac(max(yrs))])
  expect_true(all(is.finite(bb)) && all(bb > 0))
  # same data in both iterations -> same estimate
  expect_equal(bb[1], bb[2], tolerance = 1e-4)
  # direct fit gives the same terminal B/Bmsy
  se <- bet$cpue; se[, -1] <- 0.2
  d <- jb3_data(bet$catch, bet$cpue, se)
  f <- jabba3(d, jb3_priors(d, r = c(0.2, 0.5)), jb3_model(shape = "fox"), se = FALSE, osa = FALSE, nstart = 2)
  expect_equal(bb[1], tail(f$ts$est[f$ts$quant == "B/Bmsy"], 1), tolerance = 1e-3)

  h <- jabba3.hcr(est$stk, est$ind, args, est$tracking, ftgt = 1, btrigger = 0.5)
  expect_s4_class(h$ctrl, "fwdControl")
  tac <- h$ctrl$value
  expect_true(all(is.finite(tac)) && all(tac > 0))
  # TAC equals a direct jb3_fwd() forecast at the rule's F (one intermediate year at the last catch)
  fr <- attr(est$stk, "jabba3")[[1]]
  cc <- data.frame(year = max(yrs) + 1:2, value = c(tail(bet$catch[, 2], 1), 1), quant = c("Catch", "Fmsy"))
  pj <- jb3_fwd(fr, list(cc), procerr = "none")
  b <- pj$iter[[1]]$`B/Bmsy`[, 2]
  fa <- if(b >= 0.5) 1 else b*(1 - 0.001)/0.5 + 0.001
  cc$value[2] <- fa
  expect_equal(unname(tac[1]), c(jb3_fwd(fr, list(cc), procerr = "none")$iter[[1]]$Catch[, 2]), tolerance = 1e-6)

  # draws: the 35th percentile TAC is below the median TAC; TAC limits bind above Bpa only
  est2 <- jabba3.sa(stk, idx, args, tracking, model = jb3_model(shape = "fox"), priors = list(r = c(0.2, 0.5)), ndraws = 200)
  t50 <- jabba3.hcr(est2$stk, est2$ind, args, est2$tracking, ftgt = 0.8)$ctrl$value
  t35 <- jabba3.hcr(est2$stk, est2$ind, args, est2$tracking, ftgt = 0.8, tac.quantile = 0.35)$ctrl$value
  expect_true(all(t35 < t50))
  cl <- tail(bet$catch[, 2], 1)
  tl <- jabba3.hcr(est2$stk, est2$ind, args, est2$tracking, ftgt = 0.8, dlow = 0.85, dupp = 1.15)$ctrl$value
  expect_true(all(tl >= 0.85*cl - 1e-6 & tl <= 1.15*cl + 1e-6))
  tb <- jabba3.hcr(est2$stk, est2$ind, args, est2$tracking, ftgt = 0.8, dlow = 0.85, dupp = 1.15, bpa = 10)$ctrl$value
  expect_equal(unname(tb), unname(t50))
})

test_that("jb3_warmup() warm starts reproduce the multi-start mode with one start", {
  # needs the sbr example (removed from the package for now; private backup in BioProcDyn
  # ss3sbr/jabba3_backup_2026-12-15/ss3_examples_sbr.rds): set JABBA3_SBR_RDS to that file to run this test
  f <- Sys.getenv("JABBA3_SBR_RDS")
  skip_if_not(nzchar(f) && file.exists(f), "sbr example not available")
  x <- readRDS(f); se <- x$se; se$MOR <- se$MOR*2
  n <- nrow(x$catch); y0 <- x$catch$year[n - 3]
  sub <- function(df, y) df[df$year <= y, ]
  d0 <- jb3_data(sub(x$catch, y0), sub(x$cpue, y0), sub(se, y0))
  m <- jb3_model(shape = "schaefer", sdi.est = FALSE)
  f0 <- suppressWarnings(jabba3(d0, jb3_priors(d0, r = c(0.374, 0.3)), m, se = FALSE, osa = FALSE))
  w <- jb3_warmup(f0)
  expect_named(w, c("par", "mucatch"))
  d <- jb3_data(x$catch, x$cpue, se); pr <- jb3_priors(d, r = c(0.374, 0.3))
  fb <- suppressWarnings(jabba3(d, pr, m, se = FALSE, osa = FALSE))
  mw <- m; mw$inits <- w
  fw <- suppressWarnings(jabba3(d, pr, mw, se = FALSE, osa = FALSE))
  expect_equal(fw$opt$objective, fb$opt$objective, tolerance = 1e-4)
  expect_equal(fw$pars["K", "est"], fb$pars["K", "est"], tolerance = 1e-3)
  # a single prior-median start lands in the other (B above K) mode here
  mp <- m; mp$inits <- "prior"
  fp <- suppressWarnings(jabba3(d, pr, mp, se = FALSE, osa = FALSE))
  expect_gt(fp$opt$objective, fb$opt$objective + 1)
})
