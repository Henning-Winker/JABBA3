# Comparing trend (JARA) fits and joint indices: stock-structure diagnostics
# (joint indices side by side, additional SD across groupings, runs tests, cross-correlation)

#' Joint indices of several trend fits in one table
#'
#' Collects the joint index of each \code{\link{jb3_trend}()} fit (e.g. one per region) and any single index given as
#' data.frame(year, index) into one wide table, one column per element, ready for \code{\link{jbplot_jointindices}()},
#' \code{\link{jbplot_indexcor}()} and \code{\link{jbplot_indexccf}()}.
#' @param x a named list of \code{jb3trend} fits and/or data.frame(year, index[, log.se])
#' @param fill fill years without observations with the state-space trend (\code{jb3_jointindex(fill = TRUE)})
#' @return data.frame(year, one column per element of \code{x}); the log-SEs, where known, in attribute \code{"se"}
#' @examples
#' \dontrun{
#' nam <- jb3_trend(I[, c("year", "hake", "monk")], S[, c("year", "hake", "monk")], variance.weighting = "model")
#' J <- jb3_jointindices(list(Namibia = nam, WC = I[, c("year", "WC")]))
#' jbplot_jointindices(J); jbplot_indexcor(J); jbplot_indexccf(J, ref = "WC")
#' }
#' @export
jb3_jointindices <- function(x, fill = FALSE){
  if(inherits(x, "jb3trend")) x <- stats::setNames(list(x), x$run)
  if(is.null(names(x)) || any(names(x) == "")) stop("x must be a named list", call. = FALSE)
  one <- function(e, nm){
    if(inherits(e, "jb3trend")){ j <- as.data.frame(jb3_jointindex(e, fill = fill)); data.frame(year = j$year, index = j$index, log.se = j$log.se) }
    else { e <- as.data.frame(e); data.frame(year = e[[1]], index = e[[2]], log.se = if(ncol(e) > 2) e[[3]] else NA_real_) }
  }
  L <- Map(one, x, names(x))
  yrs <- sort(unique(unlist(lapply(L, `[[`, "year"))))
  I <- data.frame(year = yrs); S <- data.frame(year = yrs)
  for(nm in names(L)){ m <- match(yrs, L[[nm]]$year); I[[nm]] <- L[[nm]]$index[m]; S[[nm]] <- L[[nm]]$log.se[m] }
  I[-1] <- lapply(I[-1], function(v) ifelse(is.finite(v) & v > 0, v, NA))
  structure(I, se = S)
}

#' Joint indices side by side
#'
#' Overlays several joint (or single) indices, each scaled to its geometric mean over \code{ref.years}, so that trends of
#' regions or stock components can be compared on one axis.
#' @param x output of \code{\link{jb3_jointindices}()}, or a named list as its \code{x}
#' @param ref.years years for the geometric-mean scaling (default: the years all series share, else all years)
#' @param log log y axis
#' @param colours optional colours, named by series
#' @return a ggplot
#' @export
jbplot_jointindices <- function(x, ref.years = NULL, log = TRUE, colours = NULL){
  I <- if(is.data.frame(x)) x else jb3_jointindices(x)
  nm <- names(I)[-1]
  if(is.null(ref.years)){ all <- stats::complete.cases(I[-1]); ref.years <- if(sum(all) >= 3) I$year[all] else I$year }
  d <- do.call(rbind, lapply(nm, function(v){ ok <- is.finite(I[[v]]); r <- I$year[ok] %in% ref.years
    gm <- exp(mean(log(I[[v]][ok][if(any(r)) r else TRUE])))
    data.frame(series = v, year = I$year[ok], rel = I[[v]][ok]/gm) }))
  d$series <- factor(d$series, nm)
  cols <- if(is.null(colours)) stats::setNames(jb3cols(max(2, length(nm)))[seq_along(nm)], nm) else colours
  lab <- if(length(ref.years) > 1 && all(diff(sort(ref.years)) == 1)) paste0(min(ref.years), "-", max(ref.years)) else "reference years"
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$year, .data$rel, colour = .data$series)) +
    ggplot2::geom_hline(yintercept = 1, linetype = 2, colour = "grey60") +
    ggplot2::geom_line(linewidth = 0.7) + ggplot2::geom_point(size = 1.4) +
    ggplot2::scale_colour_manual(values = cols, name = NULL) + scale_x_year() +
    ggplot2::labs(x = "Year", y = paste("Index / geometric mean", lab)) + theme_jabba3() +
    ggplot2::theme(legend.position = "top", legend.text = ggplot2::element_text(size = 9))
  if(log) p <- p + ggplot2::scale_y_log10() else p <- p + ggplot2::expand_limits(y = 0)
  p
}

#' Cross-correlation of indices against a reference index
#'
#' Correlation of log index \eqn{i} in year \eqn{t} with the log reference index in year \eqn{t + lag}, over the years
#' both are observed, for each lag: a positive lag with a high correlation means the reference follows index \eqn{i}.
#' The grey band is the approximate 95\% limit \eqn{\pm 2/\sqrt{n}}. A broad peak at lag 0 points to a shared signal
#' (common recruitment or environment); a peak at a non-zero lag to a delayed response or directional movement.
#' @param x a \code{jb3trend} fit (its indices), output of \code{\link{jb3_jointindices}()}, or data.frame(year, index1, ...)
#' @param ref name of the reference index (default: the last column)
#' @param lags lags in years
#' @param min.n minimum number of shared years for a lag to be shown
#' @return a ggplot, one panel per index; the table (index, ref, lag, n, r, band, outside) is in attribute \code{"ccf"}
#' @examples
#' \dontrun{
#' tr <- jb3_trend(I, S, variance.weighting = "model")
#' jbplot_indexccf(tr, ref = "SA.WC")
#' }
#' @export
jbplot_indexccf <- function(x, ref = NULL, lags = -5:5, min.n = 6){
  I <- if(inherits(x, "jb3trend")) x$data$I else if(is.list(x) && !is.data.frame(x)) jb3_jointindices(x) else as.data.frame(x)
  nm <- names(I)[-1]; if(is.null(ref)) ref <- nm[length(nm)]
  if(!ref %in% nm) stop("ref must be one of: ", paste(nm, collapse = ", "), call. = FALSE)
  yr <- I[[1]]; lr <- stats::setNames(log(I[[ref]]), yr)
  tab <- do.call(rbind, lapply(setdiff(nm, ref), function(v) do.call(rbind, lapply(lags, function(l){
    a <- log(I[[v]]); b <- lr[match(as.character(yr + l), names(lr))]
    ok <- is.finite(a) & is.finite(b); n <- sum(ok)
    if(n < min.n) return(NULL)
    data.frame(index = v, ref = ref, lag = l, n = n, r = stats::cor(a[ok], b[ok])) }))))
  if(is.null(tab)) stop("no lag with at least min.n shared years", call. = FALSE)
  tab$band <- 2/sqrt(tab$n); tab$outside <- abs(tab$r) > tab$band
  tab$panel <- factor(paste(tab$index, "vs", ref), paste(setdiff(nm, ref), "vs", ref))
  p <- ggplot2::ggplot(tab, ggplot2::aes(.data$lag, .data$r)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = -.data$band, ymax = .data$band), fill = "grey88") +
    ggplot2::geom_hline(yintercept = 0, colour = "grey40") +
    ggplot2::geom_segment(ggplot2::aes(xend = .data$lag, y = 0, yend = .data$r, colour = .data$outside), linewidth = 1.6) +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", .data$r), y = .data$r + ifelse(.data$r >= 0, 0.09, -0.09)), size = 2.6) +
    ggplot2::scale_colour_manual(values = c(`TRUE` = "dodgerblue3", `FALSE` = "grey60"),
                                 labels = c(`TRUE` = "outside 2/sqrt(n)", `FALSE` = "within"), name = NULL) +
    ggplot2::facet_wrap(~panel, ncol = 1) + ggplot2::scale_x_continuous(breaks = lags) +
    ggplot2::coord_cartesian(ylim = c(-1.05, 1.05)) +
    ggplot2::labs(x = paste0("Lag (years): index in year t vs ", ref, " in year t + lag"), y = "Correlation of log indices") +
    theme_jabba3() + ggplot2::theme(legend.position = "bottom", legend.text = ggplot2::element_text(size = 9))
  attr(p, "ccf") <- tab[, c("index", "ref", "lag", "n", "r", "band", "outside")]
  p
}

#' Diagnostics of several trend fits in one table
#'
#' For a named list of \code{\link{jb3_trend}()} fits (e.g. indices grouped by region and all together), one row per fit
#' and index: number of observations, runs test on the OSA residuals, estimated additional SD, relative catchability
#' and convergence. The change in an index's additional SD between groupings measures how much it conflicts with the
#' indices added.
#' @param fits a named list of \code{jb3trend} fits
#' @param digits rounding (NULL for none)
#' @return data.frame(fit, index, n, p.runs, runs.test, sdi, q, lci, uci, converged)
#' @export
jb3_trendtable <- function(fits, digits = 3){
  if(inherits(fits, "jb3trend")) fits <- stats::setNames(list(fits), fits$run)
  out <- do.call(rbind, lapply(names(fits), function(n){
    f <- fits[[n]]; r <- attr(jbplot_runs(f), "runs"); l <- f$data$long
    q <- if(f$type == "relative") jb3_qtable(f) else data.frame(index = f$indices, q = 1, lci = 1, uci = 1)
    data.frame(fit = n, index = f$indices, n = as.vector(table(factor(l$index, f$indices))),
               p.runs = r$p.runs[match(f$indices, r$index)], runs.test = r$test[match(f$indices, r$index)],
               sdi = if(length(f$sdi)) f$sdi else NA_real_, q = q$q, lci = q$lci, uci = q$uci,
               converged = f$convergence$tier, row.names = NULL) }))
  if(!is.null(digits)) out[c("p.runs", "sdi", "q", "lci", "uci")] <- lapply(out[c("p.runs", "sdi", "q", "lci", "uci")], signif, digits)
  out
}

#' Additional SD of each index across trend fits
#'
#' Dot plot of the estimated additional observation SD (\code{variance.weighting = "model"}) of each index in each fit
#' of a named list (e.g. within its region and all together): an index whose SD grows when other indices are added
#' conflicts with them; one whose SD stays put is consistent with them.
#' @param fits a named list of \code{jb3trend} fits, in the order to plot
#' @return a ggplot; the table is in attribute \code{"sdi"}
#' @export
jbplot_sdi <- function(fits){
  tab <- jb3_trendtable(fits, digits = NULL)
  if(all(!is.finite(tab$sdi))) stop("no additional SD estimated: fit with variance.weighting = \"model\"", call. = FALSE)
  tab$fit <- factor(tab$fit, names(fits)); tab$index <- factor(tab$index, unique(tab$index))
  cols <- stats::setNames(jb3cols(max(2, length(fits)))[seq_along(fits)], names(fits))
  p <- ggplot2::ggplot(tab, ggplot2::aes(.data$sdi, .data$index, colour = .data$fit)) +
    ggplot2::geom_line(ggplot2::aes(group = .data$index), colour = "grey75") +
    ggplot2::geom_point(size = 2.8, position = ggplot2::position_dodge(width = 0.4)) +
    ggplot2::scale_colour_manual(values = cols, name = NULL) + ggplot2::expand_limits(x = 0) +
    ggplot2::labs(x = "Estimated additional SD (log scale)", y = NULL, subtitle = "Additional observation SD by index and fit") +
    theme_jabba3() + ggplot2::theme(legend.position = "right", legend.text = ggplot2::element_text(size = 9))
  attr(p, "sdi") <- tab[, c("fit", "index", "sdi")]
  p
}
