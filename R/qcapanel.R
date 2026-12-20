
# Panel data diagnostics after García-Castro & Ariño (2016): pooled, between-
# period and within-case consistency and coverage, and the distances that tell
# whether the relation varies across periods or across cases. Plain sums of
# minimums, written from the published formulas.

# Case and period of each row of the raw data (NULL when panel data are off).
# Either two variables, or one column split at a separator (e.g. "id1-2012").
qcaPanelKeys <- function(data, opts) {

    if (!isTRUE(opts$panel)) return(NULL)

    cv <- opts$panelCase
    if (is.null(cv) || !nzchar(cv))
        stop("Panel data: choose the case variable (or the column to split).", call. = FALSE)
    id <- as.character(data[[cv]])

    pv <- opts$panelPeriod
    if (!is.null(pv) && nzchar(pv)) {
        per <- as.character(data[[pv]])
    } else {
        sep <- opts$panelSep
        if (is.null(sep) || !nzchar(sep))
            stop("Panel data: give a period variable, or the separator used to split '", cv, "'.", call. = FALSE)
        caseFirst <- !identical(opts$panelFirst, "period")
        pos <- vapply(id, function(s) {
            if (is.na(s)) return(NA_integer_)
            m <- gregexpr(sep, s, fixed = TRUE)[[1]]
            if (m[1] < 0) return(-1L)
            as.integer(if (caseFirst) m[length(m)] else m[1])
        }, integer(1), USE.NAMES = FALSE)
        if (any(pos == -1L, na.rm = TRUE))
            stop("Panel data: the separator '", sep, "' was not found in every value of '", cv,
                 "'. Choose another separator or give a period variable.", call. = FALSE)
        head <- substr(id, 1, pos - 1)
        tail <- substr(id, pos + nchar(sep), nchar(id))
        if (caseFirst) { per <- tail; id <- head } else { per <- head; id <- tail }
    }

    id[!is.na(id) & trimws(id) == ""] <- NA
    per[!is.na(per) & trimws(per) == ""] <- NA
    list(id = id, period = per)
}

# Periods in their natural order (numeric when they all are numbers).
qcaPanelPeriodOrder <- function(p) {
    u <- unique(p[!is.na(p)])
    nums <- suppressWarnings(as.numeric(u))
    if (!anyNA(nums)) u[order(nums)] else sort(u)
}

# Distance of a series of consistencies (or coverages) from perfect equality,
# standardized to 0-1, then adjusted for the number of values (n):
# c(raw, adjusted); NA when it is not defined.
qcaPanelDistance <- function(v) {
    v <- v[is.finite(v)]
    n <- length(v)
    if (n < 2 || sum(v) <= 0) return(c(NA_real_, NA_real_))
    raw <- sqrt(sum((v / sum(v) - 1 / n)^2)) / sqrt(1 - 1 / n)
    c(raw, raw / sqrt(n / (n^2 + 3 * n + 2)))
}

# "none", "moderate" or "marked" (adjusted distance of .1 and .2, after the
# authors' Monte Carlo results)
qcaPanelLevel <- function(d) {
    if (is.na(d)) "n/a" else if (d > 0.2) "marked" else if (d > 0.1) "moderate" else "none"
}

# Fit of one set X (configuration, solution or condition) for the outcome Y.
# Sufficiency: consistency = sum(min) / sum(X). Necessity: sum(min) / sum(Y);
# coverage is then the other one.
qcaPanelFit <- function(x, y, id, per, necessity = FALSE) {

    m   <- pmin(x, y)
    den <- if (necessity) y else x
    cov <- if (necessity) x else y

    gper <- factor(per, levels = qcaPanelPeriodOrder(per))
    gid  <- factor(id, levels = unique(id))
    ratio <- function(g, d) {
        a <- as.numeric(tapply(m, g, sum))
        b <- as.numeric(tapply(d, g, sum))
        ifelse(b > 0, a / b, NA_real_)
    }

    be <- data.frame(period = levels(gper), cons = ratio(gper, den), cov = ratio(gper, cov),
                     stringsAsFactors = FALSE)
    wi <- data.frame(case = levels(gid), cons = ratio(gid, den), cov = ratio(gid, cov),
                     periods = as.integer(table(gid)), stringsAsFactors = FALSE)

    list(po = sum(m) / sum(den), pov = sum(m) / sum(cov), be = be, wi = wi,
         dbe = qcaPanelDistance(be$cons)[2], dwi = qcaPanelDistance(wi$cons)[2])
}

# 'items' lists the sets: data.frame(model, term); xs their membership scores
# (same order); y the outcome; id and per the case and period of each row.
qcaPanelAll <- function(items, xs, y, id, per, necessity = FALSE, maxCases = 0) {

    fit <- list(); period <- list(); cases <- list()

    for (i in seq_len(nrow(items))) {
        f <- qcaPanelFit(xs[[i]], y, id, per, necessity)
        mod <- items$model[i]; trm <- items$term[i]

        fit[[i]] <- data.frame(model = mod, term = trm, po = f$po, pov = f$pov,
            dbe = f$dbe, dwi = f$dwi,
            level = paste0("periods: ", qcaPanelLevel(f$dbe), "; cases: ", qcaPanelLevel(f$dwi)),
            stringsAsFactors = FALSE)

        period[[i]] <- data.frame(model = mod, term = trm, period = f$be$period,
            cons = f$be$cons, cov = f$be$cov, stringsAsFactors = FALSE)

        w <- f$wi[is.finite(f$wi$cons), , drop = FALSE]
        w <- w[order(w$cons), , drop = FALSE]
        if (maxCases > 0) w <- utils::head(w, maxCases)
        if (nrow(w) > 0)
            cases[[i]] <- data.frame(model = mod, term = trm, case = w$case, cons = w$cons,
                cov = w$cov, periods = w$periods, stringsAsFactors = FALSE)
    }

    bind <- function(l) { l <- l[!vapply(l, is.null, logical(1))]
        if (length(l)) { o <- do.call(rbind, l); rownames(o) <- NULL; o } }
    list(fit = bind(fit), period = bind(period), cases = bind(cases))
}

# Fills the three panel tables of a result object and their notes.
qcaPanelFill <- function(results, opts, pan, id, per, necessity = FALSE) {

    put <- function(tab, df) {
        for (i in seq_len(nrow(df))) {
            vals <- as.list(df[i, , drop = FALSE])
            vals <- vals[!vapply(vals, function(v) is.na(v), logical(1))]
            tab$addRow(rowKey = i, values = vals)
        }
    }

    put(results$panelfit, pan$fit)
    if (isTRUE(opts$panelByPeriod) && !is.null(pan$period)) put(results$panelperiod, pan$period)
    if (isTRUE(opts$panelByCase) && !is.null(pan$cases))  put(results$panelcase, pan$cases)

    nper <- length(unique(per)); ncas <- length(unique(id))
    counts <- table(id)
    shape <- paste0(length(id), " observations: ", ncas, " cases, ", nper, " periods",
        if (length(unique(counts)) > 1)
            paste0(" (unbalanced panel: ", min(counts), " to ", max(counts), " periods per case)")
        else ".")

    results$panelfit$setNote("shape", shape)
    results$panelfit$setNote("def", paste0(
        "After García-Castro & Ariño (2016). Pooled: all case-period observations together. ",
        "Distance: how far the consistency by period (periods) or by case (cases) is from being identical ",
        "everywhere, standardized to 0-1 then adjusted for the number of periods or cases ",
        "(the number of values is taken as n in the adjustment). Adjusted distance above 0.1 (moderate) ",
        "or 0.2 (marked) suggests a panel structure: time effects for periods, case effects for cases. ",
        if (necessity) "For necessity, consistency is the share of the outcome covered by the condition; coverage is the reverse. " else ""))

    if (isTRUE(opts$panelByCase) && !is.null(pan$cases) && isTRUE(opts$panelMaxCases > 0))
        results$panelcase$setNote("max", paste0("Only the ", opts$panelMaxCases,
            " cases with the lowest consistency are listed for each ",
            if (necessity) "condition." else "configuration."))
    if (isTRUE(opts$panelByCase))
        results$panelcase$setNote("sort", paste0("Sorted by increasing consistency. Cases with no membership ",
            "at all in the set (consistency undefined) are not listed."))
}

# Number of cases (firms) whose membership in each configuration of the Fiss
# table exceeds 0.5, period by period ('layout': model, term, label).
qcaPanelTrend <- function(layout, dat, per, merge = FALSE) {

    periods <- qcaPanelPeriodOrder(per)
    several <- length(unique(layout$model)) > 1
    # merged: the variants of one configuration (1a, 1b) count as one; an
    # observation belonging to several of them is counted once
    layout$key <- if (merge) paste(layout$model, layout$group) else seq_len(nrow(layout))
    out <- lapply(unique(layout$key), function(k) {
        l <- layout[layout$key == k, , drop = FALSE]
        x <- do.call(pmax, lapply(l$term, qcaSolutionScores, dat = dat))
        lab <- if (merge) as.character(l$group[1]) else l$label[1]
        data.frame(model = l$model[1], label = lab, term = paste(l$term, collapse = " + "),
                   period = periods,
                   n = vapply(periods, function(p) sum(x[per == p] > 0.5, na.rm = TRUE), numeric(1)),
                   legend = if (several) paste0(l$model[1], ": ", lab) else lab,
                   stringsAsFactors = FALSE)
    })
    do.call(rbind, out)
}

# One line per configuration, the periods on the x axis.
qcaPanelTrendPlot <- function(tr) {

    legend <- unique(tr$legend)
    periods <- unique(tr$period)
    cols <- rep(c("#E69F00", "#0072B2", "#009E73", "#CC79A7", "#D55E00", "#56B4E9", "#999999", "#000000"),
                length.out = length(legend))
    ymax <- max(tr$n, 1)

    graphics::layout(matrix(1:2, 2), heights = c(5, 0.5 + 0.3 * ceiling(length(legend) / 2)))
    op <- graphics::par(mar = c(3, 4.5, 1, 1))
    on.exit(graphics::par(op))
    graphics::plot(NA, xlim = c(1, length(periods)), ylim = c(0, ymax * 1.05), xaxt = "n",
                   xlab = "", ylab = "Number of cases", las = 1, bty = "n")
    graphics::abline(h = pretty(c(0, ymax)), col = "grey88")
    graphics::axis(1, at = seq_along(periods), labels = periods)
    for (k in seq_along(legend)) {
        d <- tr[tr$legend == legend[k], ]
        graphics::lines(match(d$period, periods), d$n, col = cols[k], lwd = 3)
        graphics::points(match(d$period, periods), d$n, col = cols[k], pch = 16, cex = 0.8)
    }
    graphics::par(mar = c(0, 1, 0, 1))
    graphics::plot.new()
    graphics::legend("top", legend = paste0("Configuration ", legend), col = cols, lwd = 3,
                     bty = "n", ncol = if (length(legend) > 3) 2 else 1)
    invisible(TRUE)
}
