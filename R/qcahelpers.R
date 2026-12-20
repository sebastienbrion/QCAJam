
# Helpers that turn QCA objects into plain data frames, so that the jamovi
# tables can be filled without any text parsing.

# Set-membership data: crisp (0/1) and fuzzy (0 to 1) variables can be mixed,
# whatever their jamovi type (nominal, ordinal or continuous). Nominal and
# ordinal columns arrive as factors, whose labels must be read, not their codes.
qcaPrepareData <- function(data, vars, caseLabels = NULL, panel = NULL) {

    # QCA writes the solutions as expressions (A*~B + C): the names of the
    # variables must be plain (a letter first, then letters, digits, '.', '_' or
    # '-'); spaces, accents or symbols such as * ~ + would break the analysis.
    bad <- vars[!grepl("^[A-Za-z][A-Za-z0-9._-]*$", vars)]
    if (length(bad) > 0)
        stop("Variable name(s) not accepted by QCA: ", paste0("'", bad, "'", collapse = ", "),
             ". Names must start with a letter and contain only letters without accents, digits, ",
             "'.', '_' or '-' (no space or symbol). Rename the variable(s) in the jamovi data tab.",
             call. = FALSE)

    out <- list()

    for (v in vars) {

        x <- data[[v]]

        if (is.factor(x)) {
            y <- suppressWarnings(as.numeric(as.character(x)))
            if (any(is.na(y) & !is.na(x))) {
                stop("Variable '", v, "' has non-numeric categories (",
                     paste(utils::head(levels(x), 4), collapse = ", "),
                     "). Set membership scores must be numbers between 0 and 1.",
                     call. = FALSE)
            }
        } else {
            y <- as.numeric(x)
        }

        if (all(is.na(y)))
            stop("Variable '", v, "' has no value at all.", call. = FALSE)

        r <- range(y, na.rm = TRUE)
        if (any(!is.finite(r)) || r[1] < 0 || r[2] > 1) {
            stop("Variable '", v, "' has values outside the 0 to 1 range (observed ",
                 format(r[1]), " to ", format(r[2]),
                 "). Calibrate it first, or recode it as 0/1.", call. = FALSE)
        }

        out[[v]] <- y
    }

    out <- as.data.frame(out, check.names = FALSE, stringsAsFactors = FALSE)

    if (!is.null(caseLabels)) {
        out <- qcaSetCaseLabels(out, data[[caseLabels]])
    }

    # listwise deletion: QCA accepts no missing value. The remaining cases keep
    # their label (or original row number).
    keep <- stats::complete.cases(out)
    # panel data: a row also needs its case and its period
    if (!is.null(panel)) keep <- keep & !is.na(panel$id) & !is.na(panel$period)
    if (!any(keep))
        stop("No case has a value on all the selected variables.", call. = FALSE)
    excluded <- rownames(out)[!keep]
    out <- out[keep, , drop = FALSE]
    attr(out, "excluded") <- excluded
    if (!is.null(panel)) {
        attr(out, "panelId") <- panel$id[keep]
        attr(out, "panelPeriod") <- panel$period[keep]
        if (anyDuplicated(paste(panel$id[keep], panel$period[keep], sep = "\r")))
            stop("Panel data: several rows share the same case and the same period.", call. = FALSE)
        if (max(table(panel$id[keep])) < 2)
            stop("Panel data: every case appears in a single row, so there is no panel. ",
                 "The 'case' variable probably contains the period too (e.g. 'id1-2012'): ",
                 "either leave the period variable empty so that this column is split at the separator, ",
                 "or choose a variable that identifies the case only.", call. = FALSE)
        if (length(unique(panel$period[keep])) < 2)
            stop("Panel data: there is a single period in the data.", call. = FALSE)
    }

    out
}

# The sentence that tells which cases were left out ('' when none was).
qcaMissingNote <- function(excluded) {

    if (length(excluded) == 0) return("")

    paste0(length(excluded), " case(s) with a missing value on the selected variables ",
           "left out of the analysis: ", paste(utils::head(excluded, 20), collapse = ", "),
           if (length(excluded) > 20) ", ..." else "", ".")
}


# Use the text of a variable as the case names (they are what QCA prints in
# the 'cases' columns). Empty labels fall back to the row number, and
# duplicated labels are made unique.
qcaSetCaseLabels <- function(dat, labels) {

    lab <- trimws(as.character(labels))
    bad <- is.na(lab) | lab == ""
    lab[bad] <- as.character(seq_along(lab))[bad]
    rownames(dat) <- make.unique(lab, sep = "_")
    dat
}


# Calibration of one raw variable into set membership scores (direct method,
# or crisp). Missing values stay missing: QCA::calibrate() cannot handle them
# in every mode.
qcaCalibrate <- function(x, type = "fuzzy", excl = NA, cross = NA, incl = NA,
                         logistic = TRUE, idm = 0.95) {

    if (is.factor(x)) x <- suppressWarnings(as.numeric(as.character(x)))
    x <- as.numeric(x)
    out <- rep(NA_real_, length(x))
    ok <- !is.na(x)

    if (sum(ok) == 0) stop("The variable has no valid value to calibrate.", call. = FALSE)

    if (type == "crisp") {

        if (is.na(cross)) stop("Please give the crossover threshold.", call. = FALSE)
        out[ok] <- QCA::calibrate(x[ok], type = "crisp", thresholds = cross)

    } else {

        if (is.na(excl) || is.na(cross) || is.na(incl))
            stop("Please give the three thresholds: full exclusion, crossover and full inclusion.", call. = FALSE)

        if (!((excl < cross && cross < incl) || (excl > cross && cross > incl)))
            stop("The crossover must lie strictly between full exclusion and full inclusion.", call. = FALSE)

        if (!(idm > 0.5 && idm < 1))
            stop("The degree of membership at the thresholds must be between 0.5 and 1.", call. = FALSE)

        out[ok] <- QCA::calibrate(
            x[ok], type = "fuzzy",
            thresholds = sprintf("e=%.15g, c=%.15g, i=%.15g", excl, cross, incl),
            logistic = logistic, idm = idm
        )
    }

    out
}


# Directional expectations, as the string QCA::minimize(dir.exp=) reads: one
# entry per condition, in order: "1" present, "0" absent, "-" present or absent.
# `dirExp` is the list of list(var=, expect=) coming from the jamovi option.
qcaDirExp <- function(conditions, dirExp) {

    code <- c(present = "1", absent = "0", both = "-")
    expect <- stats::setNames(rep("both", length(conditions)), conditions)

    for (e in dirExp) {
        if (!is.null(e$var) && e$var %in% conditions && !is.null(e$expect)) {
            expect[[e$var]] <- e$expect
        }
    }

    unname(code[expect])
}

# A readable description of the expectations, for the note under the table.
qcaDirExpText <- function(conditions, dirExp) {

    cd <- qcaDirExp(conditions, dirExp)
    pres <- conditions[cd == "1"]
    abs  <- conditions[cd == "0"]
    rest <- conditions[cd == "-"]

    parts <- character()
    if (length(pres)) parts <- c(parts, paste0("present: ", paste(pres, collapse = ", ")))
    if (length(abs))  parts <- c(parts, paste0("absent: ", paste(abs, collapse = ", ")))
    if (length(rest)) parts <- c(parts, paste0("present or absent: ", paste(rest, collapse = ", ")))

    paste0("Directional expectations – ", paste(parts, collapse = "; "), ".")
}


# Sample skewness (Fisher-Pearson moment coefficient); NA when undefined.
qcaSkewness <- function(x) {
    x <- x[!is.na(x)]
    if (length(x) < 3) return(NA_real_)
    m2 <- mean((x - mean(x))^2)
    if (m2 == 0) return(NA_real_)
    mean((x - mean(x))^3) / m2^1.5
}


# Two-panel calibration plot: the distribution of the raw values, with the
# thresholds and the number of cases on each side of the crossover, above the
# calibration curve itself.
qcaCalibrationPlot <- function(raw, cal, type, excl, cross, incl, name) {

    ok <- !is.na(raw) & !is.na(cal)
    x  <- raw[ok]
    y  <- cal[ok]
    n  <- length(x)

    th <- if (type == "crisp") cross else c(excl, cross, incl)
    red <- "#D9534F"
    blue <- "#3E6DA6"
    xlim <- range(c(x, th))
    pad <- diff(xlim) * 0.04
    xlim <- xlim + c(-pad, pad)

    below <- sum(x < cross)
    above <- sum(x > cross)
    at    <- sum(x == cross)
    pct <- function(k) sprintf("%d%%", round(100 * k / n))

    op <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(op))
    graphics::layout(matrix(1:2, ncol = 1), heights = c(1, 1.7))

    # ---- panel 1: distribution of the raw values
    graphics::par(mar = c(0.5, 4.2, 2.6, 1))
    nb <- max(10, min(30, grDevices::nclass.FD(x)))
    h <- graphics::hist(x, plot = FALSE, breaks = nb)
    graphics::plot(NA, xlim = xlim, ylim = c(0, max(h$counts) * 1.25),
                   xaxt = "n", ylab = "Number of cases", xlab = "",
                   bty = "l", las = 1)
    graphics::rect(h$breaks[-length(h$breaks)], 0, h$breaks[-1], h$counts,
                   col = "grey85", border = "white")
    graphics::rug(x, col = "grey40", ticksize = 0.06)
    graphics::abline(v = th, col = red, lwd = 2)
    ytop <- max(h$counts) * 1.2
    graphics::text(mean(c(xlim[1], cross)), ytop,
                   sprintf("n = %d (%s) below the crossover", below, pct(below)),
                   col = "grey20", cex = 0.85)
    graphics::text(mean(c(cross, xlim[2])), ytop,
                   sprintf("n = %d (%s) above", above, pct(above)),
                   col = "grey20", cex = 0.85)
    sk <- qcaSkewness(x)
    ttl <- paste0(name, if (!is.na(sk)) sprintf("   (skewness = %.2f)", sk) else "")
    if (at > 0) ttl <- paste0(ttl, sprintf("   [%d at the crossover]", at))
    graphics::title(main = ttl, cex.main = 0.95, font.main = 1, adj = 0)

    # ---- panel 2: calibration curve
    graphics::par(mar = c(4.2, 4.2, 0.5, 1))
    o <- order(x)
    graphics::plot(NA, xlim = xlim, ylim = c(0, 1), xlab = name,
                   ylab = "Membership", bty = "l", las = 1)
    graphics::abline(h = 0.5, col = "grey85", lty = 2)
    graphics::abline(v = th, col = red, lwd = 2)
    graphics::lines(x[o], y[o], col = blue, lwd = 1.5)
    graphics::points(x, y, pch = 21, col = blue, bg = "white")
    graphics::points(th, rep(0, length(th)), pch = 17, col = red, cex = 1.4, xpd = NA)

    invisible(TRUE)
}


# Observed rows of a truth table (optionally with the logical remainders)
qcaTruthTableRows <- function(tt, conditions, showRemainders = FALSE) {

    x <- tt$tt
    if (!showRemainders) {
        x <- x[as.character(x$n) != "0", , drop = FALSE]
    }

    out <- data.frame(
        stringsAsFactors = FALSE,
        row.names = NULL,
        n     = as.integer(as.character(x$n)),
        out   = as.character(x$OUT),
        incl  = suppressWarnings(as.numeric(as.character(x$incl))),
        pri   = suppressWarnings(as.numeric(as.character(x$PRI))),
        cases = as.character(x$cases)
    )

    for (i in seq_along(conditions)) {
        out[[paste0("c", i)]] <- as.character(x[[conditions[i]]])
    }

    # configurations that lead to the outcome first, then the others, then the
    # logical remainders; inside each group by consistency, then PRI, decreasing
    group <- match(out$out, c("1", "C", "0", "?"), nomatch = 4L)
    out[order(group, -out$incl, -out$pri, -out$n, na.last = TRUE), , drop = FALSE]
}


# Necessity analysis: parameters of fit of each condition (and of its
# negation) for the outcome (or its negation).
qcaNecessityRows <- function(dat, outcome, conditions, negateOutcome = FALSE,
                             showNegated = TRUE, inclCut = 0.9, ronCut = 0.5,
                             covCut = 0.6) {

    X <- dat[, conditions, drop = FALSE]

    if (showNegated) {
        Xn <- 1 - X
        names(Xn) <- paste0("~", conditions)
        X <- cbind(X, Xn)
    }

    y <- dat[[outcome]]
    if (negateOutcome) y <- 1 - y

    p <- QCA::pof(X, outcome = y, relation = "necessity")$incl.cov

    data.frame(
        stringsAsFactors = FALSE,
        row.names = NULL,
        cond  = rownames(p),
        inclN = p$inclN,
        RoN   = p$RoN,
        covN  = p$covN,
        nec   = ifelse(p$inclN >= inclCut & p$RoN >= ronCut & p$covN >= covCut, "Yes", "No")
    )
}

# The list of solution models of a minimization result, each with the
# parameters of fit of its terms and of the whole solution.
qcaSolutionRows <- function(res, type = "complex", keep = NULL) {

    models <- list()

    if (type == "intermediate" && !is.null(res$i.sol)) {
        nms <- names(res$i.sol)
        for (nm in nms) {
            obj <- res$i.sol[[nm]]
            for (k in seq_along(obj$solution)) {
                label <- if (length(obj$solution) > 1) paste0(nm, ": M", k) else nm
                models[[length(models) + 1]] <- list(
                    label = label,
                    terms = obj$solution[[k]],
                    ic    = obj$IC,
                    k     = k,
                    n     = length(obj$solution),
                    # "C1P3" comes from the third parsimonious solution
                    p     = as.integer(sub(".*P", "", nm))
                )
            }
        }
    } else {
        for (k in (if (is.null(keep)) seq_along(res$solution) else keep)) {
            models[[length(models) + 1]] <- list(
                label = paste0("M", k),
                terms = res$solution[[k]],
                ic    = res$IC,
                k     = k,
                n     = length(res$solution)
            )
        }
    }

    # QCA gives one intermediate solution per pair of complex and parsimonious
    # solutions (C1P1, C1P2, ...); identical ones are listed only once
    if (type == "intermediate" && !is.null(res$i.sol)) {
        keys <- vapply(models, function(m) paste(sort(m$terms), collapse = "+"), character(1))
        u <- unique(keys)
        # which distinct solutions each parsimonious solution leads to; the
        # numbering is the same whether or not some of them are filtered out
        map <- unique(data.frame(p = vapply(models, function(m) m$p, integer(1)),
                                 label = paste0("M", match(keys, u)),
                                 stringsAsFactors = FALSE))
        models <- models[!duplicated(keys)]
        for (i in seq_along(models)) models[[i]]$label <- paste0("M", i)
        if (!is.null(keep)) {
            shown <- map$label[map$p %in% keep]
            models <- models[vapply(models, function(m) m$label %in% shown, logical(1))]
        }
    }

    rows <- list()
    if (!exists("map", inherits = FALSE)) map <- NULL

    for (m in models) {

        ic <- m$ic
        overall <- ic

        if (m$n > 1 && !is.null(ic$individual)) {
            overall <- ic$overall
            ic <- ic$individual[[m$k]]
        }

        ic_all <- if (!is.null(overall$incl.cov)) overall$incl.cov else ic$incl.cov

        for (tm in m$terms) {

            i <- match(tm, rownames(ic$incl.cov))
            j <- match(tm, rownames(ic_all))

            rows[[length(rows) + 1]] <- data.frame(
                stringsAsFactors = FALSE,
                model = m$label,
                term  = tm,
                inclS = if (is.na(i)) NA_real_ else ic$incl.cov$inclS[i],
                PRI   = if (is.na(i)) NA_real_ else ic$incl.cov$PRI[i],
                covS  = if (is.na(i)) NA_real_ else ic$incl.cov$covS[i],
                covU  = if (is.na(i)) NA_real_ else ic$incl.cov$covU[i],
                cases = if (!is.na(j) && !is.null(ic_all$cases)) as.character(ic_all$cases[j]) else ""
            )
        }

        sc <- ic$sol.incl.cov
        if (is.null(sc) && !is.null(overall$sol.incl.cov)) sc <- overall$sol.incl.cov
        if (!is.null(sc) && nrow(sc) >= 1) {

            rows[[length(rows) + 1]] <- data.frame(
                stringsAsFactors = FALSE,
                model = m$label,
                term  = "Solution",
                inclS = sc$inclS[1],
                PRI   = sc$PRI[1],
                covS  = sc$covS[1],
                covU  = NA_real_,
                cases = ""
            )
        }
    }

    if (length(rows) == 0) return(NULL)
    out <- do.call(rbind, rows)
    attr(out, "map") <- map
    out
}


# ---------------------------------------------------------------------------
# Robustness of a QCA solution to analytic choices (fit-oriented robustness).
# ---------------------------------------------------------------------------

# Parses "0.75, 0.85" or "0,75;0,85" into numbers; stops on anything else.
qcaParseNumbers <- function(txt, what = "values", lower = -Inf, upper = Inf) {

    txt <- trimws(as.character(txt))
    if (is.na(txt) || txt == "") return(numeric())

    parts <- trimws(strsplit(gsub(",", ".", gsub("[;\\s]+", " ", txt, perl = TRUE)), " ")[[1]])
    parts <- parts[parts != ""]
    num <- suppressWarnings(as.numeric(parts))

    if (any(is.na(num)))
        stop(paste0("Cannot read the ", what, " '", txt, "'. Enter numbers separated by spaces or semicolons."), call. = FALSE)
    if (any(num < lower | num > upper))
        stop(paste0("The ", what, " must be between ", lower, " and ", upper, "."), call. = FALSE)

    unique(num)
}

# Why the last qcaMinimizeAt() call gave nothing (shown to the user).
.qcaEnv <- new.env()

# One QCA minimization for given cut-offs; NULL when it cannot be run (for
# example when no configuration reaches the consistency threshold).
qcaMinimizeAt <- function(dat, outcome, conditions, incl, pri, n, type, dirExp = NULL) {

    .qcaEnv$msg <- NULL
    tt <- tryCatch(
        suppressWarnings(QCA::truthTable(dat, outcome = outcome, conditions = conditions,
                        incl.cut = incl, pri.cut = pri, n.cut = n,
                        complete = FALSE, show.cases = FALSE)),
        error = function(e) { .qcaEnv$msg <- conditionMessage(e); NULL })
    if (is.null(tt)) return(NULL)

    .qcaEnv$ones <- sum(tt$tt$OUT == 1, na.rm = TRUE)
    .qcaEnv$rows <- nrow(tt$tt)

    tryCatch(
        switch(type,
            complex      = QCA::minimize(tt, details = TRUE),
            parsimonious = QCA::minimize(tt, include = "?", details = TRUE),
            intermediate = QCA::minimize(tt, include = "?", details = TRUE,
                                         dir.exp = paste(qcaDirExp(conditions, dirExp), collapse = ",")),
            NULL),
        error = function(e) { .qcaEnv$msg <- conditionMessage(e); NULL },
        warning = function(w) suppressWarnings(tryCatch(
            switch(type,
                complex      = QCA::minimize(tt, details = TRUE),
                parsimonious = QCA::minimize(tt, include = "?", details = TRUE),
                intermediate = QCA::minimize(tt, include = "?", details = TRUE,
                                             dir.exp = paste(qcaDirExp(conditions, dirExp), collapse = ",")),
                NULL),
            error = function(e) { .qcaEnv$msg <- conditionMessage(e); NULL })))
}

# The object rob.fit() reads: for the intermediate solution it is the first
# intermediate solution, for the others the minimize() result itself.
qcaRobTarget <- function(res, type) {
    if (is.null(res)) return(NULL)
    if (type == "intermediate") {
        if (is.null(res$i.sol)) return(NULL)
        return(res$i.sol[[1]])
    }
    res
}

# A one-line description of the solution(s): "A*B + C" (several models: "M1: ... | M2: ...").
qcaSolutionText <- function(res, type) {
    tgt <- qcaRobTarget(res, type)
    if (is.null(tgt) || length(tgt$solution) == 0) return("(no solution)")
    f <- vapply(tgt$solution, paste, character(1), collapse = " + ")
    if (length(f) == 1) f else paste0("M", seq_along(f), ": ", f, collapse = " | ")
}

# Membership scores of one condition changed by `shift` percent for every case
# (multiplicatively, kept between 0 and 1). Crisp sets cannot be varied this way.
qcaShiftScores <- function(dat, variable, shift) {

    x <- dat[[variable]]
    if (all(x[!is.na(x)] %in% c(0, 1)))
        stop("Condition '", variable, "' is a crisp set (only 0 and 1): a percentage change of its scores is not meaningful.", call. = FALSE)

    dat[[variable]] <- pmin(1, pmax(0, x * (1 + shift / 100)))
    dat
}

# Membership of the cases in a solution model: the union of its paths.
qcaSolutionMembership <- function(tgt, dat, model = 1) {
    qcaSolutionScores(tgt$solution[[model]], dat)
}

# Fit-oriented robustness parameters (Oana & Schneider 2021, equations 1 to 4).
#   IS: membership in the initial solution; TSmin / TSmax: membership in the
#   minimal (intersection) and maximal (union) test set; y: the outcome.
#   The robust core is RC = IS and minTS.
qcaRobustnessFit <- function(IS, TSmin, TSmax, y) {

    RC   <- pmin(IS, TSmin)
    cons <- function(x) sum(pmin(x, y)) / sum(x)
    cov  <- function(x) sum(pmin(x, y)) / sum(y)
    sc   <- function(a, b) sum(pmin(a, b)) / sum(pmax(a, b))

    c(cov   = cov(RC) / cov(IS),        # equation 2
      cons  = cons(IS) / cons(RC),      # equation 1
      scmin = sc(IS, TSmin),            # equation 3 (its numerator is sum(RC))
      scmax = sc(IS, TSmax))            # equation 4
}

# Fit-oriented robustness (Oana, Schneider & Thomann 2021). Variation models:
#   Var1: the scores of one condition changed by each percentage;
#   Var2: other consistency cut-offs; Var3: other minimum numbers of cases.
# Each is compared with the initial solution on its own, and (combine = TRUE)
# all of them together. The four fit parameters are computed here from the
# equations of the article (no other package is needed).
qcaRobustness <- function(data, outcome, conds, varyCond = NULL, incl, pri, n, type,
                          calShifts = numeric(), inclTests = numeric(),
                          nTests = numeric(), caseLabels = NULL, combine = FALSE) {

    vars <- c(conds, outcome)
    base <- qcaPrepareData(data, vars, caseLabels)
    excluded <- attr(base, "excluded")

    init <- qcaMinimizeAt(base, outcome, conds, incl, pri, n, type)
    initTarget <- qcaRobTarget(init, type)
    if (is.null(initTarget) || length(initTarget$solution) == 0) {
        why <- if (!is.null(.qcaEnv$msg)) gsub("\\s+", " ", trimws(.qcaEnv$msg)) else ""
        cnt <- if (!is.null(.qcaEnv$ones))
            paste0(" ", .qcaEnv$ones, " of the ", .qcaEnv$rows, " observed configurations are coded 1.") else ""
        stop("The initial analysis has no solution with these cut-offs, so there is nothing to compare with.",
             cnt, if (nzchar(why)) paste0(" QCA says: ", why) else "",
             " Try a higher consistency cut-off, a PRI cut-off or a higher minimum number of cases.", call. = FALSE)
    }

    if (length(calShifts) > 0) {
        if (is.null(varyCond) || !nzchar(varyCond))
            stop("A change in % needs a condition to apply to: drag one of your conditions into 'Condition to vary (Var1)'.", call. = FALSE)
        if (!(varyCond %in% conds))
            stop("The condition to vary ('", varyCond, "') must also be one of the conditions of the model.", call. = FALSE)
    }

    IS <- qcaSolutionMembership(initTarget, base)
    y  <- base[[outcome]]

    # each test keeps its own data: the scores differ in a Var1 test
    tests <- list()
    add <- function(label, res, msg = NULL, dat = base)
        tests[[length(tests) + 1]] <<- list(label = label, res = res, msg = msg, dat = dat)

    for (s in calShifts) {
        lab <- sprintf("Var1: %s %+g%%", varyCond, s)
        d <- tryCatch(qcaShiftScores(base, varyCond, s), error = function(e) e)
        if (inherits(d, "error")) add(lab, NULL, conditionMessage(d))
        else add(lab, qcaMinimizeAt(d, outcome, conds, incl, pri, n, type), dat = d)
    }
    for (i in inclTests)
        add(sprintf("Var2: consistency %g", i), qcaMinimizeAt(base, outcome, conds, i, pri, n, type))
    for (k in nTests)
        add(sprintf("Var3: min. cases %g", k), qcaMinimizeAt(base, outcome, conds, incl, pri, k, type))

    solFit <- function(tgt) {
        sc <- tgt$IC$sol.incl.cov
        if (is.null(sc)) sc <- tgt$IC$overall$sol.incl.cov
        if (is.null(sc) || nrow(sc) < 1) c(NA_real_, NA_real_) else c(sc$inclS[1], sc$covS[1])
    }

    row <- function(label, solution, v, f) data.frame(
        stringsAsFactors = FALSE, model = label, solution = solution,
        inclS = v[1], covS = v[2],
        rfCov = f[1], rfCons = f[2], rfMin = f[3], rfMax = f[4])

    rows <- list(row("Initial solution", qcaSolutionText(init, type), solFit(initTarget), rep(NA_real_, 4)))
    targets <- list()

    for (t in tests) {
        tgt <- qcaRobTarget(t$res, type)
        if (is.null(tgt) || length(tgt$solution) == 0) {
            rows[[length(rows) + 1]] <- row(
                t$label, if (is.null(t$msg)) "(no solution)" else paste0("(", t$msg, ")"),
                rep(NA_real_, 2), rep(NA_real_, 4))
            next
        }
        ts <- tryCatch(qcaSolutionMembership(tgt, t$dat), error = function(e) NULL)
        f <- if (is.null(ts)) rep(NA_real_, 4) else unname(qcaRobustnessFit(IS, ts, ts, y))
        rows[[length(rows) + 1]] <- row(t$label, qcaSolutionText(t$res, type), solFit(tgt), f)
        if (!is.null(ts)) targets[[length(targets) + 1]] <- ts
    }

    comb <- NULL
    if (combine && length(targets) >= 1) {

        f <- qcaRobustnessFit(IS, Reduce(pmin, targets), Reduce(pmax, targets), y)
        comb <- data.frame(
            stringsAsFactors = FALSE,
            models = length(targets),
            rfCov  = unname(round(f["cov"], 3)),
            rfCons = unname(round(f["cons"], 3)),
            rfMin  = unname(round(f["scmin"], 3)),
            rfMax  = unname(round(f["scmax"], 3)))
    }

    list(excluded = excluded, models = do.call(rbind, rows), combined = comb, tested = length(tests), used = length(targets))
}


# Turns the one-line description of the solution(s) ("M1: A*B + C | M2: ...")
# into one row per path, so that long solutions read (and paste) as a column.
# Messages in brackets, such as "(no solution)", stay on one row.
qcaSolutionPaths <- function(text) {

    if (substr(text, 1, 1) == "(")
        return(data.frame(m = "", term = text, stringsAsFactors = FALSE))

    out <- lapply(strsplit(text, " | ", fixed = TRUE)[[1]], function(model) {
        label <- if (grepl("^M[0-9]+: ", model)) sub(":.*$", "", model) else ""
        terms <- strsplit(sub("^M[0-9]+: ", "", model), " + ", fixed = TRUE)[[1]]
        data.frame(m = c(label, rep("", length(terms) - 1)), term = terms,
                   stringsAsFactors = FALSE)
    })

    do.call(rbind, out)
}


# ---- Prime implicant chart ------------------------------------------------

# The chart of a minimization: which prime implicant (P1, P2...) covers which
# primitive expression (E1, E2...), with the fit of each prime implicant.
qcaPIchart <- function(res, tt, dat, outcome, conditions, negateOutcome, dirs) {

    m <- unclass(res$PIchart)
    if (!is.matrix(m) || nrow(m) == 0) return(NULL)

    y <- dat[[outcome]]
    if (negateOutcome) y <- 1 - y

    literals <- strsplit(rownames(m), "*", fixed = TRUE)

    fit <- t(vapply(literals, function(lits) {
        x <- rep(1, nrow(dat))
        for (l in lits) {
            v <- dat[[sub("^~", "", l)]]
            x <- pmin(x, if (startsWith(l, "~")) 1 - v else v)
        }
        xy  <- sum(pmin(x, y))
        xyn <- sum(pmin(x, y, 1 - y))
        c(xy / sum(x), (xy - xyn) / (sum(x) - xyn), xy / sum(y))
    }, numeric(3)))

    contrary <- vapply(literals, function(lits) {
        neg  <- startsWith(lits, "~")
        cond <- sub("^~", "", lits)
        d    <- dirs[match(cond, conditions)]
        paste(cond[(d == "1" & neg) | (d == "0" & !neg)], collapse = ", ")
    }, character(1))

    rows <- tt$tt[colnames(m), , drop = FALSE]
    expr <- data.frame(stringsAsFactors = FALSE, row.names = NULL,
                       code = paste0("E", seq_len(ncol(m))))
    for (i in seq_along(conditions))
        expr[[paste0("c", i)]] <- as.character(rows[[conditions[i]]])
    expr$cases <- as.character(rows$cases)

    list(
        m = m,
        pis = data.frame(stringsAsFactors = FALSE, row.names = NULL,
                         code = paste0("P", seq_len(nrow(m))), pi = rownames(m),
                         inclS = fit[, 1], PRI = fit[, 2], covS = fit[, 3],
                         contrary = contrary),
        expr = expr
    )
}

# Reads "P1, P3" (or "1 3") into row numbers of the chart.
qcaPIchoice <- function(txt, n) {

    parts <- strsplit(trimws(txt), "[[:space:],;+]+")[[1]]
    parts <- parts[nzchar(parts)]
    num <- suppressWarnings(as.integer(sub("^[Pp]", "", parts)))
    ok <- !is.na(num) & num >= 1 & num <= n

    list(chosen = sort(unique(num[ok])), invalid = parts[!ok])
}

# What the chosen prime implicants cover, and which solutions they make.
qcaPIselect <- function(m, solutions, chosen) {

    covered <- colSums(m[chosen, , drop = FALSE] != 0) > 0
    left <- which(!covered)

    status <- if (length(chosen) == 0) {
        paste0("To choose, type prime implicant codes in 'Prime implicants to keep' until every ",
               "expression is covered.")
    } else {
        paste0("Chosen: ", paste0("P", chosen, collapse = ", "), ". Covered: ",
               if (any(covered)) paste0("E", which(covered), collapse = " ") else "none", ".")
    }

    if (length(left) > 0 && length(chosen) > 0) {
        status <- paste0(status, " Still to cover: ", paste(vapply(left, function(j)
            paste0("E", j, " (", paste0("P", which(m[, j] != 0), collapse = " or "), ")"),
            character(1)), collapse = ", "), ".")
    }

    keep <- NULL
    if (length(left) == 0) {
        sets <- lapply(solutions, function(s) match(s, rownames(m)))
        inside <- which(vapply(sets, function(s) all(s %in% chosen), logical(1)))
        if (length(inside) == 0) {
            status <- paste0(status, " This set does not match any of the solutions found.")
        } else {
            keep <- inside
            extra <- setdiff(chosen, unlist(sets[inside]))
            status <- paste0(status, " All expressions are covered: solution M",
                             paste(inside, collapse = ", M"), " of the minimization.",
                             if (length(extra)) paste0(" Redundant, not used: ",
                                 paste0("P", extra, collapse = ", "), ".") else "")
        }
    }

    list(keep = keep, status = status)
}

# ---- Fit and robustness of the possible solutions ---------------------------

# Membership of the cases in a solution (union of its paths).
qcaSolutionScores <- function(terms, dat) {

    paths <- lapply(strsplit(terms, "*", fixed = TRUE), function(lits) {
        x <- rep(1, nrow(dat))
        for (l in lits) {
            v <- dat[[sub("^~", "", l)]]
            x <- pmin(x, if (startsWith(l, "~")) 1 - v else v)
        }
        x
    })

    do.call(pmax, paths)
}

# For each possible solution: consistency, PRI and coverage, then how it stands
# up to variation models (other cut-offs, shifted calibration of one condition
# at a time): in how many it is found again, and its average set coincidence
# with the closest solution of each variation.
qcaSolutionTests <- function(solutions, dat, outcome, conditions, negateOutcome,
                             incl, pri, n, include, inclTests, nTests, shift, rowDom = FALSE) {

    y <- dat[[outcome]]
    if (negateOutcome) y <- 1 - y

    fit <- t(vapply(solutions, function(s) {
        x <- qcaSolutionScores(s, dat)
        xy  <- sum(pmin(x, y))
        xyn <- sum(pmin(x, y, 1 - y))
        c(xy / sum(x), (xy - xyn) / (sum(x) - xyn), xy / sum(y))
    }, numeric(3)))

    if (length(inclTests) == 0)
        inclTests <- unique(round(c(incl - 0.05, incl + 0.05), 4))
    inclTests <- inclTests[inclTests > 0 & inclTests <= 1 & inclTests != incl]
    if (length(nTests) == 0) nTests <- c(n - 1, n + 1)
    nTests <- nTests[nTests >= 1 & nTests != n]

    variations <- c(
        lapply(inclTests, function(v) list(dat = dat, incl = v, n = n)),
        lapply(nTests, function(v) list(dat = dat, incl = incl, n = v)))

    if (shift != 0) {
        for (cond in conditions) {
            if (all(dat[[cond]] %in% c(0, 1))) next
            for (s in c(-shift, shift)) {
                d <- dat
                d[[cond]] <- pmin(pmax(d[[cond]] * (1 + s / 100), 0), 1)
                variations <- c(variations, list(list(dat = d, incl = incl, n = n)))
            }
        }
    }

    found <- lapply(variations, function(v) tryCatch(suppressWarnings({
        tt <- QCA::truthTable(v$dat,
            outcome = if (negateOutcome) paste0("~", outcome) else outcome,
            conditions = conditions, incl.cut = v$incl, pri.cut = pri,
            n.cut = v$n, complete = FALSE)
        QCA::minimize(tt, include = include, details = TRUE, row.dom = rowDom)$solution
    }), error = function(e) NULL))

    # set memberships are compared on the initial calibration
    found <- found[vapply(found, length, integer(1)) > 0]
    key <- function(s) paste(sort(s), collapse = "+")

    again <- vapply(solutions, function(s)
        sum(vapply(found, function(f) key(s) %in% vapply(f, key, ""), logical(1))),
        numeric(1))

    coincidence <- vapply(solutions, function(s) {
        if (length(found) == 0) return(NA_real_)
        x <- qcaSolutionScores(s, dat)
        mean(vapply(found, function(f) max(vapply(f, function(o) {
            z <- qcaSolutionScores(o, dat)
            sum(pmin(x, z)) / sum(pmax(x, z))
        }, numeric(1))), numeric(1)))
    }, numeric(1))

    list(inclS = fit[, 1], PRI = fit[, 2], covS = fit[, 3],
         again = again, coincidence = coincidence,
         used = length(found), tried = length(variations),
         inclTests = inclTests, nTests = nTests)
}

# ---- Deviant cases (Schneider & Rohlfing, 2013) ------------------------------

# 'rows' is the output of qcaSolutionRows(); one line per deviant case and
# configuration, model by model
qcaDeviantRows <- function(rows, dat, outcome, negateOutcome) {

    y <- dat[[outcome]]
    if (negateOutcome) y <- 1 - y

    lines <- function(m, type, term, x, which) if (any(which)) data.frame(
        model = m, type = type, term = term, case = rownames(dat)[which],
        x = x[which], y = y[which], stringsAsFactors = FALSE)

    out <- list()
    for (m in unique(rows$model)) {
        terms <- rows$term[rows$model == m & rows$term != "Solution"]
        if (length(terms) == 0) next
        scores <- lapply(terms, qcaSolutionScores, dat = dat)
        kind <- Map(function(t, x) lines(m, "Consistency in kind", t, x, x > 0.5 & y < 0.5),
                    terms, scores)
        degree <- Map(function(t, x) lines(m, "Consistency in degree", t, x, x > 0.5 & y > 0.5 & x > y),
                      terms, scores)
        sx <- qcaSolutionScores(terms, dat)
        cover <- lines(m, "Coverage", "(none)", sx, y > 0.5 & sx < 0.5)
        out <- c(out, unname(kind), unname(degree), list(cover))
    }

    out <- do.call(rbind, out)
    if (is.null(out))
        out <- data.frame(model = character(), type = character(), term = character(),
                          case = character(), x = numeric(), y = numeric())
    rownames(out) <- NULL
    out
}

# ---- Configuration table after Fiss (2011) ----------------------------------

# 'rows' is the output of qcaSolutionRows() (intermediate solutions), 'pars' the
# prime implicants of the one parsimonious solution that defines the core
# conditions, 'dat' the calibrated data.
qcaFissHtml <- function(rows, pars, conditions, outcome, negateOutcome, dat) {

    esc <- function(x) gsub(">", "&gt;", gsub("<", "&lt;", gsub("&", "&amp;", x)))
    num <- function(x) if (is.na(x)) "" else formatC(x, format = "f", digits = 3)
    literals <- function(term) strsplit(term, "*", fixed = TRUE)[[1]]

    models <- unique(rows$model[rows$term != "Solution"])
    paths  <- rows[rows$term != "Solution", , drop = FALSE]
    paths  <- paths[order(match(paths$model, models)), , drop = FALSE]

    centre <- "text-align:center;padding:3px 7px;"
    left   <- "text-align:left;white-space:nowrap;padding:3px 8px 3px 2px;"
    line   <- "border-top:1px solid #333;"

    # 'gap' adds some space before the columns that open a new group
    row <- function(label, values, style = "", gap = "") paste0(
        "<tr><td style='", left, style, "'>", label, "</td>",
        paste0("<td style='", centre, style, gap, "'>", values, "</td>", collapse = ""),
        "</tr>")

    core <- lapply(paths$term, function(term) {
        in_path <- vapply(pars, function(p) all(literals(p) %in% literals(term)), logical(1))
        list(pis = pars[in_path], literals = unique(unlist(lapply(pars[in_path], literals))))
    })

    # large symbols: core conditions; small ones: peripheral conditions. The
    # filled circle glyphs are much smaller than the crossed circle at the same
    # font size, so each has its own size for the diameters to match
    glyph <- function(present, is_core) {
        size <- if (present) { if (is_core) 29 else 19 } else { if (is_core) 17 else 11 }
        paste0("<span style='font-size:", size, "px;line-height:16px;vertical-align:middle;'>",
               if (present) "&#9679;" else "&#8855;", "</span>")
    }

    symbol <- function(i, cond) {
        lits <- literals(paths$term[i])
        present <- cond %in% lits
        if (!present && !(paste0("~", cond) %in% lits)) return("")
        is_core <- (if (present) cond else paste0("~", cond)) %in% core[[i]]$literals
        glyph(present, is_core)
    }

    layout <- list()

    # one table per solution: alternative solutions must not be read as one
    one_table <- function(k) {
        m <- models[k]
        idx <- which(paths$model == m)
        # configurations with the same core conditions (Fiss's neutral
        # permutations) sit side by side and share a number: 1a, 1b, 2
        key <- vapply(idx, function(i)
            if (length(core[[i]]$pis)) paste(sort(core[[i]]$literals), collapse = "*")
            else paste("none", i), "")
        group <- match(key, unique(key))
        idx <- idx[order(group)]
        group <- sort(group)
        within <- ave(group, group, FUN = seq_along)
        size <- ave(group, group, FUN = length)
        labels <- paste0(group, ifelse(size > 1, letters[within], ""))
        layout[[k]] <<- data.frame(model = m, term = paths$term[idx], label = labels,
                                   group = group, stringsAsFactors = FALSE)
        gap <- ifelse(within == 1 & group > 1, "padding-left:18px;", "")
        total <- function(col) num(rows[[col]][rows$model == m & rows$term == "Solution"][1])
        span <- function(label, value, style = "") paste0(
            "<tr><td style='", left, style, "'>", label, "</td><td colspan='", length(idx),
            "' style='", centre, style, "'>", value, "</td></tr>")
        title <- if (length(models) > 1)
            paste0("Alternative ", k, " of ", length(models), ": solution ", m)
            else paste0("Solution ", m)

        paste0(
            "<table style='display:inline-table;vertical-align:middle;border-collapse:collapse;",
            "border-top:2px solid #333;border-bottom:2px solid #333;margin:4px 0;'>",
            "<tr><td></td><th colspan='", length(idx), "' style='", centre, "'>", title, "</th></tr>",
            "<tr><td></td><th colspan='", length(idx), "' style='", centre, line, "'>Outcome: ",
            if (negateOutcome) paste0("~", esc(outcome), " (absent)") else paste0(esc(outcome), " (present)"),
            "</th></tr>",
            row("Configuration", labels, "border-bottom:1px solid #333;", gap),
            paste0(vapply(conditions, function(cond)
                row(esc(cond), vapply(idx, symbol, "", cond = cond), gap = gap), ""), collapse = ""),
            # cases whose membership in the configuration is above 0.5
            row("Number of cases", vapply(paths$term[idx], function(term)
                sum(qcaSolutionScores(term, dat) > 0.5, na.rm = TRUE), numeric(1)), line, gap),
            row("Consistency", vapply(paths$inclS[idx], num, ""), line, gap),
            row("Raw coverage", vapply(paths$covS[idx], num, ""), gap = gap),
            row("Unique coverage", vapply(paths$covU[idx], num, ""), gap = gap),
            span("Overall solution consistency", total("inclS"), line),
            span("Overall solution coverage", total("covS")),
            "</table>")
    }

    warning <- if (length(models) > 1) paste0(
        "<div style='border:2px solid #d9822b;background:#fdf1e1;color:#222;padding:8px 12px;",
        "margin-bottom:8px;max-width:640px;'><b>&#9888; ", length(models),
        " alternative solutions: choose ONE.</b> Each table below is a complete solution on its ",
        "own; they are not to be added together. Type ",
        paste(models, collapse = " or "), " in 'Solution to keep'.</div>") else ""

    either <- paste0("<span style='display:inline-block;vertical-align:middle;margin:0 8px;",
        "padding:6px 12px;border:2px solid #d9822b;border-radius:20px;font-weight:bold;'>OR</span>")

    # two or three alternatives are kept side by side (the results scroll if
    # needed); more of them are stacked
    tables <- vapply(seq_along(models), one_table, "")
    body <- if (length(tables) %in% 2:3) paste0(
        "<table style='border-collapse:collapse;border:none;'><tr><td style='vertical-align:top;'>",
        paste(tables, collapse = paste0("</td><td style='vertical-align:middle;'>", either,
                                        "</td><td style='vertical-align:top;'>")),
        "</td></tr></table>")
        else paste0("<div>", paste(tables, collapse = either), "</div>")

    none <- which(vapply(core, function(x) length(x$pis) == 0, logical(1)))
    permutations <- any(vapply(models, function(m) {
        keys <- vapply(core[paths$model == m], function(x)
            paste(sort(x$literals), collapse = "*"), "")
        anyDuplicated(keys[nzchar(keys)]) > 0
    }, logical(1)))

    # a caption takes the width of its table, so the legend cannot stick out
    html <- paste0(warning,
        "<table style='border-collapse:collapse;border:none;'>",
        "<caption style='caption-side:bottom;text-align:left;font-size:90%;padding-top:6px;'>",
        glyph(TRUE, TRUE), " core condition present; ",
        glyph(TRUE, FALSE), " peripheral condition present; ",
        glyph(FALSE, TRUE), " core condition absent; ",
        glyph(FALSE, FALSE), " peripheral condition absent; ",
        "blank: does not matter. Core conditions belong to both the parsimonious and the ",
        "intermediate solution (Fiss 2011). ",
        if (permutations) "Configurations sharing the same core conditions carry the same number (1a, 1b). " else "",
        "Parsimonious solution used: ",
        esc(paste(pars, collapse = " + ")), ".",
        if (length(none)) " Some configurations contain no prime implicant of it: all their conditions are shown as peripheral." else "",
        "</caption><tr><td style='padding:0;'>", body, "</td></tr></table>")
    attr(html, "layout") <- do.call(rbind, layout)
    html
}
