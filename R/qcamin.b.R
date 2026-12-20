
qcaminClass <- if (requireNamespace('jmvcore', quietly=TRUE)) R6::R6Class(
    "qcaminClass",
    inherit = qcaminBase,
    private = list(

        .init = function() {

            conds <- self$options$conditions
            tt    <- self$results$ttable

            # truth table: one column per condition, then the case counts and fit
            for (i in seq_along(conds)) {
                tt$addColumn(
                    name = paste0("c", i),
                    title = conds[i],
                    type = "text",
                    superTitle = "Conditions"
                )
            }
            tt$addColumn(name = "out",   title = "Outcome",     type = "text")
            tt$addColumn(name = "n",     title = "Cases (n)",   type = "integer")
            tt$addColumn(name = "incl",  title = "Consistency", type = "number", format = "zto")
            tt$addColumn(name = "pri",   title = "PRI",         type = "number", format = "zto")
            tt$addColumn(name = "cases", title = "Cases",       type = "text")
        },

        .run = function() {

            if (is.null(self$options$outcome) ||
                length(self$options$conditions) < 1) {
                self$results$text$setContent(
                    "Select one outcome and at least one condition (fuzzy or crisp sets, values between 0 and 1).")
                self$results$text$setVisible(TRUE)
                return()
            }

            outcome <- self$options$outcome
            conds   <- self$options$conditions
            vars    <- c(conds, outcome)
            pkeys <- qcaPanelKeys(self$data, self$options)
            dat <- qcaPrepareData(self$data, vars, self$options$caseLabels, pkeys)

            tt <- QCA::truthTable(
                dat,
                outcome    = if (self$options$negateOutcome) paste0("~", outcome) else outcome,
                conditions = conds,
                incl.cut   = self$options$inclCut,
                pri.cut    = self$options$priCut,
                n.cut      = self$options$nCut,
                complete   = FALSE,
                show.cases = TRUE
            )

            sol <- self$options$solution
            dirs <- qcaDirExp(conds, self$options$dirExp)

            res <- switch(sol,
                complex       = QCA::minimize(tt, row.dom = self$options$rowDom, details = TRUE),
                parsimonious  = QCA::minimize(tt, row.dom = self$options$rowDom, include = "?", details = TRUE),
                # without any expectation no logical remainder may be used:
                # the intermediate solution is the complex one (QCA would
                # otherwise return its paths as if each were a separate model)
                intermediate  = if (all(dirs == "-"))
                    QCA::minimize(tt, row.dom = self$options$rowDom, details = TRUE)
                else
                    QCA::minimize(tt, row.dom = self$options$rowDom, include = "?", details = TRUE,
                                  dir.exp = paste(dirs, collapse = ","))
            )

            # ---- truth table
            ttab  <- self$results$ttable
            trows <- qcaTruthTableRows(tt, conds, self$options$showRemainders)
            for (i in seq_len(nrow(trows))) {
                ttab$addRow(rowKey = i, values = as.list(trows[i, , drop = FALSE]))
            }
            ttab$setNote(
                "cut",
                paste0(if (self$options$negateOutcome) paste0("Negated outcome (~", outcome, "). ") else "",
                       "Outcome = 1 when consistency ≥ ", self$options$inclCut,
                       if (self$options$priCut > 0) paste0(" and PRI ≥ ", self$options$priCut) else "",
                       "; minimum number of cases: ", self$options$nCut,
                       ". '?' marks logical remainders.")
            )

            missing <- qcaMissingNote(attr(dat, "excluded"))
            if (nzchar(missing)) ttab$setNote("na", missing)

            # ---- solution
            soltab <- self$results$sol
            soltab$setTitle(paste0(switch(sol,
                complex      = "Complex solution",
                parsimonious = "Parsimonious solution",
                intermediate = "Intermediate solution"),
                if (self$options$negateOutcome) paste0(" for ~", outcome) else ""))

            # ---- prime implicant chart, when several solutions fit the data.
            # For the intermediate solution it is the parsimonious one, which
            # also defines the core conditions (also without any expectation).
            noexp <- sol == "intermediate" && all(dirs == "-")
            chartres <- if (noexp) QCA::minimize(tt, row.dom = self$options$rowDom, include = "?", details = TRUE) else res

            keep <- NULL
            chart <- if (length(chartres$solution) > 1)
                qcaPIchart(chartres, tt, dat, outcome, conds, self$options$negateOutcome,
                           if (sol == "intermediate") dirs else rep("-", length(conds)))
            if (!is.null(chart)) {
                choice <- qcaPIchoice(self$options$piChoice, nrow(chart$m))
                essential <- which(rowSums(chart$m[, colSums(chart$m != 0) == 1, drop = FALSE] != 0) > 0)
                essential <- unname(essential)
                # they belong to every solution: added as soon as a choice is made
                if (length(choice$chosen) > 0)
                    choice$chosen <- sort(unique(c(choice$chosen, essential)))
                picked <- qcaPIselect(chart$m, chartres$solution, choice$chosen)
                keep <- picked$keep
                # PS1, PS2... when the table below lists intermediate solutions M1...
                if (sol == "intermediate") {
                    picked$status <- gsub("solution M", "parsimonious solution PS",
                                          picked$status, fixed = TRUE)
                    picked$status <- gsub(", M", ", PS", picked$status, fixed = TRUE)
                }
            }

            solkeep <- if (noexp) NULL else keep
            srows <- qcaSolutionRows(res, sol, solkeep)
            if (!is.null(chart)) {
                kind <- if (sol == "complex") "" else "?"
                tests <- qcaSolutionTests(chartres$solution, dat, outcome, conds,
                    self$options$negateOutcome, self$options$inclCut,
                    self$options$priCut, self$options$nCut, kind,
                    qcaParseNumbers(self$options$robIncl, "consistency cut-offs", 0, 1),
                    qcaParseNumbers(self$options$robN, "numbers of cases", 1),
                    self$options$robShift, self$options$rowDom)
                # which intermediate solution(s) each combination of prime
                # implicants leads to, whatever solution is displayed
                map <- attr(srows, "map")
                # (without any expectation they all lead to the complex one, so
                # there is nothing to show)
                if (sol == "parsimonious" && !all(dirs == "-")) {
                    ri <- QCA::minimize(tt, row.dom = self$options$rowDom, include = "?", details = TRUE,
                                        dir.exp = paste(dirs, collapse = ","))
                    map <- attr(qcaSolutionRows(ri, "intermediate"), "map")
                }
                # M1... are already the parsimonious solutions in that view
                if (sol == "parsimonious" && !is.null(map))
                    map$label <- sub("^M", "IS", map$label)

                private$.fillChart(chart, choice, picked, chartres$solution, conds,
                                   sol, map, tests)
            }
            # among alternative intermediate solutions, keep the one named
            kept_model <- NULL
            if (sol == "intermediate" && !is.null(srows)) {
                wanted <- toupper(trimws(self$options$modelKeep))
                if (grepl("^[0-9]+$", wanted)) wanted <- paste0("M", wanted)
                if (nzchar(wanted) && wanted %in% srows$model) {
                    kept_model <- wanted
                    srows <- srows[srows$model == wanted, , drop = FALSE]
                }
            }

            if (is.null(srows)) {
                self$results$text$setContent("No solution was found.")
                self$results$text$setVisible(TRUE)
                return()
            }

            for (i in seq_len(nrow(srows))) {
                vals <- as.list(srows[i, , drop = FALSE])
                vals <- vals[!vapply(vals, function(v) is.na(v), logical(1))]
                soltab$addRow(rowKey = i, values = vals)
            }

            if (sol == "intermediate") {
                soltab$setNote("dir", qcaDirExpText(conds, self$options$dirExp))
                if (all(qcaDirExp(conds, self$options$dirExp) == "-")) {
                    soltab$setNote(
                        "dirnone",
                        "No directional expectation was set, so the intermediate solution is the complex solution. Set the expectations (Present or Absent) in the 'Directional expectations' section.")
                }
            }
            if (!is.null(solkeep)) {
                soltab$setNote(
                    "kept",
                    "Restricted to the prime implicants chosen in the chart above. This choice is the researcher's and has to be justified theoretically.")
            }
            # ---- deviant cases of the solution(s) displayed above
            if (self$options$showDeviant) {
                devtab <- self$results$deviant
                drows <- qcaDeviantRows(srows, dat, outcome, self$options$negateOutcome)
                if (self$options$onlyKind) {
                    drows <- drows[drows$type != "Consistency in degree", , drop = FALSE]
                    devtab$setNote("kind", "Only deviance in kind is listed (consistency in kind and coverage); cases deviant in degree are hidden.")
                }
                for (i in seq_len(nrow(drows))) {
                    devtab$addRow(rowKey = i, values = as.list(drows[i, , drop = FALSE]))
                }
                devtab$setNote("def", paste0(
                    "After Schneider & Rohlfing (2013). Consistency in kind: X > 0.5 but Y < 0.5. ",
                    "Consistency in degree: X and Y above 0.5 but X > Y; such a case does not contradict the sufficiency relation in kind (it is in the configuration and in the outcome), it only lowers consistency, the more so the larger the gap. Coverage: Y > 0.5 but ",
                    "membership in the whole solution below 0.5 (X is then that membership).",
                    if (self$options$negateOutcome) paste0(" Y is the membership in ~", outcome, ".") else ""))
                if (nrow(drows) == 0)
                    devtab$setNote("none", if (self$options$onlyKind) "No case is deviant in kind." else "No deviant case.")
            }
            # ---- panel data: pooled, between-period and within-case fit
            if (self$options$panel) {
                items <- unique(srows[, c("model", "term")])
                xs <- lapply(seq_len(nrow(items)), function(i) {
                    if (items$term[i] == "Solution")
                        qcaSolutionScores(srows$term[srows$model == items$model[i] & srows$term != "Solution"], dat)
                    else qcaSolutionScores(items$term[i], dat)
                })
                yy <- dat[[outcome]]
                if (self$options$negateOutcome) yy <- 1 - yy
                pid <- attr(dat, "panelId"); pper <- attr(dat, "panelPeriod")
                pan <- qcaPanelAll(items, xs, yy, pid, pper, FALSE, self$options$panelMaxCases)
                qcaPanelFill(self$results, self$options, pan, pid, pper, FALSE)
            }
            # ---- Fiss configuration table (intermediate solution only)
            if (sol == "intermediate" && self$options$showFiss) {
                one <- if (length(chartres$solution) == 1) 1L else keep
                fiss <- if (length(one) == 1) {
                    qcaFissHtml(srows, chartres$solution[[one]], conds, outcome,
                                self$options$negateOutcome, dat)
                } else {
                    paste0("<p>Core conditions are not defined yet: several parsimonious solutions ",
                           "fit the data. Choose prime implicants that designate exactly one of them ",
                           "('Prime implicants to keep').</p>")
                }
                self$results$fiss$setContent(fiss)
                self$results$fiss$setVisible(TRUE)
                # ---- panel data: cases per configuration and period
                lay <- attr(fiss, "layout")
                if (self$options$panel && self$options$panelTrend && !is.null(lay)) {
                    tr <- qcaPanelTrend(lay, dat, attr(dat, "panelPeriod"), self$options$panelMerge)
                    self$results$trendplot$setState(tr)
                    ttab <- self$results$trendtab
                    for (i in seq_len(nrow(tr)))
                        ttab$addRow(rowKey = i, values = as.list(tr[i, c("model", "label", "term", "period", "n")]))
                    ttab$setNote("def", paste0("Number of case-period observations whose membership in the ",
                        "configuration exceeds 0.5 (as in 'Number of cases' of the table above). An observation can ",
                        "belong to several configurations, or to none.",
                        if (self$options$panelMerge) " Variants sharing the same core conditions (1a, 1b) are merged: an observation in several of them is counted once." else ""))
                }
            }

            if (sol == "intermediate") {
                others <- unique(srows$model)
                if (!is.null(kept_model)) {
                    soltab$setNote("model", paste0("Only solution ", kept_model,
                        " is shown, as chosen in 'Solution to keep'."))
                } else if (length(others) > 1) {
                    soltab$setNote("model", paste0(length(others), " ALTERNATIVE solutions (",
                        paste(others, collapse = ", "), "): choose one in 'Solution to keep'.",
                        if (nzchar(trimws(self$options$modelKeep)))
                            paste0(" '", self$options$modelKeep, "' is not one of them.") else ""))
                }
            }
            soltab$setNote(
                "pri",
                "Consistency = inclS, PRI = proportional reduction in inconsistency, coverage = covS / covU. The 'Solution' row gives the overall fit of the model."
            )
        },

        .plotTrend = function(image, ...) {
            tr <- image$state
            if (is.null(tr)) return(FALSE)
            qcaPanelTrendPlot(tr)
            TRUE
        },

        .fillChart = function(chart, choice, picked, solutions, conds, sol, map, tests) {

            nsol <- length(solutions)
            inter <- !is.null(map)
            kind <- if (sol == "complex") "complex" else "parsimonious"

            tab <- self$results$pichart
            n <- ncol(chart$m)
            tab$addColumn(name = "chosen", title = "Chosen", type = "text")
            tab$addColumn(name = "code", title = "Code", type = "text")
            tab$addColumn(name = "pi", title = "Prime implicant", type = "text")
            essential <- which(rowSums(chart$m[, colSums(chart$m != 0) == 1, drop = FALSE] != 0) > 0)
            if (length(essential)) tab$addColumn(name = "ess", title = "Essential", type = "text")
            for (j in seq_len(n)) {
                tab$addColumn(name = paste0("e", j), title = paste0("E", j), type = "text",
                              superTitle = "Configurations coded 1 (primitive expressions)")
            }
            tab$addColumn(name = "inclS", title = "Consistency", type = "number", format = "zto")
            tab$addColumn(name = "PRI", title = "PRI", type = "number", format = "zto")
            tab$addColumn(name = "covS", title = "Coverage", type = "number", format = "zto")
            if (any(nzchar(chart$pis$contrary))) {
                tab$addColumn(name = "contrary", title = "Contrary to expectation", type = "text")
            }

            for (i in seq_len(nrow(chart$m))) {
                vals <- as.list(chart$pis[i, , drop = FALSE])
                vals$chosen <- if (i %in% choice$chosen) "✓" else ""
                if (length(essential)) vals$ess <- if (i %in% essential) "yes" else ""
                for (j in seq_len(n)) {
                    vals[[paste0("e", j)]] <- if (chart$m[i, j] != 0) "●" else ""
                }
                if (!any(nzchar(chart$pis$contrary))) vals$contrary <- NULL
                tab$addRow(rowKey = i, values = vals)
            }

            tab$setNote("read", paste0("Rows are prime implicants; columns E1... are the ",
                "configurations coded 1 in the truth table, not solutions. A solution is a ",
                "set of rows that covers every column."))
            if (length(essential))
                tab$setNote("ess", paste0("Essential prime implicant(s) ",
                    paste0("P", essential, collapse = ", "), ": the only one(s) covering some ",
                    "configuration, hence part of every solution (added to your choice)."))
            tab$setNote("dom", if (self$options$rowDom)
                "Row dominance applied (as in fsQCA): prime implicants covering less than another one are removed, with the solutions that use them."
                else "Row dominance not applied: all prime implicants are listed.")
            tab$setNote("amb", paste0("Model ambiguity: ", nsol, " ", kind,
                " solutions cover the ", n, " configurations equally well",
                if (inter) paste0(", giving ", length(unique(map$label)),
                                  " distinct intermediate solutions") else "",
                "."))

            stab <- self$results$pisol
            stab$addColumn(name = "id", title = paste0(toupper(substring(kind, 1, 1)),
                substring(kind, 2), " solution"), type = "text")
            stab$addColumn(name = "codes", title = "Prime implicants", type = "text")
            if (inter)
                stab$addColumn(name = "inter", title = "Gives intermediate solution", type = "text")
            stab$addColumn(name = "inclS", title = "Consistency", type = "number", format = "zto")
            stab$addColumn(name = "PRI", title = "PRI", type = "number", format = "zto")
            stab$addColumn(name = "covS", title = "Coverage", type = "number", format = "zto")
            stab$addColumn(name = "again", title = paste0("Found again (of ", tests$used, ")"),
                           type = "integer", superTitle = "Robustness *")
            stab$addColumn(name = "coin", title = "Mean set coincidence",
                           type = "number", format = "zto", superTitle = "Robustness *")
            for (k in seq_len(nsol)) {
                vals <- list(id = paste0(if (sol == "intermediate") "PS" else "M", k),
                             codes = paste0("P", sort(match(solutions[[k]], rownames(chart$m))),
                                            collapse = " + "),
                             inclS = tests$inclS[[k]], PRI = tests$PRI[[k]],
                             covS = tests$covS[[k]], again = tests$again[[k]])
                if (!is.na(tests$coincidence[[k]])) vals$coin <- tests$coincidence[[k]]
                if (inter) vals$inter <- paste(map$label[map$p == k], collapse = ", ")
                stab$addRow(rowKey = k, values = vals)
            }
            stab$setNote("rob", paste0(
                "Variation models: consistency cut-off ", paste(tests$inclTests, collapse = " and "),
                "; minimum number of cases ", paste(tests$nTests, collapse = " and "),
                if (self$options$robShift != 0) paste0("; each fuzzy condition shifted by -",
                    self$options$robShift, "% and +", self$options$robShift, "% in turn") else "",
                ". ", tests$used, " of ", tests$tried, " have a solution. 'Found again': identical ",
                "solution among those of a variation. 'Mean set coincidence': overlap with the ",
                "closest solution of each variation (1 = identical). These indices help to compare ",
                "solutions; they do not decide between them."))
            stab$setNote("ref", paste0(
                "* Inspired by the fit-robustness criterion of Parkkinen, V.-P., & Baumgartner, M. ",
                "(2023). Robustness and model selection in configurational causal modeling. ",
                "Sociological Methods & Research, 52(1), 176-208. https://doi.org/10.1177/0049124120986200. ",
                "Their score counts sub- and supermodels in Coincidence Analysis (CNA); the two indices ",
                "shown here are an adaptation to QCA, not their score."))
            stab$setVisible(TRUE)
            tab$setNote("status", paste0(picked$status,
                if (length(choice$invalid)) paste0(" Unknown code(s) ignored: ",
                    paste(choice$invalid, collapse = ", "), ".") else ""))
            tab$setVisible(TRUE)

            etab <- self$results$piexpr
            etab$addColumn(name = "code", title = "Code", type = "text")
            for (i in seq_along(conds)) {
                etab$addColumn(name = paste0("c", i), title = conds[i], type = "text",
                               superTitle = "Conditions")
            }
            etab$addColumn(name = "cases", title = "Cases", type = "text")
            for (i in seq_len(nrow(chart$expr))) {
                etab$addRow(rowKey = i, values = as.list(chart$expr[i, , drop = FALSE]))
            }
            etab$setVisible(self$options$showCoded)
        })
)
