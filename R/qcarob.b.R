
qcarobClass <- if (requireNamespace('jmvcore', quietly=TRUE)) R6::R6Class(
    "qcarobClass",
    inherit = qcarobBase,
    private = list(
        .run = function() {

            txt <- self$results$text
            stopWith <- function(msg) { txt$setContent(msg); txt$setVisible(TRUE) }

            if (is.null(self$options$outcome) ||
                length(self$options$conditions) < 1) {
                return(stopWith("Select one outcome and at least one condition."))
            }

            parsed <- tryCatch(list(
                shifts = qcaParseNumbers(self$options$calShifts, "changes in %", -99, 1000),
                incl   = qcaParseNumbers(self$options$inclTests, "consistency cut-offs", 0, 1),
                n      = qcaParseNumbers(self$options$nTests, "minimum numbers of cases", 1, Inf)),
                error = function(e) conditionMessage(e))
            if (is.character(parsed)) return(stopWith(parsed))

            if (length(parsed$shifts) + length(parsed$incl) + length(parsed$n) == 0) {
                return(stopWith("Enter at least one variation model: Var1 (change of the scores), Var2 (consistency) or Var3 (minimum number of cases)."))
            }

            res <- tryCatch(
                qcaRobustness(
                    self$data, self$options$outcome, self$options$conditions,
                    varyCond = self$options$varyCond,
                    incl = self$options$inclCut, pri = self$options$priCut, n = self$options$nCut,
                    type = self$options$solution,
                    calShifts = parsed$shifts, inclTests = parsed$incl, nTests = parsed$n,
                    caseLabels = self$options$caseLabels,
                    combine = self$options$combine),
                error = function(e) conditionMessage(e))
            if (is.character(res)) return(stopWith(res))

            tab <- self$results$rob
            missing <- qcaMissingNote(res$excluded)
            if (nzchar(missing)) tab$setNote("na", missing)
            rows <- res$models
            line <- 0
            for (i in seq_len(nrow(rows))) {
                # '' leaves a cell blank (a missing value would be shown as a dot,
                # which gets in the way when the table is pasted into a paper)
                nums <- setdiff(names(rows), c("model", "solution"))
                fit <- lapply(rows[i, nums, drop = FALSE], function(v) if (is.na(v)) "" else v)
                blank <- stats::setNames(rep(list(""), length(nums)), nums)
                fit <- c(list(model = rows$model[i]), fit)
                paths <- qcaSolutionPaths(rows$solution[i])

                # one row per path; the name and the fit indices of the
                # variation model are given on its first row only
                for (k in seq_len(nrow(paths))) {
                    line <- line + 1
                    vals <- list(m = paths$m[k], solution = paths$term[k])
                    vals <- if (k == 1) c(fit, vals) else c(list(model = ""), blank, vals)
                    tab$addRow(rowKey = line, values = vals)
                    if (k == 1)
                        tab$addFormat(rowNo = line, col = 1, format = jmvcore::Cell.BEGIN_GROUP)
                }
            }
            tab$setNote(
                "fit",
                paste0("Each variation model changes one thing and is compared with the initial solution ",
                       "(Oana & Schneider 2021). RF coverage and RF consistency: ratios of the fit parameters ",
                       "(1 = no loss); SC: set coincidence with the initial solution (1 = identical). ",
                       "Each row of 'Solution path' is one sufficient path (they are joined by 'or'); ",
                       "M1, M2... are alternative models. ",
                       "'No solution': no configuration reached the cut-offs."))

            if (self$options$combine) {
                ctab <- self$results$comb
                if (is.null(res$combined)) {
                    ctab$setNote("none", "No variation model produced a solution, so nothing can be combined.")
                } else {
                    ctab$addRow(rowKey = 1, values = as.list(res$combined))
                    ctab$setNote(
                        "agg",
                        paste0("The ", res$used, " variation model(s) with a solution are aggregated into test sets ",
                               "(Oana, Schneider & Thomann 2021): the minimal test set is their intersection and the ",
                               "maximal test set their union. Values close to 1 indicate a robust solution."))
                }
            }
        }
    )
)
