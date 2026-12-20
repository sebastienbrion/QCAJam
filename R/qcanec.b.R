
qcanecClass <- if (requireNamespace('jmvcore', quietly=TRUE)) R6::R6Class(
    "qcanecClass",
    inherit = qcanecBase,
    private = list(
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
            dat <- qcaPrepareData(self$data, vars, NULL, pkeys)

            rows <- qcaNecessityRows(
                dat, outcome, conds,
                negateOutcome = self$options$negateOutcome,
                showNegated   = self$options$showNegated,
                inclCut       = self$options$inclCut,
                ronCut        = self$options$ronCut,
                covCut        = self$options$covCut
            )

            tab <- self$results$nec
            tab$setTitle(paste0(
                "Necessity analysis for ",
                if (self$options$negateOutcome) "~" else "", outcome))

            # the conditions flagged as necessary are in bold (jamovi accepts <b> in text cells)
            for (i in seq_len(nrow(rows))) {
                vals <- as.list(rows[i, , drop = FALSE])
                if (identical(vals$nec, "Yes")) {
                    vals$cond <- paste0("<b>", vals$cond, "</b>")
                    vals$nec  <- "<b>Yes</b>"
                }
                tab$addRow(rowKey = i, values = vals)
            }

            if (self$options$panel) {
                items <- data.frame(model = NA_character_, term = rows$cond, stringsAsFactors = FALSE)
                xs <- lapply(rows$cond, qcaSolutionScores, dat = dat)
                yy <- dat[[outcome]]
                if (self$options$negateOutcome) yy <- 1 - yy
                pid <- attr(dat, "panelId"); pper <- attr(dat, "panelPeriod")
                pan <- qcaPanelAll(items, xs, yy, pid, pper, TRUE, self$options$panelMaxCases)
                qcaPanelFill(self$results, self$options, pan, pid, pper, TRUE)
            }

            missing <- qcaMissingNote(attr(dat, "excluded"))
            if (nzchar(missing)) tab$setNote("na", missing)

            tab$setNote(
                "def",
                paste0("A condition is flagged as necessary when its consistency (inclN) is at least ",
                       self$options$inclCut, ", its coverage (covN) is at least ",
                       self$options$covCut, " and its relevance (RoN) is at least ",
                       self$options$ronCut, "."))
        })
)
