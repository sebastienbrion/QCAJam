
qcacalClass <- if (requireNamespace('jmvcore', quietly=TRUE)) R6::R6Class(
    "qcacalClass",
    inherit = qcacalBase,
    private = list(

        .num = function(s) {
            s <- trimws(gsub(",", ".", as.character(s), fixed = TRUE))
            if (identical(s, "")) return(NA_real_)
            suppressWarnings(as.numeric(s))
        },

        .run = function() {

            if (is.null(self$options$variable)) {
                self$results$text$setContent(
                    "Select the variable to calibrate, then give the thresholds.")
                self$results$text$setVisible(TRUE)
                return()
            }

            vname <- self$options$variable
            type  <- self$options$calType
            excl  <- private$.num(self$options$excl)
            cross <- private$.num(self$options$cross)
            incl  <- private$.num(self$options$incl)

            needed <- if (type == "crisp") cross else c(excl, cross, incl)
            if (any(is.na(needed))) {
                self$results$text$setContent(
                    if (type == "crisp")
                        "Enter the crossover threshold (a number)."
                    else
                        "Enter the three thresholds (numbers): full exclusion, crossover and full inclusion.")
                self$results$text$setVisible(TRUE)
                return()
            }

            raw <- self$data[[vname]]
            cal <- qcaCalibrate(raw, type = type, excl = excl, cross = cross,
                                incl = incl, logistic = self$options$logistic,
                                idm = self$options$idm)
            rawn <- as.numeric(raw)

            # ---- summary
            f <- function(v) c(sum(!is.na(v)), min(v, na.rm = TRUE),
                               mean(v, na.rm = TRUE), max(v, na.rm = TRUE),
                               qcaSkewness(v))
            r <- f(rawn); k <- f(cal)
            tab <- self$results$summary
            tab$setRow(rowNo = 1, values = list(what = paste0("Raw: ", vname),
                                                n = r[1], min = r[2], mean = r[3], max = r[4], skew = r[5]))
            tab$setRow(rowNo = 2, values = list(what = "Calibrated",
                                                n = k[1], min = k[2], mean = k[3], max = k[4], skew = k[5]))

            # ---- membership
            valid <- sum(!is.na(cal))
            counts <- c(sum(cal > 0.5, na.rm = TRUE),
                        sum(cal == 0.5, na.rm = TRUE),
                        sum(cal < 0.5, na.rm = TRUE),
                        sum(is.na(cal)))
            labs <- c("More in than out of the set (> 0.5)",
                      "Crossover (= 0.5)",
                      "More out than in of the set (< 0.5)",
                      "Missing")
            mt <- self$results$members
            for (i in 1:4) {
                mt$setRow(rowNo = i, values = list(
                    what = labs[i], n = counts[i],
                    prop = if (i < 4 && valid > 0) counts[i] / valid else NA_real_))
            }
            mt$setNote("p", "Proportions are computed on the cases with a valid value.")

            # ---- plot
            image <- self$results$curve
            image$setState(list(raw = rawn, cal = cal, type = type,
                                excl = excl, cross = cross, incl = incl,
                                name = vname))

            # ---- save to the spreadsheet
            if (self$options$calOV && self$results$calOV$isNotFilled()) {
                newname <- trimws(self$options$newName)
                if (identical(newname, "")) newname <- paste0(vname, "_cal")
                if (identical(newname, vname)) {
                    self$results$text$setContent(paste0(
                        "The new variable cannot have the same name as the original variable ('",
                        vname, "'). The original variable is never modified: choose another name."))
                    self$results$text$setVisible(TRUE)
                    return()
                }
                self$results$calOV$setTitle(newname)
                self$results$calOV$setRowNums(rownames(self$data))
                self$results$calOV$setValues(cal)
            }
        },

        .plot = function(image, ...) {

            s <- image$state
            if (is.null(s)) return(FALSE)

            qcaCalibrationPlot(s$raw, s$cal, s$type, s$excl, s$cross, s$incl, s$name)

            TRUE
        })
)
