# 60개월 경계의 사건·중도절단, 위험집단 보존, 행/contrast 불변성 검증.
source("R/07_joeun_cox_time_effects.R")
ref <- joeun_time_effects
toy <- data.frame(patient_id = letters[1:4], time_months = c(59, 60, 60, 61), event = c(1L, 1L, 0L, 1L))
sp <- split_at_60(toy)
stopifnot(nrow(sp) == 5L, sum(sp$event) == 3L,
          all(sp$period[sp$patient_id %in% c("a", "b", "c")] == 1),
          sp$period[sp$patient_id == "b" & sp$event == 1] == 1,
          sum(sp$event[sp$patient_id == "d" & sp$period == 1]) == 0,
          sum(sp$event[sp$patient_id == "d" & sp$period == 2]) == 1,
          sum(sp$time_months - sp$tstart) == sum(toy$time_months))
old <- options(contrasts = c("contr.sum", "contr.poly"))
alt <- tryCatch(run_joeun_time_effects(analysis_common[rev(seq_len(nrow(analysis_common))), ],
                                     tempfile("week3-order-"), make_plots = FALSE),
                finally = options(old))
for (n in names(ref$fits)) {
  stopifnot(isTRUE(all.equal(coef(ref$fits[[n]]), coef(alt$fits[[n]]), tolerance = 1e-7)),
            isTRUE(all.equal(vcov(ref$fits[[n]]), vcov(alt$fits[[n]]), tolerance = 1e-7)))
}
stopifnot(identical(ref$tests$df, c(3L, 7L, 6L, 3L)),
          sum(ref$counts$deaths) == 1041L,
          sum(ref$counts$patients_contributing[ref$counts$interval == "(0,60]"]) == 1815L,
          sum(ref$split_data$time_months - ref$split_data$tstart) == sum(analysis_common$time_months))
bad <- analysis_common
bad$event[1] <- NA_integer_
stopifnot(inherits(try(run_joeun_time_effects(bad, tempfile(), FALSE), silent = TRUE), "try-error"))
bad <- analysis_common
bad$time_months[1] <- 0
stopifnot(inherits(try(run_joeun_time_effects(bad, tempfile(), FALSE), silent = TRUE), "try-error"))
cat("PASS: month-60 boundary, event/person-time preservation, independent-period equivalence, row/contrast invariance, invalid inputs rejected\n")
