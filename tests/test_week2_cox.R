# 공통 표본 검증 + 행 순서·전역 contrast 옵션에 대한 결과 불변성 확인.
source("R/05_joeun_cox.R")
ref <- joeun_cox
old_options <- options(contrasts = c("contr.sum", "contr.poly"))
alt <- tryCatch(run_joeun_cox(analysis_common[rev(seq_len(nrow(analysis_common))), ],
                             metabric, tempfile("cox-order-")),
                finally = options(old_options))
for (name in names(ref$fits)) {
  stopifnot(isTRUE(all.equal(coef(ref$fits[[name]]), coef(alt$fits[[name]]), tolerance = 1e-8)),
            isTRUE(all.equal(vcov(ref$fits[[name]]), vcov(alt$fits[[name]]), tolerance = 1e-8)))
}
stopifnot(all(ref$joint$df[ref$joint$variable == "node_group"] == 3L),
          all(ref$joint$df[ref$joint$variable == "grade"] == 2L),
          ref$fits$M1$n == ref$fits$M2$n, ref$fits$M2$n == ref$fits$M3$n,
          all(ref$fits$M2$x[, "node_group1-3"] == as.integer(ref$data$node_group == "1-3")),
          all(ref$fits$M2$x[, "node_group4-9"] == as.integer(ref$data$node_group == "4-9")),
          all(ref$fits$M2$x[, "node_group10+"] == as.integer(ref$data$node_group == "10+")))
bad <- analysis_common
bad$time_months[1] <- 0
stopifnot(inherits(try(run_joeun_cox(bad, metabric, tempfile()), silent = TRUE), "try-error"))
bad <- analysis_common
bad$event[1] <- NA_integer_
stopifnot(inherits(try(run_joeun_cox(bad, metabric, tempfile()), silent = TRUE), "try-error"))
cat("PASS: week2 Cox reference coding, row/contrast invariance, same sample, invalid inputs rejected\n")
