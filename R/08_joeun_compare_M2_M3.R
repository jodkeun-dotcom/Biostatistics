# 3주차 조은: 동일 표본의 기본 보정 M2와 치료 추가 M3 비교.
# 저장소 최상위에서 Rscript R/08_joeun_compare_M2_M3.R
# 기존 분석 함수를 재사용한다. PH 위반을 해결한 최종 모형 비교가 아니다.
source("R/05_joeun_cox.R")

compare_M2_M3 <- function(result, output_dir = ".") {
  a <- result$fits$M2
  b <- result$fits$M3
  stopifnot(identical(rownames(a$model), rownames(b$model)),
            identical(as.matrix(a$y), as.matrix(b$y)),
            a$n == 1815L, b$n == 1815L, a$nevent == 1041L, b$nevent == 1041L,
            identical(a$method, "efron"), identical(b$method, "efron"),
            identical(setdiff(names(coef(b)), names(coef(a))), c("chemoYES", "hormoneYES")),
            all(names(coef(a)) %in% names(coef(b))),
            all(is.finite(coef(a))), all(is.finite(coef(b))))
  out <- file.path(output_dir, "results", "week3", "joeun_model_comparison")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  write_table <- function(x, name) {
    con <- file(file.path(out, paste0(name, ".csv")), "wb")
    on.exit(close(con))
    write.csv(x, con, row.names = FALSE, na = "", eol = "\n")
  }
  fits <- list(M2 = a, M3 = b)
  metrics <- do.call(rbind, lapply(names(fits), function(n) {
    f <- fits[[n]]; ll <- logLik(f)
    stopifnot(isTRUE(all.equal(AIC(f), -2*as.numeric(ll) + 2*attr(ll, "df"))))
    data.frame(model = n, patients = f$n, deaths = f$nevent, censored = f$n-f$nevent,
               parameters = length(coef(f)), log_partial_likelihood = as.numeric(ll),
               partial_likelihood_AIC = AIC(f), row.names = NULL)
  }))
  stat <- 2*(as.numeric(logLik(b))-as.numeric(logLik(a)))
  df <- length(coef(b))-length(coef(a))
  tab <- anova(a, b, test = "Chisq")
  stopifnot(stat >= 0, df == 2L,
            isTRUE(all.equal(as.numeric(tab$Chisq[2]), stat, tolerance = 1e-8)),
            tab$Df[2] == df)
  joint <- data.frame(test = "M2_vs_M3_joint_treatment_LR", H0 = "beta_chemo=beta_hormone=0",
                       LR = stat, df = df, p_value = pchisq(stat, df, lower.tail = FALSE),
                       AIC_M3_minus_M2 = AIC(b)-AIC(a))
  nodes <- result$hr[result$hr$model %in% names(fits) & grepl("^node_group", result$hr$term), ]
  comparison <- reshape(nodes[c("model", "term", "HR", "lower95", "upper95", "se", "p_value")],
                         idvar = "term", timevar = "model", direction = "wide")
  comparison$HR_percent_change_M3_vs_M2 <- 100*(comparison$HR.M3/comparison$HR.M2-1)
  comparison$log_HR_difference_M3_minus_M2 <- log(comparison$HR.M3)-log(comparison$HR.M2)
  comparison$SE_ratio_M3_to_M2 <- comparison$se.M3/comparison$se.M2
  treatment <- result$hr[result$hr$model == "M3" & result$hr$term %in% c("chemoYES", "hormoneYES"), ]
  ph <- result$ph[result$ph$model %in% names(fits), ]
  node_joint <- result$joint[result$joint$model %in% names(fits) & result$joint$variable == "node_group", ]
  write_table(metrics, "model_fit_comparison")
  write_table(joint, "joint_treatment_LR_test")
  write_table(comparison, "node_HR_comparison")
  write_table(treatment, "treatment_coefficients")
  write_table(ph, "PH_diagnostics")
  write_table(node_joint, "node_conditional_LR_tests")
  capture.output(sessionInfo(), file = file.path(out, "sessionInfo.txt"))
  invisible(list(metrics = metrics, joint = joint, nodes = comparison,
                 treatment = treatment, ph = ph, node_joint = node_joint))
}

joeun_M2_M3 <- compare_M2_M3(joeun_cox)
print(joeun_M2_M3$metrics, row.names = FALSE)
print(joeun_M2_M3$joint, row.names = FALSE)
print(joeun_M2_M3$nodes, row.names = FALSE)
cat("PASS: identical IDs/outcomes, 1815 patients/1041 deaths, nested two-parameter LR and partial AIC verified\n")
