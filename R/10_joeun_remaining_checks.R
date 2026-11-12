# 3주차 조은: 공선성·중복 정보와 사전 지정 림프절×ER 상호작용.
# 실행: 저장소 최상위에서 Rscript R/10_joeun_remaining_checks.R
# PPT를 만들지 않으며 기존 M2를 주 모형으로 유지한다.
source("R/05_joeun_cox.R")

cox_gvif <- function(fit, label) {
  R <- cov2cor(vcov(fit))
  logdet <- function(x) {
    if (!nrow(x)) return(0)
    z <- determinant(x, logarithm = TRUE)
    stopifnot(z$sign > 0)
    as.numeric(z$modulus)
  }
  do.call(rbind, lapply(names(fit$assign), function(term) {
    i <- fit$assign[[term]]
    df <- length(i)
    gvif <- exp(logdet(R[i, i, drop = FALSE]) + logdet(R[-i, -i, drop = FALSE]) - logdet(R))
    stopifnot(is.finite(gvif), gvif >= 1 - 1e-8)
    data.frame(model = label, term = term, df = df, GVIF = gvif,
               GVIF_root = gvif^(1/(2*df)))
  }))
}

run_joeun_remaining <- function(data, reference, output_dir = ".") {
  out <- file.path(output_dir, "results", "week3", "joeun_extra")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  write_table <- function(x, name) {
    con <- file(file.path(out, paste0(name, ".csv")), "wb")
    on.exit(close(con))
    write.csv(x, con, row.names = FALSE, na = "", eol = "\n")
  }
  required <- c("patient_id", "time_months", "event", "node_group", "age", "size_mm",
                "grade", "er", "pr", "her2", "chemo", "hormone", "menopause", "nodes_positive")
  stopifnot(nrow(data) == 1815L, all(required %in% names(data)),
            all(c("Nottingham prognostic index", "Tumor Stage") %in% names(data)),
            !anyDuplicated(data$patient_id), all(complete.cases(data[required])),
            all(is.finite(data$time_months) & data$time_months > 0),
            all(data$event %in% 0:1), sum(data$event) == 1041L,
            identical(levels(data$node_group), c("0", "1-3", "4-9", "10+")))
  d <- data
  for (v in c("node_group", "grade", "er", "pr", "her2", "chemo", "hormone")) {
    contrasts(d[[v]]) <- contr.treatment(levels(d[[v]]), base = 1)
  }
  rownames(d) <- d$patient_id
  m2 <- reference$fits$M2
  m3 <- reference$fits$M3
  stopifnot(identical(rownames(m2$model), d$patient_id),
            identical(rownames(m3$model), d$patient_id),
            identical(unname(m2$y[, "time"]), d$time_months),
            identical(unname(m2$y[, "status"]), as.numeric(d$event)))
  for (v in c("node_group", "age", "size_mm", "grade", "er", "pr", "her2")) {
    stopifnot(identical(as.character(m2$model[[v]]), as.character(d[[v]])))
  }

  # Cox 모델 기반 공분산의 계수 상관행렬에서 항별 GVIF 형태 지표를 계산한다.
  # PH 위반이 있는 모형의 기술적 진단이며 변수 삭제의 자동 기준으로 쓰지 않는다.
  gvif <- rbind(cox_gvif(m2, "M2"), cox_gvif(m3, "M3"))
  design <- do.call(rbind, lapply(list(M2 = m2, M3 = m3), function(f) {
    X <- scale(f$x)
    ev <- eigen(crossprod(X), symmetric = TRUE, only.values = TRUE)$values
    data.frame(patients = nrow(X), columns = ncol(X), centered_rank = qr(X)$rank,
               min_eigenvalue = min(ev), max_condition_index = sqrt(max(ev)/min(ev)))
  }))
  design$model <- rownames(design); rownames(design) <- NULL
  stopifnot(all(design$centered_rank == design$columns), all(design$min_eigenvalue > 0))
  pair_rows <- function(f, label) {
    C <- cor(f$x); ij <- which(upper.tri(C), arr.ind = TRUE)
    term_map <- setNames(rep(NA_character_, ncol(f$x)), colnames(f$x))
    for (term in names(f$assign)) term_map[f$assign[[term]]] <- term
    data.frame(model = label, column1 = rownames(C)[ij[, 1]], column2 = colnames(C)[ij[, 2]],
               term1 = unname(term_map[ij[, 1]]), term2 = unname(term_map[ij[, 2]]),
               same_term = unname(term_map[ij[, 1]] == term_map[ij[, 2]]),
               correlation = C[ij], row.names = NULL)
  }
  pairs <- rbind(pair_rows(m2, "M2"), pair_rows(m3, "M3"))
  pairs <- pairs[order(-abs(pairs$correlation)), ]
  menopause_mismatch <- sum((d$menopause == "Post") != (d$age >= 50))
  menopause_tab <- as.data.frame(table(age_band = ifelse(d$age >= 50, ">=50", "<50"),
                                      inferred_menopause = d$menopause))
  # 임계값으로 만든 파생 정보와 완전 선형종속을 구분한다.
  Xa <- cbind(age = d$age, post = as.integer(d$menopause == "Post"))
  redundancy <- data.frame(
    variable = c("Inferred Menopausal State", "Nottingham prognostic index", "Tumor Stage"),
    common_n = nrow(d),
    nonmissing = c(sum(!is.na(d$menopause)), sum(!is.na(d[["Nottingham prognostic index"]])),
                   sum(!is.na(d[["Tumor Stage"]]))),
    additional_check = c(paste0("age>=50 mismatch=", menopause_mismatch,
                                "; centered age/post rank=", qr(scale(Xa))$rank),
                         "composite includes tumor size, grade and nodal status; not reconstructed",
                         "composite stage overlaps nodal information; not reconstructed"),
    decision = c("retain age; omit age-derived menopause from M2",
                 "omit composite NPI; retain its planned components",
                 "omit composite stage; preserve same complete-case sample"))

  # 적합 전 4×2 칸별 인원·사망을 확인한다. 빈 칸/사건 0이면 강행하지 않는다.
  cells <- do.call(rbind, lapply(levels(d$er), function(e) do.call(rbind, lapply(levels(d$node_group), function(g) {
    dd <- d[d$er == e & d$node_group == g, ]
    data.frame(er = e, node_group = g, patients = nrow(dd), deaths = sum(dd$event),
               censored = sum(dd$event == 0))
  }))))
  write_table(cells, "er_cells")
  if (any(cells$patients == 0 | cells$deaths == 0)) {
    stop("림프절×ER 빈 칸 또는 사망 0: 상호작용을 보류하고 er_cells.csv를 확인하세요.")
  }
  fit <- function(formula, dd = d) withCallingHandlers(
    coxph(formula, data = dd, ties = "efron", na.action = na.fail, singular.ok = FALSE,
          model = TRUE, x = TRUE, y = TRUE),
    warning = function(w) stop("Cox 적합 경고: ", conditionMessage(w), call. = FALSE))
  form_int <- Surv(time_months, event) ~ node_group + age + size_mm + grade + er + pr + her2 + node_group:er
  mi <- fit(form_int)
  stopifnot(identical(rownames(mi$model), d$patient_id), mi$n == 1815L, mi$nevent == 1041L,
            all(is.finite(coef(mi))), all(is.finite(vcov(mi))))
  lr_compare <- function(reduced, full, label, expected_df) {
    stopifnot(identical(rownames(reduced$model), rownames(full$model)))
    stat <- 2*(tail(full$loglik, 1)-tail(reduced$loglik, 1))
    df <- length(coef(full))-length(coef(reduced))
    a <- anova(reduced, full, test = "Chisq")
    stopifnot(df == expected_df, stat >= -1e-7,
              isTRUE(all.equal(as.numeric(a$Chisq[2]), as.numeric(stat), tolerance = 1e-8)))
    data.frame(test = label, LR = max(stat, 0), df = df,
               p_value = pchisq(max(stat, 0), df, lower.tail = FALSE))
  }
  int_test <- lr_compare(m2, mi, "ER_interaction_3df", 3L)
  no_nodes <- fit(Surv(time_months, event) ~ age + size_mm + grade + er + pr + her2)
  node_tests <- rbind(lr_compare(no_nodes, m2, "M2_node_joint_3df", 3L),
                       lr_compare(no_nodes, mi, "interaction_model_all_node_terms_6df", 6L))

  # ER별 림프절 HR: model.matrix의 예측 차이로 주효과+상호작용을 함께 반영한다.
  prediction_matrix <- function(model, nd) {
    # 복사된 factor의 기존 contrasts 속성을 제거하고 적합 모형의 수준·코딩을 명시한다.
    for (v in names(model$xlevels)) nd[[v]] <- factor(as.character(nd[[v]]), levels = model$xlevels[[v]])
    model.matrix(delete.response(terms(model)), nd,
                 contrasts.arg = model$contrasts, xlev = model$xlevels)
  }
  contrast_row <- function(model, er_value, group) {
    nd <- d[rep(1, 2), , drop = FALSE]
    nd$node_group <- factor(c("0", group), levels = levels(d$node_group))
    nd$er <- factor(rep(er_value, 2), levels = levels(d$er))
    X <- prediction_matrix(model, nd)
    a <- X[2, names(coef(model))]-X[1, names(coef(model))]
    est <- sum(a*coef(model)); se <- sqrt(drop(t(a)%*%vcov(model)%*%a))
    c(log_HR = est, se = se, HR = exp(est), lower95 = exp(est-qnorm(.975)*se),
      upper95 = exp(est+qnorm(.975)*se), p_value = 2*pnorm(-abs(est/se)))
  }
  er_hr <- do.call(rbind, lapply(levels(d$er), function(e) do.call(rbind, lapply(levels(d$node_group)[-1], function(g) {
    v <- contrast_row(mi, e, g)
    data.frame(er = e, group = g, reference = "0", as.list(v), row.names = NULL)
  }))))
  # 각 ER 하위집단에서 동일 모형을 적합해 p값의 유무를 비교하는 방식은 사용하지 않는다.
  # ER 기준군을 바꾼 동등한 모형과 예측 대비를 대조한다(가설의 기준군 불변성).
  dr <- d
  dr$er <- relevel(dr$er, "Positive")
  contrasts(dr$er) <- contr.treatment(levels(dr$er), base = 1)
  mr <- fit(form_int, dr)
  stopifnot(abs(tail(mr$loglik, 1)-tail(mi$loglik, 1)) < 1e-7)
  # contrast_row가 모형별 factor levels를 명시할 수 있게 기준군 변경 검산은 직접 만든다.
  for (e in levels(dr$er)) for (g in levels(dr$node_group)[-1]) {
    nd <- dr[rep(1, 2), ]; nd$node_group <- factor(c("0", g), levels = levels(dr$node_group))
    nd$er <- factor(rep(e, 2), levels = levels(dr$er))
    X <- prediction_matrix(mr, nd)
    a <- X[2, names(coef(mr))]-X[1, names(coef(mr))]
    row <- er_hr[er_hr$er == e & er_hr$group == g, ]
    stopifnot(abs(sum(a*coef(mr))-row$log_HR) < 1e-7,
              abs(sqrt(drop(t(a)%*%vcov(mr)%*%a))-row$se) < 1e-7)
  }
  ph <- cox.zph(mi, transform = "km", terms = TRUE, singledf = FALSE)$table
  ph <- data.frame(variable = rownames(ph), chisq = ph[, "chisq"], df = ph[, "df"],
                    p_value = ph[, "p"], row.names = NULL)
  all_tests <- do.call(rbind, lapply(list(M2 = m2, M3 = m3, M_ER = mi), function(f) {
    z <- summary(f)
    do.call(rbind, lapply(c("logtest", "waldtest", "sctest"), function(kind) {
      v <- z[[kind]]
      data.frame(test = c(logtest = "LR", waldtest = "Wald", sctest = "Score")[[kind]],
                 statistic = unname(v[1]), df = unname(v[2]), p_value = unname(v[3]))
    }))
  }))
  all_tests$model <- rep(c("M2", "M3", "M_ER"), each = 3); rownames(all_tests) <- NULL
  write_table(gvif, "gvif")
  write_table(design, "design_rank")
  write_table(pairs, "design_correlations")
  write_table(redundancy, "redundancy")
  write_table(menopause_tab, "menopause_age50")
  write_table(int_test, "er_interaction_LR")
  write_table(er_hr, "er_specific_node_hr")
  write_table(node_tests, "node_joint_tests")
  write_table(ph, "er_model_PH")
  write_table(all_tests, "overall_tests")
  write_table(data.frame(model = "M_ER", formula = paste(deparse(form_int), collapse = " "),
                         role = "preplanned exploratory interaction; no chemo/cohort added"), "interaction_model")
  checks <- data.frame(check = c("patients", "deaths", "censored", "same_ids", "age50_mismatch",
                                 "M2_full_rank", "M3_full_rank", "interaction_full_rank", "ER_reference_invariance"),
                       value = c(nrow(d), sum(d$event), sum(d$event == 0), 1, menopause_mismatch,
                                 1, 1, qr(mi$x)$rank == ncol(mi$x), 1))
  stopifnot(all(checks$value[c(4, 6:9)] == 1))
  write_table(checks, "checks")
  capture.output(sessionInfo(), file = file.path(out, "sessionInfo.txt"))
  invisible(list(data = d, interaction = mi, gvif = gvif, design = design, pairs = pairs,
                 cells = cells, int_test = int_test, er_hr = er_hr, ph = ph,
                 redundancy = redundancy, overall = all_tests, node_tests = node_tests))
}

joeun_remaining <- run_joeun_remaining(analysis_common, joeun_cox)
print(joeun_remaining$gvif, row.names = FALSE)
print(joeun_remaining$int_test, row.names = FALSE)
print(joeun_remaining$er_hr, row.names = FALSE)
print(joeun_remaining$redundancy, row.names = FALSE)
cat("PASS: same 1815 patients, full-rank designs, 3df interaction LR and ER reference-invariant HR/CI\n")
