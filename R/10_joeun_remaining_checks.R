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

# 리뷰 후 추가한 탐색적 민감도: 기존 PR #13의 60개월 경계만 사용한다.
# 동일 환자의 관측구간을 분할하며, 새 환자/독립 사건으로 세지 않는다.
er_time_sensitivity <- function(d, fit, lr_compare) {
  keep <- c("patient_id", "time_months", "event", "node_group", "age", "size_mm",
            "grade", "er", "pr", "her2")
  s <- survSplit(Surv(time_months, event) ~ ., data = d[keep], cut = 60,
                 start = "tstart", end = "time_months", episode = "period")
  stopifnot(identical(sort(unique(s$patient_id)), sort(d$patient_id)),
            sum(s$event) == sum(d$event), all(s$tstart < s$time_months))
  for (v in c("node_group", "grade", "er", "pr", "her2"))
    contrasts(s[[v]]) <- contr.treatment(levels(s[[v]]), base = 1)
  X <- model.matrix(~ node_group + age + size_mm + grade + er + pr + her2, s)[, -1, drop = FALSE]
  late_names <- paste0("late", seq_len(ncol(X)))
  for (j in seq_len(ncol(X))) s[[late_names[j]]] <- X[, j] * (s$period == 2)
  stopifnot(ncol(X) == 10L, identical(colnames(X)[1:3],
            c("node_group1-3", "node_group4-9", "node_group10+")))
  er_j <- match("erPositive", colnames(X)); stopifnot(!is.na(er_j))
  extra <- list(constant_split = character(), node_60 = late_names[1:3],
                node_er_60 = late_names[c(1:3, er_j)], all_60 = late_names)
  make_form <- function(add, interaction = FALSE) reformulate(
    c("node_group", "age", "size_mm", "grade", "er", "pr", "her2", add,
      if (interaction) "node_group:er", "strata(period)"),
    "Surv(tstart, time_months, event)")
  bases <- lapply(extra, function(add) fit(make_form(add), s))
  ints <- lapply(extra, function(add) fit(make_form(add, TRUE), s))
  for (m in c(bases, ints)) stopifnot(m$nevent == 1041L,
    all(is.finite(coef(m))), all(is.finite(vcov(m))), qr(m$x)$rank == ncol(m$x))
  tests <- do.call(rbind, lapply(names(extra), function(n) {
    z <- lr_compare(bases[[n]], ints[[n]], paste0(n, "_ER_interaction_3df"), 3L)
    data.frame(base_model = n, test_type = "node_ER_interaction", z)
  }))
  er_test <- lr_compare(bases$node_60, bases$node_er_60, "ER_time_change_given_node_1df", 1L)
  tests <- rbind(tests, data.frame(base_model = "node_er_60", test_type = "ER_time_change", er_test))
  # 기본 node_er_60 모형의 ER HR: 각 구간에서 양성 대 음성. 상호작용 모형의 HR과 구분한다.
  hr_contrast <- function(m, a) {
    est <- sum(a * coef(m)); se <- sqrt(drop(t(a) %*% vcov(m) %*% a))
    c(log_HR = est, se = se, HR = exp(est), lower95 = exp(est-qnorm(.975)*se),
      upper95 = exp(est+qnorm(.975)*se))
  }
  er_hr <- do.call(rbind, lapply(1:2, function(k) {
    m <- bases$node_er_60; a <- setNames(rep(0, length(coef(m))), names(coef(m)))
    a["erPositive"] <- 1
    if (k == 2) a[late_names[er_j]] <- 1
    data.frame(model = "node_er_60_without_interaction", interval = c("(0,60]", "(60,max]")[k],
               comparison = "ER Positive vs Negative", as.list(hr_contrast(m, a)))
  }))
  node_hr <- do.call(rbind, lapply(1:2, function(k) do.call(rbind, lapply(levels(d$er), function(e)
    do.call(rbind, lapply(1:3, function(j) {
      m <- ints$node_er_60; a <- setNames(rep(0, length(coef(m))), names(coef(m)))
      nm <- colnames(X)[j]; a[nm] <- 1
      if (k == 2) a[late_names[j]] <- 1
      if (e == "Positive") a[paste0(nm, ":erPositive")] <- 1
      data.frame(model = "node_er_60_with_interaction", interval = c("(0,60]", "(60,max]")[k],
                 er = e, group = levels(d$node_group)[j+1], reference = "0", as.list(hr_contrast(m, a)))
    }))))))
  counts <- do.call(rbind, lapply(1:2, function(k) do.call(rbind, lapply(levels(d$er), function(e)
    do.call(rbind, lapply(levels(d$node_group), function(g) {
      z <- s[s$period == k & s$er == e & s$node_group == g, ]
      data.frame(interval = c("(0,60]", "(60,max]")[k], er = e, group = g,
                 patients_contributing = length(unique(z$patient_id)), deaths = sum(z$event),
                 person_months = sum(z$time_months-z$tstart))
    }))))))
  specs <- do.call(rbind, lapply(names(extra), function(n) do.call(rbind, lapply(c(FALSE, TRUE), function(i) {
    m <- if (i) ints[[n]] else bases[[n]]
    data.frame(base_model = n, interaction = i, patients = length(unique(s$patient_id)),
               split_rows = nrow(s), events = m$nevent, cut_months = 60,
               formula = paste(deparse(formula(m)), collapse = " "),
               partial_loglik = tail(m$loglik, 1), coefficients = length(coef(m)))
  }))))
  list(bases = bases, interactions = ints, split_data = s, tests = tests, er_hr = er_hr,
       node_hr = node_hr, counts = counts, specs = specs)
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
  same_ids <- identical(rownames(m2$model), d$patient_id) &&
    identical(rownames(m3$model), d$patient_id)
  stopifnot(same_ids, identical(rownames(m2$model), d$patient_id),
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

  time_sens <- er_time_sensitivity(d, fit, lr_compare)
  stopifnot(abs(tail(time_sens$bases$constant_split$loglik, 1)-tail(m2$loglik, 1)) < 1e-7,
    abs(time_sens$tests$LR[1]-int_test$LR) < 1e-7)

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
  reference_errors <- numeric()
  for (e in levels(dr$er)) for (g in levels(dr$node_group)[-1]) {
    nd <- dr[rep(1, 2), ]; nd$node_group <- factor(c("0", g), levels = levels(dr$node_group))
    nd$er <- factor(rep(e, 2), levels = levels(dr$er))
    X <- prediction_matrix(mr, nd)
    a <- X[2, names(coef(mr))]-X[1, names(coef(mr))]
    row <- er_hr[er_hr$er == e & er_hr$group == g, ]
    reference_errors <- c(reference_errors, abs(sum(a*coef(mr))-row$log_HR),
      abs(sqrt(drop(t(a)%*%vcov(mr)%*%a))-row$se))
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
  write_table(time_sens$tests, "er_time_sensitivity_LR")
  write_table(time_sens$er_hr, "er_hr_by_interval")
  write_table(time_sens$node_hr, "er_node_hr_by_interval")
  write_table(time_sens$counts, "er_interval_counts")
  write_table(time_sens$specs, "er_time_model_specs")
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
                       value = c(nrow(d), sum(d$event), sum(d$event == 0), same_ids, menopause_mismatch,
                                 design$centered_rank[design$model == "M2"] == design$columns[design$model == "M2"],
                                 design$centered_rank[design$model == "M3"] == design$columns[design$model == "M3"],
                                 qr(mi$x)$rank == ncol(mi$x), all(reference_errors < 1e-7)))
  stopifnot(all(checks$value[c(4, 6:9)] == 1))
  write_table(checks, "checks")
  capture.output(sessionInfo(), file = file.path(out, "sessionInfo.txt"))
  invisible(list(data = d, interaction = mi, gvif = gvif, design = design, pairs = pairs,
                 cells = cells, int_test = int_test, er_hr = er_hr, ph = ph,
                 redundancy = redundancy, overall = all_tests, node_tests = node_tests,
                 time_sensitivity = time_sens, checks = checks))
}

joeun_remaining <- run_joeun_remaining(analysis_common, joeun_cox)
print(joeun_remaining$gvif, row.names = FALSE)
print(joeun_remaining$int_test, row.names = FALSE)
print(joeun_remaining$er_hr, row.names = FALSE)
print(joeun_remaining$redundancy, row.names = FALSE)
cat("PASS: same 1815 patients, full-rank designs, 3df interaction LR and ER reference-invariant HR/CI\n")
