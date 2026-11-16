# 수정 수업자료(175쪽) 80~104쪽 반영. 결과 확인 후 추가한 탐색적 분석.
# 기존 Cox 주 분석·전처리·60개월 경계는 변경하지 않는다.
# 실행: 저장소 최상위에서 Rscript R/11_lecture_parametric_extension.R
suppressPackageStartupMessages(library(survival))
source("R/04_prepare_common.R")

lecture_dists <- c("exponential", "weibull", "lognormal", "loglogistic")
lecture_groups <- c("0", "1-3", "4-9", "10+")
lecture_full <- Surv(time_months, event) ~ node_group + age + size_mm + grade + er + pr + her2
lecture_fit <- function(form, d, dist) withCallingHandlers(
  survreg(form, data = d, dist = dist, na.action = na.fail, model = TRUE, x = TRUE, y = TRUE),
  warning = function(w) stop("survreg warning: ", conditionMessage(w), call. = FALSE))

run_lecture_extension <- function(data, output_dir = ".", make_plots = TRUE) {
  vars <- c("patient_id", "time_months", "event", "node_group", "age", "size_mm", "grade", "er", "pr", "her2")
  stopifnot(all(vars %in% names(data)), nrow(data) == 1815L,
    !anyDuplicated(data$patient_id), all(complete.cases(data[vars])),
    all(is.finite(data$time_months) & data$time_months > 0),
    all(data$event %in% 0:1), sum(data$event) == 1041L,
    identical(levels(data$node_group), lecture_groups), !is.ordered(data$node_group))
  d <- data[vars]; rownames(d) <- d$patient_id
  for (v in c("node_group", "grade", "er", "pr", "her2")) {
    d[[v]] <- factor(as.character(d[[v]]), levels = levels(data[[v]]))
    contrasts(d[[v]]) <- contr.treatment(levels(d[[v]]), base = 1)
  }
  out <- file.path(output_dir, "results", "lecture_update")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  save <- function(x, name) {
    con <- file(file.path(out, paste0(name, ".csv")), "wb"); on.exit(close(con))
    write.csv(x, con, row.names = FALSE, na = "", eol = "\n")
  }
  fits <- setNames(lapply(lecture_dists, function(z) lecture_fit(lecture_full, d, z)), lecture_dists)
  for (m in fits) stopifnot(identical(rownames(m$model), d$patient_id),
    all(is.finite(coef(m))), all(is.finite(vcov(m))), m$scale > 0,
    qr(m$x)$rank == ncol(m$x), identical(colnames(m$x), colnames(fits[[1]]$x)))
  comparison <- do.call(rbind, lapply(names(fits), function(n) {
    m <- fits[[n]]; ll <- logLik(m)
    data.frame(model = n, patients = nrow(d), deaths = sum(d$event),
      coefficients = length(coef(m)), likelihood_parameters = attr(ll, "df"),
      full_loglik = as.numeric(ll), AIC = AIC(m), scale = m$scale)
  }))
  comparison$delta_AIC <- comparison$AIC-min(comparison$AIC)
  comparison <- comparison[order(comparison$AIC), ]; rownames(comparison) <- NULL
  # 네 분포는 모두 AFT. 비중첩 분포끼리 LR 검정하지 않는다.
  tests <- do.call(rbind, lapply(names(fits), function(n) {
    f <- fits[[n]]
    reduced <- lecture_fit(update(lecture_full, . ~ . - node_group), d, n)
    null <- lecture_fit(Surv(time_months, event) ~ 1, d, n)
    do.call(rbind, lapply(list(node = reduced, overall = null), function(r) {
      lr <- 2*(as.numeric(logLik(f))-as.numeric(logLik(r)))
      df <- attr(logLik(f), "df")-attr(logLik(r), "df")
      stopifnot(identical(rownames(f$model), rownames(r$model)), lr >= -1e-7)
      data.frame(model = n, test = if (df == 3L) "node_joint" else "overall",
        LR = max(0, lr), df = df, p_value = pchisq(max(0, lr), df, lower.tail = FALSE))
    }))
  }))
  nested_lr <- 2*(as.numeric(logLik(fits$weibull))-as.numeric(logLik(fits$exponential)))
  tests <- rbind(tests, data.frame(model = "weibull_vs_exponential", test = "shape_equals_1",
    LR = nested_lr, df = 1L, p_value = pchisq(nested_lr, 1, lower.tail = FALSE)))
  node_terms <- paste0("node_group", lecture_groups[-1])
  ratios <- do.call(rbind, lapply(names(fits), function(n) {
    f <- fits[[n]]; b <- coef(f)[node_terms]; se <- sqrt(diag(vcov(f)))[node_terms]
    data.frame(model = n, group = lecture_groups[-1], reference = "0", beta_AFT = unname(b),
      se = unname(se), time_ratio = unname(exp(b)), lower95 = unname(exp(b-qnorm(.975)*se)),
      upper95 = unname(exp(b+qnorm(.975)*se)), wald_p = unname(2*pnorm(-abs(b/se))))
  }))

  # 리뷰 후 탐색적 민감도: 위치 모형은 유지하고 림프절 집단별 scale 4개만 허용한다.
  # Cox의 strata와 달리 survreg의 strata는 scale을 집단별로 추정한다.
  scale_fits <- setNames(lapply(c("weibull", "lognormal", "loglogistic"), function(n)
    lecture_fit(update(lecture_full, . ~ . + strata(node_group)), d, n)),
    c("weibull", "lognormal", "loglogistic"))
  scale_sensitivity <- do.call(rbind, lapply(names(scale_fits), function(n) {
    common <- fits[[n]]; varying <- scale_fits[[n]]
    lr <- 2*(as.numeric(logLik(varying))-as.numeric(logLik(common)))
    df <- attr(logLik(varying), "df")-attr(logLik(common), "df")
    stopifnot(identical(rownames(common$model), rownames(varying$model)),
      identical(colnames(common$x), colnames(varying$x)), length(varying$scale)==4L, identical(names(varying$scale),lecture_groups),
      all(is.finite(coef(varying))), all(is.finite(vcov(varying))), all(varying$scale>0),
      df==3L, lr>=-1e-7)
    # scale이 서로 다르면 exp(beta)를 모든 분위수의 공통 시간비로 보고하지 않는다.
    data.frame(model=n, patients=nrow(d), deaths=sum(d$event),
      common_loglik=as.numeric(logLik(common)), group_scale_loglik=as.numeric(logLik(varying)),
      common_AIC=AIC(common), group_scale_AIC=AIC(varying), LR=lr, df=df,
      nominal_p=pchisq(lr,df,lower.tail=FALSE),
      common_scale=common$scale, scale_0=unname(varying$scale[1]),
      scale_1_3=unname(varying$scale[2]), scale_4_9=unname(varying$scale[3]),
      scale_10plus=unname(varying$scale[4]))
  }))

  # PR #15와 같은 가상 프로필을 고정한다. 실제 환자나 평균 표준화가 아니다.
  profile <- d[rep(1, 4), ]; profile$node_group <- factor(lecture_groups, levels = lecture_groups)
  profile$age <- 62; profile$size_mm <- 23
  for (v in c("grade", "er", "pr", "her2"))
    profile[[v]] <- factor(rep(c(grade="2", er="Positive", pr="Positive", her2="Negative")[[v]], 4), levels=levels(d[[v]]))
  for (v in c("node_group", "grade", "er", "pr", "her2")) {
    profile[[v]] <- factor(as.character(profile[[v]]), levels=levels(d[[v]]))
    contrasts(profile[[v]]) <- contr.treatment(levels(profile[[v]]), base=1)
  }
  # 고정 시드의 계수·log(scale) 정규 근사 4000회. 원자료 bootstrap이 아니다.
  had_seed <- exists(".Random.seed", envir=.GlobalEnv, inherits=FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir=.GlobalEnv)
  on.exit(if (had_seed) assign(".Random.seed", old_seed, envir=.GlobalEnv) else
    if (exists(".Random.seed", envir=.GlobalEnv, inherits=FALSE)) rm(".Random.seed", envir=.GlobalEnv), add=TRUE)
  predictions <- do.call(rbind, lapply(names(fits), function(n) {
    set.seed(20261111) # 기존 PR #15의 와이블 구간 재현; 모형별 동시 구간은 아님
    f <- fits[[n]]; X <- model.matrix(delete.response(terms(lecture_full)), profile)
    stopifnot(identical(colnames(X), names(coef(f))))
    theta <- coef(f); estimated_scale <- n != "exponential"
    if (estimated_scale) theta <- c(theta, "Log(scale)"=log(f$scale))
    V <- vcov(f); stopifnot(length(theta) == nrow(V), identical(names(theta), colnames(V)))
    draws <- sweep(matrix(rnorm(4000*length(theta)), 4000) %*% chol(V), 2, theta, "+")
    lp <- drop(X %*% coef(f)); lp_sim <- draws[, seq_len(ncol(X)), drop=FALSE] %*% t(X)
    sc <- if (estimated_scale) exp(draws[, ncol(draws)]) else rep(1, 4000)
    do.call(rbind, lapply(seq_along(lecture_groups), function(i) {
      g <- lecture_groups[i]; last <- max(d$time_months[d$node_group == g])
      do.call(rbind, lapply(c(60,120,NA_real_), function(t) {
        med <- is.na(t)
        est <- if (med) qsurvreg(.5, lp[i], f$scale, n) else 1-psurvreg(t, lp[i], f$scale, n)
        sim <- if (med) qsurvreg(.5, lp_sim[, i], sc, n) else 1-psurvreg(t, lp_sim[, i], sc, n)
        ci <- quantile(sim, c(.025,.975), names=FALSE)
        inside <- if (med) est <= last else t <= last
        upper_inside <- !med || ci[2] <= last
        data.frame(model=n, group=g, quantity=if (med) "median_months" else paste0("S(",t,")"),
          estimate=if (inside) est else NA_real_, lower95=if (inside) ci[1] else NA_real_,
          upper95=if (inside && upper_inside) ci[2] else NA_real_, last_observed_month=last,
          note=if (!inside) "point estimate outside observed range" else if (!upper_inside)
            "median upper CI beyond observed range; not reported" else "")
      }))
    }))
  }))

  # 집단별 주변분포 QQ·변환도는 절편 모형을 사용한다. 보정모형의 타당성 검증과 구분한다.
  marginal <- list(); km_points <- list(); support <- list()
  for (g in lecture_groups) {
    z <- d[d$node_group == g, ]; k <- survfit(Surv(time_months,event) ~ 1, data=z)
    ss <- summary(k, censored=FALSE)
    ok <- ss$time > 0 & ss$surv > 0 & ss$surv < 1
    km_points[[g]] <- data.frame(time=ss$time[ok], survival=ss$surv[ok], n_risk=ss$n.risk[ok])
    marginal[[g]] <- setNames(lapply(lecture_dists, function(n)
      lecture_fit(Surv(time_months,event) ~ 1, z, n)), lecture_dists)
    support[[g]] <- data.frame(group=g, patients=nrow(z), deaths=sum(z$event),
      event_times=length(ok), omitted_nonfinite_transform=sum(!ok),
      retained_points=sum(ok), retained_n_risk_under10=sum(ss$n.risk[ok] < 10),
      last_observed_month=max(z$time_months))
  }
  marginal_params <- do.call(rbind, lapply(lecture_groups, function(g) do.call(rbind,
    lapply(lecture_dists, function(n) {
      f <- marginal[[g]][[n]]
      data.frame(group=g, model=n, mu=unname(coef(f)[1]), scale=f$scale,
        loglik=as.numeric(logLik(f)), AIC=AIC(f))
    }))))
  if (make_plots) {
    cols <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a")
    png(file.path(out,"marginal_qq.png"), width=1600,height=1300,res=140)
    tryCatch({
      par(mfrow=c(2,2),mar=c(4.5,4.5,3,1))
      for (n in lecture_dists) {
        yy <- lapply(lecture_groups, function(g) {
          f <- marginal[[g]][[n]]; q <- km_points[[g]]
          log(qsurvreg(1-q$survival, coef(f)[1], f$scale, n))
        })
        xx <- lapply(km_points,function(q) log(q$time))
        lim <- range(unlist(xx),unlist(yy))
        plot(NA,xlim=lim,ylim=lim,xlab="log observed event time (months)",
          ylab="log fitted quantile at 1 - KM S(t)",main=paste(n,"marginal Q-Q"))
        abline(0,1,lty=2,col="grey40")
        for (i in 1:4) points(xx[[i]],yy[[i]],col=cols[i],pch=ifelse(km_points[[i]]$n_risk<10,1,16),cex=.45)
        legend("topleft",c(paste("nodes",lecture_groups),"open: n.risk < 10"),
          col=c(cols,"black"),pch=c(rep(16,4),1),bty="n",cex=.8)
      }
    },finally=dev.off())
    png(file.path(out,"marginal_logit_probit.png"),width=1600,height=850,res=140)
    tryCatch({
      par(mfrow=c(1,2),mar=c(4.5,4.5,3,1))
      for (n in c("loglogistic","lognormal")) {
        yy <- lapply(km_points, function(q) if(n=="loglogistic") qlogis(1-q$survival) else qnorm(1-q$survival))
        plot(NA,xlim=range(log(d$time_months)),ylim=range(unlist(yy)),xlab="log time (months)",
          ylab=if(n=="loglogistic") "log((1 - S(t))/S(t))" else "qnorm(1 - S(t))",
          main=paste(n,"marginal check"))
        for(i in 1:4) {
          q <- km_points[[i]]; f <- marginal[[i]][[n]]
          lines(log(q$time),yy[[i]],col=cols[i],lwd=1.5)
          abline(a=-coef(f)[1]/f$scale,b=1/f$scale,col=cols[i],lty=2)
        }
        legend("topleft",c(paste("nodes",lecture_groups),"dashed: fitted reference"),
          col=c(cols,"black"),lty=c(rep(1,4),2),bty="n",cex=.8)
      }
    },finally=dev.off())
  }
  save(scale_sensitivity,"scale_sensitivity"); save(comparison,"model_comparison"); save(tests,"LR_tests"); save(ratios,"node_time_ratios")
  save(predictions,"profile_predictions")
  save(profile[c("node_group","age","size_mm","grade","er","pr","her2")],"profile")
  save(do.call(rbind,support),"diagnostic_support"); save(marginal_params,"marginal_parameters")
  capture.output(sessionInfo(),file=file.path(out,"sessionInfo.txt"))
  list(data=d,fits=fits,comparison=comparison,tests=tests,ratios=ratios,
       predictions=predictions,profile=profile,marginal=marginal,support=do.call(rbind,support),
       scale_fits=scale_fits,scale_sensitivity=scale_sensitivity)
}
lecture_extension <- run_lecture_extension(analysis_common)
print(lecture_extension$comparison,row.names=FALSE)
print(lecture_extension$ratios,row.names=FALSE)
cat("PASS: same 1815 patients; four AFT distributions; exploratory lecture extension\n")
