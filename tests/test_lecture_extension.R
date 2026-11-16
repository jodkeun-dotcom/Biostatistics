# 수정 수업자료 보완 분석의 수치 검산. 결과의 유의 여부를 통과 조건으로 쓰지 않는다.
source("R/11_lecture_parametric_extension.R")
r <- lecture_extension
d <- r$data

# 일반적인 분포함수로 검산: 사건은 밀도, 중도절단은 생존확률에 기여한다.
for (n in lecture_dists) {
  f <- r$fits[[n]]; lp <- drop(f$x %*% coef(f)); t <- d$time_months
  if (n == "exponential") {
    logf <- dexp(t, rate=exp(-lp), log=TRUE); logS <- pexp(t, rate=exp(-lp), lower.tail=FALSE, log.p=TRUE)
  } else if (n == "weibull") {
    logf <- dweibull(t, shape=1/f$scale, scale=exp(lp), log=TRUE)
    logS <- pweibull(t, shape=1/f$scale, scale=exp(lp), lower.tail=FALSE, log.p=TRUE)
  } else if (n == "lognormal") {
    logf <- dlnorm(t,meanlog=lp,sdlog=f$scale,log=TRUE)
    logS <- plnorm(t,meanlog=lp,sdlog=f$scale,lower.tail=FALSE,log.p=TRUE)
  } else {
    logf <- dlogis(log(t),location=lp,scale=f$scale,log=TRUE)-log(t)
    logS <- plogis(log(t),location=lp,scale=f$scale,lower.tail=FALSE,log.p=TRUE)
  }
  manual <- sum(ifelse(d$event == 1L,logf,logS))
  stopifnot(abs(manual-as.numeric(logLik(f))) < 1e-7,
    abs(AIC(f)-(-2*manual+2*attr(logLik(f),"df"))) < 1e-7)
  # 닫힌식 분위수·확률과 predict 일치. 같은 조건에서 분위수 비는 exp(beta)로 일정하다.
  nd <- r$profile
  for (v in c("node_group","grade","er","pr","her2"))
    nd[[v]] <- factor(as.character(nd[[v]]),levels=levels(d[[v]]))
  lp0 <- as.numeric(predict(f,newdata=nd,type="lp"))
  for (p in c(.25,.5,.75)) {
    q <- switch(n,exponential=qexp(p,rate=exp(-lp0)),
      weibull=qweibull(p,shape=1/f$scale,scale=exp(lp0)),
      lognormal=qlnorm(p,meanlog=lp0,sdlog=f$scale),
      loglogistic=exp(qlogis(p,location=lp0,scale=f$scale)))
    stopifnot(isTRUE(all.equal(unname(q),unname(predict(f,newdata=nd,type="quantile",p=p)),tolerance=1e-8)),
      max(abs(psurvreg(q,lp0,f$scale,n)-p)) < 1e-10,
      max(abs(q[-1]/q[1]-exp(coef(f)[paste0("node_group",lecture_groups[-1])]))) < 1e-8)
  }
  # 같은 분포 내의 림프절 제거 비교만 3df LR로 검정한다.
  reduced <- lecture_fit(update(lecture_full,. ~ . - node_group),d,n)
  at <- anova(reduced,f)
  row <- r$tests[r$tests$model==n & r$tests$test=="node_joint",]
  stopifnot(row$df==3L,abs(at$Deviance[2]-row$LR)<1e-7)
}
# 리뷰 후 추가한 집단별 scale: 중도절단 우도와 anova 및 추가 자유도 독립 검산.
for (n in names(r$scale_fits)) {
  f <- r$scale_fits[[n]]; lp <- drop(f$x %*% coef(f)); t <- d$time_months
  sig <- unname(f$scale[as.character(d$node_group)])
  stopifnot(all(is.finite(sig)),all(sig>0))
  if (n=="weibull") {
    logf <- dweibull(t,shape=1/sig,scale=exp(lp),log=TRUE)
    logS <- pweibull(t,shape=1/sig,scale=exp(lp),lower.tail=FALSE,log.p=TRUE)
  } else if (n=="lognormal") {
    logf <- dlnorm(t,meanlog=lp,sdlog=sig,log=TRUE)
    logS <- plnorm(t,meanlog=lp,sdlog=sig,lower.tail=FALSE,log.p=TRUE)
  } else {
    logf <- dlogis(log(t),location=lp,scale=sig,log=TRUE)-log(t)
    logS <- plogis(log(t),location=lp,scale=sig,lower.tail=FALSE,log.p=TRUE)
  }
  z <- r$scale_sensitivity[r$scale_sensitivity$model==n,]
  at <- anova(r$fits[[n]],f)
  stopifnot(abs(sum(ifelse(d$event==1L,logf,logS))-as.numeric(logLik(f)))<1e-7,
    z$df==3L,abs(at$Deviance[2]-z$LR)<1e-7,
    attr(logLik(f),"df")-attr(logLik(r$fits[[n]]),"df")==3L)
}
stopifnot(nrow(r$ratios)==12L,nrow(r$predictions)==48L,
  all(r$predictions$lower95 <= r$predictions$estimate,na.rm=TRUE),
  all(r$predictions$upper95 >= r$predictions$estimate,na.rm=TRUE),
  sum(r$support$patients)==1815L,sum(r$support$deaths)==1041L,
  all(r$support$event_times==r$support$retained_points+r$support$omitted_nonfinite_transform))
old <- options(contrasts=c("contr.sum","contr.poly"))
alt <- tryCatch(run_lecture_extension(analysis_common[rev(seq_len(nrow(analysis_common))),],
  tempfile("lecture-order-"),make_plots=FALSE),finally=options(old))
for(n in names(r$scale_fits)) stopifnot(isTRUE(all.equal(r$scale_fits[[n]]$scale,alt$scale_fits[[n]]$scale,tolerance=1e-8)))
stopifnot(isTRUE(all.equal(r$scale_sensitivity$LR,alt$scale_sensitivity$LR,tolerance=1e-8)))
for(n in lecture_dists) stopifnot(isTRUE(all.equal(coef(r$fits[[n]]),coef(alt$fits[[n]]),tolerance=1e-8)))
stopifnot(isTRUE(all.equal(r$predictions$estimate,alt$predictions$estimate,tolerance=1e-8)),
  isTRUE(all.equal(r$predictions$lower95,alt$predictions$lower95,tolerance=1e-8)))
for (v in c("time_months","event")) {
  bad <- analysis_common; bad[[v]][1] <- if(v=="event") NA_integer_ else 0
  stopifnot(inherits(try(run_lecture_extension(bad,tempfile(),FALSE),silent=TRUE),"try-error"))
}
for(p in list.files("results/lecture_update",pattern="[.]csv$",full.names=TRUE))
  stopifnot(!any(readBin(p,"raw",file.info(p)$size)==as.raw(13)))
cat("PASS: independent censored likelihood/AIC, quantiles/time ratios, nested LR, row/contrast invariance, input rejection, group-scale likelihood/LR/invariance, LF\n")
