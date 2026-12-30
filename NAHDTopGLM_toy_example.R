# Run after installation: Rscript toy_example.R
library(NAHDTopGLM)

selection <- function(fit,d) {
  chosen <- fit$selected
  data.frame(converged=fit$converged,status=fit$status,selected=length(chosen),
    true_positive=sum(chosen %in% c(d$strong,d$hidden)),
    hidden_sensitivity=mean(d$hidden %in% chosen),
    false_discovery=if(length(chosen)) mean(chosen %in% d$null) else 0,
    stationarity=fit$stationarity)
}

for (family in c("binomial","poisson")) {
  cat("\n---",family,"---\n")
  d <- simulate_hdtopglm(n=400,p=35,family=family,seed=42)
  set.seed(83)
  train <- sample(seq_len(nrow(d$x)),300)
  test <- setdiff(seq_len(nrow(d$x)),train)
  X <- d$x[train,,drop=FALSE]; y <- d$y[train]
  Xt <- d$x[test,,drop=FALSE]; yt <- d$y[test]
  # Same lambda for illustrative ablation, same small latent ridge for fairness.
  # For scientific benchmarking tune each model separately using inner CV.
  common <- list(x=X,y=y,graph=d$graph,family=family,lambda_fraction=0.12,
                 delta=0.005,tol=1e-4,inner_tol=1e-5,max_outer=150L,
                 max_inner=100L,max_wls=2500L)
  fixed <- do.call(hdtopglm,common)
  adaptive <- do.call(na_hdtopglm,c(common,list(alpha=0,tau=0.4)))
  network <- do.call(na_hdtopglm,c(common,list(alpha=0.7,tau=0.4)))
  fits <- list(HDTopGLM=fixed,Adaptive=adaptive,NA_HDTopGLM=network)
  report <- do.call(rbind,lapply(fits, function(f) {
    z <- selection(f,d)
    eta <- predict(f,Xt,type="link")
    z$test_deviance <- if(family=="binomial")
      mean(2*(pmax(eta,0)-yt*eta+log1p(exp(-abs(eta))))) else {
        mu <- exp(eta);mean(2*(ifelse(yt>0,yt*log(pmax(yt,1)/mu),0)-yt+mu))
      }
    z
  }))
  print(report)
  cat("Strong:",d$strong,"\nHidden:",d$hidden,"\n")
  print(data.frame(truth=d$beta,estimate=coef(network)[-1],
                   marginal=d$marginal,selected=names(d$beta)%in%network$selected))
  print(tail(network$history))
  # Optional tuning (can take longer); use independent test set after CV:
  # tuned <- cv_na_hdtopglm(X,y,d$graph,family=family,
  #   lambda_fractions=c(.5,.2,.1),alpha=c(0,.7),tau=c(.4,Inf),
  #   nfolds=3,delta=.005,tol=1e-4,inner_tol=1e-5)
  # print(tuned); predict(tuned,Xt)
  if (!all(vapply(fits,function(f)f$converged,logical(1))))
    warning("At least one illustrative fit did not satisfy convergence; inspect its history.")
}
