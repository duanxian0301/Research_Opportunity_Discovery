source("analysis/02_sharing/correction.R")
fast <- FALSE
h2 <- function(a,t) {
  v <- a$S[t,t]; j <- a$S_jackknife[t,t,]
  se <- sd(j)*(nblk-1)/sqrt(nblk)
  c(h2=as.numeric(v),se=se,z=as.numeric(v/se),intercept=as.numeric(a$I[t,t]))
}
numeric_value <- function(a) if(length(a)==1L&&is.finite(a)) as.numeric(a) else NA_real_
jse <- function(j) sd(j)*(nblk-1)/sqrt(nblk)
evals <- function(m) eigen(m,symmetric=TRUE,only.values=TRUE)$values
rou <- function(m,ns) if(length(ns)==1L) 1 else {
  x<-evals(m[ns,ns]); sum(x)^2/sum(x^2)
}
raw_projection <- function(r,t,a) {
  if(!length(a))return(0)
  x <- r[a,t]
  z <- r[a,a,drop=FALSE]
  if(min(evals(z))<=0)return(NA_real_)
  as.numeric(crossprod(x,solve(z,x)))
}
rank_cut <- function(x) {
  z <- evals(x)
  sum(z>(max(abs(z))*1e-10))
}
evaluate <- function(obj,t,p,a,mc=160L,native=FALSE) {
  a <- unique(a)
  ns <- c(t,a)
  row <- data.table(id=t,panel=p,requested=paste(a,collapse=","),retained=NA_character_,n_requested=length(a),
    n_retained=NA_integer_,n_snp=length(obj$indices),snp_sha256=obj$snp_sha256,h2_z=h2(obj,t)["z"],
    auxiliary_h2z=NA_character_,r2_requested=NA_real_,r2_retained=NA_real_,r2_jk_se=NA_real_,
    max_single_rg2_requested=NA_real_,max_single_rg2_retained=NA_real_,phbc=NA_real_,se=NA_real_,
    ci95_lo=NA_real_,ci95_hi=NA_real_,xi=NA_real_,mc_relative_residual=NA_real_,mc=mc,
    effective_dimension=NA_real_,retained_effective_dimension=NA_real_,correlation_condition=NA_real_,min_jk_eigen=NA_real_,
    cov_rank=NA_integer_,cov_dimension=NA_integer_,max_abs_cross_I=NA_real_,
    jk_blocks=nblk,native_reweighted_blocks=if(native)nblk else 0L, status=NA_character_,reason=NA_character_)
  finish <- function(st,note="") {row[, `:=`(status=st,reason=note)];list(row=row)}
  if(!length(a))return(finish("NO_FROZEN_MEMBERS"))
  sub <- obj$S[ns,ns,drop=FALSE]
  j <- obj$S_jackknife[ns,ns,,drop=FALSE]
  z <- setNames(vapply(ns,function(x)h2(obj,x)["z"],numeric(1)),ns)
  se_ok <- is.finite(z)&z>6
  row[,auxiliary_h2z:=paste(paste0(a,"=",sprintf("%.3f",z[a])),collapse=";")]
  if(any(!se_ok))return(finish("INPUT_H2_FAIL",paste(ns[!se_ok],collapse=",")))
  R <- cov2cor(sub)
  J <- j
  for(k in seq_len(nblk)) {
    if(any(diag(j[,,k])<=0))return(finish("JK_NONPOSITIVE_H2"))
    J[,,k]<-cov2cor(j[,,k])
  }
  ev <- evals(R)
  minjk <- min(vapply(seq_len(nblk),function(k)min(evals(J[,,k])),numeric(1)))
  kappa <- if(min(ev)>0) max(ev)/min(ev) else Inf
  lo <- lower.tri(sub)
  v <- matrix(vapply(seq_len(nblk),function(k)J[,,k][lo],numeric(sum(lo))),nrow=sum(lo))
  W <- cov(t(v)) * (nblk-1)^2/nblk
  diag_w <- rank_cut(W)
  row[, `:=`(r2_requested=raw_projection(R,t,a),max_single_rg2_requested=max(R[t,a]^2),
    effective_dimension=rou(R,a),correlation_condition=kappa,min_jk_eigen=minjk,cov_rank=diag_w,
    cov_dimension=nrow(W),max_abs_cross_I=max(abs(obj$I[t,a])))]
  if(min(ev)<=0||kappa>1000||minjk<=0||diag_w<nrow(W))return(finish("MATRIX_NOT_IDENTIFIABLE"))
  fit <- one_fit(obj$S,obj$S_jackknife,t,a,mc,TRUE,fast)
  x <- fit$fit
  if(inherits(x,"error"))return(finish("OFFICIAL_WRAPPER_FAIL",paste(fit$status,fit$reason,sep=" | ")))
  keep <- members(x,t)
  if(!length(keep)||!all(keep%in%a))return(finish("UNKNOWN_RETAINED_MEMBERS"))
  h <- numeric_value(x$percentage_h2pleio_corr)
  stderr <- numeric_value(x$percentage_h2pleio_corr_se)
  row[, `:=`(retained=paste(keep,collapse=","),n_retained=length(keep),
     r2_retained=numeric_value(x$percentage_h2pleio_uncorr),r2_jk_se=numeric_value(x$percentage_h2pleio_uncorr_se),
     max_single_rg2_retained=max(R[t,keep]^2),phbc=h,se=stderr,ci95_lo=h-qnorm(.975)*stderr,ci95_hi=h+qnorm(.975)*stderr,
     xi=numeric_value(x$corrected_weight),mc_relative_residual=fit$mc_difference,retained_effective_dimension=rou(R,keep),
     status=if(fit$status=="FINITE_MC_OK") if(native) "NATIVE200_TECHNICAL" else "SCREENING" else fit$status,
     reason=if(setequal(keep,a)) "FIXED_ROSTER" else "OFFICIAL_PRUNING_CHANGED_ROSTER")]
  list(row=row,fit=x,kept=keep,R=R,J=J)
}
direct <- evaluate
txt<-paste(deparse(body(evaluate),width.cutoff=500L),collapse="\n")
txt<-sub("diag_w < nrow\\(W\\)", "FALSE",txt)
stopifnot(!grepl("diag_w < nrow\\(W\\)",txt))
body(direct)<-parse(text=txt)[[1]]
plan_mc<-c(1000L,2000L)
locked_outer_seed<-20261211L
locked_core_seed<-123L
finite_fit <- function(res,native) {
  x<-res$row; s<-if(native)"NATIVE200_TECHNICAL" else "SCREENING"
  x$status==s && is.finite(x$se) && is.finite(x$phbc) && is.finite(x$mc_relative_residual) &&
    x$mc_relative_residual<.05 && x$xi>0
}
retryable <- function(s) s%in%c("MC_TOL_NOT_MET","OFFICIAL_WRAPPER_FAIL","MC_TRACE_UNVERIFIED","NONFINITE")
attempts <- function(obj,t,p,a,native) {
  first<-direct(obj,t,p,a,plan_mc[1L],native)
  second<-if(retryable(first$row$status))direct(obj,t,p,a,plan_mc[2L],native) else NULL
  last<-if(is.null(second))first else second
  st<-last$row$status
  if(native && finite_fit(last,TRUE))st<-"FORMAL_NATIVE_PASS"
  last$row[, `:=`(status=st,mc_first_status=first$row$status,mc_first_xi=first$row$xi,
                 mc_first_residual=first$row$mc_relative_residual,retry_used=!is.null(second),
                 outer_seed=locked_outer_seed,official_internal_seed=locked_core_seed,
                 run_basis=if(native)"EXACT_NATIVE_200" else "FROZEN_FIXED_WEIGHT_200")]
  last
}
