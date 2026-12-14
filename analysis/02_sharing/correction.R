library(data.table)
pkg <- Sys.getenv("PLEIOH2G_SOURCE")
stopifnot(dir.exists(pkg))
pkgload::load_all(pkg,quiet=TRUE)
nblk <- 200L
ref <- file.path(pkg,"inst/extdata/eur_w_ld_chr")
cached_wrapper <- function(s, sjk, target, aux, seed, mc) {
  f <- pruning_pleioh2g_wrapper
  e <- new.env(parent=environment(f))
  to_matrices <- function(n) {
    S <- s[n,n,drop=FALSE]; A <- sjk[n,n,,drop=FALSE]
    H <- t(vapply(seq_len(nblk),function(k) diag(A[,,k]),numeric(length(n))))
    colnames(H) <- n
    G <- array(0,dim(A),dimnames=dimnames(A))
    for(k in seq_len(nblk)) G[,,k] <- cov2cor(A[,,k])
    RH <- cov2cor(S)
    ZZ <- RH
    for(i in seq_along(n)) for(j in seq_along(n)) {
      ZZ[i,j] <- if(i==j) NA_real_ else RH[i,j]/(sd(G[i,j,])*(nblk-1)/sqrt(nblk))
    }
    list(full=list(h2=matrix(diag(S),nrow=1,dimnames=list(NULL,n)),rg=RH,rgz=ZZ,gcov=S),
         deleted=list(h2array=H,rgarray=G,gcovarray=A))
  }
  e$Cal_rg_h2g_alltraits <- function(phenotype,...) to_matrices(phenotype)$full
  e$Cal_rg_h2g_jk_alltraits <- function(n_block,hmp3,phenotype,...) {
    stopifnot(n_block==nblk)
    to_matrices(phenotype)$deleted
  }
  environment(f) <- e
  n <- c(target,aux)
  set.seed(seed)
  f(1,n,stats::setNames(vector("list",length(n)),n),ref,ref,NULL,NULL,nblk,
    file.path(pkg,"inst/extdata/w_hm3.snplist"),mc)
}
members <- function(f,target) setdiff(strsplit(paste(f$selected_auxD,collapse=","),",",fixed=TRUE)[[1]],target)
official <- pruning_pleioh2g_wrapper
# Repair the output target and retain original branches, thresholds, RNG and computation.
# The holder lives inside the wrapper invocation and crosses error-handler scopes.
patched <- official
code <- paste(deparse(body(official),width.cutoff=500L),collapse="\n")
code <- sub("^\\{","{\n holder <- new.env(parent=emptyenv()); holder$result <- NULL; holder$errors <- character()",code)
code <- sub("return\\(postcorrresults\\)","if(is.null(postcorrresults)) stop(paste(c('NO_OFFICIAL_FIT',holder$errors),collapse=' | ')); attr(postcorrresults,'official_path_errors') <- holder$errors; postcorrresults",code)
code <- gsub("\\bpostcorrresults\\b","holder$result",code)
code <- gsub("function *\\(e\\) *\\{","function(e) {\n holder$errors <- c(holder$errors, conditionMessage(e))",code)
stopifnot(grepl("holder\\$result",code),!grepl("\\bpostcorrresults\\b",code))
body(patched) <- parse(text=code)[[1]]
driver <- cached_wrapper
bridge <- new.env(parent=environment(driver))
bridge$pruning_pleioh2g_wrapper <- patched
environment(driver) <- bridge
one_fit <- function(s,j,t,a,mc=160L,patch=TRUE,fast=FALSE) {
  fn <- if(patch) driver else cached_wrapper
  msg <- character()
  trace <- capture.output(
    ans <- tryCatch(withCallingHandlers(fn(s,j,t,a,20261211L,mc),message=function(m) {
      msg <<- c(msg,trimws(conditionMessage(m))); invokeRestart("muffleMessage")
    }),error=function(e)e))
  nums <- function(prefix) as.numeric(sub(paste0(".*",prefix," *([0-9eE.+-]+).*"),"\\1",grep(prefix,trace,value=TRUE)))
  dif <- tail(nums("difference:"),1)
  wt <- tail(nums("corrected weight:"),1)
  summary <- if(inherits(ans,"error")) conditionMessage(ans) else {
    p <- ans$percentage_h2pleio_corr
    if(length(p)!=1L || !is.finite(p)) "NONFINITE" else if(!length(dif) || !length(wt) ||
       abs(wt-ans$corrected_weight)>1e-9) "MC_TRACE_UNVERIFIED" else if(dif>=.05) "MC_TOL_NOT_MET" else "FINITE_MC_OK"
  }
  list(fit=ans,status=summary,mc_difference=if(length(dif)) dif else NA_real_,
       weight=if(length(wt)) wt else NA_real_,reason=paste(grep("Further|needs|too large|non.*positive|Require",msg,value=TRUE),collapse=" | "),
       trace=trace, messages=msg)
}
