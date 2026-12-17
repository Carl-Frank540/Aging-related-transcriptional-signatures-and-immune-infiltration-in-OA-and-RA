# Modified CIBERSORT workflow from the study's immune infiltration script.
# Based on the CIBERSORT method of Newman et al. The local reference is refer.txt.
# Run from the extracted folder: Rscript --vanilla 01_fractions.R
# Optional worker limit: Rscript --vanilla 01_fractions.R 4
# Tested with R 4.5.2, e1071 1.7-17 and preprocessCore 1.72.0.
# OA uses the archived 40-column matrix. Nine labels in that matrix resemble
# dates. In particular, 3-Mar does not match MARCH3 in the reference. Preserve
# these strings to reproduce the archived analysis (516 matches vs 517 for RA).
# RA uses the 20 controls and 23 RA columns from correctedData.csv in group order.
# Both matrices have the same 20 controls. Retain the supplied column order.
# The original script did not specify a seed. A fixed seed is added for the
# permutation screen only. The estimated fractions do not depend on this seed.
options(stringsAsFactors = FALSE, digits = 7L, OutDec = ".")
invisible(Sys.setlocale("LC_COLLATE","C"))
if (!requireNamespace("e1071",quietly=TRUE) || !requireNamespace("preprocessCore",quietly=TRUE))
  stop("Packages e1071 and preprocessCore are required.")
base <- if (file.exists("input/refer.txt")) "." else "Figure7_S3_files"
out <- file.path(base,"output")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
args <- commandArgs(trailingOnly=TRUE)
cores <- parallel::detectCores(logical=FALSE)
workers <- if (length(args)) as.integer(args[1]) else if (is.na(cores)) 1L else max(1L,min(8L,cores-1L))
stopifnot(is.finite(workers),workers>0L)
permutations <- 1000L

# Fit each nu and keep the nonnegative normalized weights with the smallest RMSE.
fit_one <- function(target, ref) {
  if (sd(target)>0) target <- (target-mean(target))/sd(target)
  best <- Inf
  for (nu in c(0.25,0.50,0.75)) {
    model <- e1071::svm(ref, target, type="nu-regression", kernel="linear", nu=nu, scale=FALSE)
    weight <- t(model$coefs) %*% model$SV
    weight[weight<0] <- 0
    weight <- weight/sum(weight)
    estimated <- apply(sweep(ref,2,weight,"*"),1,sum)
    err <- sqrt(mean((estimated-target)^2))
    if (is.finite(err) && err<best) {
      best <- err
      answer <- c(as.numeric(weight),cor(estimated,target),err)
    }
  }
  if (!is.finite(best)) stop("No valid SVR solution.")
  answer
}

run_group <- function(disease,pool) {
  stem <- if (disease=="OA") "Figure7" else "Figure_S3"
  ref <- data.matrix(read.delim(file.path(base,"input","refer.txt"),row.names=1,check.names=FALSE))
  mix <- data.matrix(read.csv(file.path(base,"input",paste0(disease,"_Control.csv")),
                              row.names=1,check.names=FALSE))
  cls <- sub(".*_","",colnames(mix))
  stopifnot(ncol(ref)==22L, nrow(mix)==12548L, all(is.finite(ref)), all(is.finite(mix)),
            !anyDuplicated(colnames(mix)), all(cls %in% c("con",disease)),
            sum(cls=="con")==20L, sum(cls==disease)==if (disease=="OA") 20L else 23L)
  ref <- ref[order(rownames(ref)),,drop=FALSE]
  mix <- mix[order(rownames(mix)),,drop=FALSE]
  if (max(mix)<50) mix <- 2^mix
  # Quantile normalization is applied separately to OA/control and RA/control.
  nm <- dimnames(mix)
  mix <- preprocessCore::normalize.quantiles(mix)
  dimnames(mix) <- nm
  common <- intersect(rownames(ref),rownames(mix))
  if (length(common) != c(OA=516L,RA=517L)[disease])
    stop("Unexpected gene labels. Use the unmodified expression and reference files.")
  ref <- ref[common,,drop=FALSE]
  mix <- mix[common,,drop=FALSE]
  ref <- (ref-mean(ref))/sd(as.vector(ref))

  # Generate all null vectors centrally. Worker count does not affect sampling.
  set.seed(if (disease=="OA") 20261217L else 20261218L)
  null <- replicate(permutations,mix[sample.int(length(mix),nrow(ref),replace=TRUE)],simplify=FALSE)
  targets <- c(lapply(seq_len(ncol(mix)),function(j) mix[,j]),null)
  message(stem,": ",ncol(mix)," samples, ",length(common)," shared genes, ",
          permutations," permutations, ",workers," worker(s).")
  ans <- if (is.null(pool)) lapply(targets,fit_one,ref=ref) else
    parallel::parLapplyLB(pool,targets,fit_one,ref=ref,chunk.size=5L)
  all_fits <- do.call(rbind,ans)
  n <- ncol(mix)
  observed <- all_fits[seq_len(n),,drop=FALSE]
  null_dist <- sort(all_fits[-seq_len(n),23L])
  # Preserve the original nearest-rank permutation P formula.
  p <- vapply(observed[,23L],function(z) 1-which.min(abs(null_dist-z))/length(null_dist),numeric(1))
  fractions <- observed[,1:22,drop=FALSE]
  dimnames(fractions) <- list(colnames(mix),colnames(ref))
  stopifnot(max(abs(rowSums(fractions)-1))<1e-10,all(is.finite(p)))
  keep <- p < 0.05
  message(stem,": ",sum(keep),"/",n," retained at P < 0.05.")
  result <- data.frame(id=rownames(fractions)[keep],fractions[keep,,drop=FALSE],
                       check.names=FALSE,row.names=NULL)
  write.table(result,file.path(out,paste0(stem,"_fractions.csv")),
              sep=",",row.names=FALSE,quote=FALSE)
}
run_all <- function() {
  pool <- if (workers>1L) parallel::makePSOCKcluster(workers) else NULL
  if (!is.null(pool)) on.exit(parallel::stopCluster(pool),add=TRUE)
  run_group("OA",pool)
  run_group("RA",pool)
}
run_all()
