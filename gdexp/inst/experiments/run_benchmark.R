# Run after library(gdexp). Default: quick pilot; use GD_FULL=1 for full study.
# Set GD_OUT to choose a destination. Change provisional simulator/settings as needed.
library(gdexp)
full_study <- identical(Sys.getenv("GD_FULL"), "1")
sample_sizes <- if (full_study) c(100, 1000, 10000, 50000) else c(100, 1000)
repetitions <- if (full_study) 5L else 2L
mini_sizes <- c(32, 64, 128)
step_size <- .001; tolerance <- .001; max_epochs <- 50000L
C0_init <- 8; k_init <- .2; C0_true <- 10; k_true <- .3; sigma <- .2
out <- Sys.getenv("GD_OUT", unset = if (full_study) "gdexp_full_results" else "gdexp_pilot_results")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
# Do not silently overwrite previous results.
if (file.exists(file.path(out, "raw_results.csv"))) stop("Output already exists; choose a new GD_OUT directory.")
rows <- list(); ref_failures <- list(); example_saved <- FALSE
for (ni in seq_along(sample_sizes)) {
  n <- sample_sizes[ni]
  for (r in seq_len(repetitions)) {
    data_seed <- 10000 + ni * 100 + r
    opt_seed <- 20000 + ni * 100 + r
    set.seed(data_seed)
    t <- runif(n, 0, 12)
    y <- C0_true * exp(-k_true * t) + rnorm(n, 0, sigma)
    ref <- tryCatch(nls(y ~ C0 * exp(-k * t), start = list(C0 = C0_init, k = k_init)), error = identity)
    if (inherits(ref, "error") || !isTRUE(ref$convInfo$isConv) || any(!is.finite(coef(ref))) || any(coef(ref) <= 0)) {
      ref_failures[[length(ref_failures)+1L]] <- data.frame(n=n, rep=r, data_seed=data_seed,
        reason=if (inherits(ref,"error")) conditionMessage(ref) else "NLS reference not suitable")
      next
    }
    ref_mse <- mean(residuals(ref)^2)
    if (!is.finite(ref_mse)) {
      ref_failures[[length(ref_failures)+1L]] <- data.frame(n=n,rep=r,data_seed=data_seed,reason="Non-finite reference MSE")
      next
    }
    batches <- c(n, mini_sizes[mini_sizes < n])
    # Randomize execution order using a separate deterministic seed.
    set.seed(30000 + ni * 100 + r)
    batches <- sample(batches)
    histories <- list()
    for (b in batches) {
      set.seed(opt_seed)
      f <- suppressWarnings(gd_exp(t, y, ref_mse, C0_init, k_init,
                step_size=step_size, batch_size=b, tolerance=tolerance, max_epochs=max_epochs))
      label <- if (b == n) "Full" else paste0("MB", b)
      rows[[length(rows)+1L]] <- data.frame(n=n, rep=r, method=label, batch=b,
        data_seed=data_seed, optimization_seed=opt_seed, C0_true=C0_true,k_true=k_true,sigma=sigma,
        C0_init=C0_init,k_init=k_init,step_size=step_size,tolerance=tolerance,max_epochs=max_epochs,
        C0_nls=unname(coef(ref)["C0"]), k_nls=unname(coef(ref)["k"]), mse_nls=ref_mse,
        target=f$target_mse,C0=f$C0,k=f$k,abs_C0_error=abs(f$C0-C0_true),abs_k_error=abs(f$k-k_true),
        mse=f$mse,epochs=f$epochs,updates=f$iterations,seconds=f$fit_time,
        converged=f$converged,stop_reason=f$stop_reason)
      histories[[label]] <- data.frame(method=label, epoch=seq_along(f$mse_history)-1,
                                       mse=f$mse_history,target=f$target_mse)
      cat(sprintf("n=%d rep=%d %s | %.3fs | converged=%s | %s\n", n,r,label,f$fit_time,f$converged,f$stop_reason))
      # Checkpoint the actual raw results after every run.
      write.csv(do.call(rbind,rows), file.path(out,"raw_results.csv"), row.names=FALSE)
    }
    if (!example_saved) {
      write.csv(do.call(rbind,histories),file.path(out,"example_history.csv"),row.names=FALSE)
      example_saved <- TRUE
    }
  }
}
if (length(ref_failures)) write.csv(do.call(rbind,ref_failures),file.path(out,"nls_failures.csv"),row.names=FALSE)
if (!length(rows)) stop("No valid NLS reference; inspect nls_failures.csv.")
raw <- do.call(rbind,rows)
mean_safe <- function(x) if (length(x)) mean(x) else NA_real_
sd_safe <- function(x) if (length(x)>1) sd(x) else NA_real_
summary_rows <- lapply(split(raw, list(raw$n,raw$method), drop=TRUE), function(d) {
  ok <- d$converged
  data.frame(n=d$n[1], method=d$method[1], batch=d$batch[1], runs=nrow(d),
    successes=sum(ok), success_pct=100*mean(ok), mean_seconds=mean_safe(d$seconds[ok]),
    sd_seconds=sd_safe(d$seconds[ok]), mean_final_mse=mean_safe(d$mse[ok]),
    mean_epochs=mean_safe(d$epochs[ok]),mean_updates=mean_safe(d$updates[ok]),
    mean_abs_C0_error=mean_safe(d$abs_C0_error[ok]),mean_abs_k_error=mean_safe(d$abs_k_error[ok]))
})
summary_results <- do.call(rbind,summary_rows)
summary_results <- summary_results[order(summary_results$n,summary_results$batch),]
write.csv(summary_results,file.path(out,"summary_results.csv"),row.names=FALSE)
# Pairwise ratio of mean runtimes restricted to common successful repetitions.
speedups <- list()
for (n in unique(raw$n)) {
  f <- raw[raw$n==n & raw$method=="Full",]
  for (m in setdiff(unique(raw$method[raw$n==n]),"Full")) {
    g <- raw[raw$n==n & raw$method==m,]
    paired <- merge(f,g,by=c("n","rep","data_seed"),suffixes=c("_full","_mini"))
    paired <- paired[paired$converged_full & paired$converged_mini,]
    tf <- mean_safe(paired$seconds_full); tm <- mean_safe(paired$seconds_mini)
    s <- if (is.finite(tf) && is.finite(tm) && tf>0 && tm>0) tf/tm else NA_real_
    speedups[[length(speedups)+1L]] <- data.frame(n=n,method=m,paired_successes=nrow(paired),
        mean_full_seconds=tf,mean_mini_seconds=tm,speedup=s)
  }
}
if (length(speedups)) write.csv(do.call(rbind,speedups),file.path(out,"speedup_results.csv"),row.names=FALSE)
# Record software environment; hardware CPU/RAM should be recorded by researcher separately.
capture.output(sessionInfo(),file=file.path(out,"session_info.txt"))
# Simple PNG charts for slides. Missing/failed settings are not shown as zero time.
methods <- c("Full","MB32","MB64","MB128"); cols <- c("black","blue","darkgreen","purple")
plot_metric <- function(metric, filename, ylab, limits=NULL) {
  vals <- summary_results[[metric]]; finite <- vals[is.finite(vals)]
  if (!length(finite)) return(invisible(NULL))
  if (is.null(limits)) limits <- c(0,max(1e-6,finite)*1.1)
  png(file.path(out,filename),width=1200,height=750,res=130)
  plot(range(sample_sizes),limits,type="n",log="x",xlab="Sample size (log scale)",ylab=ylab)
  for (i in seq_along(methods)) {
    d <- summary_results[summary_results$method==methods[i],]
    if (nrow(d)) lines(d$n,d[[metric]],type="b",pch=i,col=cols[i],lwd=2)
  }
  legend("topleft",methods,col=cols,pch=seq_along(methods),lty=1,bty="n")
  dev.off()
}
plot_metric("mean_seconds","runtime.png","Mean elapsed seconds (successful runs)")
plot_metric("success_pct","convergence.png","Target attainment (%)",c(0,100))
print(summary_results,row.names=FALSE)
cat("\nResults saved in:",normalizePath(out),"\n")
# Additional slide-ready plots, when data are available.
if (file.exists(file.path(out,"speedup_results.csv"))) {
  ss <- read.csv(file.path(out,"speedup_results.csv"))
  vv <- ss$speedup[is.finite(ss$speedup)]
  if (length(vv)) {
    png(file.path(out,"speedup.png"),width=1200,height=750,res=130)
    plot(range(sample_sizes),c(0,max(1,vv)*1.1),type="n",log="x",xlab="Sample size (log scale)",ylab="Speedup (Full / Mini, paired successes)")
    abline(h=1,lty=2,col="grey40")
    for (i in 2:4) {
      d <- ss[ss$method==methods[i],]
      if (nrow(d)) lines(d$n,d$speedup,type="b",pch=i,col=cols[i],lwd=2)
    }
    legend("topleft",methods[2:4],col=cols[2:4],pch=2:4,lty=1,bty="n")
    dev.off()
  }
}
if (file.exists(file.path(out,"example_history.csv"))) {
  h <- read.csv(file.path(out,"example_history.csv"))
  h <- h[is.finite(h$mse),]
  if (nrow(h)) {
    png(file.path(out,"history.png"),width=1200,height=750,res=130)
    plot(c(0,max(1,h$epoch)),range(c(h$mse,h$target)),type="n",xlab="Completed epochs",ylab="Training MSE")
    for (i in seq_along(methods)) {
      d <- h[h$method==methods[i],]
      if (nrow(d)) lines(d$epoch,d$mse,col=cols[i],lwd=2)
    }
    abline(h=h$target[1],lty=2)
    legend("topright",c(methods[methods %in% h$method],"Target"),col=c(cols[methods %in% h$method],"black"),lty=c(rep(1,sum(methods %in% h$method)),2),bty="n")
    dev.off()
  }
}
