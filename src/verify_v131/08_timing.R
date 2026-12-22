# Step 8: timings, old vs v1.3.1, same container / R / BLAS, 1 BLAS thread.
# Inputs are prepared before timing (no I/O or start-up in the timed part).
# Every task: 1 warm-up per version, then REPS rounds alternating the order
# (odd round: old -> new, even round: new -> old). Short tasks are repeated
# n_inner times inside one timed batch (calibrated on the warm-up so that a
# batch lasts >= 0.5 s) and reported per call. gc() runs before every batch
# (not timed). Old irlba uses a fixed seed (set.seed(1) inside the call).
# Tasks
#   main_decomposition : irlba(t(YX1) %*% YX2, k)  vs  .qrCrossSVD(YX1, YX2, k)
#   main_full          : .guidedPLS(..., cortest=TRUE) vs the v1.3.1 variant
#                        (preprocessing, decomposition, scores, cor / p / BH)
#   revision_decomposition : old .cross_svd(A1, A2, 4) vs .qrCrossSVD(A1, A2, 4)
#   revision_fit       : fit_guided_pls vs fit_guided_pls_v131 (incl. .YX)
#   aggpca_unit / aggpca_ls : old fit_aggpca + scores + centroids vs
#                        aggrPCA() (same outputs) + .unit_cols(P)
# Usage: Rscript src/verify_v131/08_timing.R {outdir} [reps=7]
source("src/verify_v131/verify_lib.R")
a <- commandArgs(TRUE); outdir <- a[1]; REPS <- if(length(a) > 1) as.integer(a[2]) else 7L
stopifnot(REPS >= 5)
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)
env_record(file.path(outdir, "sessionInfo_before.txt"))
raw <- list()
time_batch <- function(f, n){
    gc(verbose=FALSE)
    t0 <- proc.time()[["elapsed"]]
    for(i in seq_len(n)) f()
    proc.time()[["elapsed"]] - t0
}
run_task <- function(sample, task, f_old, f_new){
    w_old <- time_batch(f_old, 1); w_new <- time_batch(f_new, 1)       # warm-up
    n_old <- max(1L, ceiling(0.5 / max(w_old, 1e-4)))
    n_new <- max(1L, ceiling(0.5 / max(w_new, 1e-4)))
    for(r in seq_len(REPS)){
        ord <- if(r %% 2 == 1) c("old", "new") else c("new", "old")
        for(pos in 1:2){
            v <- ord[pos]
            n <- if(v == "old") n_old else n_new
            el <- time_batch(if(v == "old") f_old else f_new, n)
            raw[[length(raw) + 1]] <<- data.frame(sample=sample, task=task,
                version=ifelse(v == "old", "old", "v1.3.1"), round=r, position_in_round=pos,
                n_inner=n, elapsed_batch_sec=el, elapsed_per_call_sec=el / n,
                warmup_sec=ifelse(v == "old", w_old, w_new),
                loadavg=readLines("/proc/loadavg"))
        }
    }
    cat(sprintf("%s %s done\n", sample, task))
}
for(s in c("parasitism1", "grafting")){
    d <- new.env(); load(paste0("data/", s, ".RData"), envir=d)
    X1 <- d$scaled_X_At; X2 <- d$scaled_X_Pj; Y1 <- d$Y_At_all; Y2 <- d$Y_Pj_all
    Xs1 <- t(X1); Xs2 <- t(X2)                          # samples x genes (main)
    k <- min(4, ncol(Y1), ncol(Y2))
    YX1 <- scale(t(Y1) %*% Xs1, center=TRUE, scale=TRUE)
    YX2 <- scale(t(Y2) %*% Xs2, center=TRUE, scale=TRUE)
    A1 <- .YX(X1, Y1); A2 <- .YX(X2, Y2)
    map <- category_map(Y1, Y2); Y1n <- Y1; Y2n <- Y2
    colnames(Y1n) <- colnames(Y2n) <- map$shared
    run_task(s, "main_decomposition",
        function(){ set.seed(1); irlba(t(YX1) %*% YX2, k) },
        function() qr131(YX1, YX2, k))
    run_task(s, "main_full",
        function(){ set.seed(1); .guidedPLS(Xs1, Xs2, Y1, Y2, k, cortest=TRUE) },
        function() .guidedPLS_v131(Xs1, Xs2, Y1, Y2, k, cortest=TRUE))
    run_task(s, "revision_decomposition",
        function() .cross_svd(A1, A2, 4), function() qr131(A1, A2, 4))
    run_task(s, "revision_fit",
        function() fit_guided_pls(X1, X2, Y1, Y2, 4),
        function() fit_guided_pls_v131(X1, X2, Y1, Y2, 4))
    for(pj in c("unit", "ls")){
        run_task(s, paste0("aggpca_", pj),
            function() fit_aggpca_old_full(X1, X2, Y1, Y2, 4, pj),
            function(){ r <- guidedPLS::aggrPCA(Xs1, Xs2, Y1n, Y2n, k=4, proj=pj)
                list(r, .unit_cols(r$P1), .unit_cols(r$P2)) })
    }
}
raw <- do.call(rbind, raw)
write.csv(raw, file.path(outdir, "timing_raw.csv"), row.names=FALSE)
sm <- do.call(rbind, lapply(split(raw, list(raw$sample, raw$task), drop=TRUE), function(x){
    o <- x$elapsed_per_call_sec[x$version == "old"]; n <- x$elapsed_per_call_sec[x$version == "v1.3.1"]
    data.frame(sample=x$sample[1], task=x$task[1], n_reps=length(o),
        n_inner_old=x$n_inner[x$version == "old"][1], n_inner_new=x$n_inner[x$version == "v1.3.1"][1],
        old_median_sec=median(o), old_q25=unname(quantile(o, .25)), old_q75=unname(quantile(o, .75)),
        new_median_sec=median(n), new_q25=unname(quantile(n, .25)), new_q75=unname(quantile(n, .75)),
        saved_sec=median(o) - median(n), ratio_old_over_new=median(o) / median(n))
}))
sm <- sm[order(sm$sample, sm$task), ]
write.csv(sm, file.path(outdir, "timing_summary.csv"), row.names=FALSE)
env_record(file.path(outdir, "sessionInfo_after.txt"))
print(sm, row.names=FALSE, digits=4)
