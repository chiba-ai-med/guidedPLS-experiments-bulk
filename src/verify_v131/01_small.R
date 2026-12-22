# Step 1: small fixed-seed checks (multi-label Y, species-specific column
# names, k = 1, rank deficiency). References: explicit svd(t(A1) %*% A2) and
# the old functions. Each stage (input -> aggregation -> decomposition ->
# projection -> evaluation) is compared so the first differing stage is seen.
# Usage: Rscript src/verify_v131/01_small.R {outdir}
source("src/verify_v131/verify_lib.R")
outdir <- commandArgs(TRUE)[1]
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)

mk_case <- function(seed, n1, n2, p1, p2, rankdef=FALSE){
    set.seed(seed)
    mkY <- function(n, nm_par){
        time <- sample(1:3, n, replace=TRUE); time[1:3] <- 1:3
        par <- rep(1:2, length.out=n)
        Y <- cbind(sapply(1:3, function(t) as.numeric(time == t)),
                   sapply(1:2, function(t) as.numeric(par == t)))
        colnames(Y) <- c("1d", "3d", "7d", nm_par)
        if(rankdef) Y <- cbind(Y, dup=Y[, 1])   # duplicated category
        rownames(Y) <- paste0("s", seq_len(n)); Y
    }
    Y1 <- mkY(n1, c("wPj", "woPj")); Y2 <- mkY(n2, c("wAt", "woAt"))
    if(rankdef){ colnames(Y1)[6] <- "dupAt"; colnames(Y2)[6] <- "dupPj" }
    # genes x samples, gene-centred (as scaled_X_*), with label signal
    sig <- function(Y, p) Y %*% matrix(rnorm(ncol(Y) * p, sd=2), ncol(Y), p)
    X1 <- t(sig(Y1, p1) + matrix(rnorm(n1 * p1), n1, p1))
    X2 <- t(sig(Y2, p2) + matrix(rnorm(n2 * p2), n2, p2))
    cen <- function(X) t(scale(t(X), center=TRUE, scale=FALSE))
    X1 <- cen(X1); X2 <- cen(X2)
    rownames(X1) <- paste0("a", seq_len(p1)); rownames(X2) <- paste0("b", seq_len(p2))
    colnames(X1) <- rownames(Y1); colnames(X2) <- rownames(Y2)
    list(X1=X1, X2=X2, Y1=Y1, Y2=Y2)
}
cases <- list(
    multilabel_k3=c(mk_case(1, 20, 17, 60, 50), k=3),
    k1=c(mk_case(2, 20, 17, 60, 50), k=1),
    rankdef_k4=c(mk_case(3, 22, 18, 40, 45, rankdef=TRUE), k=4))

num <- list(); dg <- list(); ts <- list()
add <- function(case, stage, res){
    num[[length(num) + 1]] <<- cbind(case=case, stage=stage, res$num)
    dg[[length(dg) + 1]] <<- cbind(case=case, stage=stage, res$diag)
}
addn <- function(case, stage, r) num[[length(num) + 1]] <<- cbind(case=case,
    stage=stage, what=stage, r)

for(cn in names(cases)){
    cs <- cases[[cn]]; k <- cs$k
    X1 <- cs$X1; X2 <- cs$X2; Y1 <- cs$Y1; Y2 <- cs$Y2
    ## ---- guided-PLS, revision path ----
    A1 <- .YX(X1, Y1); A2 <- .YX(X2, Y2)
    ref <- svd(t(A1) %*% A2)                         # explicit reference
    old <- .cross_svd(A1, A2, k)
    new <- qr131(A1, A2, k)
    newfull <- cross_svd_full_v131(A1, A2)
    addn(cn, "input_A_identical", cmp_num(A1, .YX(X1, Y1), "A1"))
    add(cn, "rev_decomp_old_vs_explicit",
        cmp_factor(old$u, old$v, old$d, ref$u, ref$v, ref$d, "old .cross_svd vs svd"))
    add(cn, "rev_decomp_new_vs_explicit",
        cmp_factor(new$u, new$v, new$d, ref$u, ref$v, ref$d, "v1.3.1 qr vs svd"))
    add(cn, "rev_decomp_old_vs_new",
        cmp_factor(old$u, old$v, old$d, new$u, new$v, new$d, "old vs v1.3.1"))
    addn(cn, "rev_spectrum_full_old_vs_new", cmp_num(old$d, newfull$d, "d_full"))
    addn(cn, "rev_spectrum_full_new_vs_explicit",
        cmp_num(ref$d[seq_along(newfull$d)], newfull$d, "d_full"))
    ## ---- guided-PLS, main path (samples x genes input) ----
    set.seed(123)
    mo <- .guidedPLS(t(X1), t(X2), Y1, Y2, k, cortest=TRUE)
    mn <- .guidedPLS_v131(t(X1), t(X2), Y1, Y2, k, cortest=TRUE)
    YX1 <- scale(t(Y1) %*% t(X1), TRUE, TRUE); YX2 <- scale(t(Y2) %*% t(X2), TRUE, TRUE)
    mref <- svd(t(YX1) %*% YX2)
    r <- cmp_factor(mo$loading1, mo$loading2, mo$res$d, mref$u, mref$v, mref$d, "old irlba vs svd")
    add(cn, "main_decomp_oldirlba_vs_explicit", r)
    r2 <- cmp_factor(mn$loading1, mn$loading2, mn$res$d, mref$u, mref$v, mref$d, "v1.3.1 qr vs svd")
    add(cn, "main_decomp_new_vs_explicit", r2)
    r3 <- cmp_factor(mo$loading1, mo$loading2, mo$res$d, mn$loading1, mn$loading2, mn$res$d,
        "old irlba vs v1.3.1")
    add(cn, "main_decomp_old_vs_new", r3)
    s <- r3$signs; kp <- r3$keep   # null components (arbitrary vectors) excluded
    for(q in c("score1", "score2", "score_cor1", "score_cor2", "cor1", "cor2"))
        addn(cn, paste0("main_", q, "_signaligned"),
            cmp_num(flip(mo[[q]], s)[, kp, drop=FALSE], mn[[q]][, kp, drop=FALSE], q))
    for(q in c("pval1", "pval2", "qval1", "qval2"))
        addn(cn, paste0("main_", q), cmp_num(mo[[q]][, kp, drop=FALSE], mn[[q]][, kp, drop=FALSE], q))
    ## ---- aggregated PCA ----
    for(pj in c("unit", "ls")){
        kk <- k
        ao <- tryCatch(fit_aggpca_old_full(X1, X2, Y1, Y2, kk, pj), error=function(e) e)
        an <- tryCatch(fit_aggpca_v131(X1, X2, Y1, Y2, kk, pj), error=function(e) e)
        if(inherits(ao, "error") || inherits(an, "error")){
            addn(cn, paste0("aggpca_", pj, "_ERROR"), data.frame(quantity=paste(
                "old:", if(inherits(ao, "error")) conditionMessage(ao) else "ok",
                "| new:", if(inherits(an, "error")) conditionMessage(an) else "ok"),
                n=NA, n_old=NA, n_new=NA, n_exact=NA, max_abs=NA, max_rel=NA,
                n_exceed=NA, nonfinite_pattern_equal=NA, n_nonfinite=NA, pass=FALSE))
            next
        }
        st <- paste0("aggpca_", pj)
        addn(cn, paste0(st, "_aggregation_mu"), rbind(cmp_num(ao$mu1, an$mu1, "mu1"), cmp_num(ao$mu2, an$mu2, "mu2")))
        addn(cn, paste0(st, "_aggregation_b"), rbind(cmp_num(ao$b1, an$b1, "b1"), cmp_num(ao$b2, an$b2, "b2")))
        nd <- min(length(ao$d), length(an$d))
        addn(cn, paste0(st, "_svd_d"), cmp_num(ao$d[seq_len(nd)], an$d[seq_len(nd)], "d"))
        r <- cmp_factor(ao$L1, ao$L2, ao$d, an$L1, an$L2, an$d, paste("L", pj))
        add(cn, paste0(st, "_L"), r); s <- r$signs
        addn(cn, paste0(st, "_P"), rbind(cmp_num(flip(ao$P1, s), an$P1, "P1"), cmp_num(flip(ao$P2, s), an$P2, "P2")))
        addn(cn, paste0(st, "_W"), rbind(cmp_num(flip(ao$W1, s), an$W1, "W1"), cmp_num(flip(ao$W2, s), an$W2, "W2")))
        addn(cn, paste0(st, "_scores"), rbind(cmp_num(flip(ao$scoreX1, s), an$scoreX1, "scoreX1"),
            cmp_num(flip(ao$scoreX2, s), an$scoreX2, "scoreX2"),
            cmp_num(flip(ao$scoreYX1, s), an$scoreYX1, "scoreYX1"),
            cmp_num(flip(ao$scoreYX2, s), an$scoreYX2, "scoreYX2")))
        ts[[length(ts) + 1]] <- cbind(case=cn, rbind(
            cmp_topsets(ao$W1, an$W1, 10, paste(st, "At")),
            cmp_topsets(ao$W2, an$W2, 10, paste(st, "Pj"))))
        write.csv(cbind(case=cn, proj=pj, an$map, k=an$k, rank=an$rank,
            categories_used=paste(an$categories$category[an$categories$used], collapse=";")),
            file.path(outdir, sprintf("category_map_%s_%s.csv", cn, pj)), row.names=FALSE)
    }
    rownames(old$u) <- rownames(new$u) <- rownames(X1)
    rownames(old$v) <- rownames(new$v) <- rownames(X2)
    ts[[length(ts) + 1]] <- cbind(case=cn, rbind(
        cmp_topsets(old$u, new$u, 10, "rev_guided_pls At"),
        cmp_topsets(old$v, new$v, 10, "rev_guided_pls Pj")))
}

## ---- public API: guidedPLS(solver="qr") vs solver="svd" (same input) ----
for(cn in names(cases)){
    cs <- cases[[cn]]
    a <- guidedPLS(t(cs$X1), t(cs$X2), cs$Y1, cs$Y2, k=cs$k, solver="qr", cortest=TRUE)
    b <- guidedPLS(t(cs$X1), t(cs$X2), cs$Y1, cs$Y2, k=cs$k, solver="svd", cortest=TRUE)
    r <- cmp_factor(b$loadingYX1, b$loadingYX2, b$res$d, a$loadingYX1, a$loadingYX2, a$res$d,
        "public svd vs qr")
    add(cn, "public_api_svd_vs_qr", r)
    addn(cn, "public_api_scoreX_signaligned", rbind(
        cmp_num(flip(b$scoreX1, r$signs), a$scoreX1, "scoreX1"),
        cmp_num(flip(b$scoreX2, r$signs), a$scoreX2, "scoreX2")))
    addn(cn, "public_api_pval", rbind(cmp_num(b$pvalYX1, a$pvalYX1, "pvalYX1"),
        cmp_num(b$pvalYX2, a$pvalYX2, "pvalYX2")))
}

num <- do.call(rbind, num); dg <- do.call(rbind, dg); ts <- do.call(rbind, ts)
write.csv(num, file.path(outdir, "small_numeric.csv"), row.names=FALSE)
write.csv(dg, file.path(outdir, "small_order_diag.csv"), row.names=FALSE)
write.csv(ts, file.path(outdir, "small_topsets.csv"), row.names=FALSE)
env_record(file.path(outdir, "sessionInfo.txt"))
# First failing stage per case
fs <- do.call(rbind, lapply(split(num, num$case), function(x){
    raw <- grepl("_raw$", x$quantity)   # before sign alignment: informative only
    bad <- x[!x$pass & !raw, ]
    data.frame(case=x$case[1], n_checks=sum(!raw), n_fail=nrow(bad),
        n_raw_sign_only=sum(!x$pass & raw),
        failing=paste(unique(paste0(bad$stage, ":", bad$quantity)), collapse=" ; "))
}))
write.csv(fs, file.path(outdir, "small_first_failure.csv"), row.names=FALSE)
print(fs, right=FALSE)
print(dg[, c("case", "stage", "order_identity", "min_abs_cos_matched",
    "n_null_components", "min_rel_gap_sv_new")])
cat("done\n")
