# Step 2: full data, main analysis (src/guided_pls.R) and revision/compare
# (guided_pls, guided_pls_classnorm, aggpca, aggpca_ls only).
# Comparisons: stored result (primary) vs v1.3.1; old code re-run in the same
# container vs v1.3.1; stored vs old re-run (environment effect).
# Evaluation uses the stored full-data DEG sets (output/{sample}/deg).
# Usage: Rscript src/verify_v131/02_full.R {sample} {outdir}
source("src/verify_v131/verify_lib.R")
args <- commandArgs(TRUE); sample <- args[1]; outdir <- args[2]
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)
d <- new.env(); load(paste0("data/", sample, ".RData"), envir=d)
X1 <- d$scaled_X_At; X2 <- d$scaled_X_Pj; Y1 <- d$Y_At_all; Y2 <- d$Y_Pj_all
g1 <- rownames(X1); g2 <- rownames(X2)
conds <- d$deg_conditions
# stored DEG sets, extracted by 00_deg_sets.R (same filter; this image has no edgeR)
ds <- readRDS(file.path(VERIFY_ROOT, "deg_sets", paste0(sample, ".rds")))
stopifnot(identical(ds$conditions, conds))
deg_at <- ds$at; deg_pj <- ds$pj
idx_at <- deg_condition_index(sample, "at", d)
dup <- duplicate_groups(idx_at, ncol(X1)); if(length(dup) == length(conds)) dup <- NULL

num <- list(); dg <- list(); ts <- list()
addf <- function(part, cmp, r){
    num[[length(num) + 1]] <<- cbind(sample=sample, part=part, comparison=cmp, r$num)
    dg[[length(dg) + 1]] <<- cbind(sample=sample, part=part, comparison=cmp, r$diag)
}
addn <- function(part, cmp, r) num[[length(num) + 1]] <<- cbind(sample=sample,
    part=part, comparison=cmp, what=r$quantity, r)
addt <- function(part, cmp, Wo1, Wn1, Wo2, Wn2){
    rownames(Wo1) <- rownames(Wn1) <- g1; rownames(Wo2) <- rownames(Wn2) <- g2
    ts[[length(ts) + 1]] <<- cbind(sample=sample, part=part, comparison=cmp,
        rbind(cmp_topsets(Wo1, Wn1, 200, "At"), cmp_topsets(Wo2, Wn2, 200, "Pj")))
}

####################################
# A. Main analysis: .guidedPLS (irlba on t(YX1) %*% YX2) vs v1.3.1 QR
####################################
k <- min(4, ncol(Y1), ncol(Y2))
saved <- new.env(); load(paste0("output/", sample, "/guided_pls.RData"), envir=saved)
S <- saved$resgPLS
new_main <- .guidedPLS_v131(t(X1), t(X2), Y1, Y2, k, cortest=TRUE)
set.seed(1)   # irlba start vector (the stored run had no fixed seed)
old_main <- .guidedPLS(t(X1), t(X2), Y1, Y2, k, cortest=TRUE)
saveRDS(new_main, file.path(outdir, "main_guided_pls_v131.rds"))

cmp_main <- function(O, N, cmp){
    r <- cmp_factor(O$loading1, O$loading2, O$res$d, N$loading1, N$loading2,
        N$res$d, "loading")
    addf("main", cmp, r); s <- r$signs
    for(q in c("score1", "score2", "score_cor1", "score_cor2", "cor1", "cor2"))
        addn("main", cmp, cmp_num(flip(O[[q]], s), N[[q]], paste0(q, "_signaligned")))
    for(q in c("score1", "score2", "cor1", "cor2"))
        addn("main", cmp, cmp_num(O[[q]], N[[q]], paste0(q, "_raw")))
    for(q in c("pval1", "pval2", "qval1", "qval2"))
        addn("main", cmp, cmp_num(O[[q]], N[[q]], q))
    # significance calls at the usual thresholds (discrete)
    for(q in c("qval1", "qval2")) for(a in c(0.05, 0.1))
        addn("main", cmp, data.frame(quantity=sprintf("%s<%g_calls_changed", q, a),
            n=length(O[[q]]), n_old=sum(O[[q]] < a), n_new=sum(N[[q]] < a),
            n_exact=sum((O[[q]] < a) == (N[[q]] < a)), max_abs=NA, max_rel=NA,
            n_exceed=sum((O[[q]] < a) != (N[[q]] < a)),
            nonfinite_pattern_equal=TRUE, n_nonfinite=0,
            pass=all((O[[q]] < a) == (N[[q]] < a))))
    addt("main", cmp, O$loading1, N$loading1, O$loading2, N$loading2)
    # every rank-based downstream (geneset top-100/500 by max |loading|, AUROC)
    mo1 <- apply(abs(O$loading1), 1, max); mn1 <- apply(abs(N$loading1), 1, max)
    mo2 <- apply(abs(O$loading2), 1, max); mn2 <- apply(abs(N$loading2), 1, max)
    cnt <- function(q, nd) data.frame(quantity=q, n=NA, n_old=NA, n_new=NA,
        n_exact=NA, max_abs=NA, max_rel=NA, n_exceed=nd,
        nonfinite_pattern_equal=TRUE, n_nonfinite=0, pass=nd == 0)
    topi <- function(m, K) order(m, decreasing=TRUE)[seq_len(K)]
    for(K in c(100, 200, 500)){
        addn("main", cmp, cnt(sprintf("maxabs_top%d_set_At_ndiff", K),
            length(setdiff(topi(mo1, K), topi(mn1, K)))))
        addn("main", cmp, cnt(sprintf("maxabs_top%d_set_Pj_ndiff", K),
            length(setdiff(topi(mo2, K), topi(mn2, K)))))
    }
    addn("main", cmp, data.frame(quantity="maxabs_full_order_identical_At_Pj",
        n=length(mo1) + length(mo2), n_old=NA, n_new=NA, n_exact=NA, max_abs=NA, max_rel=NA,
        n_exceed=NA, nonfinite_pattern_equal=TRUE, n_nonfinite=0,
        pass=identical(order(mo1, decreasing=TRUE), order(mn1, decreasing=TRUE)) &&
             identical(order(mo2, decreasing=TRUE), order(mn2, decreasing=TRUE))))
}
cmp_main(S, new_main, "stored_vs_v131")
cmp_main(old_main, new_main, "oldrerun_vs_v131")
cmp_main(S, old_main, "stored_vs_oldrerun")

# Main-analysis evaluation (factor specificity, as src/evaluate_factor_specificity.R)
fs_saved <- read.csv(paste0("output/", sample, "/evaluation/factor_specificity.csv"))
fs_saved <- fs_saved[fs_saved$method == "guided_pls", ]
main_eval <- function(W1, W2){
    rownames(W1) <- g1; rownames(W2) <- g2
    E1 <- enrichment_matrix(W1, deg_at, g1); E2 <- enrichment_matrix(W2, deg_pj, g2)
    list(E1=E1, E2=E2, m=metrics_from_E(E1, E2))
}
me_new <- main_eval(new_main$loading1, new_main$loading2)
me_stored <- main_eval(S$loading1, S$loading2)
long <- function(E, sp) data.frame(species=sp, dim=rep(seq_len(nrow(E)), ncol(E)),
    condition=rep(colnames(E), each=nrow(E)), neg_log10_p=as.vector(E))
ml_new <- rbind(long(me_new$E1, "At"), long(me_new$E2, "Pj"))
key <- function(x) paste(x$species, x$dim, x$condition)
ml_new$saved <- fs_saved$neg_log10_p[match(key(ml_new), key(fs_saved))]
ml_new$recomputed_from_stored <- rbind(long(me_stored$E1, "At"), long(me_stored$E2, "Pj"))$neg_log10_p
write.csv(cbind(sample=sample, ml_new), file.path(outdir, "main_enrichment_compare.csv"), row.names=FALSE)
addn("main_eval", "stored_csv_vs_v131", cmp_num(ml_new$saved, ml_new$neg_log10_p, "neg_log10_p"))
addn("main_eval", "stored_csv_vs_recomputed_stored", cmp_num(ml_new$saved,
    ml_new$recomputed_from_stored, "neg_log10_p"))
sum_saved <- read.csv(paste0("output/", sample, "/evaluation/factor_specificity_summary.csv"))
sum_saved <- sum_saved[sum_saved$method == "guided_pls", ]
conc_saved <- read.csv(paste0("output/", sample, "/evaluation/factor_concordance.csv"))
conc_saved <- conc_saved[conc_saved$method == "guided_pls", ]
mm <- me_new$m; ms <- me_stored$m
main_metrics <- data.frame(sample=sample,
    metric=c("FS_At", "FS_Pj", "FS", "n_distinct_At", "n_distinct_Pj", "CFC_index", "CFC_set",
             "best_At", "best_Pj"),
    stored_csv=c(sum_saved$mean_specificity[sum_saved$species == "At"],
        sum_saved$mean_specificity[sum_saved$species == "Pj"],
        mean(sum_saved$mean_specificity),
        sum_saved$n_distinct[sum_saved$species == "At"], sum_saved$n_distinct[sum_saved$species == "Pj"],
        conc_saved$concordance_rate, NA, NA, NA),
    recomputed_from_stored_loadings=c(ms$FS_At, ms$FS_Pj, ms$FS, ms$n_distinct_At,
        ms$n_distinct_Pj, ms$CFC_index, ms$CFC_set, ms$best_At, ms$best_Pj),
    v131=c(mm$FS_At, mm$FS_Pj, mm$FS, mm$n_distinct_At, mm$n_distinct_Pj, mm$CFC_index,
        mm$CFC_set, mm$best_At, mm$best_Pj))
write.csv(main_metrics, file.path(outdir, "main_metrics_compare.csv"), row.names=FALSE)

####################################
# B. revision/compare: 4 target methods
####################################
L_saved <- local({ e <- new.env(); load(paste0("output/", sample,
    "/revision/compare/loadings.RData"), envir=e); e$L })
targets <- c("guided_pls", "guided_pls_classnorm", "aggpca", "aggpca_ls")
old_fit <- list(); new_fit <- list()
old_fit$guided_pls <- fit_guided_pls(X1, X2, Y1, Y2, 4)
new_fit$guided_pls <- fit_guided_pls_v131(X1, X2, Y1, Y2, 4)
old_fit$guided_pls_classnorm <- fit_guided_pls(X1, X2, Y1, Y2, 4, normalize=TRUE)
new_fit$guided_pls_classnorm <- fit_guided_pls_v131(X1, X2, Y1, Y2, 4, normalize=TRUE)
old_fit$aggpca <- fit_aggpca_old_full(X1, X2, Y1, Y2, 4, "unit")
new_fit$aggpca <- fit_aggpca_v131(X1, X2, Y1, Y2, 4, "unit")
old_fit$aggpca_ls <- fit_aggpca_old_full(X1, X2, Y1, Y2, 4, "ls")
new_fit$aggpca_ls <- fit_aggpca_v131(X1, X2, Y1, Y2, 4, "ls")

catrec <- list()
for(m in targets){
    O <- old_fit[[m]]; N <- new_fit[[m]]
    if(grepl("^guided", m)){
        addn(m, "oldrerun_vs_v131", cmp_num(O$A1, N$A1, "A1_input"))
        addn(m, "oldrerun_vs_v131", cmp_num(O$A2, N$A2, "A2_input"))
        addn(m, "oldrerun_vs_v131", cmp_num(O$d, cross_svd_full_v131(N$A1, N$A2)$d, "d_full_spectrum"))
        r <- cmp_factor(O$W1, O$W2, O$d, N$W1, N$W2, N$d, "W")
        addf(m, "oldrerun_vs_v131", r)
    }else{
        for(q in c("mu1", "mu2", "b1", "b2")) addn(m, "oldrerun_vs_v131", cmp_num(O[[q]], N[[q]], q))
        nd <- min(length(O$d), length(N$d))
        addn(m, "oldrerun_vs_v131", cmp_num(O$d[seq_len(nd)], N$d[seq_len(nd)], "d_all_returned"))
        addn(m, "oldrerun_vs_v131", data.frame(quantity="length_d_old_new", n=NA, n_old=length(O$d),
            n_new=length(N$d), n_exact=NA, max_abs=NA, max_rel=NA, n_exceed=NA,
            nonfinite_pattern_equal=TRUE, n_nonfinite=0, pass=NA))
        r <- cmp_factor(O$L1, O$L2, O$d, N$L1, N$L2, N$d, "L")
        addf(m, "oldrerun_vs_v131", r); s <- r$signs
        for(q in c("P1", "P2", "W1", "W2", "scoreX1", "scoreX2", "scoreYX1", "scoreYX2"))
            addn(m, "oldrerun_vs_v131", cmp_num(flip(O[[q]], s), N[[q]], paste0(q, "_signaligned")))
        catrec[[m]] <- cbind(sample=sample, method=m, merge(N$map, N$categories,
            by.x="shared", by.y="category"), k=N$k, rank=N$rank,
            warnings=paste(N$warnings, collapse=" | "))
    }
    # stored W (loadings.RData) vs v1.3.1 W; stored vs old re-run
    Ws <- L_saved[[m]]
    rr <- cmp_factor(Ws$At, Ws$Pj, rep(1, 4), N$W1, N$W2, rep(1, 4), "W")
    rr$num <- rr$num[rr$num$quantity != "d", ]
    addf(m, "stored_vs_v131", rr)
    rr2 <- cmp_factor(Ws$At, Ws$Pj, rep(1, 4), O$W1, O$W2, rep(1, 4), "W")
    rr2$num <- rr2$num[rr2$num$quantity != "d", ]
    addf(m, "stored_vs_oldrerun", rr2)
    addt(m, "stored_vs_v131", Ws$At, N$W1, Ws$Pj, N$W2)
    addt(m, "oldrerun_vs_v131", O$W1, N$W1, O$W2, N$W2)
}
write.csv(do.call(rbind, catrec), file.path(outdir, "aggrpca_categories.csv"), row.names=FALSE)

# Evaluation with the new loadings (identical evaluation code)
nm <- function(W, g){ rownames(W) <- g; W }
L_new <- lapply(targets, function(m) list(At=nm(new_fit[[m]]$W1, g1), Pj=nm(new_fit[[m]]$W2, g2)))
names(L_new) <- targets
saveRDS(L_new, file.path(outdir, "compare_loadings_v131.rds"))
ev_new <- evaluate_all(L_new, deg_at, deg_pj, g1, g2, dup_groups=dup)
met_saved <- read.csv(paste0("output/", sample, "/revision/compare/metrics.csv"), stringsAsFactors=FALSE)
met_saved <- met_saved[met_saved$method %in% targets, ]
met_new <- cbind(sample=sample, ev_new$metrics)
write.csv(met_new, file.path(outdir, "compare_metrics_v131.csv"), row.names=FALSE)
cm <- cmp_metrics(met_saved, met_new, c("method", "condition_set"))
write.csv(cbind(sample=sample, cm$rows), file.path(outdir, "compare_metrics_diff.csv"), row.names=FALSE)
write.csv(cbind(sample=sample, cm$keys), file.path(outdir, "compare_metrics_keys.csv"), row.names=FALSE)
en_saved <- read.csv(paste0("output/", sample, "/revision/compare/enrichment.csv"), stringsAsFactors=FALSE)
en_saved <- en_saved[en_saved$method %in% targets, ]
en_new <- cbind(sample=sample, ev_new$enrichment)
kk <- function(x) paste(x$method, x$species, x$dim, x$condition)
en <- data.frame(key=kk(en_saved), stored=en_saved$neg_log10_p,
    v131=en_new$neg_log10_p[match(kk(en_saved), kk(en_new))])
en$absdiff <- abs(en$stored - en$v131)
write.csv(cbind(sample=sample, en), file.path(outdir, "compare_enrichment_diff.csv"), row.names=FALSE)
addn("compare_eval", "stored_vs_v131", cmp_num(en$stored, en$v131, "enrichment_neg_log10_p"))
addn("compare_eval", "stored_vs_v131", data.frame(quantity="enrichment_keys", n=nrow(en_saved),
    n_old=nrow(en_saved), n_new=nrow(en_new), n_exact=NA, max_abs=NA, max_rel=NA,
    n_exceed=sum(is.na(en$v131)) + sum(!kk(en_new) %in% kk(en_saved)),
    nonfinite_pattern_equal=TRUE, n_nonfinite=0,
    pass=nrow(en_saved) == nrow(en_new) && !anyNA(en$v131)))

####################################
# C. Reference only: public guidedPLS(solver="qr") on the same data. It
#    row-standardises X and Y before aggregation, so it is NOT the bulk
#    definition; not used for the reproduction verdict or the timings.
####################################
pub <- guidedPLS(t(X1), t(X2), Y1, Y2, k=4, solver="qr")
Lp <- list(guided_pls_public_api=list(At=nm(pub$loadingYX1, g1), Pj=nm(pub$loadingYX2, g2)))
ev_pub <- evaluate_all(Lp, deg_at, deg_pj, g1, g2, dup_groups=dup)$metrics
cosv <- function(A, B) abs(colSums(A * B)) / sqrt(colSums(A^2) * colSums(B^2))
tsp <- cmp_topsets(nm(new_main$loading1, g1), Lp[[1]]$At, 200, "At")
tsp2 <- cmp_topsets(nm(new_main$loading2, g2), Lp[[1]]$Pj, 200, "Pj")
write.csv(cbind(sample=sample, ev_pub,
    abs_cos_vs_bulk_At=paste(signif(cosv(new_main$loading1, pub$loadingYX1), 4), collapse=";"),
    abs_cos_vs_bulk_Pj=paste(signif(cosv(new_main$loading2, pub$loadingYX2), 4), collapse=";"),
    top200_ndiff_At=paste(tsp$n_diff, collapse=";"), top200_ndiff_Pj=paste(tsp2$n_diff, collapse=";"),
    d_public=paste(signif(pub$res$d, 6), collapse=";"),
    d_bulk=paste(signif(new_main$res$d, 6), collapse=";")),
    file.path(outdir, "public_api_reference.csv"), row.names=FALSE)

####################################
write.csv(do.call(rbind, num), file.path(outdir, "numeric.csv"), row.names=FALSE)
write.csv(do.call(rbind, dg), file.path(outdir, "order_diag.csv"), row.names=FALSE)
write.csv(do.call(rbind, ts), file.path(outdir, "topsets.csv"), row.names=FALSE)
env_record(file.path(outdir, "sessionInfo.txt"))
x <- do.call(rbind, num)
print(x[!grepl("_raw$", x$quantity), c("part", "comparison", "quantity",
    "max_abs", "max_rel", "n_exceed", "pass")], row.names=FALSE)
print(cm$keys); print(table(cm$rows$all_ok))
print(main_metrics)
cat("done\n")
