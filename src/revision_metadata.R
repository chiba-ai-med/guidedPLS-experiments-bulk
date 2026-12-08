# Metadata structure analyses for C = YX1^T YX2 (Reviewer 1 #7, Reviewer 2 #1)
#  (1) per-category contribution to C and leave-one-category-out influence
#  (2) granularity: alternative shared metadata schemes (number of categories I)
#  (3) imbalance (grafting only, balanced design): random down-sampling of
#      categories to one replicate; class-size-normalised Y as a SEPARATE
#      sensitivity variant (the original definition is unchanged).
# Evaluation always uses the stored full-data DEG sets (output/{sample}/deg).
# Random numbers: only in (3); seed = 20261208 + replicate index (recorded).
# Usage: Rscript src/revision_metadata.R {sample} {outdir}
source("src/revision_functions.R")
args <- commandArgs(trailingOnly=TRUE)
sample <- args[1]; outdir <- args[2]
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)
d <- new.env(); load(paste0("data/", sample, ".RData"), envir=d); d <- as.list(d)
X1 <- d$scaled_X_At; X2 <- d$scaled_X_Pj
conds <- d$deg_conditions
rd <- function(sp, cond){ e <- new.env()
    load(paste0("output/", sample, "/deg/", sp, "_", cond, ".RData"), envir=e)
    t <- e$deg@.Data[[1]]; rownames(t[t$FDR < 0.05 & abs(t$logFC) > 1, ]) }
deg_at <- lapply(conds, function(c) rd("at", c)); names(deg_at) <- conds
deg_pj <- lapply(conds, function(c) rd("pj", c)); names(deg_pj) <- conds
idx_at <- deg_condition_index(sample, "at", list2env(d))
dup <- duplicate_groups(idx_at, ncol(X1)); if(length(dup) == length(conds)) dup <- NULL

subspace_sim <- function(A, B){   # mean squared cosine of principal angles
    qa <- qr.Q(qr(A)); qb <- qr.Q(qr(B))
    sum(svd(t(qa) %*% qb)$d^2) / min(ncol(A), ncol(B))
}
spectrum <- function(Y1, Y2, normalize=FALSE){
    A1 <- .YX(X1, Y1, normalize); A2 <- .YX(X2, Y2, normalize)
    .cross_svd(A1, A2, 1)$d
}

####################################
# (1) Category contributions (current Y_all)
#     C = sum_c a_c b_c^T, a_c / b_c = row c of YX1 / YX2
####################################
contrib <- function(Y1, Y2, normalize){
    A1 <- .YX(X1, Y1, normalize); A2 <- .YX(X2, Y2, normalize)
    k <- min(4, sum(spectrum(Y1, Y2, normalize) > 1e-8))
    full <- .cross_svd(A1, A2, k)
    raw1 <- t(if(normalize) sweep(Y1, 2, colSums(Y1), "/") else Y1) %*% t(X1)
    raw2 <- t(if(normalize) sweep(Y2, 2, colSums(Y2), "/") else Y2) %*% t(X2)
    w <- sqrt(rowSums(A1^2)) * sqrt(rowSums(A2^2))
    loco <- sapply(seq_len(ncol(Y1)), function(c){
        f <- fit_guided_pls(X1, X2, Y1[, -c, drop=FALSE], Y2[, -c, drop=FALSE], k, normalize)
        1 - mean(c(subspace_sim(full$u, f$W1), subspace_sim(full$v, f$W2)))
    })
    data.frame(sample=sample, Y_definition=ifelse(normalize, "class_size_normalised", "original_sum"),
        category=colnames(Y1), category_Pj=colnames(Y2),
        n_At=colSums(Y1), n_Pj=colSums(Y2),
        raw_norm_At=sqrt(rowSums(raw1^2)), raw_norm_Pj=sqrt(rowSums(raw2^2)),
        scaled_norm_At=sqrt(rowSums(A1^2)), scaled_norm_Pj=sqrt(rowSums(A2^2)),
        weight_share=w / sum(w),
        loco_subspace_change=loco, k=k)
}
ct <- rbind(contrib(d$Y_At_all, d$Y_Pj_all, FALSE), contrib(d$Y_At_all, d$Y_Pj_all, TRUE))
write.csv(ct, file.path(outdir, "category_contribution.csv"), row.names=FALSE)

####################################
# (2) Granularity schemes (columns shared by At and Pj, aligned by position)
####################################
cross <- function(A, B){
    out <- do.call(cbind, lapply(seq_len(ncol(A)), function(i)
        sapply(seq_len(ncol(B)), function(j) A[, i] * B[, j])))
    colnames(out) <- as.vector(t(outer(colnames(A), colnames(B), paste, sep="x")))
    out
}
if(sample == "parasitism1"){
    sch <- list(
        time=list(d$Y_At_time, d$Y_Pj_time),
        parasitism=list(d$Y_At_parasm, d$Y_Pj_parasm),
        wol=list(d$Y_At_wol, d$Y_Pj_wol),
        time_plus_parasitism=list(cbind(d$Y_At_time, d$Y_At_parasm), cbind(d$Y_Pj_time, d$Y_Pj_parasm)),
        all_original=list(d$Y_At_all, d$Y_Pj_all),
        time_x_parasitism=list(cross(d$Y_At_time, d$Y_At_parasm), cross(d$Y_Pj_time, d$Y_Pj_parasm)))
}else{
    coarse <- function(Yt){ out <- cbind(
        "0-2d"=rowSums(Yt[, c("0d", "1d", "2d")]),
        "3-6d"=rowSums(Yt[, c("3d", "4d", "5d", "6d")]),
        "7-14d"=rowSums(Yt[, c("7d", "14d")])); out }
    sch <- list(
        graft=list(d$Y_At_graft, d$Y_Pj_graft),
        time_coarse3=list(coarse(d$Y_At_time), coarse(d$Y_Pj_time)),
        time_coarse3_plus_graft=list(cbind(coarse(d$Y_At_time), d$Y_At_graft),
                                     cbind(coarse(d$Y_Pj_time), d$Y_Pj_graft)),
        time9=list(d$Y_At_time, d$Y_Pj_time),
        all_original=list(d$Y_At_all, d$Y_Pj_all))
}
gran <- list(); spec <- list()
for(s in names(sch)){
    Y1 <- sch[[s]][[1]]; Y2 <- sch[[s]][[2]]
    sv <- spectrum(Y1, Y2)
    r <- sum(sv > 1e-8 * sv[1]); k <- min(4, r)
    spec[[s]] <- data.frame(sample=sample, scheme=s, I=ncol(Y1), component=seq_along(sv),
        singular_value=sv, prop=sv^2 / sum(sv^2))
    dd <- d; dd$Y_At_all <- Y1; dd$Y_Pj_all <- Y2
    L <- list()
    gp <- fit_guided_pls(X1, X2, Y1, Y2, k); L$guided_pls <- list(At=gp$W1, Pj=gp$W2)
    gn <- fit_guided_pls(X1, X2, Y1, Y2, k, TRUE); L$guided_pls_classnorm <- list(At=gn$W1, Pj=gn$W2)
    ap <- fit_agg_pca(X1, X2, Y1, Y2, k); L$agg_pca <- list(At=ap$W1, Pj=ap$W2)
    cc <- fit_guided_cca(X1, X2, Y1, Y2, k, lw_tau(X1), lw_tau(X2)); L$guided_cca_lw <- list(At=cc$W1, Pj=cc$W2)
    for(m in names(L)){ rownames(L[[m]]$At) <- rownames(X1); rownames(L[[m]]$Pj) <- rownames(X2) }
    ev <- evaluate_all(L, deg_at, deg_pj, rownames(X1), rownames(X2), dup_groups=dup)$metrics
    gran[[s]] <- cbind(sample=sample, scheme=s, I=ncol(Y1),
        min_class_At=min(colSums(Y1)), max_class_At=max(colSums(Y1)),
        min_class_Pj=min(colSums(Y2)), max_class_Pj=max(colSums(Y2)),
        rank_C=r, top4_sv_prop=sum(sv[seq_len(k)]^2) / sum(sv^2), ev)
}
write.csv(do.call(rbind, gran), file.path(outdir, "granularity_metrics.csv"), row.names=FALSE)
write.csv(do.call(rbind, spec), file.path(outdir, "granularity_spectrum.csv"), row.names=FALSE)

####################################
# (3) Imbalance simulation (grafting: 4 replicates in every time category)
####################################
if(sample == "grafting"){
    tl <- colnames(d$Y_At_time)
    base_seed <- 20261208L; n_rep <- 20L; n_down <- 3L; keep <- 1L
    sim <- list()
    fit4 <- function(Y1, Y2, xa, xp){
        L <- list()
        gp <- fit_guided_pls(xa, xp, Y1, Y2, 4); L$guided_pls <- list(At=gp$W1, Pj=gp$W2)
        gn <- fit_guided_pls(xa, xp, Y1, Y2, 4, TRUE); L$guided_pls_classnorm <- list(At=gn$W1, Pj=gn$W2)
        ap <- fit_agg_pca(xa, xp, Y1, Y2, 4); L$agg_pca <- list(At=ap$W1, Pj=ap$W2)
        cc <- fit_guided_cca(xa, xp, Y1, Y2, 4, lw_tau(xa), lw_tau(xp)); L$guided_cca_lw <- list(At=cc$W1, Pj=cc$W2)
        for(m in names(L)){ rownames(L[[m]]$At) <- rownames(xa); rownames(L[[m]]$Pj) <- rownames(xp) }
        L
    }
    capture <- function(best, cats){
        b <- unlist(strsplit(best, ";")); b[b %in% c("0d|graft", "graft")] <- "0d"
        mean(cats %in% b)
    }
    cen <- function(X) t(scale(t(X), center=TRUE, scale=FALSE))
    full_L <- fit4(d$Y_At_all, d$Y_Pj_all, X1, X2)
    full_ev <- evaluate_all(full_L, deg_at, deg_pj, rownames(X1), rownames(X2), dup_groups=dup)$metrics
    full_ev <- full_ev[full_ev$condition_set == "merged_duplicates", ]
    for(r in seq_len(n_rep)){
        seed <- base_seed + r
        set.seed(seed)
        down <- sort(sample(tl, n_down))
        # replicate kept in a down-sampled category (same replicate number in
        # both species, so a shared 'bo' library is kept or dropped jointly)
        rep_keep <- sample(1:4, 1)
        drop_At <- unlist(lapply(down, function(t){
            cn <- rownames(d$Y_At_time)[d$Y_At_time[, t] == 1]; cn[-rep_keep] }))
        drop_Pj <- unlist(lapply(down, function(t){
            cn <- rownames(d$Y_Pj_time)[d$Y_Pj_time[, t] == 1]; cn[-rep_keep] }))
        ka <- !(colnames(X1) %in% drop_At); kp <- !(colnames(X2) %in% drop_Pj)
        xa <- cen(d$X_At[, ka]); xp <- cen(d$X_Pj[, kp])
        Y1 <- d$Y_At_all[ka, ]; Y2 <- d$Y_Pj_all[kp, ]
        L <- fit4(Y1, Y2, xa, xp)
        ev <- evaluate_all(L, deg_at, deg_pj, rownames(X1), rownames(X2), dup_groups=dup)$metrics
        ev <- ev[ev$condition_set == "merged_duplicates", ]
        for(i in seq_len(nrow(ev))){
            m <- ev$method[i]; f <- full_ev[full_ev$method == m, ]
            cap_imb <- mean(c(capture(ev$best_At[i], down), capture(ev$best_Pj[i], down)))
            cap_full <- mean(c(capture(f$best_At, down), capture(f$best_Pj, down)))
            sim[[length(sim) + 1]] <- data.frame(sample=sample, replicate=r, seed=seed,
                downsampled=paste(down, collapse=";"), kept_replicate=rep_keep,
                n_At=sum(ka), n_Pj=sum(kp), method=m,
                FS=ev$FS[i], CFC_index=ev$CFC_index[i], CFC_set=ev$CFC_set[i],
                FS_full=f$FS, CFC_index_full=f$CFC_index,
                capture_downsampled=cap_imb, capture_same_categories_full=cap_full,
                best_At=ev$best_At[i], best_Pj=ev$best_Pj[i])
        }
    }
    write.csv(do.call(rbind, sim), file.path(outdir, "imbalance_simulation.csv"), row.names=FALSE)
}
cat("done\n")
