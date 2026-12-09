####################################################################
# Revision (Bioinformatics BIOINF-2026-2613) — shared functions
#
# Conventions (identical to the original pipeline unless stated):
#   X (genes x samples): log10(TPM + 1), top-5000 HVGs, gene-centred
#                         (= scaled_X_At / scaled_X_Pj in data/{sample}.RData)
#   Y (samples x I)     : one-hot metadata, columns shared by At and Pj
#   Loadings            : genes x k, evaluated with |loading| (sign-free)
#
# Nothing in this file writes to disk.
####################################################################
suppressPackageStartupMessages({
    library("edgeR")
})

####################################
# Metadata-aggregated cross-product (same as .guidedPLS in Functions.R)
#   YX = scale(t(Y) %*% t(Xc))  : I x p, each gene standardised across
#   the I metadata columns. Y is NOT normalised by class size (sums),
#   unless normalize=TRUE (sensitivity analysis only).
####################################
.YX <- function(Xc, Y, normalize=FALSE){
    if(normalize){
        Y <- sweep(Y, 2, pmax(colSums(Y), 1), "/")
    }
    A <- scale(t(Y) %*% t(Xc), center=TRUE, scale=TRUE)
    A[!is.finite(A)] <- 0
    A
}

# Exact SVD of G1^T G2 (p1 x p2) through I x I cores (I << p)
.cross_svd <- function(G1, G2, k){
    q1 <- qr(t(G1)); q2 <- qr(t(G2))
    Q1 <- qr.Q(q1); R1 <- qr.R(q1)[, order(q1$pivot), drop=FALSE]
    Q2 <- qr.Q(q2); R2 <- qr.R(q2)[, order(q2$pivot), drop=FALSE]
    s <- svd(R1 %*% t(R2))
    list(u=Q1 %*% s$u[, seq_len(k), drop=FALSE],
         v=Q2 %*% s$v[, seq_len(k), drop=FALSE],
         d=s$d)
}

.unit_cols <- function(W){
    n <- sqrt(colSums(W^2)); n[n == 0] <- 1
    sweep(W, 2, n, "/")
}

####################################
# guided-PLS: SVD of C = YX1^T YX2  (max tr(W1^T C W2), W^T W = I)
####################################
fit_guided_pls <- function(X1, X2, Y1, Y2, k, normalize=FALSE){
    A1 <- .YX(X1, Y1, normalize); A2 <- .YX(X2, Y2, normalize)
    s <- .cross_svd(A1, A2, k)
    list(W1=s$u, W2=s$v, d=s$d, A1=A1, A2=A2)
}

####################################
# Metadata-guided regularised CCA (same cross term as guided-PLS)
# v2: NOT part of the comparison (see plot/Figures/revision_bulk.md). Kept so
# the archived v1 results can be reproduced: fit_all(..., with_cca=TRUE).
#   max tr(W1^T YX1^T YX2 W2)
#   s.t. W_s^T B_s W_s = I,  B_s = (1 - tau) S_s / mu_s + tau * I
#   S_s = sample covariance of X_s (genes x genes), mu_s = tr(S_s) / p
#   tau = 1 -> guided-PLS ; tau -> 0 -> (ill-posed when p >> n) CCA
# Computed exactly in the sample space (p = 5000 never densified).
####################################
.whitener <- function(Xc, tau){
    # Xc: genes x samples (gene-centred). Returns function g(A) = A B^{-1/2}
    n <- ncol(Xc); p <- nrow(Xc)
    sv <- svd(Xc)
    r <- sum(sv$d > 1e-8 * sv$d[1])
    V <- sv$u[, seq_len(r), drop=FALSE]          # genes x r
    ev <- sv$d[seq_len(r)]^2 / (n - 1)           # eigenvalues of S
    mu <- sum(ev) / p
    f <- ((1 - tau) * ev / mu + tau)^(-1/2)
    function(A){
        AV <- A %*% V
        if(tau > 0){
            AV %*% (f * t(V)) + tau^(-1/2) * (A - AV %*% t(V))
        }else{
            AV %*% (f * t(V))
        }
    }
}

# Ledoit-Wolf shrinkage intensity towards mu * I (computed in sample space)
lw_tau <- function(Xc){
    X <- t(Xc); n <- nrow(X); p <- ncol(X)
    G <- X %*% t(X)
    S_F2 <- sum(G^2) / (n - 1)^2
    mu <- sum(diag(G)) / (n - 1) / p
    d2 <- S_F2 - p * mu^2
    xSx <- rowSums(G^2) / (n - 1)
    b2 <- sum(diag(G)^2 - 2 * xSx + S_F2) / n^2
    min(1, max(0, b2 / d2))
}

fit_guided_cca <- function(X1, X2, Y1, Y2, k, tau1, tau2, structure=FALSE){
    A1 <- .YX(X1, Y1); A2 <- .YX(X2, Y2)
    g1 <- .whitener(X1, tau1); g2 <- .whitener(X2, tau2)
    G1 <- g1(A1); G2 <- g2(A2)
    s <- .cross_svd(G1, G2, k)
    # W = B^{-1/2} u  (B^{-1/2} symmetric, so W^T = u^T B^{-1/2} = g(u^T))
    W1 <- t(g1(t(s$u))); W2 <- t(g2(t(s$v)))
    out <- list(W1=.unit_cols(W1), W2=.unit_cols(W2), d=s$d,
        tau1=tau1, tau2=tau2)
    if(structure){
        # structure coefficients ~ S W (gene-wise covariance with the score)
        out$S1 <- .unit_cols(X1 %*% (t(X1) %*% W1))
        out$S2 <- .unit_cols(X2 %*% (t(X2) %*% W2))
    }
    out
}

####################################
# Metadata-aggregated PCA — main definition (v2), ported unchanged from
# guidedPLS-experiments-sim src/revision/methods.R::fit_aggpca
# (docs/revision_methods_formulation.md section 3). Orientation here:
# X genes x samples, so A_m = D_m^{-1} Y_m^T X_m^T.
#   1. category means A_m (I x p_m)
#   2. centre across categories by the unweighted mean of category means mu_m
#   3. block scaling b_m = ||A_m^c||_F,  B_m = A_m^c / b_m
#   4. SVD  [B_1 B_2] = V S L^T,  split L into L_1 (p1 x k), L_2 (p2 x k)
#   5. projection of samples ((x - mu_m) / b_m):
#        proj="unit": Z_m = X~_m L_m diag(1/||l_mj||)          (aggpca)
#        proj="ls"  : Z_m = X~_m L_m (L_m^T L_m)^{-1}           (aggpca_ls)
#      "ls" maps the category centroids of both species to the same
#      coordinates V S.
# The FS / CFC metrics need a gene-level weight per dimension. We use the
# projection matrix P_m that defines the score (L_m for unit, and
# L_m (L_m^T L_m)^{-1} for ls), with columns scaled to unit norm. Scaling does
# not change the |weight| ranking, and 1/b_m is a scalar. For "ls" the columns
# are mixed, so the ranking differs from "unit".
####################################
# genestd=TRUE ([sens.] aggpca_genestd, NOT part of the sim definition): after
# step 2 each gene is also scaled to unit SD across categories (as guided-PLS
# does). This isolates the effect of gene-wise standardisation. Only used with
# proj="unit". As in guided-PLS (this repo and the package), the gene weights
# are the singular vectors in the standardised space (L), not L / s_g. L / s_g
# up-weights genes with near-zero between-category SD and was rejected:
# grafting FS = 0.50.
fit_aggpca <- function(X1, X2, Y1, Y2, k, proj="unit", genestd=FALSE){
    prep <- function(Xc, Y){
        X <- t(Xc)                                   # samples x genes
        nk <- colSums(Y)
        A <- crossprod(Y, X) / pmax(nk, 1)           # I x p category means
        present <- nk > 0
        mu <- colMeans(A[present, , drop=FALSE])
        Ac <- sweep(A, 2, mu)
        Ac[!present, ] <- 0
        sg <- rep(1, ncol(Ac))
        if(genestd){
            sg <- sqrt(colSums(Ac[present, , drop=FALSE]^2) / (sum(present) - 1))
            sg[sg == 0] <- 1
            Ac <- sweep(Ac, 2, sg, "/")
        }
        b <- sqrt(sum(Ac^2))
        list(B=Ac / b, mu=mu, b=b, sg=sg)
    }
    a1 <- prep(X1, Y1); a2 <- prep(X2, Y2)
    p1 <- nrow(X1)
    sv <- svd(cbind(a1$B, a2$B))                     # I x (p1+p2), I small
    if(ncol(sv$v) < k) stop("aggpca: k exceeds the number of categories")
    L1 <- sv$v[seq_len(p1), seq_len(k), drop=FALSE]
    L2 <- sv$v[p1 + seq_len(nrow(X2)), seq_len(k), drop=FALSE]
    P <- function(Lm) if(proj == "unit") .unit_cols(Lm) else Lm %*% solve(crossprod(Lm))
    P1 <- P(L1); P2 <- P(L2)
    list(W1=.unit_cols(P1), W2=.unit_cols(P2), P1=P1, P2=P2, L1=L1, L2=L2,
         d=sv$d, mu1=a1$mu, mu2=a2$mu, b1=a1$b, b2=a2$b, V=sv$u)
}

####################################
# [Sensitivity, v1 definition] aggregated PCA on the guided-PLS input:
# SVD of [YX1, YX2] (I x (p1+p2)), where YX uses category sums with each
# gene standardised across categories. This is the v1 `agg_pca`, renamed to
# `agg_pca_yx` in v2.
####################################
fit_agg_pca <- function(X1, X2, Y1, Y2, k){
    A1 <- .YX(X1, Y1); A2 <- .YX(X2, Y2)
    s <- svd(cbind(A1, A2), nu=0, nv=k)
    p1 <- ncol(A1)
    list(W1=.unit_cols(s$v[seq_len(p1), , drop=FALSE]),
         W2=.unit_cols(s$v[-seq_len(p1), , drop=FALSE]), d=s$d)
}

####################################
# Within-species baselines (reproduce src/guided_pca.R, src/pca.R)
####################################
fit_guided_pca <- function(Xc, Y, k=NULL){
    s <- svd(Xc %*% scale(Y, center=TRUE, scale=TRUE))
    if(is.null(k)) k <- ncol(s$u)
    s$u[, seq_len(k), drop=FALSE]
}
fit_pca <- function(Xc, k){
    svd(Xc, nu=k, nv=0)$u
}
# RBH-PLS (reproduces src/rbh_pls.R + loading definition of
# src/evaluate_factor_specificity.R)
fit_rbh_pls <- function(X1r, X2r, k){
    s <- svd(t(X1r) %*% X2r)
    list(W1=X1r %*% s$u[, seq_len(k)], W2=X2r %*% s$v[, seq_len(k)])
}

####################################
# Label-only reference: one "dimension" per evaluation condition,
# loading = difference of group means (in vs out) of log-expression.
# It reads the evaluation labels directly, so it is a ceiling /
# circularity check for the metrics, NOT a competing method.
####################################
fit_label_contrast <- function(Xc, idx_list){
    sapply(idx_list, function(idx){
        rowMeans(Xc[, idx, drop=FALSE]) - rowMeans(Xc[, -idx, drop=FALSE])
    })
}

####################################
# DEG (identical settings to src/deg.R)
####################################
deg_genes <- function(counts, index1, fdr=0.05, lfc=1){
    group <- rep("A", ncol(counts)); group[index1] <- "B"
    group <- factor(group)
    design <- model.matrix(~ group)
    d <- DGEList(counts=counts, group=group)
    d <- calcNormFactors(d)
    d <- estimateDisp(d, design)
    fit <- glmFit(d, design)
    lrt <- glmLRT(fit, coef=2)
    tt <- topTags(lrt, n=nrow(lrt))$table
    rownames(tt)[tt$FDR < fdr & abs(tt$logFC) > 1]
}

# Sample indices of each DEG condition (mirrors src/deg.R)
deg_condition_index <- function(sample, species, env){
    sp <- if(species == "at") "At" else "Pj"
    g <- function(nm) env[[paste0("Y_", sp, "_", nm)]]
    if(sample == "parasitism1"){
        list("1d"=which(g("time")[, 1] == 1),
             "3d"=which(g("time")[, 2] == 1),
             "7d"=which(g("time")[, 3] == 1),
             "wol"=which(g("wol")[, 1] == 1),
             "parasm"=which(g("parasm")[, 1] == 1))
    }else{
        tl <- c("0d", "1d", "2d", "3d", "4d", "5d", "6d", "7d", "14d")
        out <- lapply(seq_along(tl), function(i) which(g("time")[, i] == 1))
        names(out) <- tl
        out[["graft"]] <- which(g("graft")[, 1] == 1)
        out
    }
}

####################################
# Factor Specificity / Cross-species Factor Concordance
####################################
.fisher_nlp <- function(top, deg, universe){
    top <- intersect(top, universe); deg <- intersect(deg, universe)
    a <- length(intersect(top, deg)); b <- length(top) - a
    c <- length(deg) - a; d <- length(universe) - a - b - c
    p <- fisher.test(matrix(c(a, b, c, d), 2), alternative="greater")$p.value
    -log10(p + 1e-300)
}

# E[d, j] = -log10 p of Fisher test (top-K genes of dim d by |loading|
#           vs DEG set of condition j); genes x k loading with rownames.
enrichment_matrix <- function(W, deg_sets, universe, topK=200){
    E <- t(apply(W, 2, function(w){
        top <- names(sort(abs(w), decreasing=TRUE))[seq_len(min(topK, length(w)))]
        sapply(deg_sets, function(s) .fisher_nlp(top, s, universe))
    }))
    if(ncol(W) == 1) E <- matrix(E, nrow=1)
    dimnames(E) <- list(paste0("Dim", seq_len(ncol(W))), names(deg_sets))
    E
}

# Merge evaluation conditions that are the same sample partition
# (grafting: "0d" vs rest == "graft" vs rest) -> take the max.
merge_duplicate_conditions <- function(E, groups){
    out <- sapply(groups, function(g) apply(E[, g, drop=FALSE], 1, max))
    if(nrow(E) == 1) out <- matrix(out, nrow=1)
    dimnames(out) <- list(rownames(E), names(groups))
    out
}

# FS_d = E(1)/(E(1)+E(2)) (0 if E(1)=0); FS = mean over dims
dim_specificity <- function(E){
    apply(E, 1, function(x){
        s <- sort(x, decreasing=TRUE)
        if(s[1] == 0) 0 else s[1] / (s[1] + s[2])
    })
}
best_condition <- function(E){
    colnames(E)[apply(E, 1, which.max)]
}

metrics_from_E <- function(E_at, E_pj){
    b_at <- best_condition(E_at); b_pj <- best_condition(E_pj)
    k <- length(b_at)
    data.frame(
        FS_At=mean(dim_specificity(E_at)),
        FS_Pj=mean(dim_specificity(E_pj)),
        FS=mean(c(mean(dim_specificity(E_at)), mean(dim_specificity(E_pj)))),
        n_distinct_At=length(unique(b_at)),
        n_distinct_Pj=length(unique(b_pj)),
        # original definition: same index d -> same best condition
        CFC_index=mean(b_at == b_pj),
        # permutation-invariant, collapse-penalised:
        # |distinct best conditions shared by At and Pj| / k
        CFC_set=length(intersect(unique(b_at), unique(b_pj))) / k,
        k=k,
        best_At=paste(b_at, collapse=";"),
        best_Pj=paste(b_pj, collapse=";"))
}

####################################
# Fit every method on one data set and return per-species loadings
####################################
fit_all <- function(d, k=4, tau_grid=c(0.01, 0.1, 0.5, 0.9), with_label_ref=TRUE,
    idx_at=NULL, idx_pj=NULL, with_cca=FALSE){
    X1 <- d$scaled_X_At; X2 <- d$scaled_X_Pj
    Y1 <- d$Y_At_all; Y2 <- d$Y_Pj_all
    g1 <- rownames(X1); g2 <- rownames(X2)
    L <- list()
    nm <- function(W, g){ rownames(W) <- g; W }
    gp <- fit_guided_pls(X1, X2, Y1, Y2, k)
    L$guided_pls <- list(At=nm(gp$W1, g1), Pj=nm(gp$W2, g2))
    gpn <- fit_guided_pls(X1, X2, Y1, Y2, k, normalize=TRUE)
    L$guided_pls_classnorm <- list(At=nm(gpn$W1, g1), Pj=nm(gpn$W2, g2))
    for(pj in c("unit", "ls")){
        ap <- fit_aggpca(X1, X2, Y1, Y2, k, pj)
        L[[ifelse(pj == "unit", "aggpca", "aggpca_ls")]] <- list(At=nm(ap$W1, g1), Pj=nm(ap$W2, g2))
    }
    ag <- fit_aggpca(X1, X2, Y1, Y2, k, "unit", genestd=TRUE)
    L$aggpca_genestd <- list(At=nm(ag$W1, g1), Pj=nm(ag$W2, g2))
    ay <- fit_agg_pca(X1, X2, Y1, Y2, k)
    L$agg_pca_yx <- list(At=nm(ay$W1, g1), Pj=nm(ay$W2, g2))
    t1 <- t2 <- NA
    if(with_cca){   # dropped from the comparison in v2 (kept for reproducibility)
        t1 <- lw_tau(X1); t2 <- lw_tau(X2)
        cc <- fit_guided_cca(X1, X2, Y1, Y2, k, t1, t2, structure=TRUE)
        L$guided_cca_lw <- list(At=nm(cc$W1, g1), Pj=nm(cc$W2, g2))
        L$guided_cca_lw_structure <- list(At=nm(cc$S1, g1), Pj=nm(cc$S2, g2))
        for(tau in tau_grid){
            cg <- fit_guided_cca(X1, X2, Y1, Y2, k, tau, tau)
            L[[sprintf("guided_cca_tau%g", tau)]] <- list(At=nm(cg$W1, g1), Pj=nm(cg$W2, g2))
        }
    }
    L$guided_pca_k4 <- list(At=nm(fit_guided_pca(X1, Y1, k), g1),
        Pj=nm(fit_guided_pca(X2, Y2, k), g2))
    L$guided_pca_all <- list(At=nm(fit_guided_pca(X1, Y1), g1),
        Pj=nm(fit_guided_pca(X2, Y2), g2))
    L$pca <- list(At=nm(fit_pca(X1, k), g1), Pj=nm(fit_pca(X2, k), g2))
    rb <- fit_rbh_pls(d$scaled_X_At_RBH, d$scaled_X_Pj_RBH, k)
    L$rbh_pls <- list(At=nm(rb$W1, rownames(d$scaled_X_At_RBH)),
        Pj=nm(rb$W2, rownames(d$scaled_X_Pj_RBH)))
    if(with_label_ref){
        L$label_contrast_ref <- list(At=nm(fit_label_contrast(X1, idx_at), g1),
            Pj=nm(fit_label_contrast(X2, idx_pj), g2))
    }
    attr(L, "tau") <- c(At=t1, Pj=t2)
    L
}

# Evaluate all fitted methods. dup_groups: list of condition groups to merge
evaluate_all <- function(L, deg_at, deg_pj, univ_at, univ_pj, dup_groups=NULL,
    topK=200){
    res <- list(); E_long <- list()
    for(m in names(L)){
        E_at <- enrichment_matrix(L[[m]]$At, deg_at, univ_at, topK)
        E_pj <- enrichment_matrix(L[[m]]$Pj, deg_pj, univ_pj, topK)
        r <- cbind(method=m, condition_set="original", metrics_from_E(E_at, E_pj))
        if(!is.null(dup_groups)){
            r2 <- cbind(method=m, condition_set="merged_duplicates",
                metrics_from_E(merge_duplicate_conditions(E_at, dup_groups),
                               merge_duplicate_conditions(E_pj, dup_groups)))
            r <- rbind(r, r2)
        }
        res[[m]] <- r
        for(sp in c("At", "Pj")){
            E <- if(sp == "At") E_at else E_pj
            E_long[[paste(m, sp)]] <- data.frame(method=m, species=sp,
                dim=rep(seq_len(nrow(E)), ncol(E)),
                condition=rep(colnames(E), each=nrow(E)),
                neg_log10_p=as.vector(E))
        }
    }
    list(metrics=do.call(rbind, res), enrichment=do.call(rbind, E_long))
}

# Groups of evaluation conditions defining the same sample partition
duplicate_groups <- function(idx_list, n){
    key <- sapply(idx_list, function(i){
        v <- rep(0L, n); v[i] <- 1L
        if(v[1] == 1L) v <- 1L - v          # partition, not labelled side
        paste(v, collapse="")
    })
    grp <- split(names(idx_list), factor(key, levels=unique(key)))
    names(grp) <- sapply(grp, paste, collapse="|")
    grp
}
