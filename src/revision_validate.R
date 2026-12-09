# Validate revision_functions.R against the original pipeline outputs.
# Usage: Rscript src/revision_validate.R {sample} {outfile}
source("src/revision_functions.R")
args <- commandArgs(trailingOnly=TRUE)
sample <- args[1]; outfile <- args[2]
d <- new.env(); load(paste0("data/", sample, ".RData"), envir=d)
log <- list()
add <- function(check, value, ok){
    cat(sprintf("[%s] %s = %s\n", ifelse(ok, "OK", "NG"), check, format(value)))
    log[[length(log) + 1]] <<- data.frame(sample=sample, check=check,
        value=as.character(format(value)), ok=ok)
}
abscor_diag <- function(A, B) abs(diag(cor(A, B)))

X1 <- d$scaled_X_At; X2 <- d$scaled_X_Pj; Y1 <- d$Y_At_all; Y2 <- d$Y_Pj_all

# 1. guided-PLS vs original (irlba) loadings
e <- new.env(); load(paste0("output/", sample, "/guided_pls.RData"), envir=e)
gp <- fit_guided_pls(X1, X2, Y1, Y2, 4)
v <- min(abscor_diag(gp$W1, e$resgPLS$loading1), abscor_diag(gp$W2, e$resgPLS$loading2))
add("guided_pls_vs_original_min_abs_cor", v, v > 1 - 1e-6)

# 2. guided-PCA (all dims), PCA, RBH-PLS
e <- new.env(); load(paste0("output/", sample, "/guided_pca.RData"), envir=e)
v <- min(abscor_diag(fit_guided_pca(X1, Y1), e$resgPCA_At$u)[1:4])
add("guided_pca_vs_original_min_abs_cor_dim1to4", v, v > 1 - 1e-6)
add("guided_pca_original_n_dims_At", ncol(e$resgPCA_At$u), TRUE)
add("rank_Yc_At", qr(scale(Y1, TRUE, FALSE))$rank, TRUE)
e <- new.env(); load(paste0("output/", sample, "/pca.RData"), envir=e)
v <- min(abscor_diag(fit_pca(X1, 4), e$res_pca_At$u[, 1:4]))
add("pca_vs_original_min_abs_cor", v, v > 1 - 1e-6)

# 2b. Metadata-aggregated PCA: identical to guidedPLS-experiments-sim
#     src/revision/methods.R::fit_aggpca (copied verbatim below, commit 1ddad4d)
sim_fit_aggpca <- function(X1, X2, Y1, Y2, k, proj = "unit") {
  prep <- function(X, Y) {
    nk <- colSums(Y)
    A  <- crossprod(Y, X) / pmax(nk, 1)
    present <- nk > 0
    mu <- colMeans(A[present, , drop = FALSE])
    Ac <- sweep(A, 2, mu)
    Ac[!present, ] <- 0
    b  <- sqrt(sum(Ac^2))
    list(B = Ac / b, mu = mu, b = b)
  }
  a1 <- prep(X1, Y1); a2 <- prep(X2, Y2)
  p1 <- ncol(X1); p2 <- ncol(X2)
  sv <- svd(cbind(a1$B, a2$B))
  L  <- sv$v
  if (ncol(L) < k) stop("aggpca: k exceeds the number of categories")
  L1 <- L[seq_len(p1), , drop = FALSE]; L2 <- L[p1 + seq_len(p2), , drop = FALSE]
  Xt1 <- sweep(X1, 2, a1$mu) / a1$b
  Xt2 <- sweep(X2, 2, a2$mu) / a2$b
  project <- function(Xt, Lm, kk) {
    Lk <- Lm[, seq_len(kk), drop = FALSE]
    if (proj == "unit") {
      Xt %*% sweep(Lk, 2, sqrt(colSums(Lk^2)), "/")
    } else {
      Xt %*% Lk %*% solve(crossprod(Lk))
    }
  }
  list(s1 = project(Xt1, L1, k), s2 = project(Xt2, L2, k))
}
for(pj in c("unit", "ls")){
    ref <- sim_fit_aggpca(t(X1), t(X2), Y1, Y2, 4, pj)
    ap <- fit_aggpca(X1, X2, Y1, Y2, 4, pj)
    z1 <- (sweep(t(X1), 2, ap$mu1) / ap$b1) %*% ap$P1
    z2 <- (sweep(t(X2), 2, ap$mu2) / ap$b2) %*% ap$P2
    # singular-vector signs are fixed by the same LAPACK call on the same
    # matrix, so the scores are compared directly
    v <- max(abs(z1 - ref$s1), abs(z2 - ref$s2)) / max(abs(ref$s1), abs(ref$s2))
    add(paste0("aggpca_", pj, "_vs_sim_implementation_rel_maxdiff"), signif(v, 3), v < 1e-8)
}
# LS projection: category centroids of both species coincide (sim T6).
# Exact only when k = rank[B1 B2] = rank B_m (B_m = V S L_m^T needs every
# non-zero component). With the bulk default k = 4 the agreement is
# approximate when the rank exceeds 4 (INFO).
cen <- function(Xc, Y, mu, b, P){ A <- crossprod(Y, t(Xc)) / colSums(Y)
    (sweep(A, 2, mu) / b) %*% P }
# Y_all is multi-hot (one column per level of several factors), so a block
# B_m can have lower rank than [B1 B2]; LS needs k <= min block rank.
nrank <- function(M){ dd <- svd(M, nu=0, nv=0)$d; sum(dd > 1e-8 * dd[1]) }
a0 <- fit_aggpca(X1, X2, Y1, Y2, 1)
rB1 <- nrank(sweep(crossprod(Y1, t(X1)) / colSums(Y1), 2, a0$mu1))
rB2 <- nrank(sweep(crossprod(Y2, t(X2)) / colSums(Y2), 2, a0$mu2))
r_joint <- sum(a0$d > 1e-8 * a0$d[1])
add("rank_aggregated_blocks_At_Pj_joint", paste(rB1, rB2, r_joint), TRUE)
# Exact coincidence also requires rank B1 = rank B2 = rank [B1 B2]; with a
# multi-hot Y this can fail (parasitism: 4, 4, 6), then INFO only.
exact_possible <- (rB1 == r_joint && rB2 == r_joint)
r_agg <- min(rB1, rB2)
for(kk in unique(c(r_agg, 4))){
    ap <- fit_aggpca(X1, X2, Y1, Y2, kk, "ls")
    c1 <- cen(X1, Y1, ap$mu1, ap$b1, ap$P1); c2 <- cen(X2, Y2, ap$mu2, ap$b2, ap$P2)
    v <- max(abs(c1 - c2)) / max(abs(c1))
    if(kk == r_agg && exact_possible){
        add(paste0("aggpca_ls_centroids_coincide_k", kk, "_rel_maxdiff"), signif(v, 3), v < 1e-8)
    }else{
        add(paste0("aggpca_ls_centroids_k", kk, "_rel_maxdiff_INFO"), signif(v, 3), TRUE)
    }
}

# 3. CCA with tau = 1 is guided-PLS (CCA code kept for the v1 archive only)
cc1 <- fit_guided_cca(X1, X2, Y1, Y2, 4, 1, 1)
v <- min(abscor_diag(cc1$W1, gp$W1), abscor_diag(cc1$W2, gp$W2))
add("cca_tau1_equals_guided_pls_min_abs_cor", v, v > 1 - 1e-8)

# 4. CCA (tau = 0.3) vs dense generalised-eigen solution on 300 genes
set.seed(20261208)  # gene subset for the numerical check only
g1 <- sample(nrow(X1), 300); g2 <- sample(nrow(X2), 300)
x1 <- X1[g1, ]; x2 <- X2[g2, ]; tau <- 0.3
cc <- fit_guided_cca(x1, x2, Y1, Y2, 3, tau, tau)
Bm <- function(x){ S <- x %*% t(x) / (ncol(x) - 1); mu <- sum(diag(S)) / nrow(x)
    (1 - tau) * S / mu + tau * diag(nrow(x)) }
isqrt <- function(B){ e <- eigen(B, symmetric=TRUE); e$vectors %*% (t(e$vectors) / sqrt(e$values)) }
B1i <- isqrt(Bm(x1)); B2i <- isqrt(Bm(x2))
A1 <- .YX(x1, Y1); A2 <- .YX(x2, Y2)
s <- svd(B1i %*% t(A1) %*% A2 %*% B2i)
W1 <- .unit_cols(B1i %*% s$u[, 1:3]); W2 <- .unit_cols(B2i %*% s$v[, 1:3])
v <- min(abscor_diag(cc$W1, W1), abscor_diag(cc$W2, W2))
add("cca_lowrank_vs_dense_min_abs_cor", v, v > 1 - 1e-6)
add("lw_tau_At", lw_tau(X1), TRUE); add("lw_tau_Pj", lw_tau(X2), TRUE)

# 5. FS / CFC reproduction for the four original methods
idx_at <- deg_condition_index(sample, "at", d); idx_pj <- deg_condition_index(sample, "pj", d)
rd <- function(sp, cond){ e <- new.env()
    load(paste0("output/", sample, "/deg/", sp, "_", cond, ".RData"), envir=e)
    t <- e$deg@.Data[[1]]; rownames(t[t$FDR < 0.05 & abs(t$logFC) > 1, ]) }
deg_at <- lapply(d$deg_conditions, function(c) rd("at", c)); names(deg_at) <- d$deg_conditions
deg_pj <- lapply(d$deg_conditions, function(c) rd("pj", c)); names(deg_pj) <- d$deg_conditions
L <- fit_all(as.list(d), k=4, tau_grid=numeric(0), with_label_ref=FALSE)
ev <- evaluate_all(L, deg_at, deg_pj, rownames(X1), rownames(X2))$metrics
orig_s <- read.csv(paste0("output/", sample, "/evaluation/factor_specificity_summary.csv"))
orig_c <- read.csv(paste0("output/", sample, "/evaluation/factor_concordance.csv"))
for(m in c("guided_pls", "guided_pca", "pca", "rbh_pls")){
    mm <- if(m == "guided_pca") "guided_pca_all" else m
    new <- ev[ev$method == mm, ]
    o <- orig_s[orig_s$method == m, ]
    dv <- max(abs(c(new$FS_At - o$mean_specificity[o$species == "At"],
                    new$FS_Pj - o$mean_specificity[o$species == "Pj"])))
    if(m == "guided_pca"){
        # dims beyond rank(Y_c) span a null space: their vectors are
        # numerically arbitrary, so only dims <= rank are compared.
        add("FS_guided_pca_all_dims_absdiff_INFO_null_dims_arbitrary", signif(dv, 3), TRUE)
        r <- qr(scale(Y1, TRUE, FALSE))$rank
        oe <- read.csv(paste0("output/", sample, "/evaluation/factor_specificity.csv"))
        oe <- oe[oe$method == "guided_pca" & oe$species == "At" & oe$dim <= r, ]
        Enew <- enrichment_matrix(L$guided_pca_all$At[, 1:r], deg_at, rownames(X1))
        key <- paste(oe$dim, oe$condition)
        nv <- Enew[cbind(oe$dim, match(oe$condition, colnames(Enew)))]
        dv <- max(abs(nv - oe$neg_log10_p))
        add("enrichment_guided_pca_dims_le_rank_maxabsdiff", signif(dv, 3), dv < 1e-6)
    }else{
        add(paste0("FS_reproduced_", m, "_maxabsdiff"), signif(dv, 3), dv < 1e-6)
    }
    dc <- abs(new$CFC_index - orig_c$concordance_rate[orig_c$method == m])
    add(paste0("CFC_reproduced_", m, "_absdiff"), signif(dc, 3), dc < 1e-6)
}

# 6. DEG recomputation reproduces stored DEG sets (two conditions)
for(cond in d$deg_conditions[c(1, length(d$deg_conditions))]){
    new <- deg_genes(d$counts_At, idx_at[[cond]])
    ok <- setequal(new, deg_at[[cond]])
    add(paste0("DEG_reproduced_at_", cond, "_n"), length(new), ok)
}
# 7. Duplicate evaluation partitions
dg <- duplicate_groups(idx_at, ncol(X1))
add("evaluation_condition_groups_At", paste(names(dg), collapse=", "), TRUE)
add("deg_0d_graft_identical",
    if(sample == "grafting") setequal(deg_at[["0d"]], deg_at[["graft"]]) else NA, TRUE)

out <- do.call(rbind, log)
dir.create(dirname(outfile), recursive=TRUE, showWarnings=FALSE)
write.csv(out, outfile, row.names=FALSE)
if(!all(out$ok)) stop("validation failed")
