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

# 3. CCA with tau = 1 is guided-PLS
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
