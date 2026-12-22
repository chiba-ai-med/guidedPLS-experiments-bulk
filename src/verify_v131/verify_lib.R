####################################################################
# Verification of guidedPLS 1.3.1 against the stored bulk results.
# Shared helpers. Nothing here writes to disk.
#
#  * Runs in docker://ghcr.io/rikenbit/guidedpls:e6c1678 (guidedPLS 1.3.1,
#    CI image of the v1.3.1 commit; namespace identical to the release
#    tarball, see output/verify_v131/env/containers.txt). Old and new code
#    run in the same container (same R / BLAS). This image has no edgeR:
#    fold-wise DEG sets are computed once in the original pipeline
#    container (src/verify_v131/loro_deg_cache.R) and read from cache.
#  * Old implementations are used verbatim:
#      - main analysis : .guidedPLS() parsed out of src/Functions.R
#      - revision      : src/revision_functions.R (sourced unchanged)
#  * New implementations swap ONLY the decomposition / aggregated PCA:
#      - .guidedPLS_v131       : bulk preprocessing + v1.3.1 .qrCrossSVD()
#                                (irlba(t(YX1) %*% YX2, k) replaced, rest
#                                of the body identical, checked below)
#      - fit_guided_pls_v131   : .YX() unchanged + v1.3.1 .qrCrossSVD()
#      - spectrum_v131         : all core singular values (k_full)
#      - fit_aggpca_v131       : guidedPLS::aggrPCA() with shared unique
#                                column names (old bulk matches by position)
####################################################################
VERIFY_ROOT <- "output/verify_v131"
suppressPackageStartupMessages({
    library("guidedPLS")
    library("irlba")
})
stopifnot(as.character(packageVersion("guidedPLS")) == "1.3.1")
qr131 <- getFromNamespace(".qrCrossSVD", "guidedPLS")
stopifnot(identical(names(formals(qr131)), c("YX1", "YX2", "k")))

# Old revision functions (unchanged). Without edgeR (GHCR image) every
# top-level expression except the library() block is evaluated; deg_genes()
# is then defined but must not be called (DEG sets come from the cache).
.source_revision_functions <- function(file="src/revision_functions.R"){
    if(requireNamespace("edgeR", quietly=TRUE)){
        source(file); return(invisible("sourced"))
    }
    ex <- parse(file, keep.source=FALSE)
    is_lib <- vapply(as.list(ex), function(e) any(grepl("library(",
        deparse(e), fixed=TRUE)), logical(1))
    stopifnot(sum(is_lib) == 1)
    for(e in ex[!is_lib]) eval(e, envir=globalenv())
    invisible("evaluated without library(edgeR)")
}
.source_revision_functions()

# Old main-analysis .guidedPLS(), taken verbatim from src/Functions.R
# (only this definition is evaluated: no plotting / GO packages needed)
.load_old_guidedPLS <- function(file="src/Functions.R"){
    ex <- parse(file, keep.source=FALSE)
    hit <- Filter(function(e) is.call(e) && identical(e[[1]], as.name("<-")) &&
        identical(e[[2]], as.name(".guidedPLS")), as.list(ex))
    stopifnot(length(hit) == 1)
    eval(hit[[1]][[3]], envir=globalenv())
}
.guidedPLS <- .load_old_guidedPLS()
environment(.guidedPLS) <- globalenv()

# New: identical body, only the decomposition call is swapped
.make_v131 <- function(f){
    txt <- deparse(f, width.cutoff=500L)
    old <- "irlba(t(YX1) %*% YX2, k)"
    hits <- grepl(old, txt, fixed=TRUE)
    stopifnot(sum(hits) == 1)
    txt <- sub(old, "qr131(YX1, YX2, k)", txt, fixed=TRUE)
    g <- eval(parse(text=txt), envir=globalenv())
    # every other line is unchanged
    stopifnot(identical(deparse(f, width.cutoff=500L)[!hits],
        deparse(g, width.cutoff=500L)[!hits]))
    g
}
.guidedPLS_v131 <- .make_v131(.guidedPLS)

# Revision guided-PLS with the v1.3.1 decomposition (.YX unchanged,
# including transpose, non-finite -> 0 and classnorm)
fit_guided_pls_v131 <- function(X1, X2, Y1, Y2, k, normalize=FALSE){
    A1 <- .YX(X1, Y1, normalize); A2 <- .YX(X2, Y2, normalize)
    s <- qr131(A1, A2, k)
    list(W1=s$u, W2=s$v, d=s$d, A1=A1, A2=A2)
}
# Full core spectrum: v1.3.1 returns only the first k singular values
k_full <- function(A1, A2) min(nrow(A1), ncol(A1), ncol(A2))
cross_svd_full_v131 <- function(A1, A2) qr131(A1, A2, k_full(A1, A2))

####################################
# Metadata-aggregated PCA through guidedPLS::aggrPCA()
#   old bulk: categories matched by column POSITION
#   aggrPCA : matched by column NAME -> give both copies the same unique
#             names and keep the mapping table
####################################
.AGGR_LOG <- list()   # one row per fit_aggpca_v131() call (category record)
category_map <- function(Y1, Y2){
    stopifnot(ncol(Y1) == ncol(Y2))
    data.frame(shared=sprintf("cat%02d", seq_len(ncol(Y1))),
        name_At=colnames(Y1), name_Pj=colnames(Y2),
        n_At=colSums(Y1), n_Pj=colSums(Y2), row.names=NULL)
}
fit_aggpca_v131 <- function(X1, X2, Y1, Y2, k, proj="unit"){
    map <- category_map(Y1, Y2)
    one_sided <- (map$n_At == 0) != (map$n_Pj == 0) | (map$n_At == 0 & map$n_Pj == 0)
    Y1n <- Y1; Y2n <- Y2
    colnames(Y1n) <- colnames(Y2n) <- map$shared
    warns <- character(0)
    res <- withCallingHandlers(
        guidedPLS::aggrPCA(t(X1), t(X2), Y1n, Y2n, k=k, proj=proj),
        warning=function(w){ warns <<- c(warns, conditionMessage(w))
            invokeRestart("muffleWarning") })
    .AGGR_LOG[[length(.AGGR_LOG) + 1]] <<- data.frame(call=length(.AGGR_LOG) + 1,
        proj=proj, k_requested=k, k=res$k, rank=res$rank,
        shared=paste(map$shared, collapse=";"),
        name_At=paste(map$name_At, collapse=";"), name_Pj=paste(map$name_Pj, collapse=";"),
        n_At=paste(map$n_At, collapse=";"), n_Pj=paste(map$n_Pj, collapse=";"),
        used=paste(res$categories$used, collapse=";"), any_one_sided=any(one_sided),
        warnings=paste(warns, collapse=" | "))
    list(W1=.unit_cols(res$P1), W2=.unit_cols(res$P2), P1=res$P1, P2=res$P2,
        L1=res$L1, L2=res$L2, d=res$d, mu1=res$mu1, mu2=res$mu2,
        b1=res$b1, b2=res$b2, k=res$k, rank=res$rank,
        scoreX1=res$scoreX1, scoreX2=res$scoreX2,
        scoreYX1=res$scoreYX1, scoreYX2=res$scoreYX2,
        categories=res$categories, map=map, any_one_sided=any(one_sided),
        warnings=warns)
}
# Old fit_aggpca() + the same outputs (sample scores, category centroids)
fit_aggpca_old_full <- function(X1, X2, Y1, Y2, k, proj="unit"){
    ap <- fit_aggpca(X1, X2, Y1, Y2, k, proj)
    cen <- function(Xc, Y, mu, b, P){
        A <- crossprod(Y, t(Xc)) / pmax(colSums(Y), 1)
        (sweep(A, 2, mu) / b) %*% P
    }
    ap$scoreX1 <- (sweep(t(X1), 2, ap$mu1) / ap$b1) %*% ap$P1
    ap$scoreX2 <- (sweep(t(X2), 2, ap$mu2) / ap$b2) %*% ap$P2
    ap$scoreYX1 <- cen(X1, Y1, ap$mu1, ap$b1, ap$P1)
    ap$scoreYX2 <- cen(X2, Y2, ap$mu2, ap$b2, ap$P2)
    ap
}

####################################
# Comparison helpers
#   tolerance (fixed in advance, not changed afterwards):
#     |a - b| <= 1e-8 + 1e-6 * max(|a|, |b|)
####################################
TOL_ABS <- 1e-8; TOL_REL <- 1e-6
cmp_num <- function(a, b, what){
    a <- as.vector(as.matrix(a)); b <- as.vector(as.matrix(b))
    if(length(a) != length(b)){
        return(data.frame(quantity=what, n=NA, n_old=length(a), n_new=length(b),
            n_exact=NA, max_abs=NA, max_rel=NA, n_exceed=NA,
            nonfinite_pattern_equal=NA, n_nonfinite=NA, pass=FALSE))
    }
    nfa <- ifelse(is.nan(a), "NaN", ifelse(is.na(a), "NA",
        ifelse(is.infinite(a), ifelse(a > 0, "Inf", "-Inf"), "")))
    nfb <- ifelse(is.nan(b), "NaN", ifelse(is.na(b), "NA",
        ifelse(is.infinite(b), ifelse(b > 0, "Inf", "-Inf"), "")))
    pat <- identical(nfa, nfb)
    ok <- nfa == "" & nfb == ""
    d <- abs(a[ok] - b[ok]); m <- pmax(abs(a[ok]), abs(b[ok]))
    rel <- ifelse(m == 0, 0, d / m)
    exceed <- d > TOL_ABS + TOL_REL * m
    data.frame(quantity=what, n=length(a), n_old=length(a), n_new=length(b),
        n_exact=sum(a[ok] == b[ok]) + sum(!ok & nfa == nfb),
        max_abs=if(any(ok)) max(d) else 0, max_rel=if(any(ok)) max(rel) else 0,
        n_exceed=sum(exceed), nonfinite_pattern_equal=pat,
        n_nonfinite=sum(!ok), pass=pat && sum(exceed) == 0)
}

# Joint sign per component (both species at once):
#   s_j = sign(<u_old_j, u_new_j> + <v_old_j, v_new_j>)
joint_signs <- function(U_old, U_new, V_old, V_new){
    k <- min(ncol(U_old), ncol(U_new))
    s <- sapply(seq_len(k), function(j){
        x <- sum(U_old[, j] * U_new[, j]) + sum(V_old[, j] * V_new[, j])
        if(x == 0) 1 else sign(x)
    })
    s
}
flip <- function(M, s) sweep(as.matrix(M), 2, s, "*")

# Component-order and near-tie diagnostics on the stacked [U; V]
order_diag <- function(U_old, U_new, V_old, V_new, d_old=NULL, d_new=NULL){
    k <- min(ncol(U_old), ncol(U_new))
    S_old <- rbind(U_old, V_old)[, seq_len(k), drop=FALSE]
    S_new <- rbind(U_new, V_new)[, seq_len(k), drop=FALSE]
    nrm <- function(S) sweep(S, 2, sqrt(colSums(S^2)), "/")
    G <- abs(crossprod(nrm(S_old), nrm(S_new)))
    best <- apply(G, 1, which.max)
    # principal angles between the k-dim spaces (each block separately)
    pang <- function(A, B){
        qa <- qr.Q(qr(A)); qb <- qr.Q(qr(B))
        s <- pmin(1, svd(crossprod(qa, qb))$d)
        max(acos(s)) * 180 / pi
    }
    rel_gap <- NA
    if(!is.null(d_new) && length(d_new) >= 2){
        dd <- d_new[seq_len(min(length(d_new), k + 1))]
        # placeholder d (all equal) when only W is stored -> no gap information
        if(length(unique(dd)) > 1) rel_gap <- min(abs(diff(dd)) / dd[1])
    }
    data.frame(k=k, order_identity=all(best == seq_len(k)),
        best_match=paste(best, collapse=";"),
        min_abs_cos_matched=min(diag(G)),
        max_principal_angle_deg_block1=pang(U_old[, seq_len(k), drop=FALSE],
            U_new[, seq_len(k), drop=FALSE]),
        max_principal_angle_deg_block2=pang(V_old[, seq_len(k), drop=FALSE],
            V_new[, seq_len(k), drop=FALSE]),
        min_rel_gap_sv_new=rel_gap)
}

# Compare paired factors (U: block 1, V: block 2). Returns rows for d, u, v
# before and after the joint sign alignment, plus order / tie diagnostics.
# Components whose new singular value is numerically zero are reported
# separately (their vectors are arbitrary).
cmp_factor <- function(U_old, V_old, d_old, U_new, V_new, d_new, label,
    null_tol=NULL){
    k <- min(ncol(U_old), ncol(U_new))
    d_old <- d_old[seq_len(k)]; d_new <- d_new[seq_len(k)]
    if(is.null(null_tol)) null_tol <- max(nrow(U_new), nrow(V_new)) *
        .Machine$double.eps * max(d_new)
    keep <- which(d_new > null_tol)
    s <- joint_signs(U_old, U_new, V_old, V_new)
    rows <- rbind(
        cmp_num(d_old, d_new, "d"),
        cmp_num(U_old[, keep, drop=FALSE], U_new[, keep, drop=FALSE], "u_raw"),
        cmp_num(V_old[, keep, drop=FALSE], V_new[, keep, drop=FALSE], "v_raw"),
        cmp_num(flip(U_old, s)[, keep, drop=FALSE], U_new[, keep, drop=FALSE], "u_signaligned"),
        cmp_num(flip(V_old, s)[, keep, drop=FALSE], V_new[, keep, drop=FALSE], "v_signaligned"))
    rows <- cbind(what=label, rows)
    od <- cbind(what=label, order_diag(U_old[, seq_len(k), drop=FALSE],
        U_new[, seq_len(k), drop=FALSE], V_old[, seq_len(k), drop=FALSE],
        V_new[, seq_len(k), drop=FALSE], d_old, d_new),
        n_null_components=k - length(keep), signs=paste(s, collapse=";"))
    list(num=rows, diag=od, signs=s, keep=keep)
}

# Top-K gene sets by |weight| per component (+ boundary margin)
top_sets <- function(W, K=200){
    lapply(seq_len(ncol(W)), function(j){
        w <- abs(W[, j]); names(w) <- rownames(W)
        o <- order(w, decreasing=TRUE)
        list(set=names(w)[o[seq_len(min(K, length(w)))]],
            margin=if(length(w) > K) (w[o[K]] - w[o[K + 1]]) / w[o[1]] else NA,
            order=o)
    })
}
cmp_topsets <- function(W_old, W_new, K=200, label=""){
    a <- top_sets(W_old, K); b <- top_sets(W_new, K)
    k <- min(length(a), length(b))
    do.call(rbind, lapply(seq_len(k), function(j){
        data.frame(what=label, component=j,
            identical_set=setequal(a[[j]]$set, b[[j]]$set),
            n_diff=length(setdiff(a[[j]]$set, b[[j]]$set)),
            identical_full_rank_order=identical(a[[j]]$order, b[[j]]$order),
            first_rank_position_differing=which(a[[j]]$order != b[[j]]$order)[1],
            boundary_rel_margin_old=unname(a[[j]]$margin),
            boundary_rel_margin_new=unname(b[[j]]$margin))
    }))
}

# Evaluation (identical to revision_functions.R) for a named list of methods
eval_methods <- function(L, deg_at, deg_pj, univ_at, univ_pj, dup){
    evaluate_all(L, deg_at, deg_pj, univ_at, univ_pj, dup_groups=dup)
}
# Compare metrics data frames (key: method x condition_set [+ extra keys])
cmp_metrics <- function(old, new, keys, num=c("FS_At", "FS_Pj", "FS",
    "CFC_index", "CFC_set"), disc=c("n_distinct_At", "n_distinct_Pj",
    "best_At", "best_Pj", "k")){
    ko <- do.call(paste, c(old[keys], sep="|")); kn <- do.call(paste, c(new[keys], sep="|"))
    out <- list()
    out$keys <- data.frame(n_old=length(ko), n_new=length(kn),
        dup_old=sum(duplicated(ko)), dup_new=sum(duplicated(kn)),
        missing_in_new=sum(!ko %in% kn), extra_in_new=sum(!kn %in% ko))
    common <- intersect(ko, kn)
    o <- old[match(common, ko), ]; n <- new[match(common, kn), ]
    rows <- lapply(seq_along(common), function(i){
        r <- data.frame(key=common[i])
        for(v in num){
            a <- as.numeric(o[[v]][i]); b <- as.numeric(n[[v]][i])
            r[[paste0(v, "_old")]] <- a; r[[paste0(v, "_new")]] <- b
            r[[paste0(v, "_absdiff")]] <- abs(a - b)
            r[[paste0(v, "_ok")]] <- isTRUE(abs(a - b) <= TOL_ABS + TOL_REL * max(abs(a), abs(b)))
        }
        for(v in disc){
            r[[paste0(v, "_equal")]] <- identical(as.character(o[[v]][i]), as.character(n[[v]][i]))
        }
        r
    })
    out$rows <- do.call(rbind, rows)
    out$rows$all_ok <- apply(out$rows[, grep("_ok$|_equal$", names(out$rows)), drop=FALSE], 1, all)
    out
}

# Session / environment record
env_record <- function(file){
    si <- sessionInfo()
    lines <- c(
        sprintf("date: %s", format(Sys.time(), tz="Asia/Tokyo", usetz=TRUE)),
        sprintf("host: %s", Sys.info()[["nodename"]]),
        sprintf("guidedPLS: %s from %s", packageVersion("guidedPLS"), find.package("guidedPLS")),
        sprintf("R: %s", R.version.string),
        sprintf("edgeR: %s  irlba: %s  Matrix: %s",
            tryCatch(as.character(packageVersion("edgeR")), error=function(e) "not installed"),
            packageVersion("irlba"), packageVersion("Matrix")),
        sprintf("nproc: %s  loadavg: %s", parallel::detectCores(),
            tryCatch(readLines("/proc/loadavg"), error=function(e) NA)),
        sprintf("cpu: %s", tryCatch(sub(".*: ", "", grep("model name",
            readLines("/proc/cpuinfo"), value=TRUE)[1]), error=function(e) NA)),
        sprintf("BLAS: %s", si$BLAS), sprintf("LAPACK: %s", si$LAPACK),
        sprintf("La_library: %s", La_library()),
        sprintf("OPENBLAS_NUM_THREADS=%s OMP_NUM_THREADS=%s",
            Sys.getenv("OPENBLAS_NUM_THREADS"), Sys.getenv("OMP_NUM_THREADS")),
        sprintf("SINGULARITY_CONTAINER=%s", Sys.getenv("SINGULARITY_CONTAINER")),
        sprintf("libPaths: %s", paste(.libPaths(), collapse=" ; ")),
        "", capture.output(print(si)))
    writeLines(lines, file)
}
