####################################################################
# Final tables / figures for the Bioinformatics revision (bulk, Fig. 5d and
# metadata granularity), built from the guidedPLS 1.3.1 verification outputs
# in output/verify_v131/. Base R only (no package needed); nothing here
# writes to disk.
#
# Formal inputs (read-only):
#   output/verify_v131/summary/summary_full_data.csv
#   output/verify_v131/summary/summary_loro.csv
#   output/verify_v131/summary/summary_granularity.csv
# Independent re-derivation (src/final_v131/15_independent_check.R) reads the
# per-fold / per-scheme rows in output/verify_v131/shadow/ instead.
####################################################################
FINAL_IN  <- "output/verify_v131/summary"
FINAL_OUT <- "output/final_v131"
FINAL_FIG <- "plot/Figures/final_v131"

# Fig. 5d: methods in the order of the published figure, the two
# metadata-aggregated PCA variants appended on the right.
FIG5D_METHODS <- c("guided_pls", "rbh_pls", "guided_pca_k4", "pca", "aggpca", "aggpca_ls")
FIG5D_LABELS  <- c("guided-PLS", "RBH-PLS", "guided-PCA", "PCA",
                   "aggrPCA (unit)", "aggrPCA (LS)")
# RColorBrewer Dark2[1:6] written out (the published bars use Dark2[1:4] in
# this order, so the four existing colours are unchanged)
FIG5D_COLOURS <- c("#1B9E77", "#D95F02", "#7570B3", "#E7298A", "#66A61E", "#E6AB02")
FIG5D_SAMPLES <- c("parasitism1", "grafting")
FIG5D_METRICS <- c("FS", "CFC_index")
FIG5D_NFOLDS  <- c(parasitism1=57L, grafting=40L)

# Granularity: rows whose top-200 gene sets are not defined (I = 2: every
# gene's standardised category profile is (+-1/sqrt 2), so all |loadings| are
# equal). Fixed in advance from the definition of .YX(), confirmed on the
# actual loadings by 11_ties.R.
GRAN_UNDEF_SCHEMES <- data.frame(sample=c("parasitism1", "parasitism1", "grafting"),
    scheme=c("parasitism", "wol", "graft"), stringsAsFactors=FALSE)
GRAN_UNDEF_METHODS <- c("guided_pls", "guided_pls_classnorm")
# Columns that depend on the top-200 ranking -> NA in the publication table
GRAN_RANK_COLS <- c("FS_At", "FS_Pj", "FS", "n_distinct_At", "n_distinct_Pj",
    "CFC_index", "CFC_set", "best_At", "best_Pj")
GRAN_UNDEF_REASON <- paste("not rankable: I = 2, every gene's standardised category",
    "profile is +-1/sqrt(2), so all |loadings| are equal and the top-200 gene set is undefined")

# Quote-aware CSV reader (scheme_label contains embedded newlines)
read_csv_q <- function(f){
    x <- read.csv(f, stringsAsFactors=FALSE, quote="\"", check.names=FALSE)
    stopifnot(nrow(x) > 0)
    x
}

assert_unique_keys <- function(x, keys, what){
    k <- do.call(paste, c(x[keys], sep="|"))
    if(anyDuplicated(k)) stop(sprintf("%s: duplicated key(s): %s", what,
        paste(unique(k[duplicated(k)]), collapse=", ")))
    invisible(k)
}

####################################
# Fig. 5d table: full-data value (bar) and LORO min-max (thin line)
####################################
fig5d_table <- function(full, loro, methods=FIG5D_METHODS, samples=FIG5D_SAMPLES,
    metrics=FIG5D_METRICS, nfolds=FIG5D_NFOLDS, condition_set="original", tol=1e-12){
    assert_unique_keys(full, c("sample", "condition_set", "method"), "summary_full_data")
    assert_unique_keys(loro, c("sample", "condition_set", "method", "metric"), "summary_loro")
    out <- list()
    for(s in samples) for(m in methods) for(mt in metrics){
        f <- full[full$sample == s & full$condition_set == condition_set & full$method == m, ]
        l <- loro[loro$sample == s & loro$condition_set == condition_set &
                  loro$method == m & loro$metric == mt, ]
        if(nrow(f) != 1) stop(sprintf("full data: %d row(s) for %s/%s", nrow(f), s, m))
        if(nrow(l) != 1) stop(sprintf("LORO: %d row(s) for %s/%s/%s", nrow(l), s, m, mt))
        v <- f[[mt]]
        if(any(is.na(c(v, l$full_data, l$loro_min, l$loro_max))))
            stop(sprintf("missing value for %s/%s/%s", s, m, mt))
        if(abs(v - l$full_data) > tol)
            stop(sprintf("full_data differs between tables for %s/%s/%s: %g vs %g",
                s, m, mt, v, l$full_data))
        if(l$n_loro != nfolds[[s]])
            stop(sprintf("%s/%s/%s: n_loro = %d, expected %d", s, m, mt, l$n_loro, nfolds[[s]]))
        if(f$k != 4) stop(sprintf("%s/%s: k = %d, Fig. 5d uses 4 components", s, m, f$k))
        out[[length(out) + 1]] <- data.frame(sample=s, condition_set=condition_set,
            method=m, method_label=FIG5D_LABELS[match(m, FIG5D_METHODS)], metric=mt,
            full_data=v, n_loro=l$n_loro, loro_min=l$loro_min, loro_max=l$loro_max,
            # recorded, never altered: the range need not contain the full-data value
            range_contains_full=(l$loro_min - tol <= v) & (v <= l$loro_max + tol),
            k=f$k, CFC_set=f$CFC_set, best_At=f$best_At, best_Pj=f$best_Pj,
            stringsAsFactors=FALSE)
    }
    out <- do.call(rbind, out)
    stopifnot(nrow(out) == length(samples) * length(methods) * length(metrics))
    out
}

####################################
# Granularity publication table: rank-dependent values -> NA for the I = 2
# guided-PLS rows; everything else unchanged.
####################################
granularity_publication <- function(gr, undef=GRAN_UNDEF_SCHEMES,
    methods=GRAN_UNDEF_METHODS, cols=GRAN_RANK_COLS){
    assert_unique_keys(gr, c("sample", "scheme", "method", "condition_set"), "summary_granularity")
    hit <- paste(gr$sample, gr$scheme) %in% paste(undef$sample, undef$scheme) &
        gr$method %in% methods
    # every target scheme / method pair present exactly once
    exp_n <- nrow(undef) * length(methods)
    if(sum(hit) != exp_n) stop(sprintf("expected %d undefined rows, found %d", exp_n, sum(hit)))
    for(i in seq_len(nrow(undef))) for(m in methods){
        n <- sum(hit & gr$sample == undef$sample[i] & gr$scheme == undef$scheme[i] & gr$method == m)
        if(n != 1) stop(sprintf("%s/%s/%s: %d row(s)", undef$sample[i], undef$scheme[i], m, n))
    }
    if(any(gr$I[hit] != 2)) stop("an undefined row does not have I = 2")
    # every other I = 2 row must be a method outside the guided-PLS family
    other2 <- gr$I == 2 & !hit
    if(any(gr$method[other2] %in% methods)) stop("an I = 2 guided-PLS row is not in the undefined list")
    out <- gr
    for(cl in cols){
        if(!cl %in% names(out)) stop("missing column ", cl)
        out[[cl]][hit] <- NA
    }
    out$rank_defined <- !hit
    out$undefined_reason <- ifelse(hit, GRAN_UNDEF_REASON, "")
    out
}

####################################
# Tie profile of one loading vector at the top-K boundary
#   eps = rel_tol * max|w| (fixed in advance: 1e-10)
#   all_equal    : every |w| within eps of each other (top-K undefined)
#   boundary_tie : genes tied with the K-th value straddle rank K
#   none         : the top-K set is unique
####################################
tie_profile <- function(w, K=200, rel_tol=1e-10){
    a <- abs(as.numeric(w)); p <- length(a)
    stopifnot(p > K)
    eps <- rel_tol * max(a)
    s <- sort(a, decreasing=TRUE)
    vK <- s[K]
    n_above <- sum(a > vK + eps)
    n_tied <- sum(abs(a - vK) <= eps)
    all_equal <- (max(a) - min(a)) <= eps
    cls <- if(all_equal) "all_equal" else if(n_above + n_tied > K) "boundary_tie" else "none"
    data.frame(p=p, K=K, class=cls, n_tied_at_K=n_tied,
        tied_rank_from=n_above + 1, tied_rank_to=n_above + n_tied,
        rel_range_abs_w=(max(a) - min(a)) / max(a),
        rel_gap_K=(s[K] - s[K + 1]) / max(a), stringsAsFactors=FALSE)
}
