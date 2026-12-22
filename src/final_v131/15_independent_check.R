# Independent check of the final tables / plotted values. Does NOT use
# summary_*.csv or final_lib.R helpers: full-data values come from
# shadow/{sample}/revision/compare/metrics.csv, LORO ranges are recomputed
# from the per-fold rows in shadow/{sample}/revision/loro/loro_metrics.csv,
# granularity from shadow/{sample}/revision/metadata/granularity_metrics.csv.
# Also compares with the reference numbers given for checking (3 decimals).
# Usage: Rscript src/final_v131/15_independent_check.R
V <- "output/verify_v131/shadow"; O <- "output/final_v131"
rd <- function(f) read.csv(f, stringsAsFactors=FALSE)
res <- list(); add <- function(what, ok, detail="") {
    res[[length(res) + 1]] <<- data.frame(check=what, pass=isTRUE(ok), detail=detail)
    cat(sprintf("[%s] %s %s\n", if(isTRUE(ok)) "PASS" else "FAIL", what, detail)) }
meth <- c("guided_pls", "rbh_pls", "guided_pca_k4", "pca", "aggpca", "aggpca_ls")
f5 <- rd(file.path(O, "tables/fig5d_main.csv"))
for(s in c("parasitism1", "grafting")){
    cm <- rd(file.path(V, s, "revision/compare/metrics.csv"))
    lm <- rd(file.path(V, s, "revision/loro/loro_metrics.csv"))
    cm <- cm[cm$condition_set == "original", ]; lm <- lm[lm$condition_set == "original", ]
    for(m in meth) for(mt in c("FS", "CFC_index")){
        x <- lm[lm$method == m, mt]; fv <- cm[cm$method == m, mt]
        r <- f5[f5$sample == s & f5$method == m & f5$metric == mt, ]
        add(sprintf("%s %s %s", s, m, mt),
            nrow(r) == 1 && length(fv) == 1 && length(x) == r$n_loro &&
            abs(r$full_data - fv) < 1e-12 && abs(r$loro_min - min(x)) < 1e-12 && abs(r$loro_max - max(x)) < 1e-12,
            sprintf("full %.4f [%.4f, %.4f] n=%d", fv, min(x), max(x), length(x)))
    }
    add(paste(s, "folds"), length(unique(lm$held_out)) == c(parasitism1=57, grafting=40)[[s]])
}
# plotted bars / ranges (read back from the built ggplot) equal the recomputed values
pdf_ <- do.call(rbind, lapply(list.files(file.path(O, "plotdata"), "^Fig5d_.*csv$", full.names=TRUE), rd))
key <- function(s, m, mt) paste(s, m, mt)
lab2m <- setNames(meth, c("guided-PLS", "RBH-PLS", "guided-PCA", "PCA", "aggrPCA (unit)", "aggrPCA (LS)"))
pdf_$sample <- ifelse(pdf_$sample == "parasitism1", "parasitism1", "grafting")
ii <- match(key(pdf_$sample, lab2m[pdf_$method], pdf_$metric), key(f5$sample, f5$method, f5$metric))
add("plotted Fig5d values = table (24 bars)", nrow(pdf_) == 24 && !anyNA(ii) &&
    max(abs(pdf_$y - f5$full_data[ii]), abs(pdf_$ymin - f5$loro_min[ii]), abs(pdf_$ymax - f5$loro_max[ii])) < 1e-12)
# reference numbers given for checking (rounded)
ref <- data.frame(method=rep(meth, each=2), sample=rep(c("parasitism1", "grafting"), 6),
    FS=c(0.844, 0.787, 0.554, 0.500, 0.655, 0.677, 0.733, 0.681, 0.702, 0.711, 0.681, 0.700),
    CFC=c(1, 1, 0, 1, 0.25, 0.75, 0, 0.5, 0.25, 0.75, 0.25, 1))
for(i in seq_len(nrow(ref))){
    a <- f5[f5$sample == ref$sample[i] & f5$method == ref$method[i], ]
    add(sprintf("reference %s %s", ref$sample[i], ref$method[i]),
        round(a$full_data[a$metric == "FS"], 3) == ref$FS[i] && round(a$full_data[a$metric == "CFC_index"], 2) == ref$CFC[i])
}
# granularity: NA exactly where I = 2 and guided-PLS family; others identical to shadow
gp <- rd(file.path(O, "tables/granularity_publication.csv"))
gs <- do.call(rbind, lapply(c("parasitism1", "grafting"), function(s){
    g <- rd(file.path(V, s, "revision/metadata/granularity_metrics.csv"))
    g[g$condition_set == ifelse(s == "grafting", "merged_duplicates", "original"), ] }))
k1 <- paste(gp$sample, gp$scheme, gp$method); k2 <- paste(gs$sample, gs$scheme, gs$method)
add("granularity rows match shadow (44)", nrow(gp) == 44 && setequal(k1, k2))
gs <- gs[match(k1, k2), ]
und <- gs$I == 2 & gs$method %in% c("guided_pls", "guided_pls_classnorm")
add("granularity: 6 undefined rows", sum(und) == 6)
cols <- c("FS_At", "FS_Pj", "FS", "CFC_index", "CFC_set", "n_distinct_At", "n_distinct_Pj", "best_At", "best_Pj")
add("granularity: undefined rows all NA in rank columns", all(is.na(as.matrix(gp[und, cols]))))
add("granularity: other rows equal shadow", all(sapply(cols, function(cl) isTRUE(all.equal(gp[[cl]][!und], gs[[cl]][!und], tolerance=0)))))
add("granularity: rank / class sizes kept for undefined rows",
    all(gp[und, c("I", "rank_C", "k", "min_class_At", "max_class_At", "top4_sv_prop")] ==
        gs[und, c("I", "rank_C", "k", "min_class_At", "max_class_At", "top4_sv_prop")]))
pg <- do.call(rbind, lapply(list.files(file.path(O, "plotdata"), "^RevFigS_bulk_granularity_.*csv$", full.names=TRUE), rd))
add("granularity plot: no undefined point drawn", nrow(pg) == 3 * (44 - 6) && !anyNA(pg$value))
res <- do.call(rbind, res)
write.csv(res, file.path(O, "tests/independent_check.csv"), row.names=FALSE)
cat(sum(res$pass), "/", nrow(res), "independent checks passed\n")
if(!all(res$pass)) quit(status=1)
