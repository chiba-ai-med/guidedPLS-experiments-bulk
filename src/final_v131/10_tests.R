# Tests for src/final_v131/final_lib.R on small known examples, written
# before the real tables are built. Each block also feeds a deliberately
# wrong input / wrong processing and requires that the check fails.
# Runs in docker://ghcr.io/rikenbit/guidedpls:e6c1678 (guidedPLS 1.3.1).
# Usage: Rscript src/final_v131/10_tests.R {outfile}
source("src/verify_v131/verify_lib.R")   # guidedPLS 1.3.1 asserted there
source("src/final_v131/final_lib.R")
outfile <- commandArgs(TRUE)[1]
res <- list()
test <- function(name, expr){
    ok <- tryCatch({ isTRUE(expr) }, error=function(e){ message(name, ": ", conditionMessage(e)); FALSE })
    res[[length(res) + 1]] <<- data.frame(test=name, pass=ok)
    cat(sprintf("[%s] %s\n", if(ok) "PASS" else "FAIL", name))
}
fails <- function(expr) inherits(tryCatch({ force(expr); NULL }, error=function(e) e), "error")

####################################
# 1. tie_profile on hand-made vectors
####################################
w <- c(seq(1000, 801), seq(500, 1, length.out=300))        # 201 > 200 > ... distinct
test("tie: distinct values -> none", tie_profile(w)$class == "none")
w2 <- w; w2[200:203] <- 800.5                              # 4-way tie at ranks 200-203
tp <- tie_profile(w2)
test("tie: 4 genes tied at rank 200 -> boundary_tie, ranks 200-203",
    tp$class == "boundary_tie" && tp$tied_rank_from == 200 && tp$tied_rank_to == 203 && tp$n_tied_at_K == 4)
w3 <- w; w3[10:12] <- 990.5                                # tie inside the top-200 only
test("tie: tie inside top-K only -> none", tie_profile(w3)$class == "none")
w4 <- c(w[1:199], 800.5, 800.5 * (1 - 1e-13), w[202:500]) # equal up to 1e-13 relative
test("tie: rounding-level difference counts as tie", tie_profile(w4)$class == "boundary_tie")
test("tie: all equal -> all_equal", tie_profile(rep(c(-1, 1) / sqrt(2), 250))$class == "all_equal")
test("tie: sign ignored", tie_profile(-w2)$class == "boundary_tie")

####################################
# 2. Known I = 2 / I = 3 examples through the real code path
#    (.YX of src/revision_functions.R + guidedPLS 1.3.1 .qrCrossSVD)
####################################
set.seed(1)
p <- 400; n1 <- 8; n2 <- 6
X1 <- matrix(rnorm(p * n1), p); X2 <- matrix(rnorm(p * n2), p)
X1 <- X1 - rowMeans(X1); X2 <- X2 - rowMeans(X2)
Y1 <- cbind(a=rep(1:0, each=4), b=rep(0:1, each=4))
Y2 <- cbind(a=rep(1:0, each=3), b=rep(0:1, each=3))
A1 <- .YX(X1, Y1)
test("I=2: every standardised category profile is +-1/sqrt(2)",
    max(abs(abs(A1) - 1 / sqrt(2))) < 1e-14)
g2 <- fit_guided_pls_v131(X1, X2, Y1, Y2, 1)
test("I=2: guided-PLS |loadings| all equal (both species)",
    tie_profile(g2$W1[, 1])$class == "all_equal" && tie_profile(g2$W2[, 1])$class == "all_equal")
g2n <- fit_guided_pls_v131(X1, X2, Y1, Y2, 1, normalize=TRUE)
test("I=2: class-size-normalised guided-PLS also all equal",
    tie_profile(g2n$W1[, 1])$class == "all_equal")
a2 <- fit_aggpca_v131(X1, X2, Y1, Y2, 1, "unit")
test("I=2: aggrPCA loadings are NOT all equal (left defined)",
    tie_profile(a2$W1[, 1])$class == "none" && tie_profile(a2$W2[, 1])$class == "none")
Y1c <- cbind(a=rep(c(1, 0, 0), c(3, 3, 2)), b=rep(c(0, 1, 0), c(3, 3, 2)), c=rep(c(0, 0, 1), c(3, 3, 2)))
Y2c <- cbind(a=rep(c(1, 0, 0), each=2), b=rep(c(0, 1, 0), each=2), c=rep(c(0, 0, 1), each=2))
g3 <- fit_guided_pls_v131(X1, X2, Y1c, Y2c, 2)
test("I=3: guided-PLS loadings have a unique top-200",
    all(sapply(1:2, function(j) tie_profile(g3$W1[, j])$class == "none")))

####################################
# 3. FS / CFC on a known enrichment matrix with duplicated conditions
#    (grafting: 0d and graft are the same sample partition)
####################################
E <- cbind("0d"=c(5, 4, 3, 2), "1d"=c(1, 1, 1, 1), "14d"=c(0, 0, 0, 0), graft=c(5, 4, 3, 2))
m <- metrics_from_E(E, E)
test("dup: identical 0d/graft columns give FS = 0.5 exactly", m$FS == 0.5)
test("dup: which.max picks 0d in all dims -> CFC_index = 1", m$CFC_index == 1 && m$best_At == "0d;0d;0d;0d")
test("dup: CFC_set = 1 distinct shared condition / k = 0.25", m$CFC_set == 0.25)
mm <- metrics_from_E(merge_duplicate_conditions(E, list("0d|graft"=c("0d", "graft"), "1d"="1d", "14d"="14d")),
    merge_duplicate_conditions(E, list("0d|graft"=c("0d", "graft"), "1d"="1d", "14d"="14d")))
test("dup: merging the duplicated pair removes the 0.5 cap", mm$FS > 0.5)

####################################
# 4. granularity_publication
####################################
mk <- function(sample, scheme, I, method, cs="original", FS=0.7)
    data.frame(sample=sample, scheme=scheme, I=I, min_class_At=4, rank_C=I - 1, method=method,
        condition_set=cs, FS_At=FS, FS_Pj=FS, FS=FS, n_distinct_At=1, n_distinct_Pj=1,
        CFC_index=1, CFC_set=1, k=min(4, I - 1), best_At="x", best_Pj="x",
        scheme_label=paste0(scheme, "\n(I=", I, ")"), stringsAsFactors=FALSE)
meths <- c("guided_pls", "guided_pls_classnorm", "aggpca", "aggpca_ls")
gr <- do.call(rbind, c(
    lapply(meths, function(mt) mk("parasitism1", "parasitism", 2, mt)),
    lapply(meths, function(mt) mk("parasitism1", "wol", 2, mt)),
    lapply(meths, function(mt) mk("parasitism1", "time", 3, mt)),
    lapply(meths, function(mt) mk("grafting", "graft", 2, mt, "merged_duplicates")),
    lapply(meths, function(mt) mk("grafting", "time9", 9, mt, "merged_duplicates"))))
pub <- granularity_publication(gr)
hit <- !pub$rank_defined
check_gran_pub <- function(pub, gr){
    h <- !pub$rank_defined
    stopifnot(sum(h) == 6, all(pub$I[h] == 2), all(pub$method[h] %in% GRAN_UNDEF_METHODS))
    for(cl in GRAN_RANK_COLS) if(!all(is.na(pub[[cl]][h]))) stop(cl, " not NA")
    keep <- setdiff(names(gr), GRAN_RANK_COLS)
    if(!identical(pub[h, keep], gr[h, keep])) stop("defined columns changed in undefined rows")
    if(!identical(pub[!h, names(gr)], gr[!h, ])) stop("a defined row changed")
    if(any(nchar(pub$undefined_reason[h]) == 0)) stop("reason missing")
    TRUE
}
test("gran: exactly the 6 I=2 guided-PLS rows are NA, others identical", check_gran_pub(pub, gr))
test("gran: aggrPCA I=2 rows keep their values", all(!is.na(pub$FS[pub$I == 2 & pub$method %in% c("aggpca", "aggpca_ls")])))
zero <- pub; for(cl in c("FS_At", "FS_Pj", "FS", "CFC_index", "CFC_set")) zero[[cl]][hit] <- 0
test("gran (mutant): zero-filling instead of NA is detected", fails(check_gran_pub(zero, gr)))
half <- pub; half$CFC_set[hit] <- gr$CFC_set[hit]
test("gran (mutant): leaving one rank-dependent column is detected", fails(check_gran_pub(half, gr)))
test("gran: a missing target row is an error", fails(granularity_publication(gr[-1, ])))
test("gran: a duplicated row is an error", fails(granularity_publication(rbind(gr, gr[1, ]))))
test("gran: an extra I=2 guided-PLS scheme is an error",
    fails(granularity_publication(rbind(gr, mk("grafting", "other2", 2, "guided_pls")))))
bad <- gr; bad$I[bad$scheme == "wol"] <- 3
test("gran: a target row with I != 2 is an error", fails(granularity_publication(bad)))

####################################
# 5. fig5d_table
####################################
full <- do.call(rbind, lapply(FIG5D_SAMPLES, function(s) do.call(rbind, lapply(
    c(FIG5D_METHODS, "guided_pca_all", "agg_pca_yx"), function(m) data.frame(sample=s, method=m,
        condition_set="original", FS=0.6, CFC_index=0.5, CFC_set=0.25,
        k=ifelse(m == "guided_pca_all", 7, 4), best_At="a", best_Pj="a", stringsAsFactors=FALSE)))))
loro <- do.call(rbind, lapply(seq_len(nrow(full)), function(i) do.call(rbind, lapply(
    c("FS", "CFC_index", "CFC_set"), function(mt) data.frame(sample=full$sample[i],
        condition_set="original", method=full$method[i], metric=mt, full_data=full[[mt]][i],
        n_loro=FIG5D_NFOLDS[[full$sample[i]]], loro_min=full[[mt]][i] - 0.1,
        loro_max=full[[mt]][i] + 0.1, stringsAsFactors=FALSE)))))
ft <- fig5d_table(full, loro)
test("fig5d: 2 samples x 6 methods x 2 metrics = 24 rows, method order kept",
    nrow(ft) == 24 && identical(unique(ft$method), FIG5D_METHODS))
test("fig5d: guided_pca_all / agg_pca_yx not included", !any(ft$method %in% c("guided_pca_all", "agg_pca_yx")))
test("fig5d: duplicated LORO key is an error", fails(fig5d_table(full, rbind(loro, loro[1, ]))))
test("fig5d: missing method is an error", fails(fig5d_table(full[full$method != "aggpca_ls", ], loro)))
l2 <- loro; l2$full_data[1] <- l2$full_data[1] + 1e-6
test("fig5d: full_data mismatch between tables is an error", fails(fig5d_table(full, l2)))
l3 <- loro; l3$loro_max[2] <- NA
test("fig5d: NA range is an error", fails(fig5d_table(full, l3)))
l4 <- loro; l4$n_loro[l4$sample == "grafting"] <- 39
test("fig5d: wrong fold count is an error", fails(fig5d_table(full, l4)))
l5 <- loro; i5 <- which(l5$sample == "parasitism1" & l5$method == "pca" & l5$metric == "FS")
l5$loro_min[i5] <- 0.7; l5$loro_max[i5] <- 0.8      # range above the full-data value
ft5 <- fig5d_table(full, l5)
r5 <- ft5[ft5$sample == "parasitism1" & ft5$method == "pca" & ft5$metric == "FS", ]
test("fig5d: range not containing the full value is kept unchanged and flagged",
    r5$loro_min == 0.7 && r5$loro_max == 0.8 && !r5$range_contains_full)

####################################
# 6. Quote-aware CSV reading (embedded newline and comma)
####################################
tf <- tempfile(fileext=".csv")
write.csv(data.frame(a=c("x\n(I=2, rank C=1)", "y"), b=1:2), tf, row.names=FALSE)
r <- read_csv_q(tf)
test("csv: embedded newline / comma survive a round trip",
    nrow(r) == 2 && r$a[1] == "x\n(I=2, rank C=1)" && identical(r$b, 1:2))

res <- do.call(rbind, res)
dir.create(dirname(outfile), recursive=TRUE, showWarnings=FALSE)
write.csv(res, outfile, row.names=FALSE)
cat(sprintf("%d / %d tests passed\n", sum(res$pass), nrow(res)))
if(!all(res$pass)) quit(status=1)
