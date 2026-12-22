# wt/wol label fix, step 2: everything downstream is unchanged except the
# category names. Compares the stored data/parasitism1.RData (old names) with
# the RData written by 16a (corrected names):
#   (1) DEG comparison groups: the "# Group Index" block of src/deg.R and
#       deg_condition_index() of src/revision_functions.R give the same
#       sample indices; the wol group contains exactly the wol samples
#   (2) main analysis: bulk .guidedPLS with the v1.3.1 solver (loadings,
#       scores, correlations, p / q values) identical
#   (3) revision methods: fit_all() + evaluate_all() -> FS / CFC identical,
#       and equal to the stored v1.3.1 table (shadow compare/metrics.csv)
#   (4) category contribution recomputed (v1.3.1, same substitutions as
#       src/verify_v131/04_metadata.R) with the corrected names; numbers equal
#       to output/verify_v131/summary/summary_category_contribution.csv.
#       Writes the corrected table (both data sets).
# Runs in docker://ghcr.io/rikenbit/guidedpls:e6c1678.
# Usage: Rscript src/final_v131/16b_wol_downstream_check.R {fixed_rdata} {outdir}
source("src/verify_v131/verify_lib.R")
source("src/final_v131/final_lib.R")
a <- commandArgs(TRUE); fixed <- a[1]; outdir <- a[2]
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)
ld <- function(f){ e <- new.env(); load(f, envir=e); as.list(e) }
D <- list(old=ld("data/parasitism1.RData"), new=ld(fixed))
stopifnot(identical(colnames(D$new$Y_At_wol), c("wol", "wt")),
    identical(colnames(D$new$Y_Pj_wol), c("wol", "non_wol")))
checks <- list()
chk <- function(what, ok, detail=""){
    checks[[length(checks) + 1]] <<- data.frame(check=what, pass=isTRUE(ok), detail=detail)
    cat(sprintf("[%s] %s %s\n", if(isTRUE(ok)) "PASS" else "FAIL", what, detail)) }

####################################
# (1) DEG comparison groups
####################################
dtxt <- readLines("src/deg.R")
i0 <- grep("^# Group Index", dtxt); i1 <- grep("^index2 <- ", dtxt)
stopifnot(length(i0) == 1, length(i1) == 1)
block <- parse(text=dtxt[i0:(i1 - 1)])
deg_index <- function(d, species, degs){
    e <- list2env(d); e$sample <- "parasitism1"; e$species <- species; e$degs <- degs
    eval(block, envir=e); e$index1 }
grp <- list()
for(sp in c("at", "pj")) for(cond in D$old$deg_conditions){
    io <- deg_index(D$old, sp, cond); inew <- deg_index(D$new, sp, cond)
    ro <- deg_condition_index("parasitism1", sp, list2env(D$old))[[cond]]
    rn <- deg_condition_index("parasitism1", sp, list2env(D$new))[[cond]]
    nm <- colnames(if(sp == "at") D$new$X_At else D$new$X_Pj)[inew]
    grp[[length(grp) + 1]] <- data.frame(species=sp, condition=cond, n_group=length(inew),
        deg_R_identical=identical(io, inew), revision_identical=identical(ro, rn),
        deg_R_equals_revision=identical(inew, rn),
        group_samples_all_contain_wol=if(cond == "wol") all(grepl("wol", nm)) else NA,
        rest_contains_no_wol=if(cond == "wol") !any(grepl("wol", colnames(if(sp == "at") D$new$X_At else D$new$X_Pj)[-inew])) else NA)
}
grp <- do.call(rbind, grp)
write.csv(grp, file.path(outdir, "deg_groups_old_vs_fixed.csv"), row.names=FALSE)
chk("DEG groups identical (deg.R and revision code, 10 comparisons)",
    all(grp$deg_R_identical, grp$revision_identical, grp$deg_R_equals_revision))
n_wol <- c(at=sum(grepl("wol", colnames(D$new$X_At))), pj=sum(grepl("wol", colnames(D$new$X_Pj))))
chk("wol DEG group = exactly the samples whose name contains 'wol'",
    all(grp$group_samples_all_contain_wol, grp$rest_contains_no_wol, na.rm=TRUE) &&
    identical(grp$n_group[grp$condition == "wol"], unname(n_wol)),
    sprintf("At %d, Pj %d", n_wol[["at"]], n_wol[["pj"]]))

####################################
# (2) main analysis (bulk .guidedPLS, v1.3.1 solver)
####################################
mains <- lapply(D, function(d) .guidedPLS_v131(t(d$scaled_X_At), t(d$scaled_X_Pj),
    d$Y_At_all, d$Y_Pj_all, 4, cortest=TRUE))
strip <- function(x){ x <- unclass(x); for(n in names(x)) if(is.matrix(x[[n]])) dimnames(x[[n]]) <- NULL; x }
fields <- c("loading1", "loading2", "score1", "score2", "score_cor1", "score_cor2",
    "cor1", "cor2", "pval1", "pval2", "qval1", "qval2")
mo <- strip(mains$old); mn <- strip(mains$new)
same <- sapply(fields, function(f) identical(mo[[f]], mn[[f]]))
chk("main analysis: loadings, scores, cor, p, q identical (12 fields)", all(same))
chk("main analysis: singular values identical", identical(mains$old$res$d, mains$new$res$d))
chk("main analysis: YX row names follow the new labels",
    identical(rownames(mains$new$score_cor1)[4:5], c("wol", "wt")) &&
    identical(rownames(mains$new$score_cor2)[4:5], c("wol", "non_wol")))

####################################
# (3) every revision method: FS / CFC
####################################
ds <- readRDS("output/verify_v131/deg_sets/parasitism1.rds")
ev <- lapply(D, function(d){
    idx_at <- deg_condition_index("parasitism1", "at", list2env(d))
    idx_pj <- deg_condition_index("parasitism1", "pj", list2env(d))
    L <- fit_all(d, k=4, idx_at=idx_at, idx_pj=idx_pj)
    g <- fit_guided_pls_v131(d$scaled_X_At, d$scaled_X_Pj, d$Y_At_all, d$Y_Pj_all, 4)
    L$guided_pls <- list(At=g$W1, Pj=g$W2)
    rownames(L$guided_pls$At) <- rownames(d$scaled_X_At); rownames(L$guided_pls$Pj) <- rownames(d$scaled_X_Pj)
    evaluate_all(L, ds$at, ds$pj, rownames(d$scaled_X_At), rownames(d$scaled_X_Pj))
})
mcols <- c("method", "FS_At", "FS_Pj", "FS", "n_distinct_At", "n_distinct_Pj", "CFC_index", "CFC_set", "best_At", "best_Pj")
chk("all 11 methods: FS / CFC / best conditions identical (old vs fixed labels)",
    identical(ev$old$metrics[, mcols], ev$new$metrics[, mcols]))
chk("all methods: enrichment matrices identical", identical(ev$old$enrichment, ev$new$enrichment))
st <- read_csv_q("output/verify_v131/shadow/parasitism1/revision/compare/metrics.csv")
st <- st[st$condition_set == "original", ]
nm <- ev$new$metrics; i <- match(nm$method, st$method)
dd <- data.frame(method=nm$method, FS_new=nm$FS, FS_stored=st$FS[i],
    absdiff_FS=abs(nm$FS - st$FS[i]), absdiff_CFC_index=abs(nm$CFC_index - st$CFC_index[i]),
    absdiff_CFC_set=abs(nm$CFC_set - st$CFC_set[i]),
    same_best=nm$best_At == st$best_At[i] & nm$best_Pj == st$best_Pj[i])
write.csv(dd, file.path(outdir, "metrics_fixed_labels_vs_stored_v131.csv"), row.names=FALSE)
fig <- dd$method %in% FIG5D_METHODS
chk("Fig. 5d methods (parasitism): FS / CFC equal to the stored v1.3.1 values",
    all(dd$absdiff_FS[fig] < 1e-12, dd$absdiff_CFC_index[fig] == 0, dd$absdiff_CFC_set[fig] == 0, dd$same_best[fig]))
print(dd, digits=4)

####################################
# (4) category contribution with corrected names (v1.3.1)
####################################
mt <- parse("src/revision_metadata.R", keep.source=FALSE)
getdef <- function(name){
    h <- Filter(function(e) is.call(e) && identical(e[[1]], as.name("<-")) &&
        identical(e[[2]], as.name(name)), as.list(mt))
    stopifnot(length(h) == 1); paste(deparse(h[[1]], width.cutoff=500L), collapse="\n") }
subst <- function(txt, old, new, n){
    hits <- lengths(regmatches(txt, gregexpr(old, txt, fixed=TRUE)))
    if(hits != n) stop(sprintf("'%s': %d hit(s), expected %d", old, hits, n))
    gsub(old, new, txt, fixed=TRUE) }
defs <- c(getdef("subspace_sim"),
    subst(getdef("spectrum"), ".cross_svd(A1, A2, 1)$d", "cross_svd_full_v131(A1, A2)$d", 1),
    subst(subst(getdef("contrib"), "full <- .cross_svd(A1, A2, k)", "full <- qr131(A1, A2, k)", 1),
        "fit_guided_pls(", "fit_guided_pls_v131(", 1))
ref <- read_csv_q(file.path(FINAL_IN, "summary_category_contribution.csv"))
ct <- list()
for(s in c("parasitism1", "grafting")){
    d <- if(s == "parasitism1") D$new else ld(paste0("data/", s, ".RData"))
    env <- new.env(parent=globalenv()); env$X1 <- d$scaled_X_At; env$X2 <- d$scaled_X_Pj; env$sample <- s
    for(x in defs) eval(parse(text=x), envir=env)
    ct[[s]] <- rbind(env$contrib(d$Y_At_all, d$Y_Pj_all, FALSE), env$contrib(d$Y_At_all, d$Y_Pj_all, TRUE))
}
ct <- do.call(rbind, ct); rownames(ct) <- NULL
ct$n_pair <- ct$n_At * ct$n_Pj
num <- setdiff(names(ct)[sapply(ct, is.numeric)], character(0))
stopifnot(nrow(ct) == nrow(ref), identical(ct$sample, ref$sample), identical(ct$Y_definition, ref$Y_definition))
maxd <- max(abs(as.matrix(ct[num]) - as.matrix(ref[num])))
chk("category contribution: every number equal to the v1.3.1 summary", maxd < 1e-12, sprintf("max |diff| = %.2g", maxd))
lab <- data.frame(sample=ct$sample, Y_definition=ct$Y_definition, category_old=ref$category,
    category_new=ct$category, category_Pj_old=ref$category_Pj, category_Pj_new=ct$category_Pj)
lab <- lab[lab$category_old != lab$category_new | lab$category_Pj_old != lab$category_Pj_new, ]
write.csv(lab, file.path(outdir, "category_label_changes.csv"), row.names=FALSE)
chk("category contribution: only the wol / wt rows of parasitism are renamed (2 x 2 Y definitions)",
    nrow(lab) == 4 && all(lab$sample == "parasitism1") &&
    setequal(paste(lab$category_old, lab$category_new), c("wt wol", "wol wt")))
# the corrected rows carry the weight of the right samples: n_At of "wol" = 20
w <- ct[ct$sample == "parasitism1" & ct$Y_definition == "original_sum", ]
nA <- ncol(D$new$X_At); nP <- ncol(D$new$X_Pj)
chk("corrected labels match the sample names (n of 'wol' / other samples)",
    w$n_At[w$category == "wol"] == n_wol[["at"]] && w$n_At[w$category == "wt"] == nA - n_wol[["at"]] &&
    w$n_Pj[w$category_Pj == "wol"] == n_wol[["pj"]] && w$n_Pj[w$category_Pj == "non_wol"] == nP - n_wol[["pj"]],
    sprintf("At wol %d / wt %d; Pj wol %d / non_wol %d (incl. 12 Pj without host)",
        n_wol[["at"]], nA - n_wol[["at"]], n_wol[["pj"]], nP - n_wol[["pj"]]))
write.csv(ct, file.path(FINAL_OUT, "tables", "category_contribution.csv"), row.names=FALSE)

checks <- do.call(rbind, checks)
write.csv(checks, file.path(outdir, "wol_label_checks.csv"), row.names=FALSE)
cat(sum(checks$pass), "/", nrow(checks), "wol label checks passed\n")
if(!all(checks$pass)) quit(status=1)
