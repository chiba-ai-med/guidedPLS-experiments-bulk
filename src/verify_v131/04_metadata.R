# Step 4: src/revision_metadata.R (category contribution, granularity,
# grafting imbalance) re-run with the old code and with v1.3.1.
# The script text is used verbatim except for the checked substitutions below
# (written to {outdir}/{version}_revision_metadata.R for audit):
#   both : source() removed (verify_lib.R already loads the functions),
#          stored DEG sets read from the 00_deg_sets.R extraction (no edgeR)
#   v131 : spectrum  .cross_svd(A1, A2, 1)$d -> cross_svd_full_v131(A1, A2)$d
#                    (all core singular values, k_full = min(I, p1, p2))
#          contrib   .cross_svd(A1, A2, k)   -> qr131(A1, A2, k)
#          fit_guided_pls( -> fit_guided_pls_v131(  ; fit_aggpca( -> fit_aggpca_v131(
#   k is still chosen by the unchanged rules of the script.
# Usage: Rscript src/verify_v131/04_metadata.R {sample} {version: oldrerun|v131} {outdir}
source("src/verify_v131/verify_lib.R")
a <- commandArgs(TRUE); SAMPLE <- a[1]; VERSION <- a[2]; OUTDIR <- a[3]
stopifnot(VERSION %in% c("oldrerun", "v131"))
dir.create(OUTDIR, recursive=TRUE, showWarnings=FALSE)
txt <- readLines("src/revision_metadata.R")
subst <- function(txt, old, new, n){
    hits <- sum(lengths(regmatches(txt, gregexpr(old, txt, fixed=TRUE))))
    if(hits != n) stop(sprintf("expected %d occurrence(s) of '%s', found %d", n, old, hits))
    gsub(old, new, txt, fixed=TRUE)
}
txt <- subst(txt, 'source("src/revision_functions.R")', '# (functions loaded by verify_lib.R)', 1)
txt <- subst(txt, 'args <- commandArgs(trailingOnly=TRUE)', 'args <- c(SAMPLE, OUTDIR)', 1)
txt <- subst(txt, 'deg_at <- lapply(conds, function(c) rd("at", c)); names(deg_at) <- conds',
    'ds <- readRDS(file.path(VERIFY_ROOT, "deg_sets", paste0(sample, ".rds"))); stopifnot(identical(ds$conditions, conds)); deg_at <- ds$at', 1)
txt <- subst(txt, 'deg_pj <- lapply(conds, function(c) rd("pj", c)); names(deg_pj) <- conds',
    'deg_pj <- ds$pj', 1)
if(VERSION == "v131"){
    txt <- subst(txt, '.cross_svd(A1, A2, 1)$d', 'cross_svd_full_v131(A1, A2)$d', 1)
    txt <- subst(txt, 'full <- .cross_svd(A1, A2, k)', 'full <- qr131(A1, A2, k)', 1)
    txt <- subst(txt, 'fit_guided_pls(', 'fit_guided_pls_v131(', 5)
    txt <- subst(txt, 'fit_aggpca(', 'fit_aggpca_v131(', 4)
}
stopifnot(!any(grepl(".cross_svd(", txt, fixed=TRUE)) || VERSION == "oldrerun")
f <- file.path(OUTDIR, paste0(VERSION, "_revision_metadata.R"))
writeLines(txt, f)
writeLines(capture.output(tools::Rdiff("src/revision_metadata.R", f, Log=TRUE)),
    file.path(OUTDIR, paste0(VERSION, "_revision_metadata.diff.txt")))
t0 <- proc.time()[["elapsed"]]
eval(parse(f), envir=globalenv())
cat(sprintf("elapsed %.1f s\n", proc.time()[["elapsed"]] - t0))
if(length(.AGGR_LOG)) write.csv(cbind(sample=SAMPLE, do.call(rbind, .AGGR_LOG)),
    file.path(OUTDIR, "aggrpca_categories.csv"), row.names=FALSE)
env_record(file.path(OUTDIR, "sessionInfo.txt"))
