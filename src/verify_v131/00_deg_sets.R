# Step 0 (original pipeline container, edgeR 3.42): extract the stored
# full-data DEG gene sets (output/{sample}/deg/*.RData, edgeR TopTags) as plain
# character vectors with the same filter as src/revision_compare.R
# (FDR < 0.05 & |logFC| > 1). Read-only on the stored files.
# Usage: Rscript src/verify_v131/00_deg_sets.R {sample} {outfile.rds}
suppressPackageStartupMessages(library("edgeR"))
args <- commandArgs(TRUE); sample <- args[1]; outfile <- args[2]
d <- new.env(); load(paste0("data/", sample, ".RData"), envir=d)
conds <- d$deg_conditions
rd <- function(sp, cond){ e <- new.env()
    load(paste0("output/", sample, "/deg/", sp, "_", cond, ".RData"), envir=e)
    t <- e$deg@.Data[[1]]; rownames(t[t$FDR < 0.05 & abs(t$logFC) > 1, ]) }
deg_at <- lapply(conds, function(c) rd("at", c)); names(deg_at) <- conds
deg_pj <- lapply(conds, function(c) rd("pj", c)); names(deg_pj) <- conds
dir.create(dirname(outfile), recursive=TRUE, showWarnings=FALSE)
saveRDS(list(sample=sample, conditions=conds, at=deg_at, pj=deg_pj,
    edgeR=as.character(packageVersion("edgeR")), R=R.version.string), outfile)
print(rbind(At=sapply(deg_at, length), Pj=sapply(deg_pj, length)))
