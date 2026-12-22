# Step 3a (original pipeline container, edgeR 3.42): fold-wise DEG sets for
# LORO, computed once with the original settings (deg_genes() of
# src/revision_functions.R, subset_data() of src/revision_loro.R, both used
# verbatim) and cached for every method. No stored fold-wise DEG cache exists
# (src/revision_loro.R recomputed them in memory).
# Usage: Rscript src/verify_v131/03a_loro_deg.R {sample} {chunk} {n_chunks} {outdir}
source("src/revision_functions.R")
args <- commandArgs(TRUE); sample <- args[1]; chunk <- as.integer(args[2])
n_chunks <- as.integer(args[3]); outdir <- args[4]
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)
ex <- parse("src/revision_loro.R", keep.source=FALSE)
hit <- Filter(function(e) is.call(e) && identical(e[[1]], as.name("<-")) &&
    identical(e[[2]], as.name("subset_data")), as.list(ex))
stopifnot(length(hit) == 1); subset_data <- eval(hit[[1]][[3]])
d0 <- new.env(); load(paste0("data/", sample, ".RData"), envir=d0); d0 <- as.list(d0)
units <- sort(unique(c(colnames(d0$X_At), colnames(d0$X_Pj))))
my_units <- units[seq_along(units) %% n_chunks == (chunk %% n_chunks)]
for(u in my_units){
    t0 <- proc.time()[["elapsed"]]
    e <- subset_data(d0, u); ee <- list2env(e)
    idx_at <- deg_condition_index(sample, "at", ee)
    idx_pj <- deg_condition_index(sample, "pj", ee)
    deg_at <- lapply(idx_at, function(i) deg_genes(e$counts_At, i))
    deg_pj <- lapply(idx_pj, function(i) deg_genes(e$counts_Pj, i))
    el <- proc.time()[["elapsed"]] - t0
    saveRDS(list(sample=sample, held_out=u, idx_at=idx_at, idx_pj=idx_pj,
        deg_at=deg_at, deg_pj=deg_pj, deg_elapsed_sec=el,
        edgeR=as.character(packageVersion("edgeR")), R=R.version.string),
        file.path(outdir, paste0(u, ".rds")))
    cat(sprintf("%s DEG done in %.1f s\n", u, el))
}
writeLines(my_units, file.path(outdir, sprintf("chunk_%d.done", chunk)))
