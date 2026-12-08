# Leave-one-replicate-out (LORO) sensitivity analysis.
# Unit = one sequenced biological sample. A library that appears under the
# same column name in both species (co-cultured / grafted tissue, reads split
# by genome) is one unit and is removed from BOTH species.
# For each held-out unit everything downstream of the HVG gene set is
# recomputed: gene-centring, every method, the edgeR DEG reference sets,
# and the metrics. The HVG set (top 5,000 on all samples) is kept fixed.
# Deterministic (no random numbers): units are processed in sorted order.
# Usage: Rscript src/revision_loro.R {sample} {chunk} {n_chunks} {outfile}
source("src/revision_functions.R")
args <- commandArgs(trailingOnly=TRUE)
sample <- args[1]; chunk <- as.integer(args[2]); n_chunks <- as.integer(args[3])
outfile <- args[4]
d0 <- new.env(); load(paste0("data/", sample, ".RData"), envir=d0)
d0 <- as.list(d0)

units <- sort(unique(c(colnames(d0$X_At), colnames(d0$X_Pj))))
my_units <- units[seq_along(units) %% n_chunks == (chunk %% n_chunks)]
conds <- d0$deg_conditions

subset_data <- function(d, drop){
    ka <- !(colnames(d$X_At) %in% drop); kp <- !(colnames(d$X_Pj) %in% drop)
    cen <- function(X) t(scale(t(X), center=TRUE, scale=FALSE))
    e <- d
    e$X_At <- d$X_At[, ka]; e$X_Pj <- d$X_Pj[, kp]
    e$scaled_X_At <- cen(e$X_At); e$scaled_X_Pj <- cen(e$X_Pj)
    e$scaled_X_At_RBH <- cen(d$X_At_RBH[, ka]); e$scaled_X_Pj_RBH <- cen(d$X_Pj_RBH[, kp])
    e$counts_At <- d$counts_At[, ka]; e$counts_Pj <- d$counts_Pj[, kp]
    for(nm in grep("^Y_At_", names(d), value=TRUE)) e[[nm]] <- d[[nm]][ka, , drop=FALSE]
    for(nm in grep("^Y_Pj_", names(d), value=TRUE)) e[[nm]] <- d[[nm]][kp, , drop=FALSE]
    e
}

res <- list()
for(u in my_units){
    t0 <- Sys.time()
    e <- subset_data(d0, u)
    ee <- list2env(e)
    idx_at <- deg_condition_index(sample, "at", ee)
    idx_pj <- deg_condition_index(sample, "pj", ee)
    deg_at <- lapply(idx_at, function(i) deg_genes(e$counts_At, i))
    deg_pj <- lapply(idx_pj, function(i) deg_genes(e$counts_Pj, i))
    dup <- duplicate_groups(idx_at, ncol(e$scaled_X_At))
    if(length(dup) == length(conds)) dup <- NULL
    L <- fit_all(e, k=4, idx_at=idx_at, idx_pj=idx_pj)
    ev <- evaluate_all(L, deg_at, deg_pj, rownames(e$scaled_X_At),
        rownames(e$scaled_X_Pj), dup_groups=dup)$metrics
    res[[u]] <- cbind(sample=sample, held_out=u,
        in_At=u %in% colnames(d0$X_At), in_Pj=u %in% colnames(d0$X_Pj),
        n_At=ncol(e$X_At), n_Pj=ncol(e$X_Pj), ev)
    cat(sprintf("%s done in %.1f s\n", u, as.numeric(difftime(Sys.time(), t0, units="secs"))))
}
dir.create(dirname(outfile), recursive=TRUE, showWarnings=FALSE)
write.csv(do.call(rbind, res), outfile, row.names=FALSE)
