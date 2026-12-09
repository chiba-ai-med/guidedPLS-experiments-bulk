# Full-data comparison: guided-PLS vs metadata-aggregated PCA (unit / LS
# projection; same formulation as guidedPLS-experiments-sim) + original
# baselines and sensitivity variants. guided-CCA is not run (v2).
# Uses the stored DEG sets of the original pipeline (output/{sample}/deg).
# Deterministic (no random numbers).
# Usage: Rscript src/revision_compare.R {sample} {outdir}
source("src/revision_functions.R")
args <- commandArgs(trailingOnly=TRUE)
sample <- args[1]; outdir <- args[2]
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)
d <- new.env(); load(paste0("data/", sample, ".RData"), envir=d)

rd <- function(sp, cond){ e <- new.env()
    load(paste0("output/", sample, "/deg/", sp, "_", cond, ".RData"), envir=e)
    t <- e$deg@.Data[[1]]; rownames(t[t$FDR < 0.05 & abs(t$logFC) > 1, ]) }
conds <- d$deg_conditions
deg_at <- lapply(conds, function(c) rd("at", c)); names(deg_at) <- conds
deg_pj <- lapply(conds, function(c) rd("pj", c)); names(deg_pj) <- conds
idx_at <- deg_condition_index(sample, "at", d)
idx_pj <- deg_condition_index(sample, "pj", d)
dup <- duplicate_groups(idx_at, ncol(d$scaled_X_At))
if(length(dup) == length(conds)) dup <- NULL

L <- fit_all(as.list(d), k=4, idx_at=idx_at, idx_pj=idx_pj)
ev <- evaluate_all(L, deg_at, deg_pj, rownames(d$scaled_X_At),
    rownames(d$scaled_X_Pj), dup_groups=dup)
ev$metrics <- cbind(sample=sample, ev$metrics)
ev$enrichment <- cbind(sample=sample, ev$enrichment)
write.csv(ev$metrics, file.path(outdir, "metrics.csv"), row.names=FALSE)
write.csv(ev$enrichment, file.path(outdir, "enrichment.csv"), row.names=FALSE)

# Analysis conditions per method (for the Methods text / response letter)
tau <- attr(L, "tau")
cond_tab <- data.frame(sample=sample, method=names(L),
    k=sapply(L, function(x) ncol(x$At)),
    n_genes_At=sapply(L, function(x) nrow(x$At)),
    n_genes_Pj=sapply(L, function(x) nrow(x$Pj)))
cond_tab$tau_At <- suppressWarnings(ifelse(grepl("lw", cond_tab$method), tau["At"],
    ifelse(grepl("tau", cond_tab$method),
        as.numeric(sub(".*tau", "", cond_tab$method)), NA)))
cond_tab$tau_Pj <- ifelse(grepl("lw", cond_tab$method), tau["Pj"], cond_tab$tau_At)
write.csv(cond_tab, file.path(outdir, "method_conditions.csv"), row.names=FALSE)

# DEG set sizes (evaluation reference)
write.csv(data.frame(sample=sample, condition=conds,
    n_samples_in_At=sapply(idx_at, length), n_samples_in_Pj=sapply(idx_pj, length),
    n_deg_At=sapply(deg_at, length), n_deg_Pj=sapply(deg_pj, length)),
    file.path(outdir, "deg_sizes.csv"), row.names=FALSE)

# Save loadings for downstream inspection
save(L, file=file.path(outdir, "loadings.RData"))
print(ev$metrics[, c("method", "condition_set", "FS", "CFC_index", "CFC_set",
    "n_distinct_At", "n_distinct_Pj")])
