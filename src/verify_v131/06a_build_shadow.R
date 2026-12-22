# Step 6a: build the input tree read by revision_summary.R, with the 4 target
# methods recomputed by v1.3.1 and every other row reused from the stored
# outputs. Layout and columns are identical to output/{sample}/revision/.
# Usage: Rscript src/verify_v131/06a_build_shadow.R {root=output/verify_v131}
root <- commandArgs(TRUE)[1]
targets <- c("guided_pls", "guided_pls_classnorm", "aggpca", "aggpca_ls")
prov <- list()
P <- function(...) { f <- file.path(root, "shadow", ...); dir.create(dirname(f), recursive=TRUE, showWarnings=FALSE); f }
replace_rows <- function(stored, new, keys){
    new <- new[, names(stored)]
    out <- rbind(stored[!stored$method %in% targets, ], new)
    ko <- do.call(paste, c(stored[keys], sep="|")); kn <- do.call(paste, c(out[keys], sep="|"))
    stopifnot(setequal(ko, kn), !anyDuplicated(kn), nrow(new) == sum(stored$method %in% targets))
    out[match(ko, kn), ]
}
for(s in c("parasitism1", "grafting")){
    sd <- sprintf("output/%s/revision", s)
    m_st <- read.csv(file.path(sd, "compare/metrics.csv"), stringsAsFactors=FALSE)
    m_nw <- read.csv(file.path(root, "full", s, "compare_metrics_v131.csv"), stringsAsFactors=FALSE)
    write.csv(replace_rows(m_st, m_nw, c("method", "condition_set")), P(s, "revision/compare/metrics.csv"), row.names=FALSE)
    e_st <- read.csv(file.path(sd, "compare/enrichment.csv"), stringsAsFactors=FALSE)
    # enrichment of the v1.3.1 loadings, recomputed in 02_full.R
    e_nw <- read.csv(file.path(root, "full", s, "compare_enrichment_diff.csv"), stringsAsFactors=FALSE)
    kk <- paste(e_st$method, e_st$species, e_st$dim, e_st$condition)
    e_out <- e_st; i <- match(kk, e_nw$key); sel <- e_st$method %in% targets
    stopifnot(!anyNA(i[sel]))
    e_out$neg_log10_p[sel] <- e_nw$v131[i[sel]]
    write.csv(e_out, P(s, "revision/compare/enrichment.csv"), row.names=FALSE)
    file.copy(file.path(root, "loro_compare", s, "loro_metrics.csv"), P(s, "revision/loro/loro_metrics.csv"), overwrite=TRUE)
    md <- file.path(root, "metadata", s, "v131")
    for(f in c("granularity_metrics.csv", "category_contribution.csv", "granularity_spectrum.csv",
        if(s == "grafting") "imbalance_simulation.csv"))
        file.copy(file.path(md, f), P(s, "revision/metadata", f), overwrite=TRUE)
    prov[[s]] <- data.frame(sample=s,
        file=c("compare/metrics.csv", "compare/enrichment.csv", "loro/loro_metrics.csv",
               "metadata/granularity_metrics.csv", "metadata/category_contribution.csv",
               "metadata/granularity_spectrum.csv", "metadata/imbalance_simulation.csv"),
        provenance=c("target-method rows: v1.3.1; other rows: stored",
                     "target-method rows: v1.3.1 (neg_log10_p); other rows: stored",
                     "target-method rows: v1.3.1 (cached fold DEG); other rows: stored",
                     "all rows v1.3.1 (file contains only the 4 target methods)",
                     "all rows v1.3.1 (guided-PLS decomposition)",
                     "all rows v1.3.1 (k_full core spectrum)",
                     if(s == "grafting") "all rows v1.3.1 (4 target methods)" else "not produced (grafting only)"))
}
write.csv(do.call(rbind, prov), file.path(root, "shadow", "provenance.csv"), row.names=FALSE)
cat("shadow tree built\n")
