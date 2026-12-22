# Publication tables for Fig. 5d, the grafting 0d / graft duplicate, the
# granularity analysis (undefined I = 2 rows -> NA) and the partial-tie
# records. Base R only. Inputs: output/verify_v131/summary/*.csv (formal),
# data/*.RData + output/verify_v131/deg_sets (duplicate check),
# output/final_v131/ties (11_ties.R), per-environment records of the
# verification. Outputs: output/final_v131/tables/.
# Usage: Rscript src/final_v131/12_tables.R
source("src/final_v131/final_lib.R")
V <- "output/verify_v131"
td <- file.path(FINAL_OUT, "tables"); dir.create(td, recursive=TRUE, showWarnings=FALSE)
wcsv <- function(x, f) write.csv(x, file.path(td, f), row.names=FALSE)
full <- read_csv_q(file.path(FINAL_IN, "summary_full_data.csv"))
loro <- read_csv_q(file.path(FINAL_IN, "summary_loro.csv"))
gr   <- read_csv_q(file.path(FINAL_IN, "summary_granularity.csv"))
stopifnot(nrow(full) == 33, nrow(loro) == 99, nrow(gr) == 44)

####################################
# 1. Fig. 5d (main): original condition set, 4 components, 6 methods
####################################
f5 <- fig5d_table(full, loro)
# per-fold row count of the verification comparison (target methods)
lm <- do.call(rbind, lapply(FIG5D_SAMPLES, function(s)
    read_csv_q(file.path(V, "shadow", s, "revision/loro/loro_metrics.csv"))))
tgt <- c("guided_pls", "guided_pls_classnorm", "aggpca", "aggpca_ls")
n_tgt <- table(lm$sample[lm$method %in% tgt])
stopifnot(n_tgt[["parasitism1"]] == 228, n_tgt[["grafting"]] == 320, sum(n_tgt) == 548)
for(s in FIG5D_SAMPLES) stopifnot(length(unique(lm$held_out[lm$sample == s])) == FIG5D_NFOLDS[[s]])
wcsv(f5, "fig5d_main.csv")

####################################
# 2. Supplementary: grafting with 0d and graft merged (NOT in the main figure)
####################################
fm <- fig5d_table(full, loro, samples="grafting", metrics=c("FS", "CFC_index", "CFC_set"),
    condition_set="merged_duplicates")
fo <- fig5d_table(full, loro, samples="grafting", metrics=c("FS", "CFC_index", "CFC_set"))
fm$original_full_data <- fo$full_data[match(paste(fm$method, fm$metric), paste(fo$method, fo$metric))]
wcsv(fm[, c("sample", "condition_set", "method", "method_label", "metric", "original_full_data",
    "full_data", "n_loro", "loro_min", "loro_max", "best_At", "best_Pj")], "suppl_grafting_merged_duplicates.csv")

####################################
# 3. Full-data table with the role of every row (main / sensitivity /
#    reference / superseded); the gene-standardised aggrPCA stays a
#    sensitivity analysis
####################################
role <- c(guided_pls="main", rbh_pls="main", guided_pca_k4="main", pca="main",
    aggpca="main", aggpca_ls="main", guided_pls_classnorm="sensitivity",
    aggpca_genestd="sensitivity", agg_pca_yx="sensitivity (v1 aggregated PCA, superseded)",
    guided_pca_all="superseded (all dims, includes null-space components)",
    label_contrast_ref="reference (label-only contrast, k = #conditions)")
stopifnot(setequal(names(role), unique(full$method)))
fd <- full; fd$role <- role[fd$method]
# merged_duplicates rows (grafting, 0d & graft merged) are a supplementary
# table, never part of the main figure
mg <- fd$condition_set == "merged_duplicates"
fd$role[mg] <- ifelse(fd$role[mg] == "main", "supplementary (0d & graft merged)",
    paste0(fd$role[mg], " [0d & graft merged]"))
stopifnot(sum(fd$role == "main") == 12,
    all(fd$condition_set[fd$role == "main"] == "original"),
    setequal(paste(fd$sample, fd$method)[fd$role == "main"], paste(f5$sample, f5$method)))
fd <- fd[order(fd$sample != "parasitism1", fd$condition_set, match(fd$method, names(role))), ]
wcsv(fd, "full_data_all_methods.csv")

####################################
# 4. Grafting: 0d vs graft are the same sample partition and give the same
#    DEG sets; consequence for RBH-PLS
####################################
d <- new.env(); load("data/grafting.RData", envir=d)
ds <- readRDS(file.path(V, "deg_sets", "grafting.rds"))
part <- function(Yt, Yg){ a <- Yt[, "0d"] == 1; b <- Yg[, 1] == 1
    c(identical_labelled_side=identical(a, b), identical_partition=identical(a, b) || identical(a, !b),
      n_0d=sum(a), n_graft=sum(b), n_samples=length(a)) }
pa <- part(d$Y_At_time, d$Y_At_graft); pp <- part(d$Y_Pj_time, d$Y_Pj_graft)
dupchk <- data.frame(species=c("At", "Pj"),
    graft_column=c(colnames(d$Y_At_graft)[1], colnames(d$Y_Pj_graft)[1]),
    identical_partition=c(pa[["identical_partition"]], pp[["identical_partition"]]) == 1,
    identical_labelled_side=c(pa[["identical_labelled_side"]], pp[["identical_labelled_side"]]) == 1,
    n_0d=c(pa[["n_0d"]], pp[["n_0d"]]), n_graft=c(pa[["n_graft"]], pp[["n_graft"]]),
    n_samples=c(pa[["n_samples"]], pp[["n_samples"]]),
    n_deg_0d=c(length(ds$at[["0d"]]), length(ds$pj[["0d"]])),
    n_deg_graft=c(length(ds$at$graft), length(ds$pj$graft)),
    identical_deg_sets=c(setequal(ds$at[["0d"]], ds$at$graft), setequal(ds$pj[["0d"]], ds$pj$graft)))
stopifnot(all(dupchk$identical_partition), all(dupchk$identical_deg_sets))
wcsv(dupchk, "grafting_0d_graft_duplicate_check.csv")
en <- read_csv_q(file.path(V, "shadow/grafting/revision/compare/enrichment.csv"))
rb <- en[en$method == "rbh_pls", ]
rbt <- do.call(rbind, lapply(split(rb, list(rb$species, rb$dim)), function(x){
    s <- sort(x$neg_log10_p, decreasing=TRUE)
    data.frame(species=x$species[1], dim=x$dim[1],
        nlp_0d=x$neg_log10_p[x$condition == "0d"], nlp_graft=x$neg_log10_p[x$condition == "graft"],
        top1=s[1], top2=s[2], top1_conditions=paste(x$condition[x$neg_log10_p == s[1]], collapse=";"),
        FS_dim=ifelse(s[1] == 0, 0, s[1] / (s[1] + s[2])), stringsAsFactors=FALSE) }))
rbt <- rbt[order(rbt$species, rbt$dim), ]
stopifnot(all(rbt$top1_conditions == "0d;graft"), all(rbt$FS_dim == 0.5))
wcsv(rbt, "grafting_rbh_pls_tie_by_dimension.csv")

####################################
# 5. Granularity: publication table (6 rows -> NA with reason)
####################################
gp <- granularity_publication(gr)
tie <- read_csv_q(file.path(FINAL_OUT, "ties", "granularity_tie_by_row.csv"))
gp$tie_class_actual_loadings <- tie$tie_class[match(paste(gp$sample, gp$scheme, gp$method),
    paste(tie$sample, tie$scheme, tie$method))]
stopifnot(!any(is.na(gp$tie_class_actual_loadings)),
    identical(!gp$rank_defined, gp$tie_class_actual_loadings == "all_equal"))
# rows other than the 6 are unchanged cell by cell
keep <- gp$rank_defined
stopifnot(identical(gp[keep, names(gr)], gr[keep, ]), sum(!keep) == 6)
gp$scheme_label <- gsub("\n", " ", gp$scheme_label)
wcsv(gp, "granularity_publication.csv")
# values the 6 undefined rows took in each computing environment (why they
# cannot be reported)
envf <- c(stored_original_container_old_code="output/%s/revision/metadata/granularity_metrics.csv",
    original_container_v131=file.path(V, "origenv/metadata/%s/v131/granularity_metrics.csv"),
    ghcr_old_code=file.path(V, "metadata/%s/oldrerun/granularity_metrics.csv"),
    ghcr_v131=file.path(V, "metadata/%s/v131/granularity_metrics.csv"))
gev <- do.call(rbind, lapply(names(envf), function(e) do.call(rbind, lapply(FIG5D_SAMPLES, function(s){
    x <- read_csv_q(sprintf(envf[[e]], s))
    x <- x[paste(x$sample, x$scheme) %in% paste(GRAN_UNDEF_SCHEMES$sample, GRAN_UNDEF_SCHEMES$scheme) &
        x$method %in% GRAN_UNDEF_METHODS & x$condition_set == ifelse(s == "grafting", "merged_duplicates", "original"), ]
    cbind(environment=e, x[, c("sample", "scheme", "method", "FS", "CFC_index", "CFC_set", "best_At", "best_Pj")])
}))))
stopifnot(nrow(gev) == 24)
wcsv(gev, "granularity_undefined_rows_by_environment.csv")
# per-scheme best FS among the rows that are defined (NA rows neither win nor lose)
win <- do.call(rbind, lapply(split(gp, paste(gp$sample, gp$scheme)), function(x){
    y <- x[x$rank_defined, ]
    data.frame(sample=x$sample[1], scheme=x$scheme[1], I=x$I[1], n_methods_defined=nrow(y),
        methods_not_rankable=paste(x$method[!x$rank_defined], collapse=";"),
        best_FS_method=paste(y$method[y$FS == max(y$FS)], collapse=";"), best_FS=max(y$FS),
        guided_pls_FS=if("guided_pls" %in% y$method) y$FS[y$method == "guided_pls"] else NA,
        stringsAsFactors=FALSE) }))
stopifnot(!anyNA(win$best_FS), sum(win$n_methods_defined) == 38)
wcsv(win[order(win$sample, win$I), ], "granularity_best_by_scheme.csv")

####################################
# 6. Partial ties near rank 200 (kept in the results; range of the effect
#    and the environments that differ)
####################################
imf <- c(stored_original_container_old_code="output/grafting/revision/metadata/imbalance_simulation.csv",
    original_container_v131=file.path(V, "origenv/metadata/grafting/v131/imbalance_simulation.csv"),
    original_container_old_code=file.path(V, "origenv/metadata/grafting/oldrerun/imbalance_simulation.csv"),
    ghcr_old_code=file.path(V, "metadata/grafting/oldrerun/imbalance_simulation.csv"),
    ghcr_v131=file.path(V, "metadata/grafting/v131/imbalance_simulation.csv"))
ims <- lapply(imf, read_csv_q)
key <- function(x) paste(x$replicate, x$method)
base <- ims[[1]]
imw <- data.frame(replicate=base$replicate, method=base$method)
for(e in names(ims)){ x <- ims[[e]]; stopifnot(setequal(key(x), key(base)))
    imw[[paste0("FS_", e)]] <- x$FS[match(key(base), key(x))] }
fsm <- as.matrix(imw[, grep("^FS_", names(imw))])
imw$FS_range_across_env <- apply(fsm, 1, function(v) diff(range(v)))
it <- read_csv_q(file.path(FINAL_OUT, "ties", "imbalance_tie_profile.csv"))
itb <- aggregate(cbind(n=class == "boundary_tie") ~ replicate + method, it, sum)
imw$n_components_boundary_tie_ghcr_v131 <- itb$n[match(key(imw), key(itb))]
imw <- imw[imw$FS_range_across_env > 1e-12 | imw$n_components_boundary_tie_ghcr_v131 > 0, ]
wcsv(imw, "imbalance_partial_ties.csv")
ims_sum <- do.call(rbind, lapply(names(ims), function(e){ x <- ims[[e]][ims[[e]]$method == "guided_pls", ]
    data.frame(environment=e, method="guided_pls", FS_imb_mean=mean(x$FS), FS_imb_min=min(x$FS), FS_imb_max=max(x$FS)) }))
wcsv(ims_sum, "imbalance_guided_pls_mean_by_environment.csv")
lb <- read_csv_q(file.path(FINAL_OUT, "ties", "loro_boundary_ties.csv"))
ld <- read_csv_q(file.path(V, "loro_compare/loro_metrics_diff.csv"))
ld <- ld[!ld$all_ok, c("sample", "comparison", "key", "FS_old", "FS_new", "FS_absdiff", "best_At_equal", "best_Pj_equal")]
wcsv(lb[, c("sample", "held_out", "method", "what", "component", "boundary_rel_margin_new")], "loro_partial_ties_v131.csv")
wcsv(ld, "loro_rows_differing_between_environments.csv")
cat("tables written to", td, "\n")
print(f5[, c("sample", "method", "metric", "full_data", "loro_min", "loro_max", "range_contains_full")], digits=3)
print(gev, digits=3); print(imw, digits=3); print(ims_sum, digits=4); print(ld, digits=4)
