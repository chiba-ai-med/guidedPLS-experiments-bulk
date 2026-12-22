# Ties at the top-200 boundary on the ACTUAL loadings (guidedPLS 1.3.1).
#  (a) granularity: every scheme x {guided_pls, guided_pls_classnorm, aggpca,
#      aggpca_ls} x species x component. The schemes are rebuilt here and the
#      resulting I, rank C and metrics are compared with the stored v1.3.1
#      table (shadow/{sample}/revision/metadata/granularity_metrics.csv), so a
#      wrong reconstruction fails.
#  (b) grafting imbalance: the 20 recorded draws (down-sampled categories and
#      kept replicate read from the stored table, no RNG), same comparison.
#  (c) LORO: read from the verification record
#      (loro_compare/loro_topsets_oldrerun_vs_v131.csv, boundary margins).
# Runs in docker://ghcr.io/rikenbit/guidedpls:e6c1678.
# Usage: Rscript src/final_v131/11_ties.R {outdir}
source("src/verify_v131/verify_lib.R")
source("src/final_v131/final_lib.R")
outdir <- commandArgs(TRUE)[1]
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)
V <- "output/verify_v131"

fit4 <- function(X1, X2, Y1, Y2, k){
    L <- list()
    gp <- fit_guided_pls_v131(X1, X2, Y1, Y2, k); L$guided_pls <- list(At=gp$W1, Pj=gp$W2)
    gn <- fit_guided_pls_v131(X1, X2, Y1, Y2, k, TRUE); L$guided_pls_classnorm <- list(At=gn$W1, Pj=gn$W2)
    ap <- fit_aggpca_v131(X1, X2, Y1, Y2, k, "unit"); L$aggpca <- list(At=ap$W1, Pj=ap$W2)
    al <- fit_aggpca_v131(X1, X2, Y1, Y2, k, "ls"); L$aggpca_ls <- list(At=al$W1, Pj=al$W2)
    for(m in names(L)){ rownames(L[[m]]$At) <- rownames(X1); rownames(L[[m]]$Pj) <- rownames(X2) }
    L
}
ties_of <- function(L, keys){
    do.call(rbind, lapply(names(L), function(m) do.call(rbind, lapply(c("At", "Pj"), function(sp){
        W <- L[[m]][[sp]]
        do.call(rbind, lapply(seq_len(ncol(W)), function(j)
            cbind(keys, method=m, species=sp, component=j, tie_profile(W[, j]))))
    }))))
}
cmp_rows <- function(new, old, keys, num=c("FS_At", "FS_Pj", "FS", "CFC_index", "CFC_set")){
    kn <- do.call(paste, c(new[keys], sep="|")); ko <- do.call(paste, c(old[keys], sep="|"))
    stopifnot(!anyDuplicated(kn), setequal(kn, ko))
    old <- old[match(kn, ko), ]
    data.frame(new[keys], max_abs_diff=apply(abs(as.matrix(new[num]) - as.matrix(old[num])), 1, max),
        same_best=new$best_At == old$best_At & new$best_Pj == old$best_Pj, stringsAsFactors=FALSE)
}

tie_g <- list(); cmp_g <- list(); tie_i <- list(); cmp_i <- list()
for(sample in c("parasitism1", "grafting")){
    d <- new.env(); load(paste0("data/", sample, ".RData"), envir=d); d <- as.list(d)
    X1 <- d$scaled_X_At; X2 <- d$scaled_X_Pj
    ds <- readRDS(file.path(V, "deg_sets", paste0(sample, ".rds")))
    stopifnot(identical(ds$conditions, d$deg_conditions))
    dup <- duplicate_groups(deg_condition_index(sample, "at", list2env(d)), ncol(X1))
    if(length(dup) == length(ds$conditions)) dup <- NULL
    cs <- if(is.null(dup)) "original" else "merged_duplicates"
    # schemes exactly as in src/revision_metadata.R section (2)
    cross <- function(A, B){
        out <- do.call(cbind, lapply(seq_len(ncol(A)), function(i)
            sapply(seq_len(ncol(B)), function(j) A[, i] * B[, j])))
        colnames(out) <- as.vector(t(outer(colnames(A), colnames(B), paste, sep="x"))); out }
    if(sample == "parasitism1"){
        sch <- list(time=list(d$Y_At_time, d$Y_Pj_time),
            parasitism=list(d$Y_At_parasm, d$Y_Pj_parasm),
            wol=list(d$Y_At_wol, d$Y_Pj_wol),
            time_plus_parasitism=list(cbind(d$Y_At_time, d$Y_At_parasm), cbind(d$Y_Pj_time, d$Y_Pj_parasm)),
            all_original=list(d$Y_At_all, d$Y_Pj_all),
            time_x_parasitism=list(cross(d$Y_At_time, d$Y_At_parasm), cross(d$Y_Pj_time, d$Y_Pj_parasm)))
    }else{
        coarse <- function(Yt) cbind("0-2d"=rowSums(Yt[, c("0d", "1d", "2d")]),
            "3-6d"=rowSums(Yt[, c("3d", "4d", "5d", "6d")]), "7-14d"=rowSums(Yt[, c("7d", "14d")]))
        sch <- list(graft=list(d$Y_At_graft, d$Y_Pj_graft),
            time_coarse3=list(coarse(d$Y_At_time), coarse(d$Y_Pj_time)),
            time_coarse3_plus_graft=list(cbind(coarse(d$Y_At_time), d$Y_At_graft), cbind(coarse(d$Y_Pj_time), d$Y_Pj_graft)),
            time9=list(d$Y_At_time, d$Y_Pj_time),
            all_original=list(d$Y_At_all, d$Y_Pj_all))
    }
    stored <- read_csv_q(file.path(V, "shadow", sample, "revision/metadata/granularity_metrics.csv"))
    for(s in names(sch)){
        Y1 <- sch[[s]][[1]]; Y2 <- sch[[s]][[2]]
        sv <- cross_svd_full_v131(.YX(X1, Y1), .YX(X2, Y2))$d
        r <- sum(sv > 1e-8 * sv[1]); k <- min(4, r)
        st <- stored[stored$scheme == s, ]
        stopifnot(nrow(st) > 0, all(st$I == ncol(Y1)), all(st$rank_C == r), all(st$k == k))
        L <- fit4(X1, X2, Y1, Y2, k)
        ev <- evaluate_all(L, ds$at, ds$pj, rownames(X1), rownames(X2), dup_groups=dup)$metrics
        ev <- cbind(sample=sample, scheme=s, ev[ev$condition_set == cs, ])
        cmp_g[[paste(sample, s)]] <- cmp_rows(ev, st[st$condition_set == cs, ],
            c("sample", "scheme", "method", "condition_set"))
        tie_g[[paste(sample, s)]] <- ties_of(L, data.frame(sample=sample, scheme=s, I=ncol(Y1), rank_C=r))
    }
    # (b) imbalance draws (grafting only)
    if(sample == "grafting"){
        im <- read_csv_q(file.path(V, "shadow/grafting/revision/metadata/imbalance_simulation.csv"))
        cen <- function(X) t(scale(t(X), center=TRUE, scale=FALSE))
        for(r in sort(unique(im$replicate))){
            row <- im[im$replicate == r, ][1, ]
            down <- strsplit(row$downsampled, ";")[[1]]; rk <- row$kept_replicate
            drop_At <- unlist(lapply(down, function(t){
                cn <- rownames(d$Y_At_time)[d$Y_At_time[, t] == 1]; cn[-rk] }))
            drop_Pj <- unlist(lapply(down, function(t){
                cn <- rownames(d$Y_Pj_time)[d$Y_Pj_time[, t] == 1]; cn[-rk] }))
            ka <- !(colnames(X1) %in% drop_At); kp <- !(colnames(X2) %in% drop_Pj)
            stopifnot(sum(ka) == row$n_At, sum(kp) == row$n_Pj)
            L <- fit4(cen(d$X_At[, ka]), cen(d$X_Pj[, kp]), d$Y_At_all[ka, ], d$Y_Pj_all[kp, ], 4)
            ev <- evaluate_all(L, ds$at, ds$pj, rownames(X1), rownames(X2), dup_groups=dup)$metrics
            ev <- cbind(replicate=r, ev[ev$condition_set == "merged_duplicates", ])
            cmp_i[[r]] <- cmp_rows(ev, im[im$replicate == r, ], c("replicate", "method"), num=c("FS", "CFC_index", "CFC_set"))
            tie_i[[r]] <- ties_of(L, data.frame(sample=sample, replicate=r))
        }
    }
}
tie_g <- do.call(rbind, tie_g); cmp_g <- do.call(rbind, cmp_g)
tie_i <- do.call(rbind, tie_i); cmp_i <- do.call(rbind, cmp_i)
write.csv(tie_g, file.path(outdir, "granularity_tie_profile.csv"), row.names=FALSE)
write.csv(cmp_g, file.path(outdir, "granularity_recomputed_vs_stored.csv"), row.names=FALSE)
write.csv(tie_i, file.path(outdir, "imbalance_tie_profile.csv"), row.names=FALSE)
write.csv(cmp_i, file.path(outdir, "imbalance_recomputed_vs_stored.csv"), row.names=FALSE)

# (c) LORO boundary record (v1.3.1 loadings; margin = relative gap between
#     rank 200 and 201, 0 = tie)
lt <- read_csv_q(file.path(V, "loro_compare/loro_topsets_oldrerun_vs_v131.csv"))
lt$boundary_tie_v131 <- lt$boundary_rel_margin_new <= 1e-10
write.csv(lt[lt$boundary_tie_v131, ], file.path(outdir, "loro_boundary_ties.csv"), row.names=FALSE)

# Per row summary of the granularity table: class of the worst component
cls_rank <- c(none=0, boundary_tie=1, all_equal=2)
agg <- aggregate(cbind(level=cls_rank[tie_g$class]) ~ sample + scheme + I + method, tie_g, max)
agg$tie_class <- names(cls_rank)[agg$level + 1]
agg$n_components_all_equal <- aggregate(class ~ sample + scheme + I + method, tie_g,
    function(x) sum(x == "all_equal"))$class
agg$n_components_boundary_tie <- aggregate(class ~ sample + scheme + I + method, tie_g,
    function(x) sum(x == "boundary_tie"))$class
agg$level <- NULL
write.csv(agg, file.path(outdir, "granularity_tie_by_row.csv"), row.names=FALSE)

# Assertions: the all-equal rows are exactly the predeclared I = 2 rows
ae <- agg[agg$tie_class == "all_equal", ]
exp <- merge(GRAN_UNDEF_SCHEMES, data.frame(method=GRAN_UNDEF_METHODS))
stopifnot(nrow(ae) == 6, setequal(paste(ae$sample, ae$scheme, ae$method), paste(exp$sample, exp$scheme, exp$method)))
cat("granularity rows by tie class:\n"); print(table(agg$tie_class, agg$I == 2))
cat("granularity recomputed vs stored: max |diff| =", max(cmp_g$max_abs_diff),
    "; rows with differing metrics:", sum(cmp_g$max_abs_diff > 1e-12 | !cmp_g$same_best), "\n")
print(cmp_g[cmp_g$max_abs_diff > 1e-12 | !cmp_g$same_best, ])
cat("imbalance recomputed vs stored: max |diff| =", max(cmp_i$max_abs_diff), "\n")
cat("imbalance components with a boundary tie:\n")
print(tie_i[tie_i$class != "none", c("replicate", "method", "species", "component", "class", "n_tied_at_K", "tied_rank_from", "tied_rank_to")])
cat("LORO components with a boundary tie (v1.3.1):\n")
print(lt[lt$boundary_tie_v131, c("sample", "held_out", "method", "what", "component", "boundary_rel_margin_new")])
env_record(file.path(outdir, "sessionInfo.txt"))
# no absolute personal paths in the deliverables: repository root -> "."
si <- readLines(file.path(outdir, "sessionInfo.txt"))
writeLines(gsub(normalizePath("."), ".", si, fixed=TRUE), file.path(outdir, "sessionInfo.txt"))
