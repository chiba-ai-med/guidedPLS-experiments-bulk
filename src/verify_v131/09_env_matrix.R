# Step 9: environment attribution. For every evaluated table, count the rows
# that differ from the stored result, separately for
#   env  = original container (R 4.3.0, OpenBLAS 0.3.20) | GHCR (R-devel, OpenBLAS 0.3.32)
#   code = old code re-run | v1.3.1
# plus the unmodified original script in the original container.
# A row differs if any numeric metric exceeds 1e-8 + 1e-6 max(|a|,|b|) or any
# discrete field (best condition, n_distinct, k) differs.
# Usage: Rscript src/verify_v131/09_env_matrix.R {root=output/verify_v131}
source("src/verify_v131/verify_lib.R")
root <- commandArgs(TRUE)[1]
od <- file.path(root, "env_matrix"); dir.create(od, showWarnings=FALSE)
rd <- function(f) read.csv(f, stringsAsFactors=FALSE)
row_diff <- function(st, nw, keys){
    ks <- do.call(paste, c(st[keys], sep="|")); kn <- do.call(paste, c(nw[keys], sep="|"))
    nw <- nw[match(ks, kn), , drop=FALSE]
    numc <- intersect(c("FS_At", "FS_Pj", "FS", "CFC_index", "CFC_set", "singular_value",
        "prop", "loco_subspace_change", "weight_share", "top4_sv_prop", "capture_downsampled",
        "capture_same_categories_full", "FS_full", "CFC_index_full"), names(st))
    disc <- intersect(c("best_At", "best_Pj", "n_distinct_At", "n_distinct_Pj", "k", "rank_C",
        "downsampled", "kept_replicate"), names(st))
    bad <- rep(FALSE, nrow(st))
    for(v in numc){ a <- st[[v]]; b <- nw[[v]]
        bad <- bad | is.na(b) | abs(a - b) > TOL_ABS + TOL_REL * pmax(abs(a), abs(b)) }
    for(v in disc) bad <- bad | is.na(nw[[v]]) | as.character(st[[v]]) != as.character(nw[[v]])
    bad[is.na(bad)] <- TRUE
    data.frame(n_rows=nrow(st), n_missing=sum(!ks %in% kn), n_rows_differ=sum(bad),
        differing_keys=paste(ks[bad], collapse=" ; "))
}
out <- list()
add <- function(analysis, sample, env, code, r) out[[length(out) + 1]] <<-
    cbind(analysis=analysis, sample=sample, env=env, code=code, r)
targets <- c("guided_pls", "guided_pls_classnorm", "aggpca", "aggpca_ls")
envs <- c(original_container="origenv/", ghcr="")
for(s in c("parasitism1", "grafting")){
    # full data, revision/compare (evaluate in 02_full; re-evaluate here from metrics)
    st <- rd(sprintf("output/%s/revision/compare/metrics.csv", s)); st <- st[st$method %in% targets, ]
    for(en in names(envs)){
        nw <- rd(file.path(root, paste0(envs[en], "full"), s, "compare_metrics_v131.csv"))
        add("compare_full_data", s, en, "v1.3.1", row_diff(st, nw, c("method", "condition_set")))
        # main analysis numeric pass (loadings, scores, cor, p, q, d), stored vs code
        nm <- rd(file.path(root, paste0(envs[en], "full"), s, "numeric.csv"))
        for(cc in c("stored_vs_v131", "stored_vs_oldrerun")){
            x <- nm[nm$comparison == cc & !grepl("_raw$", nm$quantity) & !is.na(nm$pass) &
                nm$quantity != "maxabs_full_order_identical_At_Pj", ]
            add("main_and_compare_numeric", s, en, ifelse(cc == "stored_vs_v131", "v1.3.1", "old code"),
                data.frame(n_rows=nrow(x), n_missing=0, n_rows_differ=sum(!x$pass),
                    differing_keys=paste(unique(paste(x$part[!x$pass], x$quantity[!x$pass])), collapse=" ; ")))
        }
        mm <- rd(file.path(root, paste0(envs[en], "full"), s, "main_metrics_compare.csv"))
        add("main_FS_CFC", s, en, "v1.3.1", data.frame(n_rows=nrow(mm), n_missing=0,
            n_rows_differ=sum(mm$recomputed_from_stored_loadings != mm$v131),
            differing_keys=paste(mm$metric[mm$recomputed_from_stored_loadings != mm$v131], collapse=" ; ")))
    }
    # LORO
    st <- rd(sprintf("output/%s/revision/loro/loro_metrics.csv", s)); st <- st[st$method %in% targets, ]
    for(en in names(envs)){
        m <- do.call(rbind, lapply(Sys.glob(file.path(root, paste0(envs[en], "loro_fit"), s,
            "metrics_chunk_*.csv")), rd))
        for(v in c("oldrerun", "v131"))
            add("loro", s, en, ifelse(v == "v131", "v1.3.1", "old code"),
                row_diff(st, m[m$version == v, ], c("held_out", "method", "condition_set")))
    }
    # metadata
    mk <- list(granularity_metrics=c("scheme", "method", "condition_set"),
        granularity_spectrum=c("scheme", "component"),
        category_contribution=c("Y_definition", "category"),
        imbalance_simulation=c("replicate", "method"))
    for(f in names(mk)){
        sf <- sprintf("output/%s/revision/metadata/%s.csv", s, f)
        if(!file.exists(sf)) next
        st <- rd(sf)
        for(en in names(envs)) for(v in c("oldrerun", "v131"))
            add(f, s, en, ifelse(v == "v131", "v1.3.1", "old code"),
                row_diff(st, rd(file.path(root, paste0(envs[en], "metadata"), s, v, paste0(f, ".csv"))), mk[[f]]))
        add(f, s, "original_container", "unmodified src/revision_metadata.R",
            row_diff(st, rd(file.path(root, "metadata_origcontainer", s, "thr_1", paste0(f, ".csv"))), mk[[f]]))
    }
}
out <- do.call(rbind, out)
write.csv(out, file.path(od, "env_matrix_summary.csv"), row.names=FALSE)
print(out[, c("analysis", "sample", "env", "code", "n_rows", "n_missing", "n_rows_differ")], row.names=FALSE)
cat("\nDiffering keys:\n")
x <- out[out$n_rows_differ > 0, ]
for(i in seq_len(nrow(x))) cat(sprintf("- %s / %s / %s / %s: %s\n", x$analysis[i], x$sample[i], x$env[i], x$code[i], x$differing_keys[i]))
