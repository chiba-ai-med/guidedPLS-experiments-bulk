# Step 5a: merge the LORO chunks and compare with the stored LORO rows
# (output/{sample}/revision/loro/loro_metrics.csv) for the 4 target methods.
# Key: sample x held_out x method x condition_set (missing / duplicated /
# extra rows are reported). Writes the v1.3.1 LORO table with the same
# columns as the stored file (unchanged methods copied from the stored file).
# Usage: Rscript src/verify_v131/05_loro_compare.R {loro_fit_dir} {outdir}
source("src/verify_v131/verify_lib.R")
a <- commandArgs(TRUE); fitdir <- a[1]; outdir <- a[2]
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)
targets <- c("guided_pls", "guided_pls_classnorm", "aggpca", "aggpca_ls")
rdall <- function(pat) do.call(rbind, lapply(sort(Sys.glob(file.path(fitdir, "*",
    paste0(pat, "_chunk_*.csv")))), read.csv, stringsAsFactors=FALSE))
met <- rdall("metrics"); num <- rdall("numeric"); dg <- rdall("order_diag")
ts <- rdall("topsets"); cats <- rdall("aggrpca_categories")
keys <- c("sample", "held_out", "method", "condition_set")
res <- list(); keytab <- list(); merged <- list(); prov <- list()
for(s in c("parasitism1", "grafting")){
    st <- read.csv(sprintf("output/%s/revision/loro/loro_metrics.csv", s), stringsAsFactors=FALSE)
    stt <- st[st$method %in% targets, ]
    for(v in c("oldrerun", "v131")){
        nw <- met[met$version == v & met$sample == s, setdiff(names(met), "version")]
        cm <- cmp_metrics(stt, nw, keys)
        keytab[[length(keytab) + 1]] <- cbind(sample=s, comparison=paste0("stored_vs_", v), cm$keys)
        res[[length(res) + 1]] <- cbind(sample=s, comparison=paste0("stored_vs_", v), cm$rows)
    }
    # v1.3.1 table in the stored layout: target rows replaced, others kept
    nw <- met[met$version == "v131" & met$sample == s, setdiff(names(met), "version")]
    nw <- nw[, names(st)]
    out <- rbind(st[!st$method %in% targets, ], nw)
    ko <- do.call(paste, c(st[keys], sep="|")); kn <- do.call(paste, c(out[keys], sep="|"))
    stopifnot(setequal(ko, kn), !anyDuplicated(kn))
    out <- out[match(ko, kn), ]                     # stored row order
    merged[[s]] <- out
    prov[[s]] <- data.frame(sample=s, method=unique(out$method),
        source=ifelse(unique(out$method) %in% targets,
            "recomputed: v1.3.1 (GHCR e6c1678) + cached fold DEG",
            "reused: stored output/{sample}/revision/loro/loro_metrics.csv"))
    dir.create(file.path(outdir, s), showWarnings=FALSE)
    write.csv(out, file.path(outdir, s, "loro_metrics.csv"), row.names=FALSE)
}
res <- do.call(rbind, res)
write.csv(res, file.path(outdir, "loro_metrics_diff.csv"), row.names=FALSE)
write.csv(do.call(rbind, keytab), file.path(outdir, "loro_metrics_keys.csv"), row.names=FALSE)
write.csv(do.call(rbind, prov), file.path(outdir, "loro_provenance.csv"), row.names=FALSE)
write.csv(num, file.path(outdir, "loro_numeric_oldrerun_vs_v131.csv"), row.names=FALSE)
write.csv(dg, file.path(outdir, "loro_order_diag_oldrerun_vs_v131.csv"), row.names=FALSE)
write.csv(ts, file.path(outdir, "loro_topsets_oldrerun_vs_v131.csv"), row.names=FALSE)
write.csv(cats, file.path(outdir, "loro_aggrpca_categories.csv"), row.names=FALSE)

# Compact summary
sm <- do.call(rbind, lapply(split(res, list(res$sample, res$comparison)), function(x)
    data.frame(sample=x$sample[1], comparison=x$comparison[1], n_rows=nrow(x),
        n_all_ok=sum(x$all_ok), max_FS_absdiff=max(x$FS_absdiff),
        n_FS_exceed=sum(!x$FS_ok), n_CFC_index_diff=sum(!x$CFC_index_ok),
        n_CFC_set_diff=sum(!x$CFC_set_ok), n_best_At_diff=sum(!x$best_At_equal),
        n_best_Pj_diff=sum(!x$best_Pj_equal))))
nn <- num[!grepl("_raw$", num$quantity), ]
nsum <- aggregate(cbind(max_abs, max_rel, n_exceed) ~ sample + method + quantity, nn, max)
tsum <- aggregate(cbind(n_diff=n_diff) ~ sample + method, ts, sum)
write.csv(sm, file.path(outdir, "loro_summary.csv"), row.names=FALSE)
write.csv(nsum, file.path(outdir, "loro_numeric_summary.csv"), row.names=FALSE)
print(sm); print(nsum[nsum$n_exceed > 0 | nsum$quantity %in% c("d", "u_signaligned", "v_signaligned"), ])
print(tsum)
cat("order identity all:", all(dg$order_identity), " min |cos|:", min(dg$min_abs_cos_matched),
    " min rel gap:", min(dg$min_rel_gap_sv_new, na.rm=TRUE), "\n")
cat("one-sided categories:", sum(cats$one_sided), " k values:", paste(unique(cats$k), collapse=","),
    " warnings:", sum(nzchar(cats$warnings) & !is.na(cats$warnings)), "\n")
