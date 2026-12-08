# Summaries, uncertainty tables and figures for the revision analyses.
# Reads output/{sample}/revision/*, writes output/revision/*.csv and
# plot/revision/*.{png,pdf}. Deterministic.
suppressPackageStartupMessages({ library("ggplot2"); library("viridisLite") })
samples <- c("parasitism1", "grafting")
slab <- c(parasitism1="parasitism", grafting="grafting")
dir.create("output/revision", recursive=TRUE, showWarnings=FALSE)
pdir <- "plot/revision"; dir.create(pdir, recursive=TRUE, showWarnings=FALSE)

mlab <- c(
    guided_pls="guided-PLS",
    agg_pca="metadata-aggregated PCA",
    guided_cca_lw="metadata-guided CCA (LW tau)",
    rbh_pls="RBH-PLS",
    guided_pca_k4="guided-PCA (k=4)",
    pca="PCA",
    guided_pca_all="guided-PCA (all dims, original)",
    guided_pls_classnorm="[sens.] guided-PLS, class-size-normalised Y",
    guided_cca_lw_structure="[sens.] metadata-guided CCA, structure coef.",
    "guided_cca_tau0.01"="[sens.] metadata-guided CCA tau=0.01",
    "guided_cca_tau0.1"="[sens.] metadata-guided CCA tau=0.1",
    "guided_cca_tau0.5"="[sens.] metadata-guided CCA tau=0.5",
    "guided_cca_tau0.9"="[sens.] metadata-guided CCA tau=0.9",
    label_contrast_ref="[ref.] label-only contrast (k = #conditions)")
main_methods <- c("guided_pls", "agg_pca", "guided_cca_lw", "rbh_pls", "guided_pca_k4", "pca")
metrics <- c("FS", "CFC_index", "CFC_set")
save_plot <- function(g, name, w, h){
    ggsave(file.path(pdir, paste0(name, ".png")), g, width=w, height=h, dpi=300)
    ggsave(file.path(pdir, paste0(name, ".pdf")), g, width=w, height=h)
}
rd <- function(f) do.call(rbind, lapply(samples, function(s)
    read.csv(sprintf("output/%s/revision/%s", s, f), stringsAsFactors=FALSE)))

####################################
# 1. Full data
####################################
full <- rd("compare/metrics.csv")
full$method_label <- mlab[full$method]
write.csv(full, "output/revision/summary_full_data.csv", row.names=FALSE)

####################################
# 2. LORO: per-method spread and paired differences
#    LORO refits share all but one library (strongly dependent), so ranges are
#    descriptive sensitivity summaries, not confidence intervals or tests.
####################################
loro <- rd("loro/loro_metrics.csv")
sumtab <- list(); difftab <- list()
for(s in samples) for(cs in unique(loro$condition_set[loro$sample == s])) for(m in names(mlab)){
    sub <- loro[loro$sample == s & loro$condition_set == cs & loro$method == m, ]
    f <- full[full$sample == s & full$condition_set == cs & full$method == m, ]
    if(nrow(sub) == 0) next
    n <- nrow(sub)
    for(mt in metrics){
        x <- sub[[mt]]
        sumtab[[length(sumtab) + 1]] <- data.frame(sample=s, condition_set=cs, method=m,
            method_label=unname(mlab[m]), metric=mt, full_data=f[[mt]], n_loro=n,
            loro_mean=mean(x), loro_min=min(x), loro_max=max(x),
            loro_q05=unname(quantile(x, 0.05)), loro_q95=unname(quantile(x, 0.95)),
            # FS / CFC are non-smooth (top-K selection, argmax): the jackknife
            # variance formula is not valid for them, so only the spread and
            # the stability of the full-data value are reported.
            frac_equal_full=mean(abs(x - f[[mt]]) < 1e-12))
        if(m != "guided_pls"){
            g <- loro[loro$sample == s & loro$condition_set == cs & loro$method == "guided_pls", ]
            g <- g[match(sub$held_out, g$held_out), ]
            dx <- g[[mt]] - x
            fg <- full[full$sample == s & full$condition_set == cs & full$method == "guided_pls", ]
            difftab[[length(difftab) + 1]] <- data.frame(sample=s, condition_set=cs,
                comparator=m, comparator_label=unname(mlab[m]), metric=mt,
                diff_full_data=fg[[mt]] - f[[mt]], n_loro=n,
                diff_min=min(dx), diff_max=max(dx),
                frac_guidedPLS_higher=mean(dx > 1e-12), frac_tie=mean(abs(dx) <= 1e-12),
                frac_guidedPLS_lower=mean(dx < -1e-12))
        }
    }
}
sumtab <- do.call(rbind, sumtab); difftab <- do.call(rbind, difftab)
write.csv(sumtab, "output/revision/summary_loro.csv", row.names=FALSE)
write.csv(difftab, "output/revision/summary_loro_paired_difference.csv", row.names=FALSE)

####################################
# 3. Figures
####################################
th <- theme_bw(base_size=11) + theme(panel.grid.minor=element_blank(),
    axis.text.x=element_text(angle=40, hjust=1), strip.background=element_rect(fill="grey92"))
cond_label <- function(s, cs) ifelse(cs == "merged_duplicates",
    paste0(slab[s], "\n(0d & graft merged)"), slab[s])

# (a) main comparison: full-data value + LORO range
pd <- sumtab[sumtab$method %in% c(main_methods, "guided_pls_classnorm", "label_contrast_ref"), ]
pd$panel <- cond_label(pd$sample, pd$condition_set)
pd$method_label <- factor(pd$method_label, levels=mlab[c(main_methods, "guided_pls_classnorm", "label_contrast_ref")])
pd$metric <- factor(pd$metric, levels=metrics,
    labels=c("Factor specificity (FS)", "CFC (index-paired, original)", "CFC (set-level, order-free)"))
panel_levels <- c(cond_label("parasitism1", "original"), cond_label("grafting", "original"),
    cond_label("grafting", "merged_duplicates"))
pd$panel <- factor(pd$panel, levels=panel_levels)
nlab <- unique(pd[, c("panel", "n_loro")])
g <- ggplot(pd, aes(x=method_label, y=full_data, colour=method_label)) +
    geom_errorbar(aes(ymin=loro_min, ymax=loro_max), width=0.3) +
    geom_point(size=2.4) +
    facet_grid(metric ~ panel, scales="free_y") + th +
    theme(legend.position="none") + xlab("") + ylab("") +
    scale_colour_manual(values=c(RColorBrewer::brewer.pal(8, "Dark2"))) +
    labs(caption=paste0("Point: full data. Bar: min-max over leave-one-replicate-out refits ",
        "(n = ", paste(paste0(nlab$n_loro, " (", gsub("\n", " ", nlab$panel), ")"), collapse=", "),
        " held-out libraries).\nDEG reference sets and all methods are re-estimated in every refit. ",
        "Ranges are descriptive (refits share all but one library); no p-values are given."))
save_plot(g, "RevFig_bulk_comparison_loro", 12, 9)

# (b) paired differences guided-PLS minus comparator, LORO distribution
dd <- list()
for(s in samples) for(cs in unique(loro$condition_set[loro$sample == s])) for(m in main_methods[-1]){
    a <- loro[loro$sample == s & loro$condition_set == cs & loro$method == "guided_pls", ]
    b <- loro[loro$sample == s & loro$condition_set == cs & loro$method == m, ]
    b <- b[match(a$held_out, b$held_out), ]
    for(mt in metrics) dd[[length(dd) + 1]] <- data.frame(sample=s, condition_set=cs,
        comparator=unname(mlab[m]), metric=mt, diff=a[[mt]] - b[[mt]])
}
dd <- do.call(rbind, dd)
dd$panel <- factor(cond_label(dd$sample, dd$condition_set), levels=panel_levels)
dd$metric <- factor(dd$metric, levels=metrics)
dd$comparator <- factor(dd$comparator, levels=mlab[main_methods[-1]])
fd <- difftab[difftab$comparator %in% main_methods[-1], ]
fd$panel <- factor(cond_label(fd$sample, fd$condition_set), levels=panel_levels)
fd$metric <- factor(fd$metric, levels=metrics); fd$comparator <- factor(fd$comparator_label, levels=mlab[main_methods[-1]])
set.seed(1)  # jitter only (graphical)
g <- ggplot(dd, aes(x=comparator, y=diff)) +
    geom_hline(yintercept=0, linetype="dashed", colour="grey50") +
    geom_jitter(width=0.2, height=0, alpha=0.35, size=0.9) +
    geom_point(data=fd, aes(y=diff_full_data), shape=23, size=3, fill="red") +
    facet_grid(metric ~ panel, scales="free_y") + th + xlab("") +
    ylab("guided-PLS minus comparator") +
    labs(caption="Grey: one leave-one-replicate-out refit each (paired, same held-out library). Red diamond: full data.")
save_plot(g, "RevFigS_bulk_paired_difference_loro", 11, 8)

# (c) CCA regularisation path (tau = 1 is guided-PLS)
tp <- full[grepl("guided_cca_tau|guided_pls$|guided_cca_lw$", full$method), ]
tp$tau <- ifelse(tp$method == "guided_pls", 1,
    ifelse(tp$method == "guided_cca_lw", NA, suppressWarnings(as.numeric(sub("guided_cca_tau", "", tp$method)))))
tp <- tp[!is.na(tp$tau), ]
tl <- reshape(tp[, c("sample", "condition_set", "tau", metrics)], direction="long",
    varying=metrics, v.names="value", timevar="metric", times=metrics)
tl$panel <- cond_label(tl$sample, tl$condition_set)
g <- ggplot(tl, aes(x=tau, y=value, colour=metric)) + geom_line() + geom_point() +
    scale_x_log10() + facet_wrap(~ panel) + th + theme(axis.text.x=element_text(angle=0)) +
    xlab("tau (log scale; 1 = guided-PLS, ->0 = unregularised CCA)") + ylab("") +
    labs(caption="Metadata-guided regularised CCA, full data. Ledoit-Wolf tau: see output/{sample}/revision/compare/method_conditions.csv")
save_plot(g, "RevFigS_bulk_cca_tau_path", 9, 4)

# (d) granularity
gr <- rd("metadata/granularity_metrics.csv")
gr <- gr[gr$condition_set == ifelse(gr$sample == "grafting", "merged_duplicates", "original"), ]
gr$scheme_label <- paste0(gr$scheme, "\n(I=", gr$I, ", rank C=", gr$rank_C, ")")
gl <- reshape(gr[, c("sample", "scheme_label", "I", "method", metrics)], direction="long",
    varying=metrics, v.names="value", timevar="metric", times=metrics)
gl$method <- factor(mlab[gl$method], levels=mlab[c("guided_pls", "agg_pca", "guided_cca_lw", "guided_pls_classnorm")])
for(s in samples){
    x <- gl[gl$sample == s, ]
    x$scheme_label <- factor(x$scheme_label, levels=unique(x$scheme_label[order(x$I)]))
    g <- ggplot(x, aes(x=scheme_label, y=value, colour=method, group=method)) +
        geom_point(position=position_dodge(width=0.4), size=2) +
        facet_wrap(~ metric, ncol=1, scales="free_y") + th + xlab("Shared metadata scheme") + ylab("") +
        labs(caption=paste0(slab[s], ": k = min(4, rank C). Evaluation DEG sets fixed (full data)",
            ifelse(s == "grafting", "; 0d & graft merged.", ".")))
    save_plot(g, paste0("RevFigS_bulk_granularity_", slab[s]), 9, 8)
}
write.csv(gr, "output/revision/summary_granularity.csv", row.names=FALSE)

# (e) category contribution
ct <- rd("metadata/category_contribution.csv")
ct$n_pair <- ct$n_At * ct$n_Pj
write.csv(ct, "output/revision/summary_category_contribution.csv", row.names=FALSE)
g <- ggplot(ct, aes(x=n_pair, y=weight_share, label=category, colour=Y_definition)) +
    geom_point(size=2) + geom_text(size=2.6, vjust=-0.7, show.legend=FALSE) +
    facet_wrap(~ sample, scales="free") + th + theme(axis.text.x=element_text(angle=0), legend.position="bottom") +
    xlab("n_At x n_Pj (same-label sample pairs)") + ylab("share of ||a_c|| ||b_c|| in C = sum_c a_c b_c^T")
save_plot(g, "RevFigS_bulk_category_weight", 10, 5)

# (f) imbalance simulation (grafting)
im <- read.csv("output/grafting/revision/metadata/imbalance_simulation.csv")
il <- rbind(data.frame(method=im$method, what="FS (imbalanced) - FS (full)", value=im$FS - im$FS_full),
            data.frame(method=im$method, what="capture of down-sampled categories:\nimbalanced - full",
                value=im$capture_downsampled - im$capture_same_categories_full))
il$method <- factor(mlab[il$method], levels=mlab[c("guided_pls", "guided_pls_classnorm", "agg_pca", "guided_cca_lw")])
g <- ggplot(il, aes(x=method, y=value)) + geom_hline(yintercept=0, linetype="dashed", colour="grey50") +
    geom_boxplot(outlier.shape=NA) + geom_jitter(width=0.15, height=0.01, alpha=0.5, size=1) +
    facet_wrap(~ what, scales="free_y") + th + xlab("") + ylab("") +
    labs(caption=paste0("Grafting: 3 of 9 time categories reduced from 4 to 1 replicate; ",
        length(unique(im$replicate)), " random draws (seed = 20261208 + draw). Evaluation DEG sets fixed."))
save_plot(g, "RevFigS_bulk_imbalance", 10, 5)
imsum <- do.call(rbind, lapply(split(im, im$method), function(x) data.frame(method=x$method[1],
    n_draws=nrow(x), FS_full=x$FS_full[1], FS_imb_mean=mean(x$FS), FS_imb_min=min(x$FS), FS_imb_max=max(x$FS),
    capture_full_mean=mean(x$capture_same_categories_full), capture_imb_mean=mean(x$capture_downsampled),
    CFC_index_imb_mean=mean(x$CFC_index))))
write.csv(imsum, "output/revision/summary_imbalance.csv", row.names=FALSE)

# (g) dimension x condition enrichment heatmaps for the new baselines
en <- rd("compare/enrichment.csv")
for(s in samples){
    x <- en[en$sample == s & en$method %in% c("guided_pls", "agg_pca", "guided_cca_lw"), ]
    x$method <- factor(mlab[x$method], levels=mlab[c("guided_pls", "agg_pca", "guided_cca_lw")])
    x$condition <- factor(x$condition, levels=unique(x$condition))
    g <- ggplot(x, aes(x=condition, y=factor(dim, levels=rev(sort(unique(dim)))), fill=neg_log10_p)) +
        geom_tile(colour="white") + geom_text(aes(label=round(neg_log10_p, 1)), size=2.6, colour="white") +
        scale_fill_gradientn(colours=viridis(100), name="-log10(p)") +
        facet_grid(species ~ method) + th + xlab("DEG condition") + ylab("Dimension")
    save_plot(g, paste0("RevFigS_bulk_enrichment_heatmap_", slab[s]), 12, 5.5)
}
writeLines(format(Sys.time()), file.path(pdir, "finish"))
