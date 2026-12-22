# Figures from the tables of 12_tables.R (no recomputation).
#  * Fig. 5d (main): same panel files / style as src/plot_fig4d.R
#    (2 datasets x {FS, CFC}; bars = full data, Dark2, no x text, dashed 0.5
#    line for FS, CFC y-limits 0-1.1), two aggrPCA bars appended on the right
#    and the LORO min-max drawn as a thin line. RBH-PLS grafting carries a
#    "tie" label (0d = graft), not an asterisk.
#  * Fig. 5d range-emphasis version (supplement): same layout, points + ranges.
#  * RevFigS_bulk_granularity_{parasitism,grafting}: as in
#    src/revision_summary.R (d), undefined I = 2 guided-PLS rows shown as
#    "not rankable" on the axis, never as a value.
#  * RevFigS_bulk_category_weight: as in src/revision_summary.R (e), with the
#    corrected wol / wt labels (tables/category_contribution.csv, 16b).
# Every plotted number is read back from the built plot and compared with
# the table (plotdata_check.csv).
# Runs in docker://koki/guidedpls-experiments:20230502 (ggplot2 3.4.2).
# Usage: Rscript src/final_v131/13_plots.R
suppressPackageStartupMessages({ library("ggplot2"); library("patchwork") })
source("src/final_v131/final_lib.R")
pdf(NULL)   # ggplot_build / ggplotGrob must not write Rplots.pdf
td <- file.path(FINAL_OUT, "tables"); pdd <- file.path(FINAL_OUT, "plotdata")
dir.create(FINAL_FIG, recursive=TRUE, showWarnings=FALSE)
dir.create(pdd, recursive=TRUE, showWarnings=FALSE)
save2 <- function(g, name, w, h){
    ggsave(file.path(FINAL_FIG, paste0(name, ".png")), g, width=w, height=h, dpi=300, bg="white")
    ggsave(file.path(FINAL_FIG, paste0(name, ".pdf")), g, width=w, height=h)
}
slab <- c(parasitism1="parasitism", grafting="grafting")
checks <- list()
chk <- function(what, plotted, expected){
    ok <- length(plotted) == length(expected) && all(abs(plotted - expected) < 1e-12)
    checks[[length(checks) + 1]] <<- data.frame(check=what, n=length(expected), pass=ok)
    if(!ok) stop("plotted values differ from the table: ", what)
}

####################################
# Fig. 5d
####################################
f5 <- read_csv_q(file.path(td, "fig5d_main.csv"))
stopifnot(nrow(f5) == 24)
f5$method_label <- factor(f5$method_label, levels=FIG5D_LABELS)
f5$note <- ifelse(f5$sample == "grafting" & f5$method == "rbh_pls", "tie", "")
fill <- scale_fill_manual(values=setNames(FIG5D_COLOURS, FIG5D_LABELS), drop=FALSE)
common_theme <- theme_minimal() + theme(axis.text.x=element_blank(),
    text=element_text(size=16), legend.position="none")
W5 <- 8; H5 <- 4   # published 4-bar panels: 5.5 x 4 in; 6 bars -> 8 x 4 in
panel <- function(s, mt){
    d <- f5[f5$sample == s & f5$metric == mt, ]
    g <- ggplot(d, aes(x=method_label, y=full_data, fill=method_label)) +
        geom_bar(stat="identity", width=0.7) +
        geom_linerange(aes(ymin=loro_min, ymax=loro_max), linewidth=0.5, colour="grey20") +
        geom_text(aes(y=pmax(full_data, loro_max), label=note), vjust=-0.5, size=4.5,
            fontface="italic", colour="grey25") +
        common_theme + fill + xlab("") + ylab("")
    if(mt == "FS") g <- g + geom_hline(yintercept=0.5, linetype="dashed", colour="grey50", linewidth=0.4) +
        scale_y_continuous(limits=c(0, 1), expand=expansion(mult=c(0, 0.02)))
    else g <- g + scale_y_continuous(limits=c(0, 1.1), breaks=seq(0, 1, 0.25), expand=expansion(mult=c(0, 0.02)))
    b <- ggplot_build(g)
    chk(paste("Fig5d bar", s, mt), b$data[[1]]$y, d$full_data)
    chk(paste("Fig5d range min", s, mt), b$data[[2]]$ymin, d$loro_min)
    chk(paste("Fig5d range max", s, mt), b$data[[2]]$ymax, d$loro_max)
    write.csv(cbind(sample=s, metric=mt, method=as.character(d$method_label),
        b$data[[1]][, c("x", "y", "fill")], ymin=b$data[[2]]$ymin, ymax=b$data[[2]]$ymax),
        file.path(pdd, sprintf("Fig5d_%s_%s.csv", slab[s], mt)), row.names=FALSE)
    g
}
P <- list()
for(s in FIG5D_SAMPLES) for(mt in FIG5D_METRICS){
    g <- panel(s, mt); P[[paste(s, mt)]] <- g
    save2(g, sprintf("Fig5d_%s_%s", ifelse(mt == "FS", "factor_specificity", "concordance"), slab[s]), W5, H5)
}
# legend (horizontal, separate file, as Fig4D_legend)
gl <- ggplot(f5[f5$metric == "FS" & f5$sample == "grafting", ],
        aes(x=method_label, y=full_data, fill=method_label)) + geom_bar(stat="identity") +
    scale_fill_manual(values=setNames(FIG5D_COLOURS, FIG5D_LABELS), name="") + theme_minimal() +
    theme(legend.position="bottom", legend.direction="horizontal",
        legend.text=element_text(size=20), legend.key.size=unit(1.2, "cm")) +
    guides(fill=guide_legend(nrow=1))
gt <- ggplotGrob(gl); leg <- gt$grobs[[which(sapply(gt$grobs, function(x) x$name) == "guide-box")]]
for(ext in c("png", "pdf")) ggsave(file.path(FINAL_FIG, paste0("Fig5d_legend.", ext)),
    wrap_elements(full=leg), width=14, height=1.5, dpi=300, bg="white")
# composite preview of the 2 x 2 layout (columns: datasets, rows: metrics)
ttl <- function(g, t) g + ggtitle(t) + theme(plot.title=element_text(size=15, hjust=0.5))
comp <- (ttl(P[["parasitism1 FS"]], "Parasitism") | ttl(P[["grafting FS"]], "Grafting")) /
    (P[["parasitism1 CFC_index"]] | P[["grafting CFC_index"]]) / wrap_elements(full=leg) +
    plot_layout(heights=c(1, 1, 0.25))
comp <- comp & theme(plot.margin=margin(4, 8, 4, 8))
save2(comp + plot_annotation(caption=paste0("Rows: factor specificity (top), CFC index (bottom). ",
    "Bar: full data; line: min-max over leave-one-replicate-out refits (parasitism n = 57, grafting n = 40). ",
    "'tie': 0d and graft are the same contrast.")), "Fig5d_composite_preview", 16, 9.5)

# range-emphasis version (supplement): same layout, points + min-max
rng <- function(s, mt){
    d <- f5[f5$sample == s & f5$metric == mt, ]
    g <- ggplot(d, aes(x=method_label, y=full_data, colour=method_label)) +
        geom_errorbar(aes(ymin=loro_min, ymax=loro_max), width=0.25, linewidth=0.8) +
        geom_point(size=3.2) +
        geom_text(aes(label=sprintf("%.3f", full_data)), hjust=0, nudge_x=0.2, size=3.4, colour="grey20") +
        geom_text(aes(y=loro_max, label=note), vjust=-0.8, size=4, fontface="italic", colour="grey25") +
        scale_colour_manual(values=setNames(FIG5D_COLOURS, FIG5D_LABELS)) +
        theme_bw(base_size=12) + theme(legend.position="none", panel.grid.minor=element_blank(),
            axis.text.x=element_text(angle=30, hjust=1)) + xlab("") +
        ylab(ifelse(mt == "FS", "Factor specificity", "CFC index")) +
        ggtitle(paste0(ifelse(s == "parasitism1", "Parasitism", "Grafting"),
            " (LORO n = ", d$n_loro[1], ")"))
    if(mt == "FS") g <- g + geom_hline(yintercept=0.5, linetype="dashed", colour="grey50", linewidth=0.4) +
        coord_cartesian(ylim=c(0.45, 1))
    else g <- g + coord_cartesian(ylim=c(-0.05, 1.1))
    b <- ggplot_build(g)
    chk(paste("range version point", s, mt), b$data[[2]]$y, d$full_data)
    chk(paste("range version min", s, mt), b$data[[1]]$ymin, d$loro_min)
    g
}
R <- lapply(c("parasitism1 FS", "grafting FS", "parasitism1 CFC_index", "grafting CFC_index"),
    function(z){ z <- strsplit(z, " ")[[1]]; rng(z[1], z[2]) })
save2((R[[1]] | R[[2]]) / (R[[3]] | R[[4]]) + plot_annotation(caption=paste0(
    "Point and label: full data. Bar: min-max over leave-one-replicate-out refits (descriptive range; ",
    "refits share all but one library; not a confidence interval).\n",
    "'tie': grafting RBH-PLS ranks 0d and graft (identical sample partition and DEG sets) equally ",
    "in every component (FS = 0.5, index-paired CFC = 1, set-level CFC = 0.25).")),
    "FigS_bulk_fig5d_loro_range", 13, 9)

####################################
# Granularity (replaces RevFigS_bulk_granularity_*; undefined rows -> label)
####################################
mlab <- c(guided_pls="guided-PLS", aggpca="metadata-aggregated PCA",
    aggpca_ls="metadata-aggregated PCA (LS)", guided_pls_classnorm="[sens.] guided-PLS, class-size-normalised Y")
gp <- read_csv_q(file.path(td, "granularity_publication.csv"))
stopifnot(nrow(gp) == 44, sum(!gp$rank_defined) == 6)
metrics <- c("FS", "CFC_index", "CFC_set")
th <- theme_bw(base_size=11) + theme(panel.grid.minor=element_blank(),
    axis.text.x=element_text(angle=40, hjust=1), strip.background=element_rect(fill="grey92"),
    plot.margin=margin(5.5, 5.5, 5.5, 40))
for(s in FIG5D_SAMPLES){
    x <- gp[gp$sample == s, ]
    nr <- tapply(!x$rank_defined, x$scheme, any)
    x$scheme_label <- paste0(x$scheme, "\n(I=", x$I, ", rank C=", x$rank_C, ")",
        ifelse(nr[x$scheme], "\nguided-PLS (both):\nnot rankable", ""))
    gl <- reshape(x[, c("scheme_label", "I", "method", metrics)], direction="long",
        varying=metrics, v.names="value", timevar="metric", times=metrics)
    gl$method <- factor(mlab[gl$method], levels=mlab)
    gl$scheme_label <- factor(gl$scheme_label, levels=unique(x$scheme_label[order(x$I)]))
    gl$metric <- factor(gl$metric, levels=metrics)
    pdat <- gl[!is.na(gl$value), ]          # NA rows are not drawn (no zero, no line)
    stopifnot(nrow(pdat) == nrow(gl) - 3 * sum(!x$rank_defined))
    g <- ggplot(pdat, aes(x=scheme_label, y=value, colour=method, group=method)) +
        geom_point(position=position_dodge(width=0.4), size=2) +
        scale_x_discrete(drop=FALSE) +
        facet_wrap(~ metric, ncol=1, scales="free_y") + th + xlab("Shared metadata scheme") + ylab("") +
        labs(caption=paste0(slab[s], ": k = min(4, rank C). Evaluation DEG sets fixed (full data)",
            ifelse(s == "grafting", "; 0d & graft merged", ""),
            ".\nNot rankable: with I = 2 every gene's standardised category profile is +-1/sqrt(2),\n",
            "so all |loadings| are equal and the top-200 gene set (FS, CFC) is undefined; no value is shown.")) +
        theme(legend.position="bottom", legend.direction="vertical",
            plot.caption=element_text(hjust=0), plot.caption.position="plot")
    b <- ggplot_build(g)
    chk(paste("granularity", s), sort(b$data[[1]]$y), sort(pdat$value))
    write.csv(pdat, file.path(pdd, sprintf("RevFigS_bulk_granularity_%s.csv", slab[s])), row.names=FALSE)
    save2(g, paste0("RevFigS_bulk_granularity_", slab[s]), 9, 8.5)
}
####################################
# Category weights (replaces RevFigS_bulk_category_weight; design of
# src/revision_summary.R (e) unchanged, only the corrected wol / wt labels)
####################################
ct <- read_csv_q(file.path(td, "category_contribution.csv"))
stopifnot(nrow(ct) == 36, !any(ct$category[ct$sample == "parasitism1"] == "wt" &
    ct$n_At[ct$sample == "parasitism1"] != 20))
g <- ggplot(ct, aes(x=n_pair, y=weight_share, label=category, colour=Y_definition)) +
    geom_point(size=2) + geom_text(size=2.6, vjust=-0.7, show.legend=FALSE) +
    facet_wrap(~ sample, scales="free") + th + theme(axis.text.x=element_text(angle=0), legend.position="bottom") +
    xlab("n_At x n_Pj (same-label sample pairs)") + ylab("share of ||a_c|| ||b_c|| in C = sum_c a_c b_c^T")
b <- ggplot_build(g)
chk("category weight", sort(b$data[[1]]$y), sort(ct$weight_share))
write.csv(ct[, c("sample", "Y_definition", "category", "category_Pj", "n_pair", "weight_share")],
    file.path(pdd, "RevFigS_bulk_category_weight.csv"), row.names=FALSE)
save2(g, "RevFigS_bulk_category_weight", 10, 5)
write.csv(do.call(rbind, checks), file.path(pdd, "plotdata_check.csv"), row.names=FALSE)
cat(sum(sapply(checks, `[[`, "pass")), "/", length(checks), "plot checks passed\n")
writeLines(c(format(Sys.time()), R.version.string, paste("ggplot2", packageVersion("ggplot2")),
    paste("patchwork", packageVersion("patchwork"))), file.path(FINAL_FIG, "finish"))
