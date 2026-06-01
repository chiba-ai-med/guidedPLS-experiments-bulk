source("src/Functions.R")

outdir <- "plot/Figures/FigS8"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

samples <- c("parasitism1", "grafting")
sample_label <- c(parasitism1 = "parasitism", grafting = "grafting")

method_levels <- c("guided_pls", "rbh_pls", "guided_pca", "pca")
method_labels <- c("guided-PLS", "RBH-PLS", "guided-PCA", "PCA")

common_theme <- theme_minimal() +
    theme(axis.text.x = element_blank(),
          text = element_text(size = 16),
          legend.position = "none")

for (sample in samples) {
    slabel <- sample_label[sample]

    # --- Factor specificity (At/Pj faceted) ---
    spec_df <- read.csv(paste0("output/", sample,
        "/evaluation/factor_specificity_summary.csv"))
    spec_df$method <- factor(spec_df$method,
        levels = method_levels, labels = method_labels)

    g <- ggplot(spec_df, aes(x = method, y = mean_specificity, fill = method)) +
        geom_bar(stat = "identity", width = 0.7) +
        facet_wrap(~ species) +
        common_theme +
        theme(strip.text = element_text(size = 16, face = "bold")) +
        scale_fill_brewer(palette = "Dark2") +
        ylab("") + xlab("") +
        geom_hline(yintercept = 0.5, linetype = "dashed",
            color = "grey50", linewidth = 0.4)

    ggsave(paste0(outdir, "/factor_specificity_", slabel, ".png"),
        plot = g, width = 8, height = 4, dpi = 300)
    ggsave(paste0(outdir, "/factor_specificity_", slabel, ".pdf"),
        plot = g, width = 8, height = 4)

    # --- Cross-species concordance (no facet) ---
    conc_df <- read.csv(paste0("output/", sample,
        "/evaluation/factor_concordance.csv"))
    conc_df$method <- factor(conc_df$method,
        levels = method_levels, labels = method_labels)

    g <- ggplot(conc_df, aes(x = method, y = concordance_rate, fill = method)) +
        geom_bar(stat = "identity", width = 0.7) +
        common_theme +
        scale_fill_brewer(palette = "Dark2") +
        ylab("") + xlab("") +
        ylim(0, 1.1)

    ggsave(paste0(outdir, "/factor_concordance_", slabel, ".png"),
        plot = g, width = 5.5, height = 4, dpi = 300)
    ggsave(paste0(outdir, "/factor_concordance_", slabel, ".pdf"),
        plot = g, width = 5.5, height = 4)

    # --- Factor separation (At/Pj faceted) ---
    jaccard_df <- read.csv(paste0("output/", sample,
        "/evaluation/jaccard.csv"))
    dims_df <- jaccard_df[jaccard_df$deg_condition == "N_DISTINCT_DIMS", ]
    dims_long <- rbind(
        data.frame(method = dims_df$method, species = "At",
            n_dims = as.numeric(dims_df$best_dim_At)),
        data.frame(method = dims_df$method, species = "Pj",
            n_dims = as.numeric(dims_df$best_dim_Pj)))
    dims_long$method <- factor(dims_long$method,
        levels = method_levels, labels = method_labels)

    g <- ggplot(dims_long, aes(x = method, y = n_dims, fill = method)) +
        geom_bar(stat = "identity", width = 0.7) +
        facet_wrap(~ species) +
        common_theme +
        theme(strip.text = element_text(size = 16, face = "bold")) +
        scale_fill_brewer(palette = "Dark2") +
        ylab("") + xlab("")

    ggsave(paste0(outdir, "/factor_separation_", slabel, ".png"),
        plot = g, width = 8, height = 4, dpi = 300)
    ggsave(paste0(outdir, "/factor_separation_", slabel, ".pdf"),
        plot = g, width = 8, height = 4)
}

# Legend (shared across all S8 plots)
g_legend <- ggplot(data.frame(method = factor(method_labels, levels = method_labels),
        y = 1), aes(x = method, y = y, fill = method)) +
    geom_bar(stat = "identity") +
    scale_fill_brewer(palette = "Dark2", name = "") +
    theme_minimal() +
    theme(legend.direction = "horizontal",
          legend.text = element_text(size = 20),
          legend.key.size = unit(1.2, "cm"))

legend_grob <- cowplot::get_legend(g_legend + theme(legend.position = "bottom"))

ggsave(paste0(outdir, "/FigS8_legend.png"),
    plot = legend_grob, width = 10, height = 1.5, dpi = 300)
ggsave(paste0(outdir, "/FigS8_legend.pdf"),
    plot = legend_grob, width = 10, height = 1.5)
