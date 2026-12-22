# Figure Index — guidedPLS-experiments-bulk

## 投稿用の番号とファイルの対応（2026-12-22、Bioinformatics 改訂稿）

リポジトリ内のファイル名は旧番号（`Fig4A`–`D`、`FigS7`）のままにしてある（一括リネームはしない）。投稿時は次のように読み替える。

| 投稿用 | 内容 | 使うファイル | 作成スクリプト |
|---|---|---|---|
| Fig. 5a | parasitism のスコア散布図（guided-PLS、RBH-PLS） | `plot/Figures/main/Fig4A_{guided_pls,rbh_pls,legend}.{png,pdf}`（既存のまま） | `src/plot_fig4ab.R` |
| Fig. 5b | grafting のスコア散布図 | `plot/Figures/main/Fig4B_{guided_pls,rbh_pls,legend}.{png,pdf}`（既存のまま） | `src/plot_fig4ab.R` |
| Fig. 5c | guided-PLS の次元 × 条件の −log10 p | `plot/Figures/main/Fig4C_heatmap_*`、`Fig4C_legend`（既存のまま） | `src/plot_fig4c.R` |
| **Fig. 5d** | FS と CFC（index-paired）。6 手法、棒 = 全データ、細線 = LORO の min–max | **`plot/Figures/final_v131/Fig5d_{factor_specificity,concordance}_{parasitism,grafting}.{png,pdf}`、`Fig5d_legend`**（配置確認用 `Fig5d_composite_preview`）。旧版 `main/Fig4D_*` は使わない | `src/final_v131/13_plots.R` |
| Fig. S8（旧 bulk Fig. S7） | 次元 × 条件 heatmap（4 手法） | `plot/Figures/FigS7/heatmap_*`（既存のまま。BMMC が Fig. S7 に入るため番号だけ S8 に） | 既存パイプライン |
| 補足（範囲版） | Fig. 5d と同じ配置で、全データ値と LORO の範囲を見やすくした版 | `plot/Figures/final_v131/FigS_bulk_fig5d_loro_range.{png,pdf}` | `src/final_v131/13_plots.R` |
| 補足（粒度） | metadata の粒度。I = 2 の guided-PLS は「not rankable」 | `plot/Figures/final_v131/RevFigS_bulk_granularity_{parasitism,grafting}.{png,pdf}`（`plot/revision/` の同名旧版を置き換える） | `src/final_v131/13_plots.R` |
| 補足（カテゴリ重み） | wol / wt のラベルを修正した版 | `plot/Figures/final_v131/RevFigS_bulk_category_weight.{png,pdf}`（`plot/revision/` の同名旧版を置き換える） | `src/final_v131/13_plots.R` |
| その他の改訂用補足 | LORO ペア差、不均衡、enrichment | `plot/revision/RevFig*`（`docs/revision_summary.md` §10） | `src/revision_summary.R` |

- Fig. 5d の数値: `output/final_v131/tables/fig5d_main.csv`。grafting の 0d・graft 統合版は主図に混ぜず、`output/final_v131/tables/suppl_grafting_merged_duplicates.csv` に分けた。
- 作成手順: `snakemake -s workflow/final_v131.smk --use-singularity -j 2`。入力・検証・旧値との対応は `docs/final_revision_v131.md`。
- Fig. 5d の変更点（旧 `Fig4D_*` から）: aggrPCA（unit / LS）の 2 本を右に追加し、guided-PCA を全次元（7 / 11 成分）から 4 成分に揃えた。LORO の範囲を細線で加え、FS の y 軸を 0–1 に固定した。grafting の RBH-PLS は `*` をやめ、「tie」と注記した。色（Dark2 の 1–4 番）、並び、凡例の形式は変えていない。

---

以下は 2026-05 時点の計画メモ（当時は Fig.4 と呼んでいた）。パネルの説明は実際のファイルと合っていない部分がある。たとえば実際の Fig4A は parasitism の散布図、Fig4D は FS と concordance の棒グラフである。現行の対応は上の表を見ること。


## Main Figures (plot/Figures/main/)

### Fig4A — Task overview (TO BE CREATED)
- **File**: Fig4A_task_overview.pdf/png
- **Candidate panel**: Fig.4a
- **Dataset**: grafting + parasitism (schematic)
- **Guide Z**: experimental condition labels (time-point, treatment)
- **Evaluation label**: DEG sets per condition
- **Method comparison**: N/A (diagram)
- **What it shows**: Host RNA-seq × parasite RNA-seq diagonal integration task. Two species with no shared gene space; guide Z provides condition metadata; evaluation by factor specificity and cross-species concordance.
- **Main/Supplementary**: Main
- **Notes**: Needs to be created. Should illustrate X1 (host), X2 (parasite), Y (shared condition labels), and the diagonal integration concept.

### Fig4B — Latent space comparison
- **File**: Fig4B_latent_{method}_grafting.png (×4 methods)
- **Candidate panel**: Fig.4b
- **Dataset**: grafting
- **Guide Z**: time-point + graft condition
- **Evaluation label**: visual inspection of species/condition clustering
- **Method comparison**: guided-PLS vs RBH-PLS vs guided-PCA vs PCA
- **What it shows**: Score scatter plots (Dim1 vs Dim2) for each method. guided-PLS aligns At and Pj samples by condition in a shared latent space; other methods show worse alignment or no cross-species structure.
- **Main/Supplementary**: Main
- **Notes**: May select 1-2 representative methods for main, rest to supplementary.

### Fig4C — Quantitative performance (factor specificity + concordance)
- **File**: Fig4C_quantitative_performance.pdf/png
- **Candidate panel**: Fig.4c
- **Dataset**: grafting + parasitism
- **Guide Z**: condition labels
- **Evaluation label**: DEG-derived factor assignment per dimension
- **Method comparison**: guided-PLS vs RBH-PLS vs guided-PCA vs PCA
- **What it shows**: (a) Factor specificity — guided-PLS achieves highest mean specificity (0.77–0.85) across both datasets. (b) Cross-species concordance — guided-PLS achieves 100% (4/4 dimensions concordant) in both datasets; others range 0–55%.
- **Main/Supplementary**: Main
- **Notes**: Already composed as a two-panel bar chart. Key result of this experiment.

### Fig4C alt — Dimension-factor correspondence heatmap
- **File**: Fig4C_dimension_factor_heatmap.pdf/png
- **Candidate panel**: Fig.4c (alternative or additional panel)
- **Dataset**: parasitism + grafting
- **Guide Z**: condition labels
- **Evaluation label**: -log10(p) enrichment score per dimension × condition
- **Method comparison**: guided-PLS only
- **What it shows**: Each guided-PLS dimension corresponds to exactly one experimental condition, and this correspondence is consistent across At and Pj. Diagonal-like pattern in the heatmap.
- **Main/Supplementary**: Main
- **Notes**: Strong visual evidence for factor specificity and cross-species concordance.

### Fig4D — Label guidance effect (NOT AVAILABLE)
- **File**: Fig4D_label_guidance_effect.pdf/png
- **Candidate panel**: Fig.4d
- **Dataset**: —
- **Guide Z**: real labels vs shuffled labels vs no labels
- **Evaluation label**: —
- **Method comparison**: guided-PLS (with/without/shuffled labels)
- **What it shows**: Would demonstrate that guidance labels are essential, not just a trivial artifact.
- **Main/Supplementary**: Main
- **Notes**: No shuffled-label experiment exists in this repo. Consider adding, or omit this panel.

## Supplementary Figures (plot/Figures/supplementary/)

### Factor specificity per dataset
- **File**: factor_specificity_{dataset}.png
- **Dataset**: grafting, parasitism (separate)
- **What it shows**: Per-species (At/Pj) factor specificity bar charts for all 4 methods.

### Factor concordance per dataset
- **File**: factor_concordance_{dataset}.png
- **Dataset**: grafting, parasitism (separate)
- **What it shows**: Cross-species dimension concordance rate for all 4 methods.

### DEG × Loading heatmaps
- **File**: heatmap_{dataset}_{method}.png
- **Dataset**: grafting, parasitism
- **Method**: guided_pls, rbh_pls, guided_pca, pca
- **What it shows**: Jaccard overlap between DEG sets and loading-based gene sets per dimension. Reveals which dimensions capture which biological signals.

### Score scatter plots (parasitism)
- **File**: scatter_parasitism_{method}_1_2.png
- **Dataset**: parasitism
- **Method**: guided_pls, rbh_pls, guided_pca, pca
- **What it shows**: Latent score scatter (Dim1 vs Dim2) for the second dataset.

### Workflow DAG
- **File**: workflow_dag.png
- **What it shows**: Snakemake pipeline DAG.
