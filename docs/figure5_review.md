# Figure 5 の点検メモ

作成: 2026-12-22
対象: 論文の Figure 5「guided-PLS improves bulk cross-species integration in host–parasite and grafting RNA-seq datasets」。
このリポジトリでは旧番号のまま、`plot/Figures/main/Fig4A`–`Fig4D` として保存している。

| 論文 | ファイル | 生成スクリプト |
|---|---|---|
| Fig.5A | `Fig4A_*`（parasitism のスコア散布図、guided-PLS と RBH-PLS） | `src/plot_fig4ab.R` |
| Fig.5B | `Fig4B_*`（grafting の散布図） | `src/plot_fig4ab.R` |
| Fig.5C | `Fig4C_heatmap_*`（guided-PLS の次元 × 条件の −log10 p） | `src/plot_fig4c.R` |
| Fig.5D | `Fig4D_*`（FS と concordance の棒グラフ） | `src/plot_fig4d.R` |

この点検では、図・コード・数値を変更していない。

## 数値の再現

- Figure 5 の guided-PLS の値は、guidedPLS v1.3.1 で再計算しても許容誤差内で一致した（`docs/verify_guidedPLS_v1.3.1.md`）。
  - 一致したもの: 特異値、重み、スコア、enrichment、FS、CFC、top-200 遺伝子集合、最良条件。
- 新しい実装のために数値を直す必要はない。

## 修正を勧める点

### 1. Fig.5D の guided-PCA だけ評価次元数が違う

- guided-PLS、RBH-PLS、PCA は k = 4 で評価している。guided-PCA だけは全次元で評価している（parasitism 7、grafting 11）。
- metadata の rank は parasitism 4、grafting 8。rank を超える各 3 次元は零空間のベクトルで、数値的に任意である（BLAS や環境で変わり得る）。
- concordance の 14% と 55% は、分母が 7 と 11 である。
- k = 4 版の値（`output/revision/summary_full_data.csv` の `guided_pca_k4`）:

| データ | FS（現図 → k=4） | concordance（現図 → k=4） |
|---|---|---|
| parasitism | 0.695 → 0.655 | 0.14 → 0.25 |
| grafting | 0.673 → 0.677 | 0.55 → 0.75 |

- guided-PLS が最高という結論は変わらない。guided-PLS は parasitism で FS 0.844 / CFC 1、grafting で 0.787 / 1。
- `plot/Figures/paper_takeaway.md` の「guided-PCA は 14–55%」も、k=4 版では 25–75% になる。

### 2. grafting の 0d と graft が同じ比較になっている

- 0d と graft は同じサンプル分割なので、DEG 集合が完全に同じである。そのため 0d/graft に対応する次元は、FS が構造的に 0.5 になる。
- RBH-PLS の FS = 0.500 は、全次元が 0d と graft で同点になったための見かけの値である。2 条件を統合すると 0.790 になる。
- guided-PLS も統合すると 0.787 → 0.911 になる。各手法の統合版の値は `summary_full_data.csv` の `merged_duplicates` にある。
- RBH-PLS の concordance = 1（図の `*`）も同じ原因である。CFC_set では 0.25 になる。
- Fig.5C の grafting のヒートマップでは、0d 列と graft 列が同一になる。
- 対応案: 凡例に「0d と graft は同一の対比」と書くか、統合版を併記する。

## 著者の確認が必要な点

### 3. parasitism の寄生植物の種名

- `plot/Figures/DataAvailability.md` は *Phelipanche aegyptiaca*（Pa）。
- コード、CLAUDE.md、オーソログ表（`TAIR10_Pjv1_RBH2.txt`）は *Phtheirospermum japonicum*（Pj）。
- Fig.5A の凡例「Pj」と、タイトルの host–parasite の記述に関わる。

### 4. Figure 5 に載せる内容（査読対応）

- 不確実性（R3）: Fig.5D に LORO の範囲を載せるか。候補図は `plot/revision/RevFig_bulk_comparison_loro`（全データ値と LORO の min–max、guided-PCA は k=4、grafting の統合版を含む）。
- ベースライン（R2-3）: metadata-aggregated PCA（unit / LS）を Fig.5D に加えるか。
  - 全データ FS は parasitism 0.702 / 0.681、grafting 0.711 / 0.700（統合版 0.796 / 0.775）。
  - いずれも guided-PLS より低い。

## 体裁

### 5. リポジトリ内の番号と説明が古い

- ファイル名（`Fig4A`–`D`）、`plot/Figures/figure_index.md`、`paper_takeaway.md` が「Fig.4」のままになっている。
- `figure_index.md` は内容も実ファイルと合っていない。
  - 記載: 「Fig4A = task overview（未作成）」「Fig4D = label guidance（データなし）」
  - 実際: Fig4A は parasitism の散布図、Fig4D は FS と concordance の棒グラフ。

### 6. Fig.5A/B を v1.3.1 で作り直す場合の符号

- v1.3.1 では成分の符号が反転し、散布図が鏡像になる。parasitism では成分 1・3・4 が反転する。
- 今の図をそのまま使えば問題ない。作り直す場合は、旧図に符号をそろえる（両種で共通の成分ごとの符号）。

## 影響しないもの

- `preprocess_parasitism1.R` の `Y_*_wol` の列名が入れ替わっている件（列 "wt" に wol のサンプルが入っている）は、Figure 5 に影響しない。2026-12-22 にスクリプトの列名を直した（`docs/final_revision_v131.md` §13.1）。
  - Fig.5A の凡例はサンプル名から作っている。
  - DEG（`deg.R`）は正しいサンプルで計算している。
  - Fig.5C の条件名は DEG 条件名 "wol" である。

## 対応状況（2026-12-22 更新）

- 1（guided-PCA を 4 成分に）、2（0d と graft の注記、統合版は補足表）: 新しい Fig. 5d（`plot/Figures/final_v131/Fig5d_*`）で対応した。
- 3（種名）: 提供元の資料で *P. japonicum* と確認し、訂正した。
- 4（LORO と aggrPCA の追加）: 主図に入れた。
- 5（番号）: ファイル名は変えず、`figure_index.md` に投稿用番号との対応を書いた。
- 6（符号）: Fig. 5a/b は既存の画像を使う。

詳細は `docs/final_revision_v131.md` を参照。

### 当初の状態（2026-12-22 午前）

- 未対応。1、2、5 はこのリポジトリ内で直せる（図の再生成と文書の更新）。3、4 は著者が判断する。
