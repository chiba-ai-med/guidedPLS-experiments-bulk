# Bioinformatics 改訂稿の bulk 図表（Fig. 5d と粒度解析）: guidedPLS 1.3.1 による最終版

作成: 2026-12-22
開始時の main: `7659261ab2feac49a8b74069207f933f252dd7c3`（作業ツリーはクリーンだった）
関連文書:

- `docs/verify_guidedPLS_v1.3.1.md`: v1.3.1 の検証
- `docs/figure5_review.md`: Figure 5 の点検メモ
- `docs/revision_summary.md`: 査読対応のまとめ（この作業に合わせて更新済み）
- `plot/Figures/figure_index.md`: 投稿用の図番号とファイルの対応

## 1. 結論

- **Fig. 5a–c**: 既存の画像をそのまま使う。
- **Fig. 5d**: 6 手法・4 成分の版に差し替える（`plot/Figures/final_v131/Fig5d_*`）。
  - 棒は全データ値、細線は LORO の min–max。
  - 寄生・接ぎ木とも、FS は guided-PLS が最高。
  - CFC_index が 1 なのは、寄生では guided-PLS だけ。接ぎ木では aggrPCA (LS) も 1 になる。RBH-PLS の 1 は同点（0d と graft が同じ対比）による見かけの値で、図に「tie」と注記した。
- **粒度解析**: I = 2 の 3 スキーム × guided-PLS 2 種の 6 行は、top-200 が定義できないので NA（順位付け不能）にした。ほかの 38 行は変えていない。補足図は `plot/Figures/final_v131/RevFigS_bulk_granularity_*` に差し替える。
- **寄生植物の種名**: *Phtheirospermum japonicum* と確認できたので、`DataAvailability.md` と `README.md` を訂正した（§8）。
- **再計算の範囲**: 主解析・LORO の再 fit と DEG の再計算はしていない。
  - 再計算したのは、同点の診断（粒度スキームと不均衡 draw での荷重計算）だけ。
  - それ以外は既存の v1.3.1 検証結果を集計・作図した。

## 2. 入力と出典

| 用途 | ファイル（読み取りのみ） |
|---|---|
| 正式な入力（全データ値） | `output/verify_v131/summary/summary_full_data.csv`（33 行） |
| 正式な入力（LORO の範囲） | `output/verify_v131/summary/summary_loro.csv`（99 行） |
| 正式な入力（粒度） | `output/verify_v131/summary/summary_granularity.csv`（44 行） |
| 独立な検算 | `output/verify_v131/shadow/{sample}/revision/{compare/metrics.csv, loro/loro_metrics.csv, metadata/granularity_metrics.csv}`（fold・スキームごとの行） |
| 0d と graft の照合 | `data/grafting.RData`（指示行列）、`output/verify_v131/deg_sets/grafting.rds`（保存済み DEG 集合） |
| 環境間の差の記録 | `output/{sample}/revision/metadata/*`（保存値）と、`output/verify_v131/{metadata,origenv/metadata,loro_compare}/*` |

- CSV は引用符に対応したリーダー（`read.csv(quote="\"")`）で読んだ。`scheme_label` には改行を含む列があるが、往復で壊れないことをテストした。
- `summary_*.csv` の由来は `shadow/provenance.csv` にある。対象 4 手法（guided_pls、guided_pls_classnorm、aggpca、aggpca_ls）は v1.3.1、ほかは保存値。

## 3. 再現コマンドと構成

```bash
# リポジトリのルートで（約 1 分、5 ジョブ）
snakemake -s workflow/final_v131.smk --use-singularity -j 2
snakemake -s workflow/final_v131.smk -n      # ジョブ一覧だけ
```

| ステップ | スクリプト | コンテナ | 出力 |
|---|---|---|---|
| 共通関数 | `src/final_v131/final_lib.R` | （base R） | — |
| 既知解のテスト | `10_tests.R` | GHCR（guidedPLS 1.3.1） | `output/final_v131/tests/test_results.csv` |
| 実際の荷重での同点診断 | `11_ties.R` | GHCR | `output/final_v131/ties/` |
| 出版用の表 | `12_tables.R` | GHCR（base R のみ使用） | `output/final_v131/tables/` |
| 図 | `13_plots.R` | ORIG（ggplot2 3.4.2、patchwork 1.1.2） | `plot/Figures/final_v131/`、`output/final_v131/plotdata/` |
| 独立な検算 | `15_independent_check.R` | GHCR（base R のみ使用） | `output/final_v131/tests/independent_check.csv` |

- `workflow/final_v131.smk` は独立したワークフローで、主 Snakefile からは読み込まれない。`snakemake all` と `revision` は実行していない。
- 既存の検証コード（`src/verify_v131/`）と、それが文字列置換で使う `src/revision_summary.R`・`src/revision_metadata.R` は変更していない。
- 実行環境:

| 名前 | イメージ | 中身 |
|---|---|---|
| GHCR | `docker://ghcr.io/rikenbit/guidedpls:e6c1678` | guidedPLS 1.3.1（`/usr/local/lib/R/site-library/guidedPLS`）、R-devel r91103、OpenBLAS 0.3.32 |
| ORIG | `docker://koki/guidedpls-experiments:20230502` | R 4.3.0 |

  - 全ジョブ `OPENBLAS_NUM_THREADS=1`。
  - guidedPLS を使う R の中では、`stopifnot(packageVersion == "1.3.1")` を実行した（`verify_lib.R` 経由）。
  - 使った solver は内部関数 `guidedPLS:::.qrCrossSVD`。
  - 読込先と `sessionInfo()` は `output/final_v131/ties/sessionInfo.txt` にある。リポジトリの絶対パスは `.` に置き換えた。
  - 作図だけのステップでは、guidedPLS を使っていない。

## 4. テストと検算の結果

| 検査 | 結果 |
|---|---|
| 既知解のテスト（`10_tests.R`） | **32 / 32 合格** |
| 作図した値と表の一致（ggplot を組み立てた後のデータから読み戻して比較） | **22 / 22 合格** |
| 独立な検算（`15_independent_check.R`、`summary_*.csv` を使わない） | **45 / 45 合格** |
| 粒度スキームの再構成 → 保存値（v1.3.1）との比較（44 行） | 最大差 4.4e−16、最良条件は全行一致 |
| 不均衡 20 draw の再構成 → 保存値（v1.3.1）との比較（80 行） | 最大差 4.4e−16 |

既知解のテストの内訳:

- **同点判定**: 異なる値、200 位をまたぐ 4 遺伝子の同点、上位内だけの同点、1e−13 程度の丸め差、全同値。
- **I = 2 の構造**: 小さな I = 2 の例で、`.YX` が ±1/√2 になること。guided-PLS（正規化 Y 版も）の荷重の絶対値が全同値になること。aggrPCA は同値にならないこと。I = 3 では top-200 が一意になること。
- **0d と graft の重複**: 同一列を持つ既知の enrichment 行列で、FS = 0.5、CFC_index = 1、CFC_set = 0.25 になること。
- **出版用の表**: NA にする 6 行の特定。誤った処理でテストが落ちることも確かめた（0 埋め、NA の一部漏れ、行の欠け、重複、余分な I = 2 行、I の不一致）。
- **Fig. 5d の表**: 24 件と手法の並び。重複キー、欠損、元表との値の不一致、fold 数の誤りはエラーになる。範囲が全データ値を含まない場合も値を変えず、フラグだけ立てる。
- **CSV**: 改行を含むセルを往復で読めること。

照合した件数:

- Fig. 5d: 2 データ × 6 手法 × 2 指標 = 24 件。
- LORO: 寄生 57 fold、接ぎ木 40 fold。
- 検証表の比較行（対象 4 手法の fold 行）: 寄生 228 + 接ぎ木 320 = 548 件。
- Fig. 5d の 24 件はすべて、全データ値が LORO の範囲に含まれていた（範囲は記録しただけで、改変していない）。

## 5. Fig. 5d

### 5.1 採用する数値（`output/final_v131/tables/fig5d_main.csv`）

全データ値と LORO の [min, max]。`condition_set = original`、4 成分。CFC は index-paired の `CFC_index`。

| 手法 | 寄生 FS | 寄生 CFC_index | 接ぎ木 FS | 接ぎ木 CFC_index |
|---|---|---|---|---|
| guided-PLS | **0.844** [0.779, 0.879] | **1.00** [0.75, 1.00] | **0.787** [0.657, 0.817] | **1.00** [0.50, 1.00] |
| RBH-PLS | 0.554 [0.524, 0.642] | 0.00 [0.00, 0.00] | 0.500 [0.500, 0.500] tie | 1.00 [1.00, 1.00] tie |
| guided-PCA（4 成分） | 0.655 [0.589, 0.683] | 0.25 [0.00, 0.25] | 0.677 [0.620, 0.777] | 0.75 [0.50, 1.00] |
| PCA | 0.733 [0.653, 0.763] | 0.00 [0.00, 0.25] | 0.681 [0.651, 0.742] | 0.50 [0.25, 0.75] |
| aggrPCA（unit） | 0.702 [0.617, 0.768] | 0.25 [0.00, 0.50] | 0.711 [0.662, 0.775] | 0.75 [0.75, 1.00] |
| aggrPCA（LS） | 0.681 [0.574, 0.722] | 0.25 [0.00, 0.75] | 0.700 [0.658, 0.780] | 1.00 [0.75, 1.00] |

- 照合用に渡された表の 24 値とは、3 桁（CFC は 2 桁）ですべて一致した。値を照合表に合わせるような調整はしていない。
- 主図に入れなかった行:
  - `guided_pca_all`（7 / 11 成分）と `agg_pca_yx`。
  - grafting の `merged_duplicates`。
- 寄生の遺伝子標準化版 aggrPCA（FS 0.899）は、感度分析として `full_data_all_methods.csv`（role = sensitivity）に残した。

### 5.2 旧 Fig4D からの変更（旧値 → 新値と理由）

| 項目 | 旧（`plot/Figures/main/Fig4D_*`） | 新 | 理由 |
|---|---|---|---|
| guided-PCA の FS | 0.695 / 0.673 | 0.655 / 0.677 | 他手法と同じ 4 成分にそろえた。旧版は rank を超える零空間の成分（寄生 3、接ぎ木 3）を含んでいた |
| guided-PCA の CFC | 0.143 / 0.545 | 0.25 / 0.75 | 同上（旧版は分母が 7 / 11） |
| 手法 | 4 | 6（aggrPCA unit / LS を右に追加） | R2-3 への対応 |
| 不確実性 | なし | LORO の min–max を細線で表示 | R3 への対応。記述的な範囲で、95% CI ではない |
| RBH-PLS（接ぎ木）の注記 | `*` | `tie`（斜体の灰色） | 有意差の記号と誤解されないようにした |
| 図の寸法・軸 | 5.5 × 4 in、FS 軸は自動 | 8 × 4 in（棒が増えた分だけ横幅を広げた）、FS 軸は 0–1 | 棒の幅を保ち、範囲の上端が収まるようにした |
| guided-PLS、RBH-PLS、PCA の値 | 0.844 / 0.554 / 0.733、0.787 / 0.500 / 0.681 | 同じ | v1.3.1 で再現した |

色（Dark2 の 1–4 番。追加の 2 本は 5–6 番）、手法の並び、x 軸の文字なし、FS の 0.5 破線、CFC の y 範囲 0–1.1、凡例を別ファイルにする形式は、すべて旧版に合わせた。

### 5.3 接ぎ木の 0d と graft（`tables/grafting_0d_graft_duplicate_check.csv`、`grafting_rbh_pls_tie_by_dimension.csv`）

- 0d と graft は両種とも同じサンプル分割である。36 サンプル中、0d の 4 サンプルとそれ以外の 32 サンプルに分かれる。graft の列（`grafted`）は反対側の 32 サンプルに印を付けているが、分割は同じである。DEG 集合も完全に一致する（At 2,707、Pj 2,532 遺伝子）。
- RBH-PLS では、全 4 次元・両種で最大の −log10 p が 0d と graft の同点になる。
  - FS_d = E(1) / (E(1) + E(2)) なので、各次元の FS はちょうど 0.5 になる。
  - `which.max` は先に並ぶ 0d を選ぶ。そのため両種の最良条件が「0d;0d;0d;0d」になり、CFC_index = 1 になる。
  - 異なる条件の数で見る CFC_set は 1/4 = 0.25。
- 統合版（`merged_duplicates`）は補足表 `tables/suppl_grafting_merged_duplicates.csv` にだけ載せ、主図には混ぜていない。
  - RBH-PLS の FS は 0.500 → 0.790、CFC_index は 1、CFC_set は 0.25 になる。
  - guided-PLS の FS は 0.787 → 0.911。

## 6. 粒度解析の未定義値

### 6.1 原因と確認

- bulk の guided-PLS は、カテゴリごとの和 YX = Yᵀ X̃ᵀ（I × p）を遺伝子ごとに標準化する（I カテゴリの方向で中心化し、SD で割る）。
- I = 2 では、どの遺伝子の列も（+1/√2, −1/√2）か（−1/√2, +1/√2）になる。そのため C = YX₁ᵀYX₂ は階数 1 で、荷重の絶対値は全 5,000 遺伝子で等しい。
- 実際の荷重を調べた結果（`ties/granularity_tie_by_row.csv`、判定は max|w| の 1e−10 倍以内を同値とする事前固定の基準）:
  - 全遺伝子同値: I = 2 の 3 スキーム（parasitism、wol、graft）× {guided_pls, guided_pls_classnorm} の **6 行だけ**。
  - aggrPCA の I = 2 の 6 行と I ≥ 3 の 32 行: 200 位をまたぐ同値もなかった。
- 6 行の値は環境によって変わる（FS 0.515〜0.746、`tables/granularity_undefined_rows_by_environment.csv`）。

### 6.2 出版用の表と図

- **表**（`tables/granularity_publication.csv`）:
  - 6 行は、FS_At、FS_Pj、FS、CFC_index、CFC_set、n_distinct_At/Pj、best_At/Pj を NA にし、`rank_defined = FALSE` と `undefined_reason` を付けた。
  - I、rank_C、クラスの大きさ、top4_sv_prop、k は残した。
  - 接ぎ木は既存どおり `merged_duplicates`。
  - ほかの 38 行は、セルごとに入力と同一であることをスクリプト内で確認した。
- **図**（`plot/Figures/final_v131/RevFigS_bulk_granularity_*`）:
  - NA の行は点を描かない。0 も代入しない。
  - 該当スキームの軸ラベルに「guided-PLS (both): not rankable」と書き、キャプションに理由を書いた。
  - 線は元から描いていないので、欠損をまたぐ線は生じない。
- **勝敗の集計**（`tables/granularity_best_by_scheme.csv`）: 定義できる行だけで最良手法を求めた。I = 2 の 3 スキームでは比較の対象を aggrPCA の 2 本に限り、guided-PLS の勝ちにも負けにも数えていない。

| 旧値（保存版、元のコンテナ） | 新 |
|---|---|
| 寄生 parasitism: guided-PLS FS 0.746 / CFC 1、正規化版 0.600 / 0 | NA（順位付け不能） |
| 寄生 wol: 0.655 / 0、正規化版 0.515 / 0 | NA |
| 接ぎ木 graft: 0.597 / 0、正規化版 0.683 / 0 | NA |

### 6.3 200 位付近の部分的な同点（全同値とは別。除外していない）

| 解析 | 同点のある成分（v1.3.1、GHCR） | 結果が環境で変わったもの | 影響の幅 |
|---|---|---|---|
| 不均衡 20 draw（接ぎ木） | 8 成分。guided-PLS の draw 1（20 遺伝子、188–207 位）、draw 20（18 遺伝子）、draw 5・15（2〜4 遺伝子）。aggrPCA 系の draw 3・13・17（2 遺伝子） | guided-PLS の draw 1 と draw 20 だけ | draw 1 の FS は 0.886〜0.928、draw 20 は 0.925〜0.927。guided-PLS の不均衡時 FS 平均は 0.8455〜0.8476 |
| LORO（接ぎ木） | 12 成分（guided-PLS 4、正規化版 1、aggrPCA 4、LS 3）。寄生は 0 | 旧コードを GHCR で再実行したときの fold L1_Gra14bo2（guided-PLS、2 行）だけ | FS 0.795 → 0.805（統合版 0.920 → 0.929）。v1.3.1 は保存値と一致し、Fig. 5d の範囲は不変 |

- 環境別の値は `tables/imbalance_partial_ties.csv`、`imbalance_guided_pls_mean_by_environment.csv`、`loro_partial_ties_v131.csv`、`loro_rows_differing_between_environments.csv` にある。
- 比べた環境は 5 つ: 保存値、元のコンテナ × 旧コード / v1.3.1、GHCR × 旧コード / v1.3.1。
- 表の値は保存値のままにして、幅を併記した（`docs/revision_summary.md` §7.4）。

## 7. 実装の記録（原稿・回答書の記述用）

実コード（`src/Functions.R` の `.guidedPLS`、`src/revision_functions.R` の `.YX`）での処理順:

1. log10(TPM + 1)。種ごとに分散の大きい 5,000 遺伝子を選ぶ。
2. 遺伝子ごとに中心化する（スケーリングはしない）。これが X̃。
3. カテゴリごとの**和** Yᵀ X̃ᵀ（I × p）を取る。平均ではない。
4. 遺伝子ごとに、I カテゴリの方向で中心化し、SD で割る（R の `scale()`）。revision 版では、非有限値を 0 にする。
5. C = YX₁ᵀ YX₂ の上位 k = 4 の特異ベクトルを求める。v1.3.1 では内部関数 `.qrCrossSVD` を使う（YXₛᵀ の thin QR と I × I のコアの SVD で、p × p の C は作らない）。旧版では `irlba(t(YX1) %*% YX2, k)` だった。

- 公開関数 `guidedPLS()` は、既定で X と Y をサンプルごとに標準化するので、上とは前処理が異なる。
  - bulk の数値は、**公開 `guidedPLS()` を既定のまま呼んだものではない**。
  - 公開 API をそのまま使った別条件の FS は、寄生 0.879、接ぎ木 0.679（統合版 0.801）。これは参考値で、主解析とは区別する（`output/verify_v131/full/*/public_api_reference.csv`）。
- aggrPCA（unit / LS）は、`guidedPLS::aggrPCA()` に両種で共通のカテゴリ名を付けて呼んだ。カテゴリ平均を取り、平均の平均で中心化し、Frobenius ノルムで割る。

## 8. 寄生植物の種名

- **訂正した**: `plot/Figures/DataAvailability.md` と `README.md` の *Phelipanche aegyptiaca* を *Phtheirospermum japonicum* (Pj) に直した。
- **根拠**:
  1. 提供元の `data/naist/README.txt` に「Pj (コシオガマ、寄生植物)」とある。
  2. 入力 `filtered_Pj_tpm.csv` の遺伝子 ID が `Pjv1_*`（*P. japonicum* ゲノム v1）である。
  3. オーソログ表の README（`data/naist/Tosend20211025/README20211025.txt`）に「ArabidopsisとP.japonicum(コシオガマ)」とある。
- **未確定**:
  - 原稿本文の種名は確認していない（このリポジトリにないため）。
  - 接ぎ木（Kurotani et al. 2020）は既存の記載どおり Pj のままで、元論文との照合はしていない。
  - `data/naist` はリポジトリ外のデータへのシンボリックリンクで、配布物には含まれない。

## 9. 原稿用の英文差し替え案（最小限）

**Methods（Fig. 5 の評価、追記）**

> Each method was evaluated with k = 4 components (guided-PCA was restricted to its first four components so that all methods are compared at the same dimensionality). As additional baselines we included metadata-aggregated PCA with unit-norm and least-squares projections. To assess sensitivity to individual libraries we refitted every method, including the DEG reference sets, after leaving out one RNA-seq library at a time (57 refits for the parasitism data, 40 for the grafting data) and report the minimum–maximum range of each metric across refits. These ranges are descriptive; refits share all but one library and are not confidence intervals.

**Methods（guided-PLS の bulk 前処理、必要なら）**

> For the bulk data, category-level profiles were obtained as sums of the gene-centred log10(TPM + 1) values over the samples of each category and standardised per gene across categories; the leading singular vectors of the cross-product of the two species' standardised profiles were computed with the QR-based solver of guidedPLS (v1.3.1).

**Results（Fig. 5d）**

> guided-PLS achieved the highest factor specificity in both datasets (0.844 and 0.787 versus at most 0.733 and 0.711 for the other methods), and this ordering held across the leave-one-library-out refits for the parasitism data. Index-paired cross-species concordance was 1 for guided-PLS in both datasets. In the grafting data, concordance of 1 was also obtained by the least-squares variant of metadata-aggregated PCA, and by RBH-PLS only because the 0 d and graft conditions define the same contrast and are tied in every component.

注: `summary_loro_paired_difference.csv` で確認した。

- 寄生: 57 の refit すべてで、guided-PLS の FS が 5 手法を上回った。
- 接ぎ木: 上回った refit の割合は次のとおりで、100% ではない。そのため英文では寄生に限定した。

| 比較手法 | 上回った割合 |
|---|---|
| aggrPCA unit | 87.5% |
| aggrPCA LS | 87.5% |
| PCA | 92.5% |
| guided-PCA | 100% |
| RBH-PLS | 100% |

- 接ぎ木の CFC_index は、guided-PLS が上回らない refit が多い（aggrPCA LS に対して上回ったのは 2.5%、同点 57.5%）。CFC の優位を主張できるのは寄生だけである。

**Caption（Fig. 5d）**

> (d) Factor specificity (top) and index-paired cross-species factor concordance (bottom) for the parasitism (left) and grafting (right) data, k = 4 components. Bars, full data; thin lines, minimum–maximum over leave-one-library-out refits (n = 57 and 40). "tie": in the grafting data, 0 d and graft are the same sample partition with identical DEG sets; RBH-PLS ranks them equally in every component, which gives a factor specificity of exactly 0.5 and an index-paired concordance of 1 (set-level concordance 0.25).

**Supplementary caption（粒度）**

> With two categories (I = 2) every gene's standardised category profile is ±1/√2, so all guided-PLS loadings have equal magnitude and the top-200 gene set, and hence factor specificity and concordance, are undefined ("not rankable"); no value is shown.

## 10. Response to Reviewers 用の要点

- **R1-7 / R2-1（粒度・不均衡）**:
  - Two-category schemes cannot be ranked for guided-PLS because standardisation makes all loadings equal in magnitude; we report them as not rankable rather than as a performance value.
  - With I ≥ 3, guided-PLS had higher factor specificity than metadata-aggregated PCA in every scheme.
  - Finer categories are not uniformly better.
  - Sum aggregation is sensitive to class imbalance (results unchanged).
- **R2-3（ベースライン）**:
  - Metadata-aggregated PCA (unit / LS) is now shown in Fig. 5d. guided-PLS has the highest factor specificity in both datasets.
  - In the grafting data, the LS variant reaches the same index-paired concordance (1.0).
  - A gene-standardised variant of aggregated PCA is reported as a sensitivity analysis (parasitism FS 0.899).
- **R3（不確実性）**:
  - Leave-one-library-out ranges are shown as thin lines in Fig. 5d and in a supplementary range-emphasis version.
  - They describe sensitivity to single libraries and are not confidence intervals; no p-values are given because the refits are not independent.

**回答書用の内部メモ（本文には書かない）**:

- 数値の計算は、guidedPLS v1.3.1 の QR solver に切り替えて再実行した。全データ値、LORO、FS、CFC は旧版と許容誤差内で一致した（`docs/verify_guidedPLS_v1.3.1.md`）。
- 変わったのは次の 3 点だけ。
  1. guided-PCA を 4 成分にそろえた。
  2. I = 2 の未定義値を NA にした。
  3. 同点の注記を変えた。

## 11. 変更・追加したファイル

- **追加**:
  - `src/final_v131/{final_lib,10_tests,11_ties,12_tables,13_plots,15_independent_check}.R`
  - `workflow/final_v131.smk`
  - `output/final_v131/`（約 0.2 MB）
  - `plot/Figures/final_v131/`（約 1.3 MB）
  - 本書
- **更新（文書のみ）**:
  - `docs/revision_summary.md`（§3 の注記、§7.2、§7.4、§10、§12）
  - `docs/figure5_review.md`（対応状況）
  - `plot/Figures/revision_bulk.md`（粒度、種名）
  - `plot/Figures/figure_index.md`（投稿用番号の対応）
  - `plot/Figures/paper_takeaway.md`（更新ブロックを追加）
  - `plot/Figures/DataAvailability.md`、`README.md`（種名、手順）
- **変更していない**:
  - 既存の図（`plot/Figures/main/*`、`plot/revision/*`）
  - 保存済みの結果
  - `output/verify_v131/`
  - 既存のコード
  - 別リポジトリと論文本体

## 12. 未解決点

1. **原稿本文**: 種名と Fig. 5 の記述を、論文本体で確認・差し替えること（このリポジトリの外）。
2. **散布図の作り直し**: Fig. 5a/b を作り直す場合、v1.3.1 では成分の符号が両種そろって反転し得る（寄生では成分 1・3・4）。既存の画像を使う限り問題はない。
3. **旧版の粒度図**: `plot/revision/RevFigS_bulk_granularity_*` の旧版は残してある。投稿には `plot/Figures/final_v131/` の版を使うこと。
4. **`wol` の列名**: `Y_*_wol` の列名の入れ替わり（ラベルのみ）は Figure 5 に影響しないので、変更していない。
