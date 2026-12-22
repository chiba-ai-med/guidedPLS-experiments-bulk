# Revision (BIOINF-2026-2613) — bulk RNA-seq の追加解析

作成日: 2026-12-08 / v2 改訂: 2026-12-09（比較方針の変更。§9 を参照）
実行方法: `snakemake revision --use-singularity -j 8 --rerun-triggers mtime`。
実行時間は、elwood000上で8並列・コンテナ `koki/guidedpls-experiments:20230502` を使い約3分（CPU時間は約21分、各ジョブのメモリは0.3 GB未満）。

このモジュールの出力先は `output/{sample}/revision/`、`output/revision/`、`plot/revision/` だけ。
既存の出力（`output/{sample}/*.RData`、`evaluation/`、`plot/Figures/main` など）は `ancient()` で保護しているので、上書きも再実行もされない。
`--rerun-triggers mtime` は必ず付ける。付けないと、既存パイプラインの provenance トリガーによって preprocess から再実行されてしまう。これは今回の変更前からそうなっていた。

## 0. 査読コメントとの対応

| 査読コメント | 今回の対応 | 主な出力 |
|---|---|---|
| R1-1 導出の不足（PLS/CCAとの関係） | §2で目的関数を明示した。CCA との関係は文章で説明する（guided-CCA は v2 で比較から外した。§9） | – |
| R1-2 スコアの定義 | §2でサンプルレベルとカテゴリレベルのスコアを区別して式にした | – |
| R1-5 / R2-5 FS・CFCの定義 | §3に式・入力・集約方法・解釈を記載した | `compare/enrichment.csv` |
| R1-7 / R2-1 metadataの粒度・不均衡、Cの要素表現 | §2で要素表現、§5で寄与の分解・粒度・不均衡シミュレーションを行った | `metadata/*`, `RevFigS_bulk_{granularity,category_weight,imbalance}` |
| R2-3 metadataのみのベースライン | metadata-aggregated PCA と aggregated PCA (LS) を、guidedPLS-experiments-sim と同じ定式化で追加した。label-only 参照も加えた | `RevFig_bulk_comparison_loro` |
| R2-3 metadata-guided CCA / Multi-block PLS | 追加実験はしない。Response で理由を説明する（§9） | `output/revision/archive_v1_with_guided_cca/`（v1 の結果） |
| R3 エラーバー・p値がない | 生物学的反復を単位にしたLORO感度解析を行った。p値は付けない（§4） | `summary_loro*.csv` |
| R1-minor2 seed | 乱数を使うのは不均衡シミュレーションだけ。seedは 20261208 + draw で、CSVに記録している | `imbalance_simulation.csv` |

## 1. 入力と前処理（全手法で共通）

- X（遺伝子×サンプル）: log10(TPM+1) の高変動遺伝子上位5,000を、遺伝子ごとに中心化したもの（`scaled_X_At`、`scaled_X_Pj`）。欠損値はない。サンプル方向のスケーリングはしていない。
- Y（サンプル×I）: metadata の指示行列。factor ごとの one-hot を列方向に連結したもので（parasitism は multi-hot）、列は At と Pj で共通（位置で対応）。
  - parasitism: I=7（time 3、wol 2、parasm 2）、rank(Y_c)=4。
  - grafting: I=11（time 9、graft 2）、rank(Y_c)=8。0d と alone は同じ列で、grafted = 1 − alone。
- 成分数: 全手法で k=4 に統一した。例外は二つ。
  - 元論文の guided-PCA は全列を次元として使っていた（7次元と11次元）。今回は k=4 版を主比較に使い、元の版は `guided_pca_all` として残した。
  - label-only 参照は k = 評価条件数。
- 符号と順序: 評価は |loading| の上位遺伝子で行うので符号に依存しない。成分の順序は CFC_set（§3）で扱う。
- 実装の注意: このリポジトリの guided-PLS（`src/Functions.R::.guidedPLS`）は、パッケージ版 `guidedPLS()` と違い、X と Y をサンプルごとに行標準化しない。本文の式はこのリポジトリの実装に合わせる必要がある。

## 2. 手法の定式化（R1-1, R1-2, R2-1）

A_s = scale_genes(Y_s^T X̃_s^T)（I × p_s）とする。各遺伝子を I 個のカテゴリ方向に中心化・標準化したもので、Y は**クラスサイズで正規化しない和**を使う。

- **要素表現（スケーリング前）**:
  R_s[c,g] = Σ_{i∈c} x̃_{gi} = n_{c,s}(x̄_{g,c} − x̄_g) なので、
  (R_1^T R_2)[g,h] = Σ_c Σ_{i∈c, j∈c} x̃^{At}_{gi} x̃^{Pj}_{hj}。
  これは同じラベルを持つ種間サンプルペアだけで積を足し合わせた「metadataで制限された cross-association」で、通常の cross-covariance ではない。
  カテゴリ c の寄与は平均偏差の積に n_{c,At}·n_{c,Pj} を掛けた大きさになる。その後に遺伝子ごとの標準化が入るので、この重みは部分的にしか打ち消されない。
- **guided-PLS**: C = A_1^T A_2、max tr(W_1^T C W_2) s.t. W_s^T W_s = I。解は C の SVD で W_1=U, W_2=V。
  I 個の共有カテゴリを「対応のとれた観測」とみなし、A_1、A_2 に PLS-SVD（Tucker inter-battery）を当てたものに相当する。目的関数は、カテゴリレベルのスコア A_1w_1 と A_2w_2 の（中心化済み）内積の和。
- **スコア**: サンプルレベルのスコアは Z_s = X̃_s^T W_s（n_s × k）で、図の散布図はこちら。カテゴリレベルのスコアは A_s W_s（I × k）。
- **rank の上限**: rank C ≤ min(rank A_1, rank A_2) ≤ I − 1。重なりのある factor を併用すると、さらに Y_c の rank まで下がる。
  実測値: parasitism は I=7 で rank 4、grafting は I=11 で rank 8。§5 の各スキームでも rank C = I − 1（time×parasitism だけ 6 → 5）。
- **metadata-aggregated PCA（主比較、sim と同じ定式化）**: `guidedPLS-experiments-sim` の `src/revision/methods.R::fit_aggpca`（commit 1ddad4d、docs/revision_methods_formulation.md §3）をそのまま移植した。sim の関数を `revision_validate.R` に逐語コピーし、スコアが一致することを確認している（unit: 差 0、LS: 相対差 < 1e−15）。
  1. カテゴリ平均 M_s = D_s^{-1} Y_s^T X̃_s^T（I × p_s）。**和ではなく平均**で、**遺伝子ごとの標準化はしない**。
  2. カテゴリ方向の中心化。カテゴリ平均の単純平均 μ_s を引く。
  3. ブロックスケーリング b_s = ‖M_s^c‖_F。種間のスケールの差を除く。
  4. [M_1^c/b_1, M_2^c/b_2] = V S L^T を SVD し、L を種ごとの L_1、L_2 に分ける。
  5. サンプルの射影: `aggpca` は Z_s = ((x − μ_s)/b_s) L_s diag(1/‖l_sj‖)。`aggpca_ls` は Z_s = ((x − μ_s)/b_s) L_s (L_s^T L_s)^{-1}（最小二乗射影）。
  - **FS/CFC に使う遺伝子重み**: スコアを定める射影行列 P_s（unit は L_s、LS は L_s(L_s^T L_s)^{-1}）の列を単位ノルムにしたもの。b_s はスカラーなので順位に影響しない。LS では列が混ざるので、unit とは順位が変わる。
  - **LS の重心一致の条件**: sim では「両種のカテゴリ重心が同じ座標 VS に一致する」性質があった。これが厳密に成り立つのは、k = rank[B_1 B_2] = rank B_1 = rank B_2 のときだけ。
    - grafting は rank が 8, 8, 8 で、k=8 なら一致する（相対差 8e−16）。主解析の k=4 では一致せず、相対差は 0.059。
    - parasitism の Y は複数の factor を並べた multi-hot なので、ブロックごとの rank は 4 だが結合 rank は 6 になる。この場合はどの k でも厳密には一致しない（k=4 で相対差 0.21）。
    - sim は one-hot で k = K−1 だったので、この違いが出なかった。
- **[感度] aggpca_genestd**: sim の定式化の手順2の後に、各遺伝子をカテゴリ方向に SD 1 に揃える処理だけを足したもの。guided-PLS と同じく、遺伝子重みには標準化空間の特異ベクトル L を使う。
  - L/s_g も試したが採用しなかった。カテゴリ間の SD がほぼ 0 の遺伝子の重みが極端に大きくなり、grafting の FS が 0.50 になったため。
- **[感度] agg_pca_yx**: v1 で `agg_pca` と呼んでいたもの。guided-PLS の入力 A_s（和、遺伝子ごとの標準化あり）を連結した [A_1, A_2] の SVD。sim の定式化とは別物なので、v2 で名前を変えた。
- **label-only contrast（参照）**: 各評価条件について、群内平均 − 群外平均をローディングとする。評価ラベルを直接読むので競合手法ではない。指標の性質を確かめるための参照として使う。
- **guided-PLS（クラスサイズ正規化 Y）**: Y の列を n_c で割る。既存の定義は置き換えず、感度解析としてだけ使う。
- **metadata-guided CCA**: v2 では比較対象から外した（§9）。コード（`fit_guided_cca`、`lw_tau`、`fit_all(..., with_cca=TRUE)`）と v1 の結果（`output/revision/archive_v1_with_guided_cca/`、commit 602e829）は保存している。
  - v1 で確認したこと:
    - τ=1 で guided-PLS に一致する。
    - Ledoit–Wolf τ を使うと FS は guided-PLS と同等かやや低い（parasitism 0.817、grafting merged 0.799）。
    - パッケージ版 `sumcor=TRUE`（λ=1e−6）は p ≫ n で退化する。

## 3. 評価指標の定義（R1-5, R2-5）

入力は二つ。

1. 手法ごと・種ごとのローディング W_s（p × k）
2. 評価条件 j ごとの DEG 集合 D_{s,j}

DEG 集合は、edgeR の GLM-LRT で「条件 j のサンプル vs それ以外」を比べ、FDR<0.05 かつ |logFC|>1 を満たす遺伝子とした。母集団は 5,000 HVG。

- **次元×条件の enrichment**: T_{s,d} = |W_s[:,d]| の上位 K=200 遺伝子とする。
  E_s[d,j] = −log10 p_{Fisher}(T_{s,d}, D_{s,j}; 片側 greater)。
- **Factor Specificity**: FS_{s,d} = E_(1) / (E_(1) + E_(2))（次元 d の中で1位と2位の値。E_(1)=0 なら 0）。
  FS = ½(mean_d FS_{At,d} + mean_d FS_{Pj,d})。値は 0.5（上位2条件が同点）から 1（1条件に特異的）の範囲。
- **Cross-species Factor Concordance**: 次元ごとの最良条件を b_s(d) = argmax_j E_s[d,j] とする。
  - CFC_index = (1/k) Σ_d 1[b_At(d) = b_Pj(d)]（元論文の定義）。At と Pj で同じ番号の次元を比べる。PCA や guided-PCA は種ごとに別々に分解するので、番号の対応に意味がない。
  - CFC_set = |{b_At(d)} ∩ {b_Pj(d)}| / k（新規）。次元の並び順に依存しない。全次元が同じ条件に偏った場合（RBH-PLS の grafting がこれで、CFC_index=1 になる）にもペナルティがかかる。
- **merged_duplicates**: grafting の「0d vs 残り」と「graft vs 残り」は同じサンプル分割なので、DEG 集合が完全に一致する（At 2,707 遺伝子で確認）。
  元の定義では、この2条件に対応する次元の FS が必ず 0.5 になる。重複条件を1つにまとめた（max を取る）値も併記した。
- **解釈上の注意**:
  - Fisher の p は遺伝子を単位にしている。遺伝子は独立ではないので、推論には使えない記述的スコアである。
  - −log10 p は DEG 集合の大きさとともに大きくなる。DEG が多い条件が最良になりやすい。
  - DEG 数の偏りは極端で、grafting の 2d–6d は At 0–4、Pj 0–25 しかない。parasitism の 3d は At 5、Pj 36、wol は Pj 30。
  - このため grafting で事実上評価できる条件は 0d/graft、1d、7d、14d の4つに限られる。
  - label-only 参照の FS が 0.74 / 0.65 と guided-PLS より低いのは、この性質による。FS と CFC は「単一の対比を正確に復元できたか」ではなく、「大きく互いに異なる DEG 集合を次元ごとに分けたか」を測る指標として読むべき。

## 4. 不確実性（R3）

- 独立な単位は**生物学的サンプル（ライブラリ）**とした。各群の反復数は parasitism で 3–6、grafting で 4。
- 共培養・接木組織のライブラリは、両種で同じ列名で現れる（ゲノムごとにリードを分けたもの）。これは1単位として扱い、両種から同時に除く。
- 単位数は parasitism 57、grafting 40。
- **LORO**: 1ライブラリを除くたびに、中心化・全手法・edgeR DEG・指標をすべて計算し直す。HVG 集合だけは全サンプルで選んだものに固定した（軽い情報漏れがある）。
- 報告している値:
  - 全データでの値
  - LORO の min–max と 5–95% 区間
  - 全データの値と一致した割合
  - 手法間のペア差（同じ除外ライブラリ同士で比べる）の符号の割合
- 報告していないもの:
  - p値・信頼区間: LORO の各回はライブラリを1つしか違えないので強く従属しており、信頼区間にはならない。
  - jackknife SE: FS と CFC は argmax や top-K に基づく非平滑な統計量で、jackknife の分散公式が成り立たない。
  - 遺伝子やリードを反復とみなす検定: 疑似反復になる。
- 不均衡シミュレーションの20回は、同じデータの再サンプリングであって独立な反復ではない。

## 5. 結果

### 5.1 手法比較（全データ値 [LORO min–max]）

| | parasitism FS | CFC_index | CFC_set | grafting FS (orig / merged) | CFC_index | CFC_set |
|---|---|---|---|---|---|---|
| guided-PLS | 0.844 [0.78, 0.88] | 1.00 [0.75, 1] | 1.00 [0.75, 1] | 0.787 / 0.911 [0.78, 0.94] | 1.00 [0.5, 1] | 1.00 [0.5, 1] |
| metadata-aggregated PCA | 0.702 [0.62, 0.77] | 0.25 [0, 0.5] | 0.50 [0.25, 0.5] | 0.711 / 0.796 [0.75, 0.86] | 0.75 [0.75, 1] | 0.75 [0.75, 1] |
| metadata-aggregated PCA (LS) | 0.681 [0.57, 0.72] | 0.25 [0, 0.75] | 0.50 [0.25, 0.75] | 0.700 / 0.775 [0.74, 0.86] | 1.00 [0.75, 1] | 0.75 [0.75, 1] |
| RBH-PLS | 0.554 | 0.00 | 0.00 | 0.500 / 0.790 | 1.00* | 0.25 |
| guided-PCA (k=4) | 0.655 | 0.25 | 0.75 | 0.677 / 0.769 | 0.75 | 0.75 |
| PCA | 0.733 | 0.00 | 0.50 | 0.681 / 0.739 | 0.50 | 0.75 |
| [感度] guided-PLS, 正規化 Y | 0.887 | 0.75 | 0.75 | 0.742 / 0.867 | 1.00 | 1.00 |
| [感度] aggregated PCA + 遺伝子標準化 | 0.899 | 0.75 | 0.75 | 0.735 / 0.860 | 1.00 | 1.00 |
| [感度] agg_pca_yx（v1 の agg_pca） | 0.862 | 0.75 | 0.75 | 0.784 / 0.909 | 1.00 | 1.00 |
| [参照] label-only | 0.738 | 0.60 | 0.60 | 0.647 / 0.748 | 0.70 | 0.40 |

\* 全次元が 0d に偏っている。

LORO のペア差（guided-PLS − 比較手法。FS について guided-PLS が上回った割合）:

- 対 RBH-PLS・guided-PCA(k=4)・PCA: parasitism 100% / 100% / 100%、grafting 100% / 100% / 93%。
- 対 metadata-aggregated PCA:
  - FS: parasitism 100%（差 +0.06 から +0.24）、grafting 88%（merged では 98%、差 −0.02 から +0.14）。
  - CFC_index: parasitism 100%。grafting では上 18%、同 43%、下 40%。
- 対 metadata-aggregated PCA (LS):
  - FS: parasitism 100%（差 +0.12 から +0.27）、grafting merged 98%。
  - CFC_index: parasitism 上 91%、同 9%。grafting では上 3%、同 58%、下 40%。
- 対 [感度] 遺伝子標準化版: FS で guided-PLS が上回ったのは parasitism 16%（84% は下回る。差 −0.11 から +0.07）、grafting 73–75%。

**解釈**:

- guided-PLS が種内手法（PCA、guided-PCA）や RBH-PLS より高い FS と CFC を示す結果は、反復を除いても安定している（v1 と同じ）。
- sim と同じ定式化の metadata-aggregated PCA に対しては、bulk では guided-PLS が FS で明確に上回った。parasitism では CFC でも上回った。grafting の CFC はほぼ同等。
  - sim では aggregated PCA が同等以上だった。bulk では結論が逆になる。
- この差の大部分は、分解の仕方（クロス積 SVD か連結 SVD か）ではなく、**遺伝子ごとの標準化**で説明できる。
  - aggregated PCA に遺伝子標準化だけを加えると、FS は parasitism 0.70 → 0.90、grafting merged 0.80 → 0.86 になり、guided-PLS と同程度になる。
  - guided-PLS の入力をそのまま連結した v1 版（agg_pca_yx）も guided-PLS とほぼ同じ。
  - 標準化しないと、log TPM の分散が大きい遺伝子が上位を占める。sim のデータは特徴量のスケールがほぼ揃っていたため、この差が出なかったと考えられる。
- したがって R2 への答えは次のとおり。
  - bulk での性能の大部分は、共有 metadata によるカテゴリ集約と、遺伝子ごとの標準化に由来する。
  - 同じ前処理の下では、クロス積 SVD 固有の上乗せは小さい（データセットによって符号が変わる）。
- LS 射影は bulk の FS/CFC をほとんど改善しない。sim で効いた「重心の一致」は、k=4 < rank の bulk では成り立たない（§2）。

### 5.2 metadata の構造（R1-7, R2-1）

- **2値 factor 内の不均衡は相殺される**: X̃ を遺伝子中心化しているので、Σ_{i∈c} x̃ = −Σ_{i∉c} x̃ が成り立つ。補完関係にある列（wt/wol、wPj/woPj、grafted/alone）は、n が違っても（例: 26 と 19）A の行ノルムが一致する。
- **factor 間・カテゴリ間の重み**: 生の行ノルムは n_c × 平均偏差に比例する。
  - parasitism では、2値 factor（n=19–26）の生ノルムが 267–278、time（n=14–16）が 125–188。
  - 遺伝子ごとの標準化の後で、C への重みの比率（‖a_c‖‖b_c‖ の比率）は 0.08–0.17。
  - grafting は全カテゴリ n=4 で均衡しているが、重みの比率は 0.045–0.153 とばらつく。これは生物学的な効果の大きさを反映している。
  - leave-one-category-out で部分空間が最も大きく変わったのは 14d（0.25）と 1d（0.19）。
- **不均衡シミュレーション**（grafting、9時点のうち3時点を反復1つに減らす、20回）:
  - 減らしたカテゴリが次元の最良条件として拾われる割合（capture）、全データ → 不均衡:

    | 手法 | capture | FS（平均） |
    |---|---|---|
    | guided-PLS | 0.40 → 0.225 | 0.911 → 0.846（範囲 0.63–0.95） |
    | 正規化版 | 0.40 → 0.433 | 0.867 → 0.903 |
    | aggregated PCA | 0.342 → 0.433 | 0.796 → 0.817 |
    | aggregated PCA (LS) | 0.283 → 0.458 | 0.775 → 0.817 |

  - 結論: 和で集約する guided-PLS では、反復の少ないカテゴリが過小に表現される。カテゴリ平均を使う手法（正規化版、aggregated PCA）は不均衡に頑健で、この点は sim と一致する。
  - ただし正規化版は、全データの parasitism で CFC が 1.00 から 0.75 に下がる。どちらにも長所と短所がある。
- **粒度**（`summary_granularity.csv`）:
  - 情報を持つ成分数は rank C = I−1 で決まる。
  - **I = 2 の guided-PLS（正規化版も）は順位付け不能**（2026-12-22 更新）。各遺伝子の標準化後のカテゴリプロファイルが ±1/√2 になり、荷重の絶対値が全遺伝子で等しいので、top-200 による FS・CFC は定義できない。出版用の表（`output/final_v131/tables/granularity_publication.csv`）では NA とし、理由列を付けた。
  - 単一の2値 factor（k=1）では、その factor が両種で DEG を持っていないと CFC=0 になる。例: aggregated PCA の wol（Pj の DEG は 30 しかない）。
  - parasitism で time だけ（I=3）だと CFC_index は 0.5。factor を組み合わせる（I=7）と 1.0 になる。
  - 細かい time×parasitism（I=6）では 0.5（正規化版は 0.75）。
  - grafting の time9 は FS 0.825 / CFC 1、coarse3（k=2）は 0.918 / 1。graft だけ（k=1）の guided-PLS は順位付け不能（以前の 0.597 / 0 は同値の並びで偶然決まった値）。
  - aggregated PCA (unit / LS) と比べると、I=2 の単一 factor（parasitism、wol、graft）では guided-PLS 側が定義できないので比較しない（aggregated PCA の FS は 0.96 / 0.79 / 0.92）。I ≥ 3 では、すべてのスキームで guided-PLS の FS が高い（差 +0.08 から +0.18）。
  - カテゴリを増やせばよいわけではない。必要なのは、両種で信号のある factor を十分な rank で与えること。

## 6. 推論上の限界

- 各データセットは1実験・1バッチ。反復は 3–6 だけで、LORO は感度解析にすぎない。手法間の差に統計的有意性は主張できない。
- 評価の参照（DEG）と guided 系手法は、同じラベルと同じサンプルを使う。LORO でも DEG を再推定しているので、この循環性は解消されない。
- 次の3つは同じデータ・同じラベル情報を使う手法同士の比較で、外部の正解で検証したものではない。
  - FS・CFC で guided-PLS > aggregated PCA（遺伝子標準化を加えるとほぼ同等）
  - 種内手法・RBH-PLS に対する差
  - 種内手法・RBH-PLS にはラベル情報が無い（RBH-PLS、PCA）か、種間の対応が無い。この点で比較は非対称。
- 共培養・接木のライブラリは両種で共有されている（ライブラリ単位で部分的に対応がある）。どの手法もこの対応を使っていないが、完全に unpaired なデータとは言えない。R2-2 と同じ論点。
  - At のみ / Pj のみ / 共有: parasitism 19 / 12 / 26、grafting 4 / 4 / 32。
  - 対応を使っていないことは、Pj の ID を付け替えて並びを変える検査で確認した（`docs/final_revision_v131.md` §13.2）。

## 7. 既存コード・データについて確認が必要な点（変更はしていない）

1. （2026-12-22 修正済み）`preprocess_parasitism1.R`: `Y_*_wol` の列名が実際の中身と入れ替わっていた（列 "wt" に wol サンプルが入っていた）。
   - 列名を At `wol` / `wt`、Pj `wol` / `non_wol` に直した。Pj 単独培養（宿主なし、12 サンプル）は `non_wol` 側に入る。
   - DEG、分解、FS、CFC は不変であることを確認した。カテゴリ寄与の表と図は修正版を `output/final_v131/`、`plot/Figures/final_v131/` に置いた。
2. （2026-12-22 訂正済み）parasitism の寄生植物は *Phtheirospermum japonicum*。提供元の `data/naist/README.txt`（「Pj (コシオガマ、寄生植物)」）、遺伝子 ID `Pjv1_*`、RBH 表の README（「ArabidopsisとP.japonicum(コシオガマ)」）で確認し、`DataAvailability.md` と `README.md` を直した。
3. 元の guided-PCA の評価は rank を超える次元（parasitism 5–7、grafting 9–11）を含む。これらは零空間のベクトルで数値的に任意なので、FS は再現しない（再計算すると parasitism で 0.095 ずれる）。k=4 版（またはランク内の次元だけ）への置き換えを推奨する。
4. grafting の 0d と graft は同じ対比なので、本文の FS（0.77–0.80 など）は構造的に下がっている。merged 版の併記を推奨する。

## 8. Reviewer 3 が挙げた手法の扱い（今回は実装しない）

| 手法 | 必要な対応関係 | このデータへの適用可能性と必要な作業 |
|---|---|---|
| multi-domain / joint NMF（iNMF など） | 共通サンプルか共通特徴 | どちらも無い。カテゴリ集約行列（I × p、非負・非中心化）に当てれば「metadata-aggregated NMF」になる。aggregated PCA の非負版にあたる。rank ≤ I なので k ≤ 7/11。実装は1日程度 |
| JIVE / multi-block PCA | 共通サンプル（列） | 集約行列 [A_1; A_2] を I 列の共通「サンプル」として当てられる。joint 部分は aggregated PCA にほぼ相当する。I=7/11 では順列による rank 推定が不安定（r.jive、CRAN） |
| LMF | 共通サンプル（行列分解で行または列を共有） | JIVE と同じ扱い。どの LMF を指すかを特定する必要がある |
| MOCSS | 対応のとれたサンプル（深層の共有・特異表現） | unpaired の bulk には適用できない（共有ライブラリだけを使うと別の paired タスクになる）。Python/GPU 環境と、n≈40 での学習の妥当性が課題 |

いずれも、サンプルの対応が無い bulk データでは metadata 集約を経由するしかない。その場合、今回の metadata-aggregated PCA と同じ枠組みの変種になる。

## 9. 比較方針の変更（v2、2026-12-09）と Response to Reviewers 用の要点

guidedPLS-experiments-sim の追加実験の結果を受けて、全ベンチマーク共通で次のように決めた。

- **metadata-guided CCA**: 追加実験の対象から外し、本文の比較にも含めない。
  - sim では、高次元での数値計算上の問題（±固有値対の重複選択、p≈n での特異性）、正則化パラメータへの強い依存、高い計算コストが確認された。
  - R2 はこの手法を候補として例示しただけで、必須の要求ではない。
  - diagonal integration 用の guided-CCA は標準的な CCA そのものではなく、独自に定式化した派生手法である。
  - Response には、実際に検討したが上の理由で採用しなかったと書く。bulk の v1 結果（Ledoit–Wolf τ で FS は guided-PLS と同等かやや低い）は補足として示せる。
  - コードと v1 結果は保存している（§2）。
- **Multi-block PLS**: 追加実験はしない。
  - 標準的な Multi-block PLS は対応する観測サンプルを必要とするので、diagonal integration には直接は使えない。
  - metadata カテゴリで集約した行列に PLS を当てる場合、定式化によっては guided-PLS と数学的に等価か、非常に近い手法になる（§2: guided-PLS はカテゴリを対応のとれた観測とみなした PLS-SVD）。
- **metadata-aggregated PCA**: 主比較として残し、sim と同じ定式化（unit / LS）で実装した（§2, §5）。
- その他（粒度・不均衡の感度解析、LORO による不確実性評価）は変更していない。

## ファイル

- `src/revision_functions.R`: 手法・指標の共通関数
- `src/revision_validate.R`: 元の出力の再現確認と、sim 版 aggregated PCA との一致確認（`output/{sample}/revision/validation.csv`、全項目 OK）
- `src/revision_compare.R`: 全データでの比較
- `src/revision_loro.R`: LORO（8チャンク）
- `src/revision_metadata.R`: 寄与・粒度・不均衡
- `src/revision_summary.R`: 集計表と図
- `docs/revision_summary.md`: 論文改訂用のまとめ（数値・主張・限界・未完了事項）
- `workflow/revision.smk`: ルール定義。`Snakefile` から include している
- 集計表: `output/revision/summary_{full_data,loro,loro_paired_difference,granularity,category_contribution,imbalance}.csv`
- 図: `plot/revision/RevFig_bulk_comparison_loro`（主図の候補）、`RevFigS_bulk_*`（補足図）。v1 の CCA τ パスの図は archive に移した
- v1 アーカイブ（guided-CCA を含む）: `output/revision/archive_v1_with_guided_cca/`
