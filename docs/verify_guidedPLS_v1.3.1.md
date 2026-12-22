# guidedPLS 1.3.1 による bulk 解析の再計算と旧結果との照合

作成: 2026-12-22
対象: `chiba-ai-med/guidedPLS-experiments-bulk`（main = `3945096`、作業ツリーはクリーン）
比較元: 同じ HEAD の保存済み出力（`output/{sample}/guided_pls.RData`、`output/{sample}/evaluation/`、`output/{sample}/revision/`、`output/revision/summary_*.csv`）。旧 v1 アーカイブ（`archive_v1_with_guided_cca`）は比較に使っていない。
出力: `output/verify_v131/`。スクリプト: `src/verify_v131/`、`workflow/verify_v131.smk`。

## 1. 結論

1. **前回の論文用数値は、ほぼすべて v1.3.1 で再現した。**
   - 本解析と `revision/compare`、LORO の全 548 行、カテゴリ寄与、スペクトルが該当する。
   - 本解析は、特異値・重み・スコア・相関・p・BH q・enrichment・FS・CFC_index・CFC_set のすべてで許容誤差内だった。
   - 差は符号の反転だけで、top-200 遺伝子集合と最良条件は完全に一致した。
2. **一致しなかったのは、top-200 の境界が「完全な同値（タイ）」の中に落ちる行だけである。** 該当は次の3つ。
   - 粒度解析の I=2 スキーム（parasitism、wol、graft）の guided-PLS と正規化 Y 版。I=2 では全 5,000 遺伝子の |重み| が同値になる。
   - 接木の不均衡シミュレーションの draw 1 と 20（guided-PLS）。
   - LORO の 1 fold。v1.3.1 では一致し、旧コードを新環境で再実行したときだけ差が出た。

   これらはどの集合が選ばれるかが丸め誤差で決まり、元のコンテナで v1.3.1 を動かしても変わる。保存値は、元のコンテナで旧コードを動かした場合にだけ再現する。

   実装の誤りではなく、評価（同値を含む top-K 選択）が一意に決まらないことによる差である。ただし、I=2 の guided-PLS の FS・CFC は値そのものに意味がない。査読対応資料の記述は修正が必要（§7）。
3. **計算時間**（中央値、1 スレッド、同一コンテナ）
   - 本解析の分解: 約 0.95 秒 → 約 0.9 ms で、約 1,000 倍速く、1 回あたり約 0.95 秒短縮した。
   - 本解析ジョブ全体（前処理・スコア・相関検定を含む）: 約 4.1 秒 → 約 3.1 秒（1.30〜1.31 倍）。残り約 3 秒は相関検定である。
   - 査読対応の分解（旧 QR 対 v1.3.1 QR）: 1.7〜2.6 ms → 0.6〜0.9 ms で、1 回あたり 1〜2 ms の短縮。
   - aggrPCA は unit が 1.4〜1.9 倍速くなった。LS は parasitism で 1.2 倍速く、grafting では 0.83 倍と遅くなった。

## 2. 実行環境と比較条件

| 項目 | 内容 |
|---|---|
| 計算（新旧とも） | `docker://ghcr.io/rikenbit/guidedpls:e6c1678`。v1.3.1 のコミットから CI が作ったイメージで、digest は `sha256:626548fb…`（`latest` と同じ） |
| 中の guidedPLS | 1.3.1。名前空間の 42 オブジェクトを deparse して比べ、GitHub Release の tarball（sha256 `40bb025d…4059f1`）と完全一致した |
| R / BLAS（GHCR） | R-devel（2026-12-15 r91103）、OpenBLAS 0.3.32 pthread、irlba 2.4.1、Matrix 1.7.8 |
| 元のコンテナ | `docker://koki/guidedpls-experiments:20230502`（R 4.3.0、edgeR 3.42.0、OpenBLAS 0.3.20、irlba 2.3.5.1）。GHCR イメージに edgeR が無いため、次の用途だけに使った。<br>・保存 DEG の読み出し<br>・fold ごとの DEG<br>・集計図の作成<br>・環境要因の切り分け（§5.6） |
| 元のコンテナでの v1.3.1 | Release の tarball を隔離ライブラリ `output/verify_v131/Rlib_orig` に入れて使った。コンテナ自体と、その中の guidedPLS 0.99.0 は変更していない |
| スレッド | すべてのジョブで `OPENBLAS_NUM_THREADS=1`、`OMP_NUM_THREADS=1` |
| CPU | AMD EPYC 9354（32 コア）、elwood000。計時中の loadavg は 3.2〜6.4 で、他ユーザーのジョブがあった |
| 版の確認 | 各ジョブの R 内で `stopifnot(as.character(packageVersion("guidedPLS")) == "1.3.1")` を実行した。読込先と `sessionInfo()` は各出力の `sessionInfo*.txt` にある |
| 実行方法 | `snakemake -s workflow/verify_v131.smk --use-singularity -j 8`（48 ジョブ）、`… origenv_all`（27 ジョブ）。いずれも事前に dry-run でジョブ一覧を確認した |

- 再利用し、再計算していないもの: 前処理済みデータ、HVG、全データ DEG、RBH-PLS、guided-PCA、PCA、ラベル参照、`aggpca_genestd`、`agg_pca_yx`。guided-CCA と MB-PLS は実行も変更もしていない。
- `snakemake all` と `revision` は実行していない。
- 保存済み 93 ファイルの sha256 は、実行の前後で不変だった（`output/verify_v131/env/baseline_sha256_{before,final}.txt`）。

## 3. 実装の切り替え（解析条件は旧のまま）

- **本解析**（`src/Functions.R` の `.guidedPLS()`）
  - 関数本体はそのまま使い、`irlba(t(YX1) %*% YX2, k)` の 1 行だけを v1.3.1 の `.qrCrossSVD(YX1, YX2, k)` に置き換えた。置き換えが 1 か所だけで、ほかの行が同一であることはスクリプト内で検査している。
  - 入力は bulk の前処理のまま（サンプル × 遺伝子の X と元の Y から `A = scale(t(Y) %*% X)`）で、k = 4、`cortest=TRUE`。
  - 以下、これを「bulk の前処理 + v1.3.1 の QR」と呼ぶ。`.qrCrossSVD` は内部関数なので、`getFromNamespace` で取得し、引数名 `(YX1, YX2, k)` を確認してから使った。
  - 旧 irlba の再実行では `set.seed(1)` を使った。保存済みの実行では seed は固定されていなかった。
- **査読対応**（`src/revision_functions.R`）
  - `.YX()`（転置、非有限値を 0 にする処理、classnorm）はそのまま使い、分解だけを `.qrCrossSVD` に替えた。
  - 共有関数は変更していない。
  - スペクトルは `k_full = min(nrow(A1), ncol(A1), ncol(A2))` で全コア特異値を取り、k は従来の判定式で決めた。
  - `revision_metadata.R` は本文をそのまま使い、置換箇所の数を検査したうえで置換した。差分は `metadata/*/*_revision_metadata.diff.txt` にある。
- **Metadata-aggregated PCA**
  - `guidedPLS::aggrPCA(t(Xc1), t(Xc2), Y1, Y2, k, proj="unit"/"ls")` を使い、評価用の重みは `W = .unit_cols(P)` とした。
  - 旧 bulk は列の位置でカテゴリを対応させ、aggrPCA は列名で対応させる。そこで、両種のコピーに共通の一意名 `cat01…` を付けた。元の名前との対応表は `full/*/aggrpca_categories.csv` と `metadata/*/v131/aggrpca_categories.csv` に保存した。
  - 対応表の例: parasitism の At `wPj`/`woPj` ↔ Pj `wAt`/`woAt`、time×parasitism の `1dxwPj` ↔ `1dxwAt` など。
  - 全データで使ったカテゴリ数は、parasitism 7（rank 6）、grafting 11（rank 8）。全設定で k は要求どおりだった。
  - 片側だけ、または両側とも空のカテゴリは、全データ・LORO 194 fit・粒度・不均衡のどこにも無かった。したがって、カテゴリや k が黙って減った箇所はない。
- **公開 API**（参考）
  - 公開 API `guidedPLS()` は X と Y をサンプル行ごとに標準化してから集約するため、bulk の定義とは別物である。
  - 一致判定にも速度比にも使っていない（§8）。

## 4. 一致判定の方法

- 保存値との比較を第一にした。保存されていない中間値（LORO の重み、aggrPCA の μ・b・L・P など）は、同じ環境で旧コードを再実行して照合した。
- 連続値の判定: `|a−b| ≤ 1e−8 + 1e−6·max(|a|,|b|)`。閾値は事前に決め、変更していない。
  - 完全一致数、最大絶対差・最大相対差、超過数、NA・NaN・Inf の位置を記録した。
- 符号: 成分ごとに、両種を同時に1つの符号でそろえた。補正前の値も `*_raw` として残した。p 値と q 値には符号を掛けていない。
- 成分の対応: 成分順の対応、主角、隣接特異値の相対ギャップも記録した。全比較で順序は恒等で、|cos| は 1。相対ギャップの最小値は全データで 0.031、LORO で 0.0096。
- 行の突き合わせ: データ・手法・条件セット・成分・除外ライブラリ・反復をキーにし、欠落・重複・余分な行を数えた。結果はすべて 0 件。
- 離散結果の比較: 次の項目は完全一致で判定した。
  - 各成分の |重み| 上位 200 遺伝子の集合と、200 位/201 位の差
  - enrichment（−log10 p）
  - 最良条件
  - FS（種別・平均）、CFC_index、CFC_set

## 5. 結果

### 5.1 小規模の確認（`small/`）

固定 seed の小行列で 3 ケースを確認した。

- ケース: 複数ラベル（k=3）、k=1、ランク不足（カテゴリの重複、k=4）。いずれも種間で列名が異なる。
- 照合した工程: 入力 → 集約（μ・b）→ 分解 → 射影（P）→ 重み → スコア → top 集合。旧実装、v1.3.1、明示的な `svd(t(A1) %*% A2)` を相互に比べた。
- 結果: 全工程が許容誤差内だった。
  - 符号をそろえた後の最大差は、重みで 1e−13 程度、公開 API の qr 対 svd のスコアで 1.5e−11。
  - ランク不足ケースの第 4 成分はゼロ成分（特異ベクトルが不定）なので、値の比較から除いて件数だけを記録した。
- 例外: ランク不足ケースの LS（k=4）は、新旧とも停止した。
  - 旧: `solve` で「計算上特異」。
  - 新: 「k ≤ 3 にすること」という説明つきのエラー。
  - 一致の扱いとはしていない。

### 5.2 全データ（`full/{sample}/`）

**本解析**（`guided_pls.RData`、保存値 vs v1.3.1）は、すべて許容誤差内だった。

- 最大絶対差: parasitism 7.3e−12、grafting 6.4e−12。最も大きいのは d で、相対差は 1e−15 程度。
- 相関の最大相対差は 7.4e−11、p・q の最大相対差は 4.7e−13 以下だった。
- q < 0.05 / 0.1 の判定は 1 件も変わらなかった。
- top-200、および max|loading| の上位 100 / 200 / 500 遺伝子集合は、全成分で同一だった。
- FS・CFC は保存 CSV と一致した。

| データ | FS_At | FS_Pj | FS | CFC_index | CFC_set | 最良条件（At = Pj） |
|---|---|---|---|---|---|---|
| parasitism | 0.8511 | 0.8368 | 0.8440 | 1 | 1 | parasm;7d;wol;3d |
| grafting | 0.8016 | 0.7719 | 0.7868 | 1 | 1 | 0d;1d;14d;7d |

5,000 遺伝子全体の |重み| の順位には入れ替わりがある。ただし、これは保存値と旧コード再実行の間でも同じように起きている。要素ごとの値は許容誤差内なので、ほぼ同値の遺伝子同士の入れ替わりであり、top-200 には影響しない。

**`revision/compare`**（guided_pls、guided_pls_classnorm、aggpca、aggpca_ls）も、すべて許容誤差内だった。

- 保存済みの重み（`loadings.RData`）との比較で、最大相対差は 5e−10 以下だった。
- aggrPCA の μ・b・d・L は、旧実装の再実行と完全一致した（差 0）。P・スコア・重心の差は 1e−14 以下だった。
- 指標行（parasitism 4 行、grafting 8 行。original と merged_duplicates を区別）と enrichment は全件一致した。
  - FS の例: guided-PLS 0.8440 / 0.7868 / 0.9114（merged）、aggPCA 0.7023 / 0.7108 / 0.7958、LS 0.6810 / 0.6996 / 0.7748。

### 5.3 LORO（`loro_compare/`）

- 除外数は parasitism 57、grafting 40。共有ライブラリは両種から同時に除き、HVG は固定した。
- fold ごとの DEG は、元のコンテナで従来の edgeR 設定により 1 回だけ計算し、キャッシュした（`loro_deg/`）。全データの DEG では代用していない。
- 保存値 vs v1.3.1: parasitism 228 行、grafting 320 行の全行が一致した。FS の最大差は 1e−15、最良条件・CFC は完全一致。
- 旧コードを GHCR 環境で再実行した場合だけ、grafting の 1 fold（`L1_Gra14bo2`、guided_pls の original / merged の 2 行）が保存値と異なった。
  - At の FS は 0.795 → 0.805、最良条件が 1 つ変わった。
  - 第 3 成分の 200〜203 位の 4 遺伝子は、`.YX` で標準化した後のカテゴリ方向のプロファイルが完全に同一で、|重み| は数学的に同値である。どの遺伝子が 200 位に入るかは最下位ビットで決まる（§5.7）。

### 5.4 metadata（`metadata/`）と集計（`summary/`、`tables_compare_*.csv`）

一致したもの:

- カテゴリ寄与（leave-one-category-out の部分空間変化を含む）とスペクトル（k_full）は、新旧・両環境とも保存値と一致した。
- 不均衡シミュレーションの draw（seed 20261208 + r、減らした時点、残す反復番号）は 20 回とも一致した。
- 集計表は、`summary_full_data`、`summary_loro`、`summary_loro_paired_difference`、`summary_category_contribution` が全セル一致した。LORO の範囲・分位点・ペア差の割合も含む。

一致しなかったもの:

| 表 | 差のある行 | 内容 |
|---|---|---|
| `summary_granularity` | I=2 の 3 スキームの guided_pls と guided_pls_classnorm、計 6 行 | 例: grafting の graft で guided-PLS の FS が 0.597 → 0.741、parasitism の parasitism で 0.746 → 0.651。I=2 では全 5,000 遺伝子の |重み| が同値で、top-200 は任意に決まる |
| `summary_imbalance` | guided_pls の `FS_imb_mean` | 0.8457 → 0.8476（GHCR）。元のコンテナでの v1.3.1 では 0.846。min・max・capture・CFC は不変 |
| `imbalance_simulation` | draw 1 と 20 の guided_pls | draw 1: FS 0.890 → 0.928、draw 20: 0.927 → 0.925。第 3 成分の 200 位に、18〜20 遺伝子の完全同値が重なっている |

### 5.5 v1.3.1 で再計算した集計と図

`summary/` には、v1.3.1 による集計表と図（`summary/plot/`）がある。`plot/revision/` の既存の図は変更していない。

対象 4 手法以外の行は、保存値をそのまま再利用した。各行の由来は `shadow/provenance.csv` と `loro_compare/loro_provenance.csv` に記録した。

### 5.6 環境要因の切り分け（`env_matrix/env_matrix_summary.csv`）

保存値と異なる行の数を、環境とコードの組み合わせごとに数えた。

| | 旧コード | v1.3.1 |
|---|---|---|
| 元のコンテナ（R 4.3.0 / OpenBLAS 0.3.20） | **全表 0 行**。無改変の `revision_metadata.R` でも 0 行で、1 スレッドでも既定スレッド数でも同じ | I=2 の粒度 5 行、不均衡 2 行 |
| GHCR（R-devel / OpenBLAS 0.3.32） | I=2 の粒度 8 行、不均衡 2 行、LORO 2 行 | I=2 の粒度 8 行、不均衡 2 行 |

差のある行は、すべて §5.7 の同値のケースである。同値でない行（全データ、compare、LORO のほぼ全部、寄与、スペクトル、不均衡の 18 回、I ≥ 3 の粒度）は、4 つの組み合わせのすべてで一致した。

### 5.7 同値（タイ）について

- **I=2**: 各遺伝子の `.YX` 列は 2 行の標準化なので、値は ±1/√2 になる。そのため C は階数 1 で、重みの絶対値は全遺伝子で等しい（有効数字 12 桁で確認）。top-200 は定義できない。
- **I ≥ 3**: 2 カテゴリだけで発現する遺伝子など、標準化後のプロファイルが同一の遺伝子群がある。grafting の全データでは 42 遺伝子が該当する。そうした群が 200 位をまたぐと、集合が決まらない。
  - LORO で境界が同値だった成分: grafting で guided_pls 4、classnorm 1、aggpca 4、aggpca_ls 3。parasitism では 0。
  - 全データでは 0（境界の相対差の最小値は 4.7e−6）。
- 判定基準は変えていない。これらは「許容誤差内」とは扱わず、離散結果の差として報告した。

## 6. 計算時間（`timing/timing_summary.csv`、生データは `timing_raw.csv`）

計測条件:

- GHCR イメージ、1 スレッド。新旧とも同じプロセス・同じ入力・同じ k で計測した。
- ウォームアップを 1 回行い、その後 7 回計測した。新旧の順序は回ごとに交互に入れ替えた。
- 短い処理は 1 バッチが 0.5 秒以上になるよう内部で繰り返し、1 回あたりに換算した。
- 読み書き・起動・LORO の DEG の時間は含めていない。

単位は秒（中央値と IQR）、倍率 = 旧の中央値 ÷ 新の中央値。

| データ | 処理 | 旧 | v1.3.1 | 短縮 | 倍率 |
|---|---|---|---|---|---|
| parasitism | 本解析の分解: 大行列 + irlba 対 QR | 0.949（0.945–0.967） | 0.00093（0.00093–0.00107） | 0.948 | 1022 |
| grafting | 同上 | 0.953（0.921–0.962） | 0.00089（0.00088–0.00089） | 0.952 | 1071 |
| parasitism | 本解析の全体: 前処理・スコア・相関検定込み | 4.093（4.082–4.119） | 3.113（3.099–3.119） | 0.980 | 1.31 |
| grafting | 同上 | 4.078（4.071–4.094） | 3.135（3.121–3.158） | 0.943 | 1.30 |
| parasitism | 査読対応の分解: 旧 QR 対 v1.3.1 QR | 0.00171 | 0.00064 | 0.0011 | 2.68 |
| grafting | 同上 | 0.00264 | 0.00088 | 0.0018 | 3.01 |
| parasitism | 査読対応の fit（`.YX` 込み） | 0.0295 | 0.0290 | 0.0005 | 1.02 |
| grafting | 同上 | 0.0322 | 0.0312 | 0.0010 | 1.03 |
| parasitism | aggrPCA unit（W・スコア・重心まで） | 0.0102 | 0.0055 | 0.0047 | 1.85 |
| grafting | 同上 | 0.0101 | 0.0071 | 0.0030 | 1.42 |
| parasitism | aggrPCA LS | 0.0088 | 0.0073 | 0.0015 | 1.20 |
| grafting | 同上 | 0.0100 | 0.0120 | −0.0020 | 0.83（遅くなった） |

- 本解析ジョブ全体の残り約 3.1 秒は、相関検定（`cor.test` を 4 成分 × 2 種 × 5,000 遺伝子 = 40,000 回）による。
- 旧方式は 5,000 × 5,000 の密行列（約 200 MB）を作るが、QR では作らない。メモリは今回測っていない。参考として、元のパイプラインの benchmark（旧方式、マルチスレッド）では、ジョブの max_rss は約 830 MB だった。
- 査読対応の短縮は 1 回あたり 1〜2 ms である。LORO 全体（97 fold × 2 手法）でも 0.3 秒程度で、実用上の差はない。
- aggrPCA の LS が grafting で遅くなったのは、入力の検査とカテゴリ照合の固定費が上回ったためとみられる。原因は詳しく調べていない。

## 7. 論文・図表・査読回答への影響

- **本文の主図（Figure 2・3）と元の評価 CSV**: 修正不要。本解析の数値はすべて再現した。
- **査読対応の主表・主図**: 修正不要。
  - 対象: `summary_full_data`、LORO の表、`RevFig_bulk_comparison_loro`、`RevFigS_bulk_paired_difference_loro`、enrichment のヒートマップ、カテゴリ重み。
  - v1.3.1 でも数値は同一だった。
- **粒度の表と図**（`docs/revision_summary.md` §7.2、`RevFigS_bulk_granularity_*`）: **修正を推奨する。**
  - I=2 の guided-PLS と正規化 Y 版の FS・CFC（parasitism 0.746 / wol 0.655 / graft 0.597 など）は、全遺伝子が同値の中から丸め誤差で top-200 を選んだ値である。手法の性能としての意味はない。
  - 「NA（I=2 では guided-PLS の遺伝子重みが全て等しく、top-K が定まらない）」に置き換えることを推奨する。
  - 「I=2 では aggregated PCA が上回った」という文は、「I=2 では guided-PLS は遺伝子を順位付けできない」に改める。こちらの方が正確で、査読回答（R1-7 / R2-1）にもそのまま使える。
  - I ≥ 3 の行は再現しており、変更はない。
- **不均衡の表**（§7.4）: 実質的な変更はない。
  - guided-PLS の FS 平均 0.846（範囲 0.63–0.95）と、拾われる割合 0.400 → 0.225 は、元の環境の v1.3.1 でも 0.846 だった。GHCR では 0.848。
  - 20 回のうち 2 回は同値を含むので、本文には有効数字 2 桁程度で書くのが安全である。
- **公開 API への移行**: 参考値（§8）のとおり結果が大きく変わる。bulk の論文値の再現には使えない。

## 8. 参考: 公開 `guidedPLS(..., solver="qr")` を全データにそのまま適用した場合（`full/*/public_api_reference.csv`）

公開 API は行ごとの標準化を含むため、定義が異なる。この節は一致判定にも速度比にも使っていない。

| データ | FS（original / merged） | CFC_index | 重みの \|cos\|（bulk 定義との比較、At） | top-200 の差（At、成分ごと） |
|---|---|---|---|---|
| parasitism | 0.879 / – | 1 | 0.67–0.93 | 123–158 遺伝子 |
| grafting | 0.679 / 0.801 | 0.75 | 0.89–0.99 | 36–76 遺伝子 |

公開関数への直接移行は「別の前処理による別の結果」になる。bulk の再現計算は、今回の検証用ラッパー（bulk の前処理 + `.qrCrossSVD`）で行う必要がある。

## 9. 未確認事項とクローズの可否

未確認事項:

- 計時は GHCR 環境（R-devel）だけで行った。元のコンテナ（R 4.3.0）では測っていない。
- メモリのピークは測っていない。
- 計時中は他ユーザーのジョブがあった（loadavg 3〜6 / 32 コア）。ただし IQR は狭い。
- GO enrichment や DEG 回収率など、上位集合を使うほかの下流評価は再実行していない。本解析の top-100 / 200 / 500 集合が同一なので、結果は変わらないと判断した。
- aggrPCA LS が grafting で遅くなった原因は詳しく調べていない。

クローズの可否:

- 数値の再現と計時は完了した。
- 残る対応は §7 の粒度表（I=2）の記述修正だけである。これを反映すれば、このリポジトリの検証作業はクローズできる。
- 今回の作業では、既存の図・表・文書を変更していない。commit と push もしていない。

## 10. 再実行方法と主な出力

```bash
# 主要な検証（48 ジョブ、8 並列で約 7 分）
snakemake -s workflow/verify_v131.smk --use-singularity -j 8
# 環境の切り分け（27 ジョブ）
snakemake -s workflow/verify_v131.smk --use-singularity -j 8 origenv_all
```

| パス（`output/verify_v131/` 以下） | 内容 |
|---|---|
| `env/` | 比較元の HEAD、git status、ハッシュ（実行前 / 後 / 最終）、コンテナの情報、名前空間のダンプ |
| `small/` | 小規模の確認（`small_first_failure.csv`、数値、順序、top 集合、カテゴリ対応） |
| `full/{sample}/` | 本解析と compare の数値差（`numeric.csv`）、順序の診断、top-200、評価差、カテゴリ対応、公開 API の参考値、v1.3.1 の結果（rds） |
| `loro_deg/`、`loro_fit/`、`loro_compare/` | fold ごとの DEG キャッシュ、fold ごとの新旧の結果、保存値との照合（`loro_metrics_diff.csv`、`loro_summary.csv`） |
| `metadata/{sample}/{oldrerun,v131}/` | 置換したスクリプト、diff、結果 |
| `metadata_origcontainer/` | 元のコンテナで無改変スクリプトを再実行した結果 |
| `origenv/` | 元のコンテナでの旧コードと v1.3.1 の結果 |
| `summary/`、`shadow/` | v1.3.1 での集計（表と図）と、入力行の由来 |
| `tables_compare_overview.csv`、`tables_compare_columns.csv` | 集計表と metadata 表の保存値との照合 |
| `env_matrix/` | 環境 × コードの切り分け |
| `timing/` | 計時の生データ・集計・sessionInfo |
| `logs/` | 各ジョブと snakemake のログ |
