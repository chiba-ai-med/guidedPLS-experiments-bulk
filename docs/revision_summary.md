# guided-PLS 査読対応（BIOINF-2026-2613）: bulk RNA-seq 追加実験のまとめ

最終更新: 2026-12-22（§3 注記、§7.2、§7.4、§10、§12 を guidedPLS 1.3.1 の最終版に合わせて更新。経緯は `docs/final_revision_v131.md`）
対象リポジトリ: `guidedPLS-experiments-bulk`。single-cell（Pamona との比較など）とシミュレーションは、それぞれ `guidedPLS-experiments-sc` と `guidedPLS-experiments-sim` で扱っている。

詳しい定式化と導出は `plot/Figures/revision_bulk.md` にある。この文書は、論文改訂に使うための要約である。数値はすべて `output/revision/*.csv` から転記した。

---

## 1. 目的と実験条件

### 目的

1. guided-PLS の性能が「metadata によるカテゴリ集約」だけで得られるのかを確かめる（R2-3）。そのために、ラベルだけを使うベースラインとして Metadata-aggregated PCA（unit / LS）と比較する。
2. FS（Factor Specificity）と CFC（Cross-species Factor Concordance）の定義を明示する（R1-5、R2-5）。
3. FS と CFC が生物学的反復に対してどれだけ安定かを、LORO 感度評価で示す（R3）。
4. metadata の粒度・カテゴリ数・クラス不均衡が結果に与える影響を調べる（R1-7、R2-1）。
5. seed、実行条件、出力を追跡できるようにする（R1-minor2）。

### 実行条件

- **実行方法**: `snakemake revision --use-singularity -j 8 --rerun-triggers mtime`。
  - ルールは `workflow/revision.smk` にある。
  - コンテナは `docker://koki/guidedpls-experiments:20230502`（R 4.3.0、edgeR 3.42）。
- **計算量**: elwood000 上で 8 並列、約 3 分（CPU 時間 約 21 分、各ジョブのメモリは 0.3 GB 未満）。
- **乱数**: 使うのは不均衡シミュレーションだけ。seed は 20261208 + draw で、CSV に記録している。それ以外の解析は決定的である。
- **成分数**: 全手法で k = 4。
- **既存出力の保護**: 既存の出力は `ancient()` で保護しており、上書きしない。
- **再現確認**（`output/{sample}/revision/validation.csv`、両データセットで全項目 OK）:
  - 元論文の guided-PLS、PCA、RBH-PLS の FS と CFC を差 < 1e−6 で再現した。
  - guided-PCA は、rank 以内の次元だけが再現する。
  - aggregated PCA は、sim 実装を逐語コピーしたものとスコアが一致した（unit は差 0、LS は相対差 < 1e−15）。

## 2. データセット、比較手法、評価指標

### データセット（元論文と同じ）

| データ | 種 | サンプル数（At / Pj） | metadata（Y） | rank C | 独立単位（ライブラリ） |
|---|---|---|---|---|---|
| parasitism | *A. thaliana* × 寄生植物（種名は §10-3 を参照） | 45 / 38 | time 3 + wol 2 + parasm 2（I=7、multi-hot） | 4 | 57 |
| grafting | *A. thaliana* × *P. japonicum*（接木） | 36 / 36 | time 9 + graft 2（I=11） | 8 | 40 |

- X は log10(TPM+1) の高変動遺伝子上位 5,000 を、遺伝子ごとに中心化したもの。
- 共培養・接木のライブラリは両種に現れる（リードをゲノムごとに分けたもの）。

### 比較手法

| 区分 | 手法 | 内容 |
|---|---|---|
| 提案 | guided-PLS | C = A₁ᵀA₂ の SVD。A は Y で集約した和を、遺伝子ごとにカテゴリ方向で標準化したもの |
| 主比較 | metadata-aggregated PCA | sim と同じ定式化（カテゴリ平均、カテゴリ平均の単純平均で中心化、Frobenius ブロックスケーリング、連結 SVD、単位ノルム射影） |
| 主比較 | metadata-aggregated PCA (LS) | 上と同じで、最小二乗射影を使う |
| 既存 | RBH-PLS、guided-PCA（k=4）、PCA | 元論文の比較手法。guided-PCA は rank を超える次元を除いて k=4 にした |
| 感度 | guided-PLS（クラスサイズ正規化 Y） | 既存の定義は置き換えていない |
| 感度 | aggregated PCA + 遺伝子標準化（`aggpca_genestd`） | 遺伝子ごとの標準化の効果を切り分けるため |
| 感度 | `agg_pca_yx` | guided-PLS の入力をそのまま連結して SVD したもの（v1 の agg_pca） |
| 参照 | label-only contrast | 評価ラベルを直接使う参照。競合手法ではない |
| 除外 | metadata-guided CCA、Multi-block PLS | 実験の対象外（§6） |

### 評価指標

- **E[d, j]**: 次元 d の |loading| 上位 200 遺伝子と、条件 j の DEG 集合との Fisher 検定（片側）の −log10 p。
  - DEG は edgeR の GLM-LRT で「条件 j vs その他」を比べ、FDR < 0.05 かつ |logFC| > 1 を満たすもの。母集団は 5,000 HVG。
- **FS**: 次元ごとに E の 1 位と 2 位から E₍₁₎ /(E₍₁₎+E₍₂₎) を求め、次元平均・両種平均をとったもの。範囲は 0.5–1。
- **CFC_index**: At と Pj の同じ番号の次元で、最良条件が一致する割合（元論文の定義）。
- **CFC_set**: 最良条件の集合の重なり |{b_At} ∩ {b_Pj}| / k（今回追加）。次元の順序に依存せず、最良条件が1つに集中した場合にも低くなる。
- **merged_duplicates**: grafting の 0d と graft は同じサンプル分割なので、DEG 集合が一致する。そのため 2 条件を統合した値も併記する。

## 3. 主要な結果（全データ）

`output/revision/summary_full_data.csv`

| 手法 | parasitism FS | CFC_index | CFC_set | grafting FS | grafting FS（merged） | CFC_index | CFC_set |
|---|---|---|---|---|---|---|---|
| guided-PLS | **0.844** | **1.00** | **1.00** | **0.787** | **0.911** | **1.00** | **1.00** |
| aggregated PCA | 0.702 | 0.25 | 0.50 | 0.711 | 0.796 | 0.75 | 0.75 |
| aggregated PCA (LS) | 0.681 | 0.25 | 0.50 | 0.700 | 0.775 | 1.00 | 0.75 |
| RBH-PLS | 0.554 | 0.00 | 0.00 | 0.500† | 0.790 | 1.00† | 0.25 |
| guided-PCA (k=4) | 0.655 | 0.25 | 0.75 | 0.677 | 0.769 | 0.75 | 0.75 |
| PCA | 0.733 | 0.00 | 0.50 | 0.681 | 0.739 | 0.50 | 0.75 |
| [感度] 正規化 Y | 0.887 | 0.75 | 0.75 | 0.742 | 0.867 | 1.00 | 1.00 |
| [感度] aggregated PCA + 遺伝子標準化 | 0.899 | 0.75 | 0.75 | 0.735 | 0.860 | 1.00 | 1.00 |
| [感度] agg_pca_yx | 0.862 | 0.75 | 0.75 | 0.784 | 0.909 | 1.00 | 1.00 |
| [参照] label-only | 0.738 | 0.60 | 0.60 | 0.647 | 0.748 | 0.70 | 0.40 |

† 同点。grafting の 0d と graft は同じサンプル分割で、DEG 集合も両種で完全に一致する（`output/final_v131/tables/grafting_0d_graft_duplicate_check.csv`）。RBH-PLS は全 4 次元で 0d と graft が同じ最大値になり（`grafting_rbh_pls_tie_by_dimension.csv`）、次元ごとの FS はちょうど 0.5、`which.max` が先頭の 0d を選ぶので CFC_index = 1 になる。異なる条件の数で見る CFC_set は 0.25。Fig. 5d ではこの 2 本に「tie」と注記した（有意差の記号ではない）。

**読み取り**

- guided-PLS は、全データでは全指標で既存手法と aggregated PCA（unit / LS）以上の値を示した。
- 一方、感度版の「aggregated PCA + 遺伝子標準化」と比べると、parasitism の FS は guided-PLS より高かった（0.899 対 0.844）。
- LS 射影は unit 射影に対して改善しなかった。

## 4. FS／CFC の LORO 感度評価

`output/revision/summary_loro.csv`、`summary_loro_paired_difference.csv`、図 `RevFig_bulk_comparison_loro`、`RevFigS_bulk_paired_difference_loro`

**方法**

- 独立単位（ライブラリ）を 1 つずつ除き、中心化・全手法・edgeR DEG・指標をすべて計算し直した。HVG 集合だけは固定した。
- 両種に現れるライブラリは、両種から同時に除いた。
- 除外数は parasitism 57、grafting 40。

### 4.1 手法ごとのばらつき

全データの値と、LORO の min–max（5–95% 分位）。

| | parasitism FS | grafting FS（merged） | parasitism CFC_index | grafting CFC_index |
|---|---|---|---|---|
| guided-PLS | 0.844 [0.779–0.879]（0.803–0.874） | 0.911 [0.782–0.942]（0.797–0.936） | 1.00 [0.75–1]、全データと一致 58% | 1.00 [0.5–1]、一致 53% |
| aggregated PCA | 0.702 [0.617–0.768] | 0.796 [0.753–0.861] | 0.25 [0–0.5] | 0.75 [0.75–1] |
| aggregated PCA (LS) | 0.681 [0.574–0.722] | 0.775 [0.740–0.856] | 0.25 [0–0.75] | 1.00 [0.75–1] |

### 4.2 ペア差（guided-PLS − 比較手法）

同じライブラリを除いた回同士で差をとる。表の値は guided-PLS が「上回った / 同値 / 下回った」割合。

| 比較手法 | parasitism FS | grafting FS（merged） | parasitism CFC_index | grafting CFC_index（merged） |
|---|---|---|---|---|
| aggregated PCA | 100 / 0 / 0%（差 +0.06〜+0.24） | 97.5 / 0 / 2.5%（−0.02〜+0.14） | 100 / 0 / 0% | 17.5 / 42.5 / 40% |
| aggregated PCA (LS) | 100 / 0 / 0%（+0.12〜+0.27） | 97.5 / 0 / 2.5%（−0.01〜+0.16） | 91 / 9 / 0% | 2.5 / 57.5 / 40% |
| RBH-PLS | 100%（+0.21〜+0.35） | 97.5%（−0.00〜+0.23） | 100% | 0 / 52.5 / 47.5%* |
| guided-PCA (k=4) | 100%（+0.11〜+0.26） | 100%（+0.04〜+0.17） | 100% | 47.5 / 32.5 / 20% |
| PCA | 100%（+0.04〜+0.21） | 100%（+0.03〜+0.23） | 100% | 77.5 / 22.5 / 0% |
| [感度] aggregated PCA + 遺伝子標準化 | **16 / 0 / 84%**（−0.11〜+0.07） | 72.5 / 0 / 27.5%（−0.15〜+0.11） | 58 / 42 / 0% | 22.5 / 57.5 / 20% |
| [感度] 正規化 Y | **3.5 / 0 / 96.5%**（−0.11〜+0.07） | 80 / 0 / 20% | 60 / 39 / 2% | 25 / 55 / 20% |

\* RBH-PLS の CFC_index は全次元が 0d に偏った結果で、CFC_set では guided-PLS が 100% 上回る。

grafting の統合前（original）の FS は、対 aggregated PCA で 87.5%、対 LS で 87.5% だった。

## 5. 統計的不確実性の評価と限界

### 5.1 現在の評価が示していること

- LORO は「どの 1 ライブラリにも結果が依存していないか」を調べる**感度（影響）解析**である。
- 示せること:
  - 全データで見られた手法間の大小関係が、1 ライブラリを除いても保たれるか（ペア差の符号の割合）。
  - 指標がどの程度の幅で動くか。
  - 対 PCA・guided-PCA・RBH-PLS・aggregated PCA（unit / LS）の FS の優位は、ほぼすべての LORO で保たれた。
  - CFC は離散的な値（0.25 刻み）で、grafting では比較手法との差の符号が LORO ごとに入れ替わる。
- 示せないこと: 母集団（別の実験・別のバッチ）での差の大きさや、その信頼区間。

### 5.2 LORO と統計的推測の違い

| | LORO（実施済み） | CI / SE / p 値（未実施） |
|---|---|---|
| 問い | 今のデータのどこか 1 単位に結果が左右されていないか | 同じ母集団から新しく反復を取ったら、差はどの範囲に入るか |
| 必要な前提 | なし（記述的） | 独立な反復単位が十分にあること、統計量の性質（平滑性など） |
| 今回の扱い | min–max、5–95% 分位、ペア差の符号の割合を報告 | 報告しない |

LORO の各回は n−1 個の単位を共有しているので、強く従属している。分位を信頼区間とは解釈できない。jackknife の SE も適さない。FS と CFC は top-K の選択と argmax に基づく非平滑な統計量で、分散公式が成り立たないからである（実際に計算すると、過大で不安定な値になった）。

### 5.3 独立な反復単位

- 使える単位は**生物学的サンプル（ライブラリ）**だけ。各群の反復は parasitism で 3–6、grafting で各時点 4。
- 共培養・接木のライブラリは両種で共有されているので、両種をまとめて 1 単位とした。
- 遺伝子、リード、DEG、次元、LORO の各回、不均衡シミュレーションの各回は、独立な反復ではない。これらを反復とみなすと擬似反復になる。
- 各データセットは 1 実験・1 バッチなので、実験レベルの独立な反復は「parasitism と grafting の 2 データセット」だけである。

### 5.4 統計的推測を追加すべきか

**追加しないことを推奨する（実行は保留）。** 理由は次のとおり。

1. **ブートストラップの CI**: 群内 n = 4 の重複リサンプリングでは、同じライブラリが複数回現れ、edgeR の分散推定（DEG の参照集合）が歪む。そのうえ統計量が非平滑なので、被覆確率が保証されない。
2. **サブサンプリング（delete-d jackknife、m-out-of-n）**: 理論的に正しくなるには n → ∞ が必要で、群あたり 4 では成り立たない。
3. **ライブラリラベルの並べ替え検定**: 「metadata をランダムにしたら FS が下がるか」という自明な帰無仮説しか検定できない。手法間比較の問いには答えない。しかも評価用の DEG も同じラベルから作るので、並べ替えると参照集合も変わってしまう。
4. **遺伝子単位の検定（Fisher の p そのものなど）**: 擬似反復になる。

推測的な主張を補強できるのは、独立な実験（別のバッチや別のデータセット）での再現だけである。今回は 2 データセットで同じ方向の結果が出ており、これを「再現性」として記述するのが妥当である。

### 5.5 現在の結果だけで査読に回答できるか

回答できると判断する。R3 の「エラーバーや p 値がない」には、次のように答える。

1. 独立単位を明示したうえで、LORO の範囲を図に示す（`RevFig_bulk_comparison_loro`）。
2. p 値を付けない理由を説明する（反復数が少ないこと、統計量が非平滑であること、評価参照と手法が同じラベルを使う循環性）。
3. 主張を「このデータでの記述的な比較と、反復除外に対する頑健性」に限定する。

## 6. 比較対象から外した手法（Response to Reviewers 用）

- **metadata-guided CCA（R2-3 の例示）**: 比較対象から外した。
  - sim の追加実験で、次の問題が確認された。
    - 高次元での数値的な問題（パッケージ版は ± 固有値対を重複して選ぶ。p ≈ n で行列が特異になる）。
    - 正則化パラメータへの強い依存。
    - 高い計算コスト。
  - diagonal integration 用の guided-CCA は標準的な CCA ではなく、独自に定式化した派生手法である。
  - 検討の記録として、bulk v1 の結果が残っている（Ledoit–Wolf τ を使った場合、FS は parasitism 0.817、grafting merged 0.799 で、guided-PLS 以下）。保存先は `output/revision/archive_v1_with_guided_cca/` と commit 602e829。コードは `fit_guided_cca` と `fit_all(with_cca=TRUE)` に残している。
- **Multi-block PLS**: 追加実験はしない。
  - 標準形は対応する観測サンプルを必要とするので、diagonal integration には直接は適用できない。
  - カテゴリで集約した行列に当てると、guided-PLS（カテゴリを対応のとれた観測とみなした PLS-SVD）と等価か、非常に近い手法になる。
- **R3 が挙げた手法（joint NMF、JIVE、LMF、MOCSS）**: 実装しない。適用可能性は `revision_bulk.md` §8 にまとめた。サンプルの対応がない bulk データでは metadata 集約を経由するしかなく、その場合は aggregated PCA と同じ枠組みの変種になる。

## 7. metadata の粒度と不均衡（R1-7、R2-1）

`summary_granularity.csv`、`summary_category_contribution.csv`、`summary_imbalance.csv`

### 7.1 rank

情報を持つ成分数は rank C ≤ I − 1 で決まる。各スキームで実測した rank は表に示す。

### 7.2 粒度（FS: guided-PLS / aggregated PCA / LS）

出典は `output/final_v131/tables/granularity_publication.csv`（guidedPLS 1.3.1）。

| データ | スキーム | I | rank | FS（guided-PLS / aggPCA / LS） | CFC_index（同） |
|---|---|---|---|---|---|
| parasitism | parasitism だけ | 2 | 1 | NA‡ / 0.963 / 0.963 | NA‡ / 1 / 1 |
| parasitism | wol だけ | 2 | 1 | NA‡ / 0.785 / 0.785 | NA‡ / 0 / 0 |
| parasitism | time | 3 | 2 | **0.677** / 0.571 / 0.568 | 0.5 / 0.5 / 0.5 |
| parasitism | time + parasitism | 5 | 3 | **0.861** / 0.703 / 0.700 | 0.67 / 0.67 / 0.67 |
| parasitism | time × parasitism | 6 | 5 | **0.815** / 0.698 / 0.721 | 0.5 / 0.5 / 0.5 |
| parasitism | 全体（元の定義） | 7 | 4 | **0.844** / 0.702 / 0.681 | 1 / 0.25 / 0.25 |
| grafting | graft だけ | 2 | 1 | NA‡ / 0.921 / 0.921 | NA‡ / 1 / 1 |
| grafting | time を 3 区分に粗く | 3 | 2 | **0.918** / 0.734 / 0.737 | 1 / 0.5 / 0.5 |
| grafting | 粗い time 3 + graft | 5 | 3 | **0.931** / 0.787 / 0.789 | 0.67 / 0.67 / 0.67 |
| grafting | time 9 | 9 | 8 | **0.825** / 0.741 / 0.725 | 1 / 0.75 / 1 |
| grafting | 全体（元の定義） | 11 | 8 | **0.911** / 0.796 / 0.775 | 1 / 0.75 / 1 |

‡ 順位付け不能（値なし）。I = 2 では、各遺伝子のカテゴリ方向のプロファイルを標準化すると必ず ±1/√2 になる。そのため guided-PLS（正規化 Y 版も同じ）の荷重の絶対値は全遺伝子で等しく、top-200 遺伝子集合が定まらない。実際の荷重でも、この 6 行（3 スキーム × 2 手法）だけが全遺伝子同値で、ほかの 38 行に同値はなかった（`output/final_v131/ties/granularity_tie_by_row.csv`）。以前の表の値（0.746、0.655、0.597 など）は同値の並びが偶然決めたもので、環境によって 0.52〜0.75 の間で変わる（`granularity_undefined_rows_by_environment.csv`）。FS_At、FS_Pj、FS、CFC_index、CFC_set、最良条件、n_distinct を NA とし、I、rank、クラスの大きさ、上位成分の寄与率は残した。aggregated PCA の I = 2 の値は定義どおりに計算でき、そのまま残した。

- I = 2 の単一 factor では、guided-PLS は top-200 による評価ができないので、aggregated PCA との優劣は比較できない（「aggregated PCA が上回った」とはしない）。
- I ≥ 3 では、すべてのスキームで guided-PLS の FS が aggregated PCA（unit / LS）より高かった（+0.08〜+0.18）。
- カテゴリを細かくすれば良くなるわけではない。parasitism では time × parasitism（I=6）が、組み合わせない元の定義（I=7）より低かった。

### 7.3 寄与

- 2 値 factor の補完的な列（wt/wol、grafted/alone）は、遺伝子中心化のため、n が違っても C への寄与が等しい。
- grafting は全時点 n = 4 で均衡しているが、重みの比率は 0.045–0.153 とばらつく。leave-one-category-out で部分空間が最も大きく変わったのは 14d（0.25）と 1d（0.19）だった。

### 7.4 不均衡シミュレーション（grafting、9 時点のうち 3 時点を反復 1 つに減らす、20 回）

| 手法 | 減らした時点が拾われる割合（全データ → 不均衡） | FS 平均（全データ → 不均衡、範囲） |
|---|---|---|
| guided-PLS | 0.400 → **0.225** | 0.911 → 0.846（0.63–0.95） |
| 正規化 Y | 0.400 → 0.433 | 0.867 → 0.903 |
| aggregated PCA | 0.342 → 0.433 | 0.796 → 0.817 |
| aggregated PCA (LS) | 0.283 → 0.458 | 0.775 → 0.817 |

- 和で集約する guided-PLS は、反復の少ないカテゴリを過小に表現する。平均で集約する手法は、この影響を受けにくい。
- 表の値は保存値（元のコンテナ、旧コード）。一部の draw では、200 位付近に少数の遺伝子の同値がある（全遺伝子同値の §7.2 とは別の現象で、除外はしていない）。結果が計算環境で変わったのは guided-PLS の draw 1（FS 0.886〜0.928）と draw 20（0.925〜0.927）だけで、guided-PLS の不均衡時 FS 平均は 0.8455〜0.8476 の幅に収まる（`output/final_v131/tables/imbalance_partial_ties.csv`、`imbalance_guided_pls_mean_by_environment.csv`）。ほかの draw の同値（2〜4 遺伝子）は、どの環境でも結果を変えなかった。
- 20 回は同じデータの再サンプリングであり、独立な反復ではない。

## 8. 結果から支持される主張

1. guided-PLS は、両データセットで FS と CFC_set が種内手法（PCA、guided-PCA）と RBH-PLS を上回った。FS の優位は LORO の 92.5–100% で保たれた。grafting の CFC_index は RBH-PLS と同値で、これは RBH-PLS の全次元が 0d に偏ったことによる。
2. sim と同じ定式化の Metadata-aggregated PCA（unit / LS）に対して、guided-PLS は FS で上回った（parasitism では LORO の 100%、grafting merged では 97.5%）。parasitism では CFC でも上回った。
3. この差の大部分は、遺伝子ごとの標準化（guided-PLS の前処理）で説明できる。aggregated PCA に遺伝子標準化だけを加えると、guided-PLS と同程度になる（parasitism FS 0.899 対 0.844、grafting merged 0.860 対 0.911）。
4. 情報を持つ成分数は metadata の rank（I − 1 以下）で上限が決まる。粒度とカテゴリの組み合わせ方で結果が変わる（§7.2）。
5. guided-PLS の元の定義（和による集約）は、クラス不均衡に弱い（§7.4）。

## 9. 結果から支持されない主張と限界

- **統計的に有意な優位性**: 推測は行っていない（§5）。「有意に優れる」とは書けない。
- **クロス積 SVD そのものの優位性**: 前処理を揃えた比較（遺伝子標準化版、agg_pca_yx）では、guided-PLS との差は小さい。符号もデータセットで変わる（parasitism では guided-PLS が LORO の 84% で下回る）。「PLS 型の分解が集約 PCA より優れる」とは言えない。
- **sim との整合**: sim では aggregated PCA が guided-PLS と同等以上だったが、bulk では逆になった。手法の優劣はデータの性質（特徴量のスケールの不均一性）に依存する。「guided-PLS が常に優れる」とは書けない。
- **LS 射影の利点**: bulk では成り立たない。両種の重心の一致は k = rank のときに限られ、k = 4 < rank の grafting と multi-hot の parasitism では成り立たない。LS は unit 以下だった。
- **CFC の安定性**: grafting では、比較手法との CFC_index の差が LORO で ±0.25 の範囲で揺れる。aggregated PCA に対しては 40% の回で下回った。CFC の優位を主張できるのは parasitism だけである。
- **クラス不均衡への頑健性**: guided-PLS は aggregated PCA や正規化版より弱い。
- **評価の循環性**: DEG 参照と guided 系手法は同じラベルと同じサンプルを使う。label-only 参照の FS（0.738 / 0.748）が guided-PLS より低いことからも分かるように、FS と CFC は「大きく互いに異なる DEG 集合を次元ごとに分けたか」を測る指標である。外部の正解で検証したものではない。
- **評価条件の偏り**: grafting の 2d–6d は DEG が 0–25 しかなく、事実上評価できない。また 0d と graft は同じ対比である。
- **データの偏り**: どちらも 1 実験・1 バッチで、群あたりの反復は 3–6。
- **部分的な対応**: 共有ライブラリがあるので、データは完全な unpaired ではない（R2-2 と同じ論点）。どの手法もこの対応は使っていない。
  - 内訳（At のみ / Pj のみ / 共有）: parasitism 19 / 12 / 26、grafting 4 / 4 / 32（`output/final_v131/tables/shared_libraries.csv`）。
  - Pj のサンプル ID を付け替えて並びを逆にしても、全手法の荷重と FS・CFC は変わらなかった。LORO では共有ライブラリを両種から同時に除いている（`docs/final_revision_v131.md` §13.2）。

## 10. 論文に使える図表

投稿用の番号との対応と最終版のファイルは `plot/Figures/figure_index.md` にまとめた。bulk の主図は本稿の **Fig. 5**（リポジトリ内のファイル名は旧番号の `Fig4A`–`D`）。BMMC が Fig. S7 に入るため、従来の bulk の Fig. S7 は投稿時に **Fig. S8** として扱う。

| 用途 | ファイル |
|---|---|
| Fig. 5d（6 手法、全データの棒 + LORO 範囲） | `plot/Figures/final_v131/Fig5d_{factor_specificity,concordance}_{parasitism,grafting}.{png,pdf}`、凡例 `Fig5d_legend`、配置確認用 `Fig5d_composite_preview` |
| 補足: Fig. 5d の範囲を見やすくした版 | `plot/Figures/final_v131/FigS_bulk_fig5d_loro_range.{png,pdf}` |
| 補足: 粒度（I = 2 の guided-PLS は「not rankable」） | `plot/Figures/final_v131/RevFigS_bulk_granularity_{parasitism,grafting}.{png,pdf}`（`plot/revision/` の旧版を置き換える） |
| 補足: 全手法の全データ値と LORO の範囲 | `plot/revision/RevFig_bulk_comparison_loro.{png,pdf}` |
| 補足: LORO ペア差 | `plot/revision/RevFigS_bulk_paired_difference_loro.{png,pdf}` |
| 補足: カテゴリ重み（wol / wt のラベルを修正した版） | `plot/Figures/final_v131/RevFigS_bulk_category_weight.{png,pdf}`（`plot/revision/` の旧版を置き換える） |
| 補足: 不均衡 | `plot/revision/RevFigS_bulk_imbalance.{png,pdf}` |
| 補足: 次元 × 条件の enrichment | `plot/revision/RevFigS_bulk_enrichment_heatmap_{parasitism,grafting}.{png,pdf}` |
| 表: Fig. 5d の値 | `output/final_v131/tables/fig5d_main.csv` |
| 表: grafting の 0d・graft 統合版（主図とは別） | `output/final_v131/tables/suppl_grafting_merged_duplicates.csv` |
| 表: 全データ（全手法、主・感度・参照の区別つき） | `output/final_v131/tables/full_data_all_methods.csv` |
| 表: 粒度（出版用、NA と理由つき） | `output/final_v131/tables/granularity_publication.csv` |
| 表: LORO | `output/revision/summary_loro.csv`、`summary_loro_paired_difference.csv` |
| 表: 寄与（ラベル修正済み） | `output/final_v131/tables/category_contribution.csv` |
| 表: 不均衡 | `output/revision/summary_imbalance.csv` |
| 表: 共有ライブラリ | `output/final_v131/tables/shared_libraries.csv`、`shared_library_membership.csv` |
| 実行条件（k、遺伝子数） | `output/{sample}/revision/compare/method_conditions.csv` |
| DEG 数 | `output/{sample}/revision/compare/deg_sizes.csv` |

## 11. 対応する査読コメント

| コメント | 対応 | 本書の該当箇所 |
|---|---|---|
| R1-1 導出（PLS/CCA との関係） | 目的関数と要素表現を示した。CCA は Response で説明 | revision_bulk.md §2、本書 §6 |
| R1-2 スコアの定義 | サンプルレベルとカテゴリレベルのスコアを区別 | revision_bulk.md §2 |
| R1-5 / R2-5 FS・CFC の定義 | 式と解釈上の注意を記載。CFC_set を追加 | §2、§9 |
| R1-7 / R2-1 粒度・不均衡 | 粒度スキーム、寄与の分解、不均衡シミュレーション | §7 |
| R2-2 対応の有無 | 共有ライブラリの数を集計した。どの手法もサンプル対応を使わないことを、ID の付け替えで確認した | §9、final_revision_v131.md §13.2 |
| R2-3 ベースライン | aggregated PCA（unit / LS）と感度版。CCA と MB-PLS は除外理由を記載 | §3、§4、§6 |
| R3 エラーバー・p 値 | LORO 感度評価と、p 値を付けない理由 | §4、§5 |
| R3 他手法 | 適用可能性を整理 | §6 |
| R1-minor2 seed | seed を CSV に記録 | §1 |

## 12. 未完了事項

**bulk の追加実験はすべて完了している。** `snakemake -n revision` の未実行ジョブは 0。

著者の確認が必要な点（コードは変更していない。詳細は revision_bulk.md §7）:

1. （2026-12-22 修正済み）`preprocess_parasitism1.R` で、`Y_*_wol` の列名と中身が入れ替わっていた。
   - 列の値と順序はそのままで、名前を At `wol` / `wt`、Pj `wol` / `non_wol` に直した。Pj の `non_wol` には、宿主なしの 12 サンプルが入る。
   - DEG、分解、FS、CFC が不変であることを確認し、カテゴリ寄与の表と図のラベルを直した（final_revision_v131.md §13.1）。
2. （2026-12-22 に訂正）parasitism の寄生植物は *Phtheirospermum japonicum*（コシオガマ）。提供元の `data/naist/README.txt`、遺伝子 ID（`Pjv1_*`）、RBH 表の README で確認し、`DataAvailability.md` と `README.md` の *Phelipanche aegyptiaca* を直した。
3. （対応済み）Fig. 5d は guided-PCA を k = 4 版にした。
4. （対応済み）grafting の merged 版は主図に混ぜず、補足表 `suppl_grafting_merged_duplicates.csv` に分けた。

既存パイプラインについて:

- 既存パイプライン（`snakemake all`）の dry-run では 37 ジョブ（評価と描画）が未実行と表示される。
- 原因は mtime の逆転で、2026-04-02 に `data/*.RData` が再生成された時刻が、描画ファイル（2026-04-01）より新しいことによる。今回の作業以前からの状態である。
- 再現確認では、現在の `data/` から既存の評価 CSV（FS、CFC）を完全に再現できた。数値の不整合はない。
- 実行すると論文の既存図が上書きされるので、実行していない。必要なら、図を再生成するかどうかを判断してほしい。
