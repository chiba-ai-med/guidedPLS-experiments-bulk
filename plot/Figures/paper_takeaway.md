# Paper Takeaway — Bulk Omics Experiment (Fig. 5 in the revised manuscript; Fig.4 in file names)

## 2026-12-22 更新（改訂稿の Fig. 5d、6 手法・4 成分、`output/final_v131/tables/fig5d_main.csv`）

- 項目 2: guided-PLS の FS は 0.844（parasitism）/ 0.787（grafting）。比較 5 手法は 0.554–0.733 / 0.500–0.711。両データで guided-PLS が最高。LORO の範囲は 0.779–0.879 / 0.657–0.817。
- 項目 3 は修正が必要。CFC_index が 1 なのは、parasitism では guided-PLS だけである。grafting では aggrPCA (LS) も 1、RBH-PLS も 1 になる。RBH-PLS の 1 は、0d と graft（同じ対比）が全次元で同点になったためで、CFC_set は 0.25。guided-PCA は 4 成分にそろえると 0.25 / 0.75 になる（旧記載の 14–55% は 7 / 11 成分での値）。
- 「有意に優れる」とは書かない。LORO は記述的な範囲であって、信頼区間ではない。

以下は旧版（2026-05）。


1. **guided-PLSはbulk RNA-seqの種間diagonal integrationでも有効**。共通遺伝子空間を持たないhost/parasiteデータに対して、metadata-guided alignmentにより解釈可能な潜在因子を抽出できる。

2. **因子特異性(factor specificity)でguided-PLSが最高性能**。各次元が特定の実験条件に1対1対応する度合いが0.77–0.85と、他手法(0.50–0.81)を上回る。特にRBH-PLSは全次元が同一条件に固着(n_distinct=1)。

3. **種間concordanceがguided-PLSのみ100%**。AtとPjで同じ次元が同じ実験条件に対応する割合が4/4(100%)。guided-PCAは同じラベルを使うにもかかわらず14–55%に留まり、種間統合(PLS構造)とラベルガイドの両方が必要であることを示す。

4. **空間オミクス・single-cellに続くrobustness実証**。bulk RNA-seqという異なるモダリティ・スケールでもguided-PLSの優位性が再現され、手法のgeneralityを裏付ける。
