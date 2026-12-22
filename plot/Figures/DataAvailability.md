# Data Availability

## Datasets

### Parasitism

- **Organisms**: *Arabidopsis thaliana* (At) × *Phtheirospermum japonicum* (Pj)
  - 2026-12-22 訂正（以前は *Phelipanche aegyptiaca* (Pa) と誤記）。根拠: 提供元の `data/naist/README.txt`「Pj (コシオガマ、寄生植物)」、入力 `filtered_Pj_tpm.csv` の遺伝子 ID が *P. japonicum* ゲノム v1（`Pjv1_*`）、オーソログ表 `TAIR10_Pjv1_RBH2.txt` の README「ArabidopsisとP.japonicum(コシオガマ)」。
- **Source**: 共同研究者（NAIST）より提供
- **GEO accession**: なし（未公開データ）
- **内容**: wt/wol × 寄生±、時系列 (1d, 3d, 7d)、TPM + raw counts

### Grafting

- **Organisms**: *Arabidopsis thaliana* (At) × *Phtheirospermum japonicum* (Pj)
- **Source**: 共同研究者より提供
- **参考文献**: Kurotani et al., *Communications Biology*, 3, 407 (2020). DOI: 10.1038/s42003-020-01143-5
- **公開データベース**: DDBJ DRA010010（GEOには未登録）
- **内容**: 接木実験、時系列 (0d–14d)、TPM + raw counts

## Ortholog table

- **File**: `TAIR10_Pjv1_RBH2.txt`（Reciprocal Best Hit）
- **Source**: 共同研究者（NAIST）より提供（2021年10月）

## Gene set annotations

### Procambium gene set

- **Source**: Wendrich et al., *Science*, 370, eaay4970 (2020). DOI: 10.1126/science.aay4970
- **GEO accession**: GSE141730

### Gene Ontology (GO)

- **Files**: `At_GO.list`, `Pj_GO.list`
- **Source**: 共同研究者（NAIST）より提供
