# Case 05 — CPTAC Clear Cell Renal Cell Carcinoma (ccRCC Tumor vs. NAT, 4-Layer Multi-Omics)

**Model:** `human-gem` (Human-GEM 2.1.1)  
**Contrast:** 110 primary ccRCC tumors vs. 84 matched Normal Adjacent Tissue (NAT) kidney samples on physiological human plasma medium **Plasmax** (`plasmax`), paired with 138 matched Tumor vs. NAT ccRCC metabolomics pairs.

## 1. Provenance & Downloaded Files

- **Proteomics, Phosphoproteomics & RNA-seq:** Clark et al. (2019), *Cell* 179(4):964–983.e31 (DOI: `10.1016/j.cell.2019.10.007`, `PMC6881642`), downloaded from open PayneLab CPTAC **Zenodo Record `8034305`**:
  - `umich-ccrcc-proteomics-Report_abundance_groupby=protein_protNorm=MD_gu=2.tsv.gz`
  - `umich-ccrcc-phosphoproteomics-Report_abundance_groupby=multi-site_protNorm=MD_gu=2.tsv.gz`
  - `washu-ccrcc-transcriptomics-ccRCC_tumor_RNA-Seq_Expr_WashU_FPKM.tsv.gz` & `..._NAT_...tsv.gz`
  - `umich-ccrcc-mapping-aliquot_to_patient_ID.tsv.gz`
- **Metabolomics (138 matched Tumor/NAT pairs):** Hakimi et al. (2016), *Cancer Cell* 29(1):104–116 (DOI: `10.1016/j.ccell.2015.12.004`), downloaded from `https://raw.githubusercontent.com/MultiOmics-Intelligence/lsma-lab-metabolomics-kidney-cancer/main/results/all_metabolites_tumour_vs_normal.tsv`.

Raw downloads are cached in `tools/cache/proteomics_cases/05_cptac_ccrcc_human/`.

## 2. Exact Transformations (`prepare.py`)

1. **Proteomics (`proteomics_diff.tsv`, 10,557 genes):** Aliquots mapped to `.N` = NAT (`n=84`), `C3L-/C3N-` without `.N` = Tumor (`n=110`). Highest-coverage isoform per gene (≥10/group); `log2fc = mean(Tumor) - mean(NAT)` + Welch *t*-test BH FDR (`padj`).
2. **Phosphoproteomics (`phosphoproteomics.tsv`, 3,320 metabolic phosphosites):** Filtered to Human-GEM Ensembl IDs and single-site residue tokens (`_[STY]\d+$`); highest-coverage peptide per `(gene, site)` (≥10/group); `log2fc` + Welch *t*-test BH FDR.
3. **RNA-seq (`rnaseq_diff.tsv`, 58,387 genes):** WashU FPKM → $\log_2(\text{FPKM}+1)$; `log2fc = mean(Tumor) - mean(NAT)` + Welch *t*-test BH FDR.
4. **Metabolomics (`metabolomics_diff.tsv`, 500 metabolites):** Extracted `metabolite`, `log2_fold_change`, `padj` directly from Hakimi et al. (2016) Tumor vs. NAT differential table.

## 3. Files in This Folder

- [`prepare.py`](prepare.py) — reproducible ETL script.
- [`build_session.mjs`](build_session.mjs) — runs MetfluxLive core modules & writes the session JSON.
- [`proteomics_diff.tsv`](proteomics_diff.tsv), [`phosphoproteomics.tsv`](phosphoproteomics.tsv), [`metabolomics_diff.tsv`](metabolomics_diff.tsv), [`rnaseq_diff.tsv`](rnaseq_diff.tsv).
- [`metfluxlive_session_cptac_ccrcc.json`](metfluxlive_session_cptac_ccrcc.json) — ready-to-import 4-layer MetfluxLive session.

## 4. How to Load in MetfluxLive

- **Instant Import:** Click **Import** → select `metfluxlive_session_cptac_ccrcc.json`. All 4 omics layers, scenarios (`Kidney NAT` vs. `ccRCC Tumor` on `Plasmax`), and pool predictions load automatically.

## 5. Verification & Key Biological Insights Surfaced by MetfluxLive

- **pFBA (`Plasmax`, `MAR13082`):** Optimal (`0.02384 /h`; with `341` proteomics $E_B/E_A$ caps applied → `0.00529 /h`, optimal).
- **4-Layer Coverage:** `2,059` Human-GEM proteins (`6,657` reactions projected), `3,319` metabolic phosphosites (`1,044` genes), `141` unique Human-GEM metabolites (`40` bottleneck steps), `58,387` RNA-seq genes.
- **Canonical Regulatory Phosphosites Detected Automatically (`annotatePhosphosites`):**
  - **`ACLY S455`** (`log2fc = +1.71`, AKT/PKA, **activates** ATP-citrate lyase → cytosolic acetyl-CoA for clear-cell lipid accumulation).
  - **`LDHA Y10`** (`log2fc = +1.10`, FGFR1/HER2, **activates** LDHA tetramer → Warburg lactate fermentation).
  - **`ACACB S222`** (`log2fc = +1.05`, AMPK, **inhibits** ACC2).
  - **`PKM S37`** (`log2fc = +1.02`, ERK2, **inhibits** PKM2 active tetramer / nuclear Warburg switch).
  - **`CAD S1859`** (`log2fc = +0.98`, S6K1, **activates** *de novo* pyrimidine synthesis).
  - **`PFKFB2 S483` (`-0.48`) & `S466` (`-0.36`)** (AKT/PKA, reduced PFK-2 activation).
- **RNA vs. Protein Discordance:** Pearson $r = 0.739$, **`310` post-transcriptionally discordant metabolic genes**, including **`NDUFS4`** (Complex I: RNA `+0.08` vs. Protein **`-2.18`**) and **`GYS2`** (RNA `-0.13` vs. Protein **`-2.22`**).
