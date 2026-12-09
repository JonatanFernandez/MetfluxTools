# Case 04 — CCLE / DepMap NSCLC (`KEAP1`-mutant vs. `KEAP1`-WT) Multi-Omics

**Model:** `human-gem` (Human-GEM 2.1.1)  
**Contrast:** 5 canonical `KEAP1`-mutant (NRF2-hyperactive) NSCLC cell lines (`A549`, `NCI-H460`, `NCI-H2122`, `HCC15`, `NCI-H23`) vs. 5 `KEAP1`-WT NSCLC cell lines (`NCI-H1975`, `HCC827`, `NCI-H1299`, `NCI-H358`, `NCI-H441`) on `RPMI-1640` (`rpmi1640`).

## 1. Provenance & Downloaded Files

| Layer | Study / Source | Exact URL / Local Path |
|---|---|---|
| **Proteomics** (TMT) | Nusinow et al. (2020), *Cell* 180(2):387–402 (`10.1016/j.cell.2019.12.023`) | `https://gygi.hms.harvard.edu/data/ccle/protein_quant_current_normalized.csv.gz` |
| **Metabolomics** (LC-MS, 225 mets) | Li et al. (2019), *Nat Med* 25:850–860 (`10.1038/s41591-019-0404-8`) | `https://data.broadinstitute.org/ccle/CCLE_metabolomics_20190502.csv` |
| **RNA-seq** (log2 TPM+1) | DepMap Public Expression Matrix | `tools/validation/depmap/OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv` |

Raw downloaded matrices are cached in `tools/cache/proteomics_cases/04_ccle_nci60_human/`.

## 2. Exact Transformations (`prepare.py`)

1. **Proteomics (`proteomics_diff.tsv`, 9,255 genes)**:
   - Selected the 5 `KEAP1`-mut and 5 `KEAP1`-WT `_TenPx*` columns from `protein_quant_current_normalized.csv.gz` (already log2-normalized relative protein abundance).
   - Skipped multi-gene protein groups (`;` in `Gene_Symbol`); kept the isoform with highest non-missing coverage per gene (requiring ≥ 2 values per group).
   - Computed `log2fc = mean(KEAP1-mut) - mean(KEAP1-WT)`, two-sided Welch's *t*-test *p*-value, and Benjamini-Hochberg FDR (`padj`).
2. **Metabolomics (`metabolomics_diff.tsv`, 225 metabolites)**:
   - Extracted the exact same 5 vs. 5 cell lines from `CCLE_metabolomics_20190502.csv`.
   - Converted Li et al.'s $\log_{10}$ peak areas to $\log_2$ (`value * log2(10)`), then computed `log2fc = mean(KEAP1-mut) - mean(KEAP1-WT)` and Welch's *t*-test + BH FDR (`padj`).
3. **RNA-seq (`rnaseq_diff.tsv`, 19,218 genes)**:
   - Matched the same 5 vs. 5 cell lines via `DepMap_ID` (`IsDefaultEntryForModel == "Yes"`).
   - Values are already $\log_2(\text{TPM}+1)$; computed `log2fc = mean(KEAP1-mut) - mean(KEAP1-WT)` and Welch's *t*-test + BH FDR (`padj`).

## 3. Files in This Folder

- [`prepare.py`](prepare.py) — reproducible ETL script producing the 3 MetfluxLive-ready TSVs.
- [`build_session.mjs`](build_session.mjs) — runs MetfluxLive core modules & writes the session JSON.
- [`proteomics_diff.tsv`](proteomics_diff.tsv) — differential proteomics (`gene`, `log2fc`, `padj`).
- [`metabolomics_diff.tsv`](metabolomics_diff.tsv) — differential intracellular metabolomics (`metabolite`, `log2fc`, `padj`).
- [`rnaseq_diff.tsv`](rnaseq_diff.tsv) — differential RNA-seq (`gene`, `log2fc`, `padj`).
- [`metfluxlive_session_ccle_keap1.json`](metfluxlive_session_ccle_keap1.json) — ready-to-import MetfluxLive session.

## 4. How to Load in MetfluxLive

### Option A — Instant Import
Click **Import** in MetfluxLive and select `metfluxlive_session_ccle_keap1.json`. Both scenarios (`NSCLC KEAP1-WT` and `NSCLC KEAP1-mut` on `RPMI-1640`), all 3 omics layers, and pool predictions recompute automatically.

### Option B — Step-by-Step Manual Workflow
1. Select **Human-GEM** and medium **RPMI-1640**, objective **Biomass (`MAR13082`)** (pFBA). Save scenario as `NSCLC KEAP1-WT (RPMI-1640)` and click **Compare**.
2. Open **Interpret → Metabolomics** (Differential tab) and load `metabolomics_diff.tsv`.
3. Open **Interpret → Proteomics** (Differential tab) and load `proteomics_diff.tsv`. Optionally click **Apply flux caps ($E_B/E_A$)** to constrain downregulated enzymes.
4. Open **Interpret → Gene expression / Regulators** and load `rnaseq_diff.tsv` to inspect `NFE2L2` (NRF2) TF activity and RNA–protein discordances.

## 5. Verification & Initial Insights Extracted by MetfluxLive

- **pFBA (`RPMI-1640`, `MAR13082`)**: Optimal, baseline growth = `0.00831 /h`; with proteomics $E_B/E_A$ caps applied (`141` active reactions capped out of `1,011` downregulated), growth adjusts to `0.00347 /h` (optimal).
- **Coverage**: `1,747` Human-GEM metabolic genes mapped from proteomics (`5,936` reactions projected), `84` unique Human-GEM metabolites mapped (`40` candidate bottleneck steps), `19,218` RNA-seq genes.
- **RNA vs. Protein concordance**: Pearson $r = 0.675$ across overlapping metabolic genes, with **`329` post-transcriptionally discordant metabolic genes** — e.g.:
  - `CYP4F22` (RNA `+0.15` vs. Prot **`+4.09`**) and `AKR1D1` (RNA `-0.03` vs. Prot **`+2.43`**) — strong protein-level induction invisible in RNA-seq.
  - `GCNT3` (RNA `+1.63` vs. Prot **`-3.05`**), `HGD` (RNA `+1.94` vs. Prot **`-1.47`**), and `GPX3` (RNA `+1.09` vs. Prot **`-1.55`**) — opposite RNA vs. protein direction.
  - `FBP2` (RNA `-0.06` vs. Prot **`-2.49`**) and `SLC2A5` (RNA `-0.20` vs. Prot **`-2.95`**) — protein-level loss not captured by mRNA.
