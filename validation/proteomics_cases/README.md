# Proteomics & Multi-Omics Validation / Discovery Case Studies (MetfluxLive)

Five reproducible, zero-cheat case studies ordered from simplest to most complex. Every folder contains:
- `prepare.py` — reproducible ETL script with exact public URLs and transformations (raw downloads cached in `tools/cache/proteomics_cases/`).
- Pure MetfluxLive-format `.tsv` input files ready to drag-and-drop into the UI.
- `build_session.mjs` — verifies pFBA + omics parsing/analysis via MetfluxLive's own core modules and exports `metfluxlive_session_*.json`.
- `metfluxlive_session_*.json` — importable directly via MetfluxLive's **Import** button to resume analysis immediately.
- `README.md` — full provenance, transformations, step-by-step UI instructions, and initial findings.

## Overview (Simplest → Most Complex)

| # | Folder | Model | Contrast | Omics Layers | Mapped Coverage | Key Highlight |
|---|---|---|---|---|---|---|
| **01** | [`01_schmidt2016_ecoli_acetate`](01_schmidt2016_ecoli_acetate/) | `ecoli-gem` | M9 Glucose vs. M9 Acetate | Proteomics (diff + basal) | 892 GEM genes (`1,662` rxns, `253` capped) | Gluconeogenesis & glyoxylate shunt; acetate pFBA `0.306 /h` vs. measured `0.30 /h` |
| **02** | [`02_gecko_yeast_basal`](02_gecko_yeast_basal/) | `yeast-gem` | Verduyn Glucose vs. YNB Ethanol | Proteomics (basal nmol/gDW) | 1,772 UniProt proteins | Native UniProt → Yeast-GEM resolution + Crabtree/ethanol pool shifts (`28` combined) |
| **03** | [`03_schmidt2016_ecoli_lb`](03_schmidt2016_ecoli_lb/) | `ecoli-gem` | M9 Glucose vs. LB Miller | Proteomics (diff + basal) | 891 GEM genes (`1,672` rxns, `70` capped) | *De novo* amino acid biosynthesis shutdown in rich medium |
| **04** | [`04_ccle_nci60_human`](04_ccle_nci60_human/) | `human-gem` | 5 `KEAP1`-mut vs. 5 `KEAP1`-WT NSCLC (`RPMI-1640`) | **3 layers:** Proteomics + Metabolomics + RNA-seq | 1,747 proteins, 84 mets (`40` steps), 19,218 RNA | RNA–Prot $r = 0.675$, `329` discordant genes (`CYP4F22`, `GCNT3`, `FBP2`) |
| **05** | [`05_cptac_ccrcc_human`](05_cptac_ccrcc_human/) | `human-gem` | 110 ccRCC Tumors vs. 84 NAT (`Plasmax`) | **4 layers:** Proteomics + Phosphoproteomics + Metabolomics + RNA-seq | 2,059 proteins, 3,319 phosphosites, 141 mets, 58,387 RNA | Canonical Warburg/lipid phosphosites (`ACLY S455`, `LDHA Y10`, `PKM S37`, `CAD S1859`) + `NDUFS4` OXPHOS RNA–Prot discordance |
