# Case 03 — *E. coli* BW25113 M9 Glucose vs. LB Miller Rich Broth (Schmidt et al. 2016)

**Model:** `ecoli-gem` (iML1515)  
**Contrast:** `M9 Minimal Medium + Glucose` ($\mu = 0.58\text{ h}^{-1}$, preset `m9glc`) vs. `LB Miller` ($\mu = 1.90\text{ h}^{-1}$, preset `lb`).

## 1. Provenance & Downloaded Files

- **Primary Study:** Schmidt et al. (2016), *Nature Biotechnology* 34:104–110 (DOI: `10.1038/nbt.3418`).
- **Source URL:** `https://raw.githubusercontent.com/RPGroup-PBoC/growth_limits/publication/code/figures/complex_explorer/proteins_compressed.csv`.
- **Local Cache:** `tools/cache/proteomics_cases/01_gerosa2015_ecoli/schmidt2016_proteins.csv`.

## 2. Exact Transformations (`prepare.py`)

- Filtered `dataset_name == "Schmidt et al. 2016"` for `"M9 Minimal Medium + Glucose"` and `"LB Miller"`.
- Computed `log2fc = log2(abundance_LB / abundance_Glucose)` across `1,975` proteins (`proteomics_diff.tsv`) and exported `2,009` LB basal abundances (`proteomics_basal_lb.tsv`).

## 3. Files in This Folder

- [`prepare.py`](prepare.py) — reproducible ETL script.
- [`build_session.mjs`](build_session.mjs) — builds & verifies the MetfluxLive session.
- [`proteomics_diff.tsv`](proteomics_diff.tsv) — LB vs. M9 Glucose proteomics (`gene`, `log2fc`).
- [`proteomics_basal_lb.tsv`](proteomics_basal_lb.tsv) — LB Miller basal proteomics (`gene`, `abundance`).
- [`metfluxlive_session_schmidt2016_lb.json`](metfluxlive_session_schmidt2016_lb.json) — ready-to-import MetfluxLive session.

## 4. How to Load in MetfluxLive

- **Instant Import:** Click **Import** → select `metfluxlive_session_schmidt2016_lb.json`.
- **Manual:** Select `E. coli (iML1515)`, medium `M9 Glucose`, save scenario, switch to `LB Broth`, click **Compare**, and load `proteomics_diff.tsv` + `proteomics_basal_lb.tsv` in **Interpret → Proteomics**.

## 5. Verification & Initial Insights

- **pFBA:** M9 Glucose = `0.708 /h`, LB Broth = `0.662 /h` (optimal).
- **Coverage:** `891` iML1515 metabolic genes mapped (`1,672` reactions projected, `70` active reactions capped by $E_B/E_A$ out of `125` downregulated — reflecting the shutdown of *de novo* amino acid biosynthesis when exogenous amino acids are abundant in LB).
- **Pool Shifts (MOMA + MDF):** `30` combined differential pool shifts (`B* = 2.07 kJ/mol`).
