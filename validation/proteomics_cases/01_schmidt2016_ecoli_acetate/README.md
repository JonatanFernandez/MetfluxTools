# Case 01 — *E. coli* BW25113 M9 Glucose vs. M9 Acetate (Schmidt et al. 2016)

**Model:** `ecoli-gem` (iML1515)  
**Contrast:** `M9 Minimal Medium + Glucose` ($\mu = 0.58\text{ h}^{-1}$, preset `m9glc`) vs. `M9 Minimal Medium + Acetate` ($\mu = 0.30\text{ h}^{-1}$, preset `m9ace`).

## 1. Provenance & Downloaded Files

- **Primary Study:** Schmidt et al. (2016), *The quantitative and condition-dependent Escherichia coli proteome*, *Nature Biotechnology* 34:104–110 (DOI: `10.1038/nbt.3418`).
- **Source URL:** `https://raw.githubusercontent.com/RPGroup-PBoC/growth_limits/publication/code/figures/complex_explorer/proteins_compressed.csv` (Rob Phillips Lab, Caltech).
- **Local Cache:** `tools/cache/proteomics_cases/01_gerosa2015_ecoli/schmidt2016_proteins.csv`.

## 2. Exact Transformations (`prepare.py`)

- Filtered `dataset_name == "Schmidt et al. 2016"` and conditions `"M9 Minimal Medium + Glucose"` and `"M9 Minimal Medium + Acetate"`.
- Computed `log2fc = log2(abundance_Acetate / abundance_Glucose)` across all 1,968 proteins quantified with positive copies/cell in both conditions (`proteomics_diff.tsv`).
- Exported basal glucose copies/cell for 1,986 proteins (`proteomics_basal_glc.tsv`).

## 3. Files in This Folder

- [`prepare.py`](prepare.py) — reproducible ETL script.
- [`build_session.mjs`](build_session.mjs) — builds & verifies the MetfluxLive session.
- [`proteomics_diff.tsv`](proteomics_diff.tsv) — Acetate vs. Glucose proteomics (`gene`, `log2fc`).
- [`proteomics_basal_glc.tsv`](proteomics_basal_glc.tsv) — Glucose basal proteomics (`gene`, `abundance`).
- [`metfluxlive_session_schmidt2016_acetate.json`](metfluxlive_session_schmidt2016_acetate.json) — ready-to-import MetfluxLive session.

## 4. How to Load in MetfluxLive

- **Instant Import:** Click **Import** → select `metfluxlive_session_schmidt2016_acetate.json`.
- **Manual:** Select `E. coli (iML1515)`, medium `M9 Glucose`, save scenario `E. coli M9 Glucose`, switch to `M9 Acetate`, click **Compare**, then load `proteomics_diff.tsv` (Differential tab) and `proteomics_basal_glc.tsv` (Basal tab) in **Interpret → Proteomics**.

## 5. Verification & Initial Insights

- **pFBA:** M9 Glucose = `0.708 /h`, M9 Acetate = `0.306 /h` (remarkably close to Schmidt's measured `0.30 /h` on acetate!).
- **Coverage:** `892` iML1515 metabolic genes mapped (`1,662` reactions projected, `253` active reactions capped by $E_B/E_A$ out of `867` downregulated).
- **Pool Shifts (MOMA + MDF):** `30` combined differential pool shifts (`B* = 2.45 kJ/mol`), highlighting the classic glycolysis → gluconeogenesis & glyoxylate shunt (`aceA`/`aceB`/`acs`) reprogramming.
