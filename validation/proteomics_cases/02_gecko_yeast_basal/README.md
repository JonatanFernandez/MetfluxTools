# Case 02 — *S. cerevisiae* S288c Basal Absolute Proteomics (GECKO / Lahtvee et al. 2017)

**Model:** `yeast-gem` (Yeast-GEM v9.1.1)  
**Contrast:** `Verduyn Glucose` (`verduyn`) vs. `YNB Ethanol` (`ynbEth`), with absolute basal proteomics (`nmol/gDW`) resolved natively via UniProt accessions.

## 1. Provenance & Downloaded Files

- **Primary Study:** Lahtvee et al. (2017), *Cell Systems* 4:495–504 (curated in SysBioChalmers/GECKO).
- **Source URL:** `https://raw.githubusercontent.com/SysBioChalmers/GECKO/main/tutorials/full_ecModel/data/proteomics.tsv`.
- **Local Cache:** `tools/cache/proteomics_cases/02_oliveira2012_yeast/gecko_yeast_proteomics.tsv`.

## 2. Exact Transformations (`prepare.py`)

- Averaged the 3 positive biological replicates (`Standard _A`, `Standard _B`, `Standard _C`, units: `nmol/gDW`) per UniProt accession (`uniprotID_S288c`).
- Exported `1,772` UniProt proteins to `proteomics_basal.tsv` (`protein`, `abundance`) — testing MetfluxLive's native UniProt → Yeast-GEM ORF/symbol resolver and **Basal Proteomics** mode.

## 3. Files in This Folder

- [`prepare.py`](prepare.py) — reproducible ETL script.
- [`build_session.mjs`](build_session.mjs) — builds & verifies the MetfluxLive session.
- [`proteomics_basal.tsv`](proteomics_basal.tsv) — absolute yeast proteome (`protein`, `abundance` in nmol/gDW).
- [`metfluxlive_session_gecko_yeast.json`](metfluxlive_session_gecko_yeast.json) — ready-to-import MetfluxLive session.

## 4. How to Load in MetfluxLive

- **Instant Import:** Click **Import** → select `metfluxlive_session_gecko_yeast.json`.
- **Manual:** Select `Yeast (Yeast-GEM)`, medium `Verduyn`, save scenario `S. cerevisiae Verduyn Glucose`, switch to `YNB Ethanol`, click **Compare**, and load `proteomics_basal.tsv` in **Interpret → Proteomics (Basal tab)**.

## 5. Verification & Initial Insights

- **pFBA:** Verduyn Glucose = `0.664 /h`, YNB Ethanol = `0.134 /h` (both optimal).
- **Pool Shifts (MOMA + MDF):** `28` combined differential pool shifts (`B* = 0.96 kJ/mol`) capturing the Crabtree fermentation → respiratory ethanol assimilation transition.
