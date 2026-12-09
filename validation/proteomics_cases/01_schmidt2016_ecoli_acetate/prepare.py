#!/usr/bin/env python3
"""
Prepare Case 01: Schmidt et al. (2016) E. coli BW25113 M9 Glucose vs. M9 Acetate proteomics for MetfluxLive.

Source:
  Schmidt et al. (2016), Nature Biotechnology 34:104-110 (DOI: 10.1038/nbt.3418).
  Tidy public CSV from Rob Phillips Lab (Caltech):
  https://raw.githubusercontent.com/RPGroup-PBoC/growth_limits/publication/code/figures/complex_explorer/proteins_compressed.csv

Transformations (pure MetfluxLive format, zero cheats):
  - Filter dataset_name == "Schmidt et al. 2016" and conditions:
      A = "M9 Minimal Medium + Glucose" (mu = 0.58 /h)
      B = "M9 Minimal Medium + Acetate" (mu = 0.30 /h)
  - Abundances are absolute copies/cell (positive floats).
  - Compute log2fc = log2(abundance_Acetate / abundance_Glucose) for every protein with positive abundance in both.
  - Output:
      proteomics_diff.tsv      (gene, log2fc)
      proteomics_basal_glc.tsv (gene, abundance)
"""

import csv
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
SRC = ROOT / "tools/cache/proteomics_cases/01_gerosa2015_ecoli/schmidt2016_proteins.csv"
OUT = Path(__file__).resolve().parent

COND_A = "M9 Minimal Medium + Glucose"
COND_B = "M9 Minimal Medium + Acetate"


def main():
    glc, ace = {}, {}
    with open(SRC, "r", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            if "Schmidt" not in row["dataset_name"]:
                continue
            gene = row["protein"].strip()
            cond = row["condition"].strip()
            try:
                val = float(row["abundance"])
            except ValueError:
                continue
            if not gene or not math.isfinite(val) or val <= 0:
                continue
            if cond == COND_A:
                glc[gene] = val
            elif cond == COND_B:
                ace[gene] = val

    diff_rows = []
    for g in sorted(set(glc) & set(ace)):
        lfc = math.log2(ace[g] / glc[g])
        diff_rows.append((g, lfc))
    diff_rows.sort(key=lambda x: -abs(x[1]))

    with open(OUT / "proteomics_diff.tsv", "w", encoding="utf-8") as f:
        f.write("gene\tlog2fc\n")
        for g, lfc in diff_rows:
            f.write(f"{g}\t{lfc:.4f}\n")

    with open(OUT / "proteomics_basal_glc.tsv", "w", encoding="utf-8") as f:
        f.write("gene\tabundance\n")
        for g, val in sorted(glc.items(), key=lambda x: -x[1]):
            f.write(f"{g}\t{val:.4g}\n")

    print(f"Wrote proteomics_diff.tsv ({len(diff_rows)} genes) and proteomics_basal_glc.tsv ({len(glc)} genes)")


if __name__ == "__main__":
    main()
