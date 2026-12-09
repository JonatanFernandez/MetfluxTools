#!/usr/bin/env python3
"""
Prepare Case 02: GECKO / Lahtvee et al. (2017) S. cerevisiae S288c basal absolute proteomics for MetfluxLive.

Source:
  SysBioChalmers/GECKO full_ecModel tutorial proteomics (Lahtvee et al. 2017, Cell Systems 4:495-504):
  https://raw.githubusercontent.com/SysBioChalmers/GECKO/main/tutorials/full_ecModel/data/proteomics.tsv

Transformations (pure MetfluxLive format, zero cheats):
  - Input columns: uniprotID_S288c, Standard _A, Standard _B, Standard _C (absolute abundance in nmol/gDW).
  - Compute mean across positive replicates per UniProt accession.
  - Output: proteomics_basal.tsv (protein, abundance) — MetfluxLive resolves UniProt accessions natively.
"""

import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
SRC = ROOT / "tools/cache/proteomics_cases/02_oliveira2012_yeast/gecko_yeast_proteomics.tsv"
OUT = Path(__file__).resolve().parent


def main():
    rows = []
    with open(SRC, "r", encoding="utf-8") as f:
        head = f.readline().rstrip("\r\n").split("\t")
        for line in f:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 2:
                continue
            uid = parts[0].strip()
            vals = []
            for x in parts[1:]:
                try:
                    v = float(x)
                    if math.isfinite(v) and v > 0:
                        vals.append(v)
                except ValueError:
                    pass
            if uid and vals:
                rows.append((uid, sum(vals) / len(vals)))

    rows.sort(key=lambda x: -x[1])
    with open(OUT / "proteomics_basal.tsv", "w", encoding="utf-8") as f:
        f.write("protein\tabundance\n")
        for uid, mean_v in rows:
            f.write(f"{uid}\t{mean_v:.5g}\n")

    print(f"Wrote proteomics_basal.tsv: {len(rows)} UniProt proteins (nmol/gDW)")


if __name__ == "__main__":
    main()
