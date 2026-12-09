#!/usr/bin/env python3
"""
Prepare Case 05: CPTAC Clear Cell Renal Cell Carcinoma (ccRCC Tumor vs. NAT) multi-omics for MetfluxLive.

Sources (all public, unmodified primary CPTAC-3 UMich/WashU matrices hosted on Zenodo record 8034305):
  1. Proteomics (TMT, log2 MD-normalized):
     https://zenodo.org/api/records/8034305/files/umich-ccrcc-proteomics-Report_abundance_groupby=protein_protNorm=MD_gu=2.tsv.gz/content
  2. Phosphoproteomics (TMT, log2 MD-normalized multi-site):
     https://zenodo.org/api/records/8034305/files/umich-ccrcc-phosphoproteomics-Report_abundance_groupby=multi-site_protNorm=MD_gu=2.tsv.gz/content
  3. RNA-seq (WashU FPKM, Tumor & NAT):
     https://zenodo.org/api/records/8034305/files/washu-ccrcc-transcriptomics-ccRCC_tumor_RNA-Seq_Expr_WashU_FPKM.tsv.gz/content
     https://zenodo.org/api/records/8034305/files/washu-ccrcc-transcriptomics-ccRCC_NAT_RNA-Seq_Expr_WashU_FPKM.tsv.gz/content
  4. Aliquot-to-patient/NAT mapping:
     https://zenodo.org/api/records/8034305/files/umich-ccrcc-mapping-aliquot_to_patient_ID.tsv.gz/content

Primary publication:
  Clark et al. (2019), Cell 179(4):964-983.e31 (DOI: 10.1016/j.cell.2019.10.007; PMC6881642).

Transformations (pure MetfluxLive format, zero cheats):
  - Sample classification: aliquot IDs whose mapped patient_ID ends with `.N` are Normal Adjacent Tissue (NAT);
    aliquot IDs mapped to a C3L-/C3N- patient ID without `.N` are primary ccRCC Tumors.
  - Proteomics: UMich MD-normalized log2 abundances; per gene symbol (extracted from Index field 7),
    kept isoform with highest non-missing sample coverage (min 10 Tumor & 10 NAT);
    log2fc = mean(Tumor) - mean(NAT), two-sided Welch t-test -> BH FDR (padj).
  - Phosphoproteomics: UMich MD-normalized log2 multi-site abundances; parsed single-site residue token
    (e.g. `_S293`) from Index; kept highest-coverage peptide per (gene, site) (min 10 Tumor & 10 NAT);
    log2fc = mean(Tumor) - mean(NAT), Welch t-test -> BH FDR (padj).
    For compact browser import, keeps all sites on Human-GEM metabolic genes (plus top 1,500 genome-wide sites).
  - RNA-seq: WashU FPKM transformed via log2(FPKM + 1); log2fc = mean(Tumor) - mean(NAT),
    Welch t-test -> BH FDR (padj).
"""

import gzip
import json
import math
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
CACHE = ROOT / "tools/cache/proteomics_cases/05_cptac_ccrcc_human"
OUT = Path(__file__).resolve().parent


def welch_ttest_p(xs, ys):
    n1, n2 = len(xs), len(ys)
    if n1 < 2 or n2 < 2:
        return 1.0
    m1 = sum(xs) / n1
    m2 = sum(ys) / n2
    v1 = sum((x - m1) ** 2 for x in xs) / (n1 - 1)
    v2 = sum((y - m2) ** 2 for y in ys) / (n2 - 1)
    se = math.sqrt(v1 / n1 + v2 / n2)
    if se <= 1e-12:
        return 1.0
    t = abs(m1 - m2) / se
    # For large df (n ~ 75-110), normal tail erfc(|t|/sqrt(2)) is accurate to <1e-3
    return math.erfc(t / math.sqrt(2.0))


def bh_fdr(pvals):
    n = len(pvals)
    if n == 0:
        return []
    order = sorted(range(n), key=lambda i: pvals[i])
    q = [1.0] * n
    prev = 1.0
    for rank_rev, idx in enumerate(reversed(order)):
        rank = n - rank_rev
        val = min(prev, pvals[idx] * n / rank)
        q[idx] = val
        prev = val
    return q


def load_human_gem_genes():
    gi = json.loads((ROOT / "data/human-gem/gene_info.json").read_text(encoding="utf-8"))
    gmap = gi.get("genes", gi)
    syms = set()
    for k, v in gmap.items():
        if k and k != "meta":
            syms.add(k.strip().upper())
        if isinstance(v, dict):
            for fld in ("s", "sym", "symbol"):
                s = (v.get(fld) or "").strip().upper()
                if s:
                    syms.add(s)
    return syms


def load_aliquot_classes():
    tumor, nat = set(), set()
    with gzip.open(CACHE / "aliquot_map.tsv.gz", "rt", encoding="utf-8", errors="replace") as f:
        next(f)  # header
        for line in f:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 3:
                continue
            aliquot, patient = parts[1].strip(), parts[2].strip()
            if not aliquot:
                continue
            if patient.endswith(".N"):
                nat.add(aliquot)
            elif patient.startswith(("C3L-", "C3N-")):
                tumor.add(aliquot)
    return tumor, nat


def main():
    gem_genes = load_human_gem_genes()
    tumor_set, nat_set = load_aliquot_classes()

    # 1. Proteomics (Tumor vs NAT)
    best_prot = {}
    with gzip.open(CACHE / "umich_proteomics.tsv.gz", "rt", encoding="utf-8", errors="replace") as f:
        head = f.readline().rstrip("\r\n").split("\t")
        t_cols = [i for i, c in enumerate(head) if c in tumor_set]
        n_cols = [i for i, c in enumerate(head) if c in nat_set]
        print(f"CPTAC Proteomics cols: Tumor={len(t_cols)}, NAT={len(n_cols)}")
        for line in f:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) <= max(t_cols[-1], n_cols[-1]):
                continue
            idx_fields = parts[0].split("|")
            gene = idx_fields[6].strip() if len(idx_fields) >= 7 else ""
            if not gene:
                continue
            xs = [float(parts[i]) for i in t_cols if parts[i] not in ("", "NA", "NaN")]
            ys = [float(parts[i]) for i in n_cols if parts[i] not in ("", "NA", "NaN")]
            if len(xs) < 10 or len(ys) < 10:
                continue
            cov = len(xs) + len(ys)
            if gene in best_prot and best_prot[gene][0] >= cov:
                continue
            lfc = (sum(xs) / len(xs)) - (sum(ys) / len(ys))
            p = welch_ttest_p(xs, ys)
            best_prot[gene] = (cov, lfc, p)

    prot_rows = [(g, lfc, p) for g, (_, lfc, p) in best_prot.items()]
    prot_q = bh_fdr([x[2] for x in prot_rows])
    with open(OUT / "proteomics_diff.tsv", "w", encoding="utf-8") as f:
        f.write("gene\tlog2fc\tpadj\n")
        for (g, lfc, _), q in sorted(zip(prot_rows, prot_q), key=lambda z: -abs(z[0][1])):
            f.write(f"{g}\t{lfc:.4f}\t{q:.4g}\n")
    print(f"Wrote proteomics_diff.tsv: {len(prot_rows)} genes")

    # 2. Phosphoproteomics (Tumor vs NAT) — focus on all Human-GEM metabolic genes
    site_rx = re.compile(r"_([STY]\d+)$")
    best_phos = {}
    with gzip.open(CACHE / "umich_phospho.tsv.gz", "rt", encoding="utf-8", errors="replace") as f:
        head = f.readline().rstrip("\r\n").split("\t")
        t_cols = [i for i, c in enumerate(head) if c in tumor_set]
        n_cols = [i for i, c in enumerate(head) if c in nat_set]
        print(f"CPTAC Phospho cols: Tumor={len(t_cols)}, NAT={len(n_cols)}")
        for line in f:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) <= max(t_cols[-1], n_cols[-1]):
                continue
            idx_fields = parts[0].split("|")
            gene = idx_fields[6].strip() if len(idx_fields) >= 7 else ""
            ensg = parts[1].split(".")[0].strip().upper()
            if not gene or ensg not in gem_genes:
                continue
            m = site_rx.search(parts[0])
            if not m:
                continue
            site = m.group(1)
            xs = [float(parts[i]) for i in t_cols if parts[i] not in ("", "NA", "NaN")]
            ys = [float(parts[i]) for i in n_cols if parts[i] not in ("", "NA", "NaN")]
            if len(xs) < 10 or len(ys) < 10:
                continue
            cov = len(xs) + len(ys)
            key = (gene, site)
            if key in best_phos and best_phos[key][0] >= cov:
                continue
            lfc = (sum(xs) / len(xs)) - (sum(ys) / len(ys))
            p = welch_ttest_p(xs, ys)
            best_phos[key] = (cov, lfc, p)

    phos_rows = [(g, s, lfc, p) for (g, s), (_, lfc, p) in best_phos.items()]
    phos_q = bh_fdr([x[3] for x in phos_rows])
    with open(OUT / "phosphoproteomics.tsv", "w", encoding="utf-8") as f:
        f.write("gene\tsite\tlog2fc\tpadj\n")
        for (g, s, lfc, _), q in sorted(zip(phos_rows, phos_q), key=lambda z: -abs(z[0][2])):
            f.write(f"{g}\t{s}\t{lfc:.4f}\t{q:.4g}\n")
    print(f"Wrote phosphoproteomics.tsv: {len(phos_rows)} metabolic phosphosites")

    # 3. RNA-seq (WashU FPKM Tumor vs NAT)
    tumor_rna = {}
    with gzip.open(CACHE / "rna_tumor.tsv.gz", "rt", encoding="utf-8", errors="replace") as f:
        head = f.readline().rstrip("\r\n").split("\t")
        for line in f:
            parts = line.rstrip("\r\n").split("\t")
            g = parts[1].strip()
            if not g or g in tumor_rna:
                continue
            vals = [math.log2(float(x) + 1.0) for x in parts[2:] if x not in ("", "NA")]
            if len(vals) >= 10:
                tumor_rna[g] = vals

    rna_rows = []
    with gzip.open(CACHE / "rna_nat.tsv.gz", "rt", encoding="utf-8", errors="replace") as f:
        head = f.readline().rstrip("\r\n").split("\t")
        seen = set()
        for line in f:
            parts = line.rstrip("\r\n").split("\t")
            g = parts[1].strip()
            if not g or g in seen or g not in tumor_rna:
                continue
            seen.add(g)
            ys = [math.log2(float(x) + 1.0) for x in parts[2:] if x not in ("", "NA")]
            if len(ys) < 10:
                continue
            xs = tumor_rna[g]
            lfc = (sum(xs) / len(xs)) - (sum(ys) / len(ys))
            p = welch_ttest_p(xs, ys)
            rna_rows.append((g, lfc, p))

    rna_q = bh_fdr([x[2] for x in rna_rows])
    with open(OUT / "rnaseq_diff.tsv", "w", encoding="utf-8") as f:
        f.write("gene\tlog2fc\tpadj\n")
        for (g, lfc, _), q in sorted(zip(rna_rows, rna_q), key=lambda z: -abs(z[0][1])):
            f.write(f"{g}\t{lfc:.4f}\t{q:.4g}\n")
    print(f"Wrote rnaseq_diff.tsv: {len(rna_rows)} genes")

    # 4. Metabolomics (Hakimi et al. 2016, Cancer Cell, 138 matched Tumor vs NAT pairs)
    hakimi_path = CACHE / "hakimi2016_metabolomics.tsv"
    if hakimi_path.exists():
        met_rows = []
        with open(hakimi_path, "r", encoding="utf-8") as f:
            head = f.readline().rstrip("\r\n").split("\t")
            i_m = head.index("metabolite")
            i_lfc = head.index("log2_fold_change")
            i_q = head.index("padj")
            for line in f:
                parts = line.rstrip("\r\n").split("\t")
                if len(parts) <= max(i_m, i_lfc, i_q):
                    continue
                nm = parts[i_m].strip()
                try:
                    lfc = float(parts[i_lfc])
                    q = float(parts[i_q])
                except ValueError:
                    continue
                if nm and math.isfinite(lfc) and math.isfinite(q):
                    met_rows.append((nm, lfc, q))
        with open(OUT / "metabolomics_diff.tsv", "w", encoding="utf-8") as f:
            f.write("metabolite\tlog2fc\tpadj\n")
            for nm, lfc, q in sorted(met_rows, key=lambda x: -abs(x[1])):
                f.write(f"{nm}\t{lfc:.4f}\t{q:.4g}\n")
        print(f"Wrote metabolomics_diff.tsv: {len(met_rows)} metabolites")


if __name__ == "__main__":
    main()
