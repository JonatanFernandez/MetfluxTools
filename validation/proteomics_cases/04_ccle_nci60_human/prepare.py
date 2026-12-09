#!/usr/bin/env python3
"""
Prepare Case 04: CCLE / NCI-60 Human NSCLC (KEAP1-mutant vs KEAP1-WT) multi-omics for MetfluxLive.

Sources (all public, unmodified primary matrices):
  1. Proteomics: Nusinow et al. (2020) Cell, Gygi Lab CCLE TMT proteomics
     URL: https://gygi.hms.harvard.edu/data/ccle/protein_quant_current_normalized.csv.gz
  2. Metabolomics: Li et al. (2019) Nature Medicine, Broad CCLE LC-MS metabolomics (225 metabolites)
     URL: https://data.broadinstitute.org/ccle/CCLE_metabolomics_20190502.csv
  3. RNA-seq: DepMap Public OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv + Model.csv
     Local: tools/validation/depmap/

Biological contrast:
  5 canonical KEAP1-mutant (NRF2-hyperactive) NSCLC cell lines:
    A549_LUNG, NCIH460_LUNG, NCIH2122_LUNG, HCC15_LUNG, NCIH23_LUNG
  vs.
  5 canonical KEAP1-WT NSCLC cell lines:
    NCIH1975_LUNG, HCC827_LUNG, NCIH1299_LUNG, NCIH358_LUNG, NCIH441_LUNG

Transformations (pure MetfluxLive format, zero cheats):
  - Proteomics: Nusinow normalized log2 relative abundance per protein; group mean(KEAP1-mut) - mean(KEAP1-WT)
    = log2FC; two-sided Welch t-test -> Benjamini-Hochberg FDR (padj). One row per gene symbol (highest
    non-missing coverage / peptide count when multiple isoforms exist).
  - Metabolomics: Li 2019 log10-transformed peak areas (converted to log2 by multiplying by log2(10) = 3.321928);
    group mean(KEAP1-mut) - mean(KEAP1-WT) = log2FC; two-sided Welch t-test -> BH FDR (padj).
  - RNA-seq: DepMap log2(TPM + 1); group mean(KEAP1-mut) - mean(KEAP1-WT) = log2FC; Welch t-test -> BH FDR (padj).
"""

import csv
import gzip
import math
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
CACHE = ROOT / "tools/cache/proteomics_cases/04_ccle_nci60_human"
DEPMAP = ROOT / "tools/validation/depmap"
OUT = Path(__file__).resolve().parent

KEAP1_MUT = ["A549_LUNG", "NCIH460_LUNG", "NCIH2122_LUNG", "HCC15_LUNG", "NCIH23_LUNG"]
KEAP1_WT = ["NCIH1975_LUNG", "HCC827_LUNG", "NCIH1299_LUNG", "NCIH358_LUNG", "NCIH441_LUNG"]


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
    # Normal approximation for fast zero-dependency p-value; refine with erf
    # (for df ~ 6-8, use Student-t approximation via incomplete beta / Wilson-Hilferty)
    num = (v1 / n1 + v2 / n2) ** 2
    den = (v1 / n1) ** 2 / (n1 - 1) + (v2 / n2) ** 2 / (n2 - 1)
    df = max(1.0, num / den) if den > 0 else float(n1 + n2 - 2)
    # Regularized incomplete beta I_x(df/2, 1/2) where x = df / (df + t^2)
    x = df / (df + t * t)
    return reg_inc_beta(df / 2.0, 0.5, x)


def reg_inc_beta(a, b, x):
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    bt = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log(1.0 - x))
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * betacf(a, b, x) / a
    return 1.0 - bt * betacf(b, a, 1.0 - x) / b


def betacf(a, b, x):
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < 1e-30:
        d = 1e-30
    d = 1.0 / d
    h = d
    for m in range(1, 100):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < 1e-30:
            d = 1e-30
        c = 1.0 + aa / c
        if abs(c) < 1e-30:
            c = 1e-30
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < 1e-30:
            d = 1e-30
        c = 1.0 + aa / c
        if abs(c) < 1e-30:
            c = 1e-30
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 1e-10:
            break
    return h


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


def main():
    # 1. Proteomics (Nusinow et al. 2020)
    prot_path = CACHE / "protein_quant_current_normalized.csv.gz"
    with gzip.open(prot_path, "rt", encoding="utf-8", errors="replace") as f:
        r = csv.reader(f)
        head = next(r)
        mut_cols = [i for i, c in enumerate(head) if "_TenPx" in c and c.split("_TenPx")[0] in KEAP1_MUT]
        wt_cols = [i for i, c in enumerate(head) if "_TenPx" in c and c.split("_TenPx")[0] in KEAP1_WT]
        print(f"Proteomics columns matched: KEAP1-mut={len(mut_cols)}, KEAP1-WT={len(wt_cols)}")
        gene_idx = head.index("Gene_Symbol")
        best_by_gene = {}
        for row in r:
            gene = row[gene_idx].strip()
            if not gene or ";" in gene:
                continue
            xs = []
            for i in mut_cols:
                try:
                    v = float(row[i])
                    if math.isfinite(v):
                        xs.append(v)
                except ValueError:
                    pass
            ys = []
            for i in wt_cols:
                try:
                    v = float(row[i])
                    if math.isfinite(v):
                        ys.append(v)
                except ValueError:
                    pass
            if len(xs) < 2 or len(ys) < 2:
                continue
            cov = len(xs) + len(ys)
            if gene in best_by_gene and best_by_gene[gene][0] >= cov:
                continue
            lfc = (sum(xs) / len(xs)) - (sum(ys) / len(ys))
            p = welch_ttest_p(xs, ys)
            best_by_gene[gene] = (cov, lfc, p)

    prot_rows = [(g, lfc, p) for g, (_, lfc, p) in best_by_gene.items()]
    prot_q = bh_fdr([x[2] for x in prot_rows])
    prot_out = OUT / "proteomics_diff.tsv"
    with open(prot_out, "w", encoding="utf-8") as f:
        f.write("gene\tlog2fc\tpadj\n")
        for (g, lfc, _), q in sorted(zip(prot_rows, prot_q), key=lambda z: -abs(z[0][1])):
            f.write(f"{g}\t{lfc:.4f}\t{q:.4g}\n")
    print(f"Wrote {prot_out.name}: {len(prot_rows)} genes")

    # 2. Metabolomics (Li et al. 2019)
    met_path = CACHE / "CCLE_metabolomics_20190502.csv"
    LOG2_10 = math.log2(10.0)
    with open(met_path, "r", encoding="utf-8") as f:
        r = csv.reader(f)
        head = next(r)
        met_names = head[2:]
        mut_rows, wt_rows = [], []
        mut_ids, wt_ids = set(), set()
        for row in r:
            cid = row[0].strip()
            did = row[1].strip()
            if cid in KEAP1_MUT:
                mut_rows.append(row[2:])
                if did:
                    mut_ids.add(did)
            elif cid in KEAP1_WT:
                wt_rows.append(row[2:])
                if did:
                    wt_ids.add(did)
    print(f"Metabolomics lines matched: KEAP1-mut={len(mut_rows)}, KEAP1-WT={len(wt_rows)}")
    met_res = []
    for j, mname in enumerate(met_names):
        xs, ys = [], []
        for row in mut_rows:
            try:
                v = float(row[j])
                if math.isfinite(v):
                    xs.append(v * LOG2_10)
            except ValueError:
                pass
        for row in wt_rows:
            try:
                v = float(row[j])
                if math.isfinite(v):
                    ys.append(v * LOG2_10)
            except ValueError:
                pass
        if len(xs) < 2 or len(ys) < 2:
            continue
        lfc = (sum(xs) / len(xs)) - (sum(ys) / len(ys))
        p = welch_ttest_p(xs, ys)
        met_res.append((mname, lfc, p))
    met_q = bh_fdr([x[2] for x in met_res])
    met_out = OUT / "metabolomics_diff.tsv"
    with open(met_out, "w", encoding="utf-8") as f:
        f.write("metabolite\tlog2fc\tpadj\n")
        for (mname, lfc, _), q in sorted(zip(met_res, met_q), key=lambda z: -abs(z[0][1])):
            f.write(f"{mname}\t{lfc:.4f}\t{q:.4g}\n")
    print(f"Wrote {met_out.name}: {len(met_res)} metabolites")

    # 3. RNA-seq (local DepMap)
    rna_mut, rna_wt = [], []
    with open(DEPMAP / "OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv", "r", encoding="utf-8") as f:
        r = csv.reader(f)
        head = next(r)
        i_mid = head.index("ModelID")
        i_def = head.index("IsDefaultEntryForModel")
        g_start = i_def + 1
        genes = [h.split(" (")[0].strip() for h in head[g_start:]]
        for row in r:
            if row[i_def].strip() != "Yes":
                continue
            mid = row[i_mid].strip()
            if mid in mut_ids:
                rna_mut.append(row[g_start:])
            elif mid in wt_ids:
                rna_wt.append(row[g_start:])
    print(f"RNA-seq lines matched: KEAP1-mut={len(rna_mut)}, KEAP1-WT={len(rna_wt)}")
    rna_res = []
    for j, g in enumerate(genes):
        if not g:
            continue
        xs = [float(row[j]) for row in rna_mut if row[j] != ""]
        ys = [float(row[j]) for row in rna_wt if row[j] != ""]
        if len(xs) < 2 or len(ys) < 2:
            continue
        lfc = (sum(xs) / len(xs)) - (sum(ys) / len(ys))
        p = welch_ttest_p(xs, ys)
        rna_res.append((g, lfc, p))
    rna_q = bh_fdr([x[2] for x in rna_res])
    rna_out = OUT / "rnaseq_diff.tsv"
    with open(rna_out, "w", encoding="utf-8") as f:
        f.write("gene\tlog2fc\tpadj\n")
        for (g, lfc, _), q in sorted(zip(rna_res, rna_q), key=lambda z: -abs(z[0][1])):
            f.write(f"{g}\t{lfc:.4f}\t{q:.4g}\n")
    print(f"Wrote {rna_out.name}: {len(rna_res)} genes")


if __name__ == "__main__":
    main()
