"""Build signed TF-target regulons for Yeast-GEM (data/yeast-gem/regulons.json) from YEASTRACT+.

    python3 tools/build_yeast_regulons.py

Source
  YEASTRACT+ (Saccharomyces cerevisiae S288c, Coutinho et al., NAR 2026; Teixeira et al., NAR):
    https://yeastract-plus.org/Yeastract-Regulations-Saccharomyces_cerevisiae_S288c-2026-10-28.tsv.gz
    Free open-access academic resource (INESC-ID / ELIXIR Portugal).

Filtering rationale
  Raw YEASTRACT+ contains >820,000 rows combining Direct DNA-binding assays (ChIP-chip, ChIP-seq,
  EMSA, footprinting) and Indirect expression-only associations (knockout/overexpression microarrays
  and RNA-seq, which include downstream cascades up to >4,800 genes per TF).
  To match the precision of CollecTRI (human/mouse) and RegulonDB (E. coli), we require BOTH:
    1. Direct physical DNA-binding evidence (`EvidenceCode == "Direct"`), AND
    2. Unambiguous signed expression evidence (`AssociationType` strictly `Positive` or strictly
       `Negative`; dual/conflicting sign pairs are dropped, consistent with build_regulons.mjs).
  We require at least 3 total targets and at least 1 metabolic target in yeast-GEM.
"""
import collections
import csv
import datetime
import gzip
import json
import os
import sys

ROOT = "/home/ouuiea/Projects/MetfluxLive"
SLUG = "yeast-gem"
CACHE_GZ = f"{ROOT}/tools/cache/regulons/yeastract_scerevisiae.tsv.gz"
OUT_JSON = f"{ROOT}/data/{SLUG}/regulons.json"
MIN_TARGETS = 3


def load_model_genes():
    m = json.load(open(f"{ROOT}/data/{SLUG}/model.json"))
    met = {}
    for g in m["genes"]:
        sym = g[1] or g[0]
        met[sym.lower()] = sym
        met[g[0].lower()] = sym
    return met, len(m["genes"])


def main():
    if not os.path.exists(CACHE_GZ):
        sys.exit(f"Missing {CACHE_GZ}; download from YEASTRACT+ first.")
    met, n_model_genes = load_model_genes()

    # Track per (tf, targetKey): [has_direct, pos_count, neg_count, canonical_sym, is_met]
    edges = {}
    with gzip.open(CACHE_GZ, "rt", encoding="utf-8", errors="replace") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            tf = (row["TFgene"] or row["TForf"] or "").strip()
            tg_orf = (row["TGorf"] or "").strip()
            tg_sym = (row["TGgene"] or tg_orf or "").strip()
            if not tf or not tg_sym or tf == "-" or tg_sym == "-":
                continue
            ec = (row["EvidenceCode"] or "").strip()
            at = (row["AssociationType"] or "").strip()

            if tg_orf.lower() in met:
                tkey, canon, is_met = met[tg_orf.lower()].lower(), met[tg_orf.lower()], True
            elif tg_sym.lower() in met:
                tkey, canon, is_met = met[tg_sym.lower()].lower(), met[tg_sym.lower()], True
            else:
                tkey, canon, is_met = tg_sym.lower(), tg_sym, False

            k = (tf, tkey)
            rec = edges.get(k)
            if rec is None:
                rec = [False, 0, 0, canon, is_met]
                edges[k] = rec
            if ec == "Direct":
                rec[0] = True
            if at == "Positive":
                rec[1] += 1
            elif at == "Negative":
                rec[2] += 1

    # Keep Direct + unambiguous signed edges
    by_tf = collections.defaultdict(list)
    for (tf, _), (has_direct, pos, neg, canon, is_met) in edges.items():
        if not has_direct:
            continue
        if (pos > 0) == (neg > 0):  # neither signed, or conflicting dual regulation
            continue
        by_tf[tf].append((canon, 1 if pos > 0 else -1, is_met))

    kept = []
    met_syms, other_syms = set(), set()
    for tf, lst in sorted(by_tf.items()):
        if len(lst) < MIN_TARGETS or not any(is_met for _, _, is_met in lst):
            continue
        kept.append((tf, lst))
        for canon, _, is_met in lst:
            (met_syms if is_met else other_syms).add(canon)

    genes = sorted(met_syms) + sorted(other_syms)  # metabolic genes first (0..nMet-1)
    n_met = len(met_syms)
    g_idx = {g: i for i, g in enumerate(genes)}

    out_tfs = []
    n_met_edges = 0
    n_all_edges = 0
    for tf, lst in kept:
        lst.sort(key=lambda x: g_idx[x[0]])
        flat = []
        for canon, sign, is_met in lst:
            flat.append(g_idx[canon])
            flat.append(sign)
            n_all_edges += 1
            if is_met:
                n_met_edges += 1
        out_tfs.append([tf, flat])

    doc = {
        "meta": {
            "source": "YEASTRACT+ (S. cerevisiae S288c, Direct DNA-binding + unambiguous signed expression)",
            "organism": "Saccharomyces cerevisiae (559292)",
            "license": "YEASTRACT+: free open-access academic resource (INESC-ID / ELIXIR Portugal; Coutinho et al., NAR 2026)",
            "signed": True,
            "filters": {
                "evidence": "Direct DNA-binding AND unambiguous Positive/Negative expression",
                "minTargets": MIN_TARGETS,
                "minMetTargets": 1,
            },
            "built": datetime.date.today().isoformat(),
            "nTFs": len(out_tfs),
            "nMetGenes": n_met,
            "nGenes": len(genes),
            "nMetEdges": n_met_edges,
            "nAllEdges": n_all_edges,
        },
        "nMet": n_met,
        "genes": genes,
        "tfs": out_tfs,
    }
    with open(OUT_JSON, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, separators=(",", ":"))

    print(json.dumps(doc["meta"], indent=1))
    print(f"wrote {OUT_JSON} ({os.path.getsize(OUT_JSON)} bytes, {100*n_met/n_model_genes:.1f}% of {n_model_genes} yeast-GEM genes)")

    # Sanity-check canonical yeast metabolic TFs
    tf_lookup = {tf: {genes[flat[i]]: flat[i+1] for i in range(0, len(flat), 2)} for tf, flat in out_tfs}
    for tf, probes in [
        ("Gal4p", ["GAL1", "GAL7", "GAL10"]),
        ("GAL4", ["GAL1", "GAL7", "GAL10"]),
        ("MIG1", ["GAL1", "SUC2", "HXK1"]),
        ("GCN4", ["ARG1", "HIS4", "TRP2", "LYS1"]),
        ("HAP4", ["COX4", "CYC1", "CIT1", "SDH1"]),
        ("INO2", ["INO1", "CHO1", "OPI3"]),
        ("UPC2", ["ERG2", "ERG11", "ERG3"]),
        ("MET4", ["MET17", "MET3", "MET14"]),
    ]:
        if tf in tf_lookup:
            d = tf_lookup[tf]
            hits = {g: d.get(g) for g in probes if g in d}
            print(f"  canonical {tf:6s} (n={len(d):3d}): {hits}")


if __name__ == "__main__":
    main()
