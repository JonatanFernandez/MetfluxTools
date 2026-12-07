"""Draft TF-target regulons for Fruitfly-GEM (data/fruitfly-gem/regulons.json).

    python3 -I tools/flyreg/build_fly_regulons.py <workdir>

Sources
  TFLink v1.0, Drosophila melanogaster, all evidence (Liska et al., Database 2022, baac083):
    https://cdn.netbiol.org/tflink/download_files/TFLink_Drosophila_melanogaster_interactions_All_simpleFormat_v1.0.tsv
    56 MB, 368 629 rows, columns Name.TF / Name.Target are FlyBase symbols, plus a
    Small-scale.evidence Yes/No flag. Free for non-commercial use.
  JASPAR 2024, species 7227 (CC BY 4.0), used ONLY as a whitelist of sequence-specific TFs:
    https://jaspar.elixir.no/api/v1/species/7227/?page_size=500&format=json   -> 337 TF names

Why the filters exist
  Raw TFLink gives 522 "TFs" and 307 826 edges, but the largest regulons belong to ash1, Myc,
  Top3beta, Cp190, TfIIB, Su(var)205, AGO2 and Nipped-B -- chromatin proteins, general
  transcription machinery, insulators and Argonaute, each with >1000 of the 1738 GEM genes as
  "targets". A ULM over a regulon covering 60 % of the genes just reports the global mean.
  So: keep only JASPAR sequence-specific TFs, drop the architectural/insulator/PcG factors by
  name, and require 3..400 metabolic targets.

  Restricting instead to TFLink's Small-scale.evidence = Yes leaves 5 TFs with >=3 metabolic
  targets and 1.8 % gene coverage: unusable.

What this file CANNOT do
  TFLink edges are binding/interaction evidence with NO direction of regulation. Every sign is
  written as +1 and meta.signed is false. With all weights +1 the ULM in js/core/reginfer.js
  degenerates to a regulon-shift t-statistic, which is a legitimate statistic -- but the
  sign-dependent machinery downstream (`expected = tfDir * sign`, the 3-step concordance, the
  regulon-knockdown feature) would silently treat every TF as an activator. Gate those on
  meta.signed before shipping this.
"""
import csv
import datetime
import json
import os
import sys
from collections import Counter, defaultdict

ROOT = "/home/ouuiea/Projects/MetfluxLive"
SLUG = "fruitfly-gem"
MIN_MET, MAX_MET = 3, 600
# HOT (High-Occupancy Target) promoters: a gene bound by this many or more DIFFERENT whitelist TFs
# is dropped from every regulon. 18 is the 99th percentile of the degree distribution.
MAX_TF_PER_TARGET = 18
# JASPAR gives these a motif, but they bind thousands of promoters: insulators, PcG, GAGA factor.
ARCH = {"dref", "ctcf", "su(hw)", "trl", "beaf-32", "zipic", "pho", "phol", "cp190", "zw5",
        "gaf", "mod(mdg4)", "ibf1", "ibf2", "pita"}


def gene_resolver():
    """lowercase symbol / alias / FBgn / Entrez / UniProt -> canonical model gene symbol."""
    model = json.load(open(f"{ROOT}/data/{SLUG}/model.json"))
    out = {}
    for g in model["genes"]:
        sym = g[1] or g[0]
        out.setdefault(sym.lower(), sym)
        out.setdefault(g[0].lower(), sym)
    info = json.load(open(f"{ROOT}/data/{SLUG}/gene_info.json"))["genes"]
    for sym, rec in info.items():
        for a in rec.get("al") or []:
            out.setdefault(a.lower(), sym)
        for k in ("eg", "fb", "ens", "up"):
            if rec.get(k):
                out.setdefault(str(rec[k]).lower(), sym)
    return out


def main(work):
    resolve = gene_resolver()
    tfs_ok = set()
    for name in json.load(open(f"{work}/jaspar_dmel_tfs.json")):
        for part in name.split("::"):          # JASPAR writes dimers as "Bgb::run"
            tfs_ok.add(part.strip().lower())

    edges = defaultdict(dict)                   # tf -> {target symbol: is_metabolic}
    with open(f"{work}/tflink_dmel_all.tsv", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            tf, target = row["Name.TF"].strip(), row["Name.Target"].strip()
            if not tf or not target or tf == "-" or target == "-":
                continue
            if tf.lower() not in tfs_ok or tf.lower() in ARCH:
                continue
            sym = resolve.get(target.lower())
            edges[tf][sym or target] = sym is not None

    # HOT filter: degree = how many different whitelist TFs bind this gene, genome-wide
    degree = Counter()
    for targets in edges.values():
        for sym in targets:
            degree[sym] += 1
    hot = {sym for sym, d in degree.items() if d >= MAX_TF_PER_TARGET}
    print(f"HOT promoters dropped (>= {MAX_TF_PER_TARGET} TFs): {len(hot)} of {len(degree)} targets")
    for tf in edges:
        edges[tf] = {s: m for s, m in edges[tf].items() if s not in hot}

    kept, met_syms, other_syms = [], set(), set()
    for tf, targets in edges.items():
        n_met = sum(1 for is_met in targets.values() if is_met)
        if not (MIN_MET <= n_met <= MAX_MET):
            continue
        kept.append((tf, targets))
        for sym, is_met in targets.items():
            (met_syms if is_met else other_syms).add(sym)

    genes = sorted(met_syms) + sorted(other_syms)   # metabolic genes first, as reginfer expects
    n_met = len(met_syms)
    idx = {g: i for i, g in enumerate(genes)}
    out_tfs, n_met_edges, n_all_edges = [], 0, 0
    for tf, targets in sorted(kept):
        flat = []
        for sym in sorted(targets, key=lambda s: idx[s]):
            flat += [idx[sym], 1]                   # +1 is a PLACEHOLDER: see meta.signed
            n_all_edges += 1
            n_met_edges += targets[sym]
        out_tfs.append([tf, flat])

    doc = {
        "meta": {
            "source": "TFLink v1.0 (D. melanogaster, all evidence) restricted to JASPAR 2024 "
                      "D. melanogaster sequence-specific TFs",
            "organism": "Drosophila melanogaster (7227)",
            "license": "TFLink: free for non-commercial use (Liska et al., Database 2022, "
                       "baac083). JASPAR 2024: CC BY 4.0",
            "signed": False,
            "note": "Binding/interaction evidence with NO direction of regulation: every sign is "
                    "+1 as a placeholder. The ULM score is a regulon-shift statistic, not a TF "
                    "activity direction.",
            "filters": {"tfWhitelist": f"JASPAR 2024 species 7227, {len(tfs_ok)} TF names",
                        "excluded": sorted(ARCH),
                        "minMetTargets": MIN_MET, "maxMetTargets": MAX_MET,
                        "maxTFsPerTarget": MAX_TF_PER_TARGET, "hotPromotersDropped": len(hot)},
            "built": datetime.date.today().isoformat(),
            "nTFs": len(out_tfs), "nMetGenes": n_met, "nGenes": len(genes),
            "nMetEdges": n_met_edges, "nAllEdges": n_all_edges,
        },
        "nMet": n_met, "genes": genes, "tfs": out_tfs,
    }
    path = f"{work}/regulons_fruitfly_draft.json"
    json.dump(doc, open(path, "w"), separators=(",", ":"))
    print(json.dumps(doc["meta"], indent=1))
    print("wrote", path, os.path.getsize(path), "bytes")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else ".")
