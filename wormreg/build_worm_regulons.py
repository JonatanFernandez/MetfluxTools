#!/usr/bin/env python3
"""
Build data/worm-gem/regulons.json from CelEsT, a published C. elegans GRN built for exactly this
purpose: estimating TF activity with decoupleR.

Source
------
CelEsT -- Perez MF, "A unified gene regulatory network for the estimation of transcription factor
activity in Caenorhabditis elegans", Genetics 229(3):iyae189, 2025. doi:10.1093/genetics/iyae189
  file  : CelEsT_annotated_v1pt1.txt from github.com/IBMB-MFP/CelEsT-MS   (code CC0 1.0)
  tables: figshare doi:10.25386/genetics.27612672.v1                      (CC BY 4.0)
  shape : 371 128 edges, 485 TFs, 14 613 targets
  cols  : source, target, weight, with_motif, in_ChIP, in_eY1H

Why CelEsT and not TFLink
-------------------------
TFLink v1.0 C. elegans (316 018 rows, 255 TFs) reaches 67.0 % of Worm-GEM but with the same
promiscuity problem as the fly: daf-16 alone takes 711 of the 1604 model genes (44 %), pha-4 669,
dpl-1 589, pqm-1 568. Restricting to Small-scale.evidence = Yes leaves 0 TFs with >=3 metabolic
targets. CelEsT is better on every axis and, decisively, the authors already did the filtering we
could not do for the fly: HOT regions excluded, operon-downstream genes removed, detection required
in 2/3 of CeNDR wild isolates, TFs with <15 targets dropped. They also tested and REJECTED
WormBase curated interactions and SJARACNe coexpression as not improving performance.

Identifier problem, and how it is solved
----------------------------------------
CelEsT uses WormBase SEQUENCE names (R13H8.1, B0304.1); Worm-GEM uses PUBLIC names for 1265 of its
1604 genes (gpd-1, pyk-1) and its gene_info.json carries no alias lists at all. Two maps bridge it,
both built from Ensembl and cached as JSON beside this script:
  worm_seqnames.json  GEM gene -> sequence name, via transcript ids (R13H8.1a.1 -> R13H8.1).
                      1563 of 1604 resolved. This is what produces the metabolic coverage.
  celest_public.json  CelEsT sequence name -> public name, via /xrefs/symbol/ one id at a time
                      (batch /lookup/symbol and MyGene.info both fail: they match only genes whose
                      SYMBOL is the sequence name, 43 %). 14 584 of 14 613 resolved (99.8 %).
  celest_tfnames.json the same for the 485 TFs; 438 have a readable public name (R13H8.1 -> daf-16).

Signs and weights
-----------------
CelEsT is unsigned BY DESIGN, not by limitation -- verbatim: "an unsigned network that does not
assign a mode of regulation (i.e. activator, repressor or bifunctional) to each TF". The authors
labelled mode of regulation from WormBase and UniProt, put it in, and removed it because it "did
not consistently improve network performance". So meta.signed is false, as for fruitfly-gem.

The weight slot carries CelEsT's own per-edge weight (0.333 / 0.667 / 1.0 by number of supporting
sources), which the paper reports improves performance. This works today: ulm() in
js/core/reginfer.js uses flat[k+1] as the regression weight with no meta.signed check and the
exact sumX2 accumulation (:177-:189), while buildIndex() forces sign = 0 for unsigned networks
(:1134), so no direction-dependent code path ever reads these magnitudes as a direction.

Caveat the paper states and we must not hide: the authors recommend mlm over ulm ("mlm consistently
performed best"), and their AUPRC 0.719 / AUROC 0.638 over 87 TF perturbation experiments is an mlm
figure. MetfluxLive has only ULM, so expect somewhat worse.

Usage: python3 tools/wormreg/build_worm_regulons.py <workdir> [--min-weight 0.0] [-o OUT]
       where <workdir> holds CelEsT_annotated_v1pt1.txt, worm_seqnames.json, celest_public.json
       and celest_tfnames.json
"""
import csv, json, os, sys, argparse, datetime, statistics
from collections import defaultdict, Counter

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SLUG = "worm-gem"
MIN_MET = 3


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("workdir")
    ap.add_argument("--min-sources", type=int, default=1, choices=(1, 2, 3),
                    help="1 = full CelEsT (the benchmarked network); 2 = corroborated edges only. "
                         "Filtering on the raw 0.333/0.667/1.0 weight is unsafe: the file stores "
                         "0.6666... and `w < 0.667` silently drops every 2-source edge.")
    ap.add_argument("-o", "--out", default=None)
    a = ap.parse_args()
    W = a.workdir
    today = datetime.date.today().isoformat()

    # ---- model universe
    model = json.load(open(f"{ROOT}/data/{SLUG}/model.json"))
    # lookup maps a key to EVERY model gene it can mean, not just the first. One worm locus is
    # shared by two distinct model genes -- ZC416.8 is both cha-1 (choline acetyltransferase) and
    # unc-17 (the vesicular ACh transporter) -- so a CelEsT edge on that sequence name is genuinely
    # ambiguous and is attached to both, exactly as a zebrafish edge is attached to both ohnologs.
    canon = set()
    lookup = defaultdict(list)

    def add_key(k, sym):
        k = str(k).lower()
        if sym not in lookup[k]:
            lookup[k].append(sym)

    for g in model["genes"]:
        gid, sym = g[0], (g[1] or g[0])
        canon.add(sym)
        add_key(sym, sym)
        add_key(gid, sym)

    # GEM gene -> sequence name; invert to sequence name -> GEM gene
    seqmap = json.load(open(f"{W}/worm_seqnames.json"))
    for wb, v in seqmap.items():
        names = [v.get("gene"), v.get("display")] if isinstance(v, dict) else [v]
        syms = next((lookup[str(n).lower()] for n in names
                     if n and lookup.get(str(n).lower())), None) or lookup.get(str(wb).lower())
        if not syms:
            continue
        keys = list(v.get("seq") or []) if isinstance(v, dict) else []
        for k in keys + [wb] + [n for n in names if n]:
            if k:
                for sym in list(syms):
                    add_key(k, sym)
    ncoll = sum(1 for v in lookup.values() if len(v) > 1)
    print(f"keys meaning more than one model gene: {ncoll}" +
          (f"  {[k for k, v in lookup.items() if len(v) > 1]}" if ncoll else ""))
    pub = json.load(open(f"{W}/celest_public.json"))      # seqname -> public name
    tfpub = json.load(open(f"{W}/celest_tfnames.json"))   # seqname -> {name: public}
    print(f"model {len(canon)} genes; resolution keys {len(lookup)}; "
          f"celest names {len(pub)}; TF names {len(tfpub)}")

    def tfname(seq):
        v = tfpub.get(seq)
        n = v.get("name") if isinstance(v, dict) else v
        return n or pub.get(seq, seq)

    def targets(seq):
        """-> list of canonical GEM symbols if in the model, else [public name]"""
        s = lookup.get(seq.lower())
        if s:
            return list(s)
        p = pub.get(seq, seq)
        s = lookup.get(p.lower())
        if s:
            return list(s)
        return [p]

    # ---- read CelEsT
    edges = defaultdict(dict)      # tf display name -> {target: weight}
    nrows = kept = 0
    wdist = Counter()
    with open(f"{W}/CelEsT_annotated_v1pt1.txt", newline="", encoding="utf-8", errors="replace") as f:
        sample = f.read(4096); f.seek(0)
        delim = "\t" if "\t" in sample.split("\n")[0] else ","
        for r in csv.DictReader(f, delimiter=delim):
            nrows += 1
            src = (r.get("source") or "").strip()
            tgt = (r.get("target") or "").strip()
            if not src or not tgt:
                continue
            try:
                w = float(r.get("weight") or 0)
            except ValueError:
                continue
            wdist[round(w, 3)] += 1
            nsrc = 3 if w > 0.9 else (2 if w > 0.5 else 1)   # supporting sources, see note below
            if nsrc < a.min_sources:
                continue
            name = tfname(src)
            for sym in targets(tgt):
                prev = edges[name].get(sym)
                if prev is None or nsrc > prev:  # a TF reached twice keeps the stronger edge
                    edges[name][sym] = nsrc
            kept += 1
    print(f"rows {nrows}; weights {dict(sorted(wdist.items()))}; kept {kept}; TFs {len(edges)}")

    # ---- emit
    met, other = set(), set()
    for d in edges.values():
        for g in d:
            (met if g in canon else other).add(g)
    genes = sorted(met) + sorted(other)        # metabolic first, as reginfer.js expects
    idx = {g: i for i, g in enumerate(genes)}
    n_met = len(met)

    out_tfs, n_met_edges, n_all_edges, sizes = [], 0, 0, []
    for name in sorted(edges):
        d = edges[name]
        n_m = sum(1 for g in d if g in canon)
        if n_m < MIN_MET:
            continue
        flat = []
        for g in sorted(d):
            flat += [idx[g], d[g]]
        out_tfs.append([name, flat])
        n_met_edges += n_m
        n_all_edges += len(d)
        sizes.append(n_m)
    kept_names = {n for n, _ in out_tfs}
    cov = {g for n in kept_names for g in edges[n] if g in canon}

    doc = {
        "meta": {
            "source": "CelEsT v1.1 (unified C. elegans GRN, annotated edge table)",
            "organism": "Caenorhabditis elegans (6239)",
            "license": "CelEsT code CC0 1.0 (github.com/IBMB-MFP/CelEsT-MS); "
                       "supplementary tables CC BY 4.0 (doi:10.25386/genetics.27612672.v1)",
            "cite": ["Perez MF, Genetics 229(3):iyae189, 2025. doi:10.1093/genetics/iyae189"],
            "signed": False,
            "note": "Unsigned BY DESIGN, not by limitation. Verbatim from the paper: 'an unsigned "
                    "network that does not assign a mode of regulation (i.e. activator, repressor "
                    "or bifunctional) to each TF'. The authors labelled mode of regulation from "
                    "WormBase and UniProt, tested it, and removed it because it 'did not "
                    "consistently improve network performance'. The weight slot therefore carries "
                    "CelEsT's own confidence weight (0.333/0.667/1.0 by number of supporting "
                    "sources), NOT a direction. The ULM score is a regulon-shift statistic.",
            "weights": "Number of supporting sources (motif / ChIP / eY1H): 1, 2 or 3. These are "
                       "CelEsT's weights 0.333/0.667/1.0 rescaled by 3, which is the same "
                       "regression: the ULM correlation r is invariant to a global scale of w "
                       "(sxx scales as c^2 and sxy as c), and 1/3 : 2/3 : 1 is exactly 1 : 2 : 3. "
                       "Integers keep the file about 40 % smaller. Used by ulm() as the "
                       "regression weight, never as a direction.",
            "filters": {
                "byCelEsTAuthors": [
                    "HOT (highly occupied target) regions excluded",
                    "operon-downstream genes removed",
                    "expression required in 2/3 of CeNDR wild isolates",
                    "TFs with fewer than 15 targets dropped",
                    "WormBase curated interactions and SJARACNe coexpression tested and rejected "
                    "as not improving performance",
                ],
                "here": {"minSupportingSources": a.min_sources, "minMetTargets": MIN_MET,
                         "maxMetTargets": None},
            },
            "identifiers": "CelEsT uses WormBase sequence names; Worm-GEM uses public names. "
                           "Mapped via Ensembl: GEM gene -> sequence name through transcript ids "
                           "(1563/1604), and CelEsT sequence name -> public name through "
                           "/xrefs/symbol/ (14584/14613 = 99.8 %; 485/485 TFs). A sequence name "
                           "that means more than one model gene (ZC416.8 = cha-1 and unc-17, one "
                           "locus, two gene products) is attached to every one of them.",
            "limitations": [
                "98.3 % of CelEsT edges rest on a SINGLE source (weight 0.333); the network is "
                "mostly motif prediction. Raising the cut to >=2 sources leaves 69 TFs and 26 % "
                "coverage, so the benchmarked full network is shipped instead.",
                "The authors recommend mlm over ulm ('mlm consistently performed best'). Their "
                "AUPRC 0.719 / AUROC 0.638 over 87 TF perturbation experiments is an mlm figure. "
                "MetfluxLive has only ULM, so performance here is expected to be somewhat worse "
                "and that benchmark must not be quoted as ours.",
                "No direction of regulation: a strong ULM score says the regulon moved, not "
                "whether the TF drove it up or down.",
                "CelEsT was assembled from whole-animal data across developmental stages; it is "
                "not tissue-specific, and C. elegans metabolic regulation is strongly "
                "tissue-partitioned (intestine, hypodermis, germline).",
            ],
            "built": today,
            "nTFs": len(out_tfs), "nMetGenes": n_met, "nGenes": len(genes),
            "nMetEdges": n_met_edges, "nAllEdges": n_all_edges,
        },
        "nMet": n_met, "genes": genes, "tfs": out_tfs,
    }
    tag = "" if a.min_sources <= 1 else f"_src{a.min_sources}"
    out = a.out or f"{os.path.dirname(os.path.abspath(__file__))}/regulons_worm_draft{tag}.json"
    json.dump(doc, open(out, "w"), separators=(",", ":"))

    print(f"\n=== {SLUG}  (minSupportingSources {a.min_sources})")
    print(f"  TFs with >={MIN_MET} metabolic targets : {len(out_tfs)}")
    print(f"  model genes covered                   : {len(cov)} of {len(canon)} "
          f"({100*len(cov)/len(canon):.1f} %)")
    print(f"  genes in file                         : {len(genes)} (nMet {n_met})")
    print(f"  metabolic edges / all edges           : {n_met_edges} / {n_all_edges}")
    if sizes:
        print(f"  regulon size (metabolic)              : median {statistics.median(sizes):g}  "
              f"p90 {sorted(sizes)[int(.9*len(sizes))-1]}  max {max(sizes)} "
              f"({100*max(sizes)/len(canon):.0f} % of the model)")
    else:
        print("  regulon size (metabolic)              : -- (no TF survived the filters)")
    print(f"  -> {out} ({os.path.getsize(out)} bytes)")

if __name__ == "__main__":
    main()
