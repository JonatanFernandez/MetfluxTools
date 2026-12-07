#!/usr/bin/env python3
"""
Build data/<slug>/regulons.json for organisms with no native TF-target resource, by projecting
the human CollecTRI network through curated model-organism-database (MOD) orthology.

Why this exists
---------------
Three of MetfluxLive's GEMs have no usable native network:

  * zebrafish-gem -- TFLink v1.0 D. rerio holds only 17 distinct TFs in total, and they are
    embryonic pluripotency ChIP-seq (nanog 1206 targets, foxh1 620, sall4 392, pou5f1, sox2,
    eomesa) plus two architectural proteins (ctcf, rad21a). nanog alone is 67 % of the genes it
    covers, and Small-scale.evidence = Yes leaves 0 TFs with >=3 metabolic targets. There is no
    metabolic TF in the file at all.
  * rat-gem -- already shipped from "CollecTRI (OmniPath orthology)", but OmniPath's homology
    translation reaches only 425 of the 2804 model genes (15.2 %), against 1069 of 2846 (37.6 %)
    for mouse built the same way. The bottleneck is the orthology, not CollecTRI.

Both are fixed by the same change: take the orthology from the organism's own MOD, which curates
it gene by gene with a publication per assertion, instead of from a generic homology translation.

What this does NOT do
---------------------
It adds no measurement made in the target organism. Every edge is a human edge re-labelled.
See the "Limitations" block in the emitted meta, and tools/orthoreg/README.md.

Usage:  python3 tools/orthoreg/build_ortho_regulons.py zebrafish <human_orthos.txt> [-o OUT]
        python3 tools/orthoreg/build_ortho_regulons.py rat <ORTHOLOGS_RAT.txt>   [-o OUT]
"""
import csv, json, os, sys, argparse, datetime, statistics
from collections import defaultdict, Counter

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

# ---------------------------------------------------------------- organism table
ORG = {
    "zebrafish": dict(
        slug="zebrafish-gem", taxon="Danio rerio (7955)",
        orth_source="ZFIN human_orthos.txt (retrieved {date})",
        orth_license="ZFIN data and annotations: CC BY 4.0 "
                     "(https://zfin.atlassian.net/wiki/spaces/general/pages/1942160112)",
        orth_cite="Bradford YM et al., Genetics 220(4):iyac016, 2022 (ZFIN)",
        # one row per orthology assertion+publication: col1 = zf symbol, col3 = human symbol
        cols=(1, 3), skip_hash=False,
    ),
    "rat": dict(
        slug="rat-gem", taxon="Rattus norvegicus (10116)",
        orth_source="RGD ORTHOLOGS_RAT.txt (retrieved {date})",
        orth_license="RGD data: free for academic and commercial use with attribution "
                     "(https://rgd.mcw.edu/wg/citing-rgd/)",
        orth_cite="Vedi M et al., Nucleic Acids Res 53(D1):D1057, 2025 (RGD)",
        cols=(0, 4), skip_hash=True,
    ),
}

HUMAN_SRC = "CollecTRI (OmniPath), as shipped in data/human-gem/regulons.json"
HUMAN_CITE = "Muller-Dott S et al., Nucleic Acids Res 51(20):10934, 2023 (CollecTRI)"
MIN_MET = 3          # same threshold as every other bundled regulons.json
IDENTITY_SEP = "/"   # how collapsed ohnolog groups are named: "myca/mycb"


def load_orthology(path, cols, skip_hash):
    """human symbol (upper) -> {target symbol: n assertions}"""
    ci, hi = cols
    h2t = defaultdict(Counter)
    with open(path, newline="", encoding="utf-8", errors="replace") as f:
        src = (l for l in f if not l.startswith("#")) if skip_hash else f
        rd = csv.reader(src, delimiter="\t")
        first = True
        for row in rd:
            if len(row) <= max(ci, hi):
                continue
            tgt, hum = row[ci].strip(), row[hi].strip()
            if first and (hum.upper().startswith("HUMAN_GENE") or hum == "" or "SYMBOL" in hum.upper()):
                first = False
                continue
            first = False
            if tgt and hum:
                h2t[hum.upper()][tgt] += 1
    return h2t


def model_universe(slug):
    """lowercase symbol/alias -> canonical model symbol; plus the canonical set"""
    model = json.load(open(f"{ROOT}/data/{slug}/model.json"))
    canon, lookup = set(), {}
    for g in model["genes"]:
        gid, sym = g[0], (g[1] or g[0])
        canon.add(sym)
        lookup.setdefault(sym.lower(), sym)
        lookup.setdefault(gid.lower(), sym)
    try:
        info = json.load(open(f"{ROOT}/data/{slug}/gene_info.json"))["genes"]
        for sym, v in info.items():
            for a in v.get("al", []):
                lookup.setdefault(str(a).lower(), sym)
    except FileNotFoundError:
        pass
    return canon, lookup


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("organism", choices=sorted(ORG))
    ap.add_argument("orthology")
    ap.add_argument("-o", "--out", default=None)
    a = ap.parse_args()
    cfg = ORG[a.organism]
    slug = cfg["slug"]
    today = datetime.date.today().isoformat()

    canon, lookup = model_universe(slug)
    h2t = load_orthology(a.orthology, cfg["cols"], cfg["skip_hash"])
    print(f"orthology: {len(h2t)} human genes -> {sum(len(v) for v in h2t.values())} pairs")

    human = json.load(open(f"{ROOT}/data/human-gem/regulons.json"))
    hgenes = human["genes"]
    print(f"human source: {len(human['tfs'])} TFs, "
          f"{sum(len(f)//2 for _, f in human['tfs'])} edges")

    def best(sym_u):
        """the single highest-evidence ortholog of a human gene (ties -> alphabetical)"""
        c = h2t.get(sym_u)
        if not c:
            return None
        return sorted(c.items(), key=lambda kv: (-kv[1], kv[0]))[0][0]

    # ---- project every human edge -------------------------------------------------------
    # TARGETS keep every paralog: a human edge genuinely applies to each ohnolog and we have no
    # evidence to pick one. COMPLEXES (CollecTRI "A_B") collapse to one entry built from the
    # best-evidence paralog of each subunit, so that FOS_JUN does not become 6 identical regulons.
    edges = defaultdict(dict)          # tf name -> {target symbol: sign}
    conflicts = 0
    lost_tf, kept_tf = set(), set()
    for tf, flat in human["tfs"]:
        parts = tf.split("_")
        if len(parts) > 1:
            sub = [best(p.upper()) for p in parts]
            names = ["_".join(sub)] if all(sub) else []
        else:
            names = sorted(h2t.get(tf.upper(), {}))
        if not names:
            lost_tf.add(tf)
            continue
        kept_tf.add(tf)
        for k in range(0, len(flat), 2):
            tgt_h, sign = hgenes[flat[k]], flat[k + 1]
            for tgt in h2t.get(tgt_h.upper(), ()):
                sym = lookup.get(tgt.lower(), tgt)
                for name in names:
                    prev = edges[name].get(sym)
                    if prev is not None and prev != sign:
                        edges[name][sym] = 0      # conflicting evidence: cancel, as compileRegulons does
                        conflicts += 1
                    else:
                        edges[name][sym] = sign
    for t in list(edges):
        edges[t] = {g: s for g, s in edges[t].items() if s}
    print(f"human TFs with no ortholog: {len(lost_tf)} (mapped {len(kept_tf)}); "
          f"cancelled by sign conflict: {conflicts}")

    # ---- collapse indistinguishable regulons --------------------------------------------
    # After paralog expansion myca and mycb carry byte-identical target sets, so the ULM must give
    # them the same t statistic for ever. Shipping both means half the table is tied pairs that
    # look like a bug. They are merged into one entry "myca/mycb"; meta.ohnologs keeps the members.
    # The TF name is only a label and an identity key in the app (reginfer.js never looks it up:
    # zRna is the ULM t statistic, and the knockdown uses the entry's metGenes), so this needs no
    # code change.
    groups = defaultdict(list)
    for t, d in edges.items():
        groups[frozenset(d.items())].append(t)
    def compact_group_name(members, species_key):
        raw = IDENTITY_SEP.join(members)
        if len(members) >= 6 and all("_" in m for m in members):
            low = [m.lower() for m in members]
            if all(any(k in m for k in ("fos", "jun")) for m in low):
                return "ap1 (fos/jun)" if species_key == "zebrafish" else "AP1 (Fos/Jun)"
            if all(any(k in m for k in ("nfkb", "rel")) for m in low):
                return "nfkb (rel/nfkb)" if species_key == "zebrafish" else "NFKB (Rel/Nfkb)"
        if len(raw) > 40:
            return f"{members[0]}/… ({len(members)})"
        return raw

    merged, ohno = {}, {}
    for key, members in groups.items():
        members.sort()
        name = compact_group_name(members, species)
        merged[name] = dict(key)
        if len(members) > 1:
            ohno[name] = members
    n_tied = sum(len(v) for v in ohno.values())
    print(f"collapsed {n_tied} paralogous TFs into {len(ohno)} merged entries "
          f"({len(edges)} -> {len(merged)} regulons)")

    # ---- emit ----------------------------------------------------------------------------
    met, other = set(), set()
    for d in merged.values():
        for g in d:
            (met if g in canon else other).add(g)
    genes = sorted(met) + sorted(other)          # metabolic first, as reginfer.js expects
    idx = {g: i for i, g in enumerate(genes)}
    n_met = len(met)

    out_tfs, n_met_edges, n_all_edges, sizes = [], 0, 0, []
    for name in sorted(merged):
        d = merged[name]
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

    kept = {n for n, _ in out_tfs}
    cov = {g for n in kept for g in merged[n] if g in canon}
    pos = sum(1 for n in kept for s in merged[n].values() if s > 0)
    neg = sum(1 for n in kept for s in merged[n].values() if s < 0)

    doc = {
        "meta": {
            "source": f"{HUMAN_SRC}, projected onto {cfg['taxon']} by curated MOD orthology",
            "organism": cfg["taxon"],
            "orthology": cfg["orth_source"].format(date=today),
            "license": f"{cfg['orth_license']}. Human network: CollecTRI, open academic/research via OmniPath.",
            "cite": [HUMAN_CITE, cfg["orth_cite"]],
            "signed": True,
            "method": [
                "Every CollecTRI edge (TF, target, sign) is re-labelled with the curated orthologs "
                "of both endpoints; signs are carried over unchanged.",
                "Targets keep ALL paralogs: a human edge applies to each ohnolog and there is no "
                "evidence here to choose between them. This inflates coverage relative to a "
                "one-to-one network.",
                "Complexes (CollecTRI 'A_B') emit ONE entry, from the highest-evidence ortholog of "
                "each subunit, so that FOS_JUN does not become six identical regulons.",
                "Paralogous TFs whose projected target set is byte-identical are merged into one "
                "entry named 'a/b' (see meta.ohnologs); the ULM could never separate them.",
                "Edges with conflicting signs after projection cancel and are dropped, as in "
                "tools/build_regulons.mjs.",
                f"TFs with fewer than {MIN_MET} metabolic targets are dropped. No upper cap is "
                "applied, matching the human, mouse and rat files.",
            ],
            "limitations": [
                "NOT a measurement in this organism. No TF-binding or TF-perturbation experiment "
                "from this species contributed a single edge; the evidence is human, the orthology "
                "is curated, the regulatory conservation is assumed.",
                "Coverage is generous: paralog expansion duplicates one human edge onto every "
                "ohnolog, so the fraction of model genes covered overstates the independent "
                "evidence behind it.",
                "A merged 'a/b' entry means the two paralogs are indistinguishable from this "
                "network alone, not that they are biologically interchangeable.",
                "Human-specific and lineage-specific regulation is imported wholesale; "
                "teleost- or rodent-specific regulation is absent by construction.",
                "Divergence of regulatory wiring after the ortholog split is not modelled, and is "
                "expected to be largest for stress- and immune-responsive TFs.",
            ],
            "built": today,
            "nTFs": len(out_tfs), "nMetGenes": n_met, "nGenes": len(genes),
            "nMetEdges": n_met_edges, "nAllEdges": n_all_edges,
        },
        "nMet": n_met, "genes": genes, "tfs": out_tfs,
    }
    if ohno:
        doc["meta"]["ohnologs"] = {k: v for k, v in sorted(ohno.items()) if k in kept}

    out = a.out or f"{os.path.dirname(os.path.abspath(__file__))}/regulons_{a.organism}_draft.json"
    json.dump(doc, open(out, "w"), separators=(",", ":"))

    print(f"\n=== {slug}")
    print(f"  TFs with >={MIN_MET} metabolic targets : {len(out_tfs)}")
    print(f"  model genes covered                   : {len(cov)} of {len(canon)} "
          f"({100*len(cov)/len(canon):.1f} %)")
    print(f"  genes in file                         : {len(genes)} (nMet {n_met})")
    print(f"  metabolic edges / all edges           : {n_met_edges} / {n_all_edges}")
    print(f"  regulon size (metabolic)              : median {statistics.median(sizes):g}  "
          f"p90 {sorted(sizes)[int(.9*len(sizes))-1]}  max {max(sizes)}")
    print(f"  signs                                 : +1 {pos}  -1 {neg} "
          f"({100*neg/(pos+neg):.1f} % repressing)")
    print(f"  merged ohnolog entries kept           : {len(doc['meta'].get('ohnologs', {}))}")
    print(f"  -> {out} ({os.path.getsize(out)} bytes)")

if __name__ == "__main__":
    main()
