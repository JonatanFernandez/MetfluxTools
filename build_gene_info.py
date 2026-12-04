#!/usr/bin/env python3
"""Build compact offline gene metadata (gene_info.json) for Human-GEM, Mouse-GEM, and E. coli iML1515.

Sources (all open, redistributable):
  - MyGene.info v3 (NCBI Gene / HGNC / Ensembl / MGI — CC0 / Apache 2.0):
    chromosomal location, cytoband/coordinates, aliases, Entrez/MGI/Ensembl/OMIM IDs, Swiss-Prot accessions.
  - UniProtKB/Swiss-Prot REST API (CC BY 4.0):
    curated protein names, subcellular locations, curated human genetic diseases (with MIM numbers),
    and EcoCyc cross-references for E. coli.

Usage:
  python3 tools/build_gene_info.py                  # builds human-gem, mouse-gem, ecoli-gem
  python3 tools/build_gene_info.py human-gem        # builds one slug
"""

import datetime
import gzip
import json
import pathlib
import sys
import time
import urllib.parse
import urllib.request

ROOT = pathlib.Path(__file__).resolve().parent.parent
UA = "MetfluxLive-GeneInfoBuilder/1.0 (+https://metflux.live)"


def http_json(url, data=None, headers=None, retries=3):
    hdrs = {"User-Agent": UA, "Accept": "application/json"}
    if headers:
        hdrs.update(headers)
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, data=data, headers=hdrs)
            with urllib.request.urlopen(req, timeout=45) as resp:
                raw = resp.read()
                while raw[:2] == b"\x1f\x8b":
                    raw = gzip.decompress(raw)
                return json.loads(raw.decode("utf-8"))
        except urllib.error.HTTPError as err:
            body = ""
            try:
                body = err.read().decode("utf-8", errors="replace")[:300]
            except Exception:
                pass
            if attempt == retries - 1:
                raise RuntimeError(f"HTTP {err.code} for {url}: {body}") from err
            time.sleep(1.5 * (attempt + 1))
        except Exception:
            if attempt == retries - 1:
                raise
            time.sleep(1.5 * (attempt + 1))


def query_mygene(ids, scopes, species, fields):
    """Batch-POST up to 600 IDs per request to MyGene.info v3 using JSON body (safe for colons/commas)."""
    out = {}
    batch = 600
    for i in range(0, len(ids), batch):
        chunk = ids[i : i + batch]
        body = json.dumps({
            "q": chunk,
            "scopes": scopes,
            "species": species,
            "fields": fields,
        }).encode("utf-8")
        res = http_json(
            "https://mygene.info/v3/query",
            data=body,
            headers={"Content-Type": "application/json"},
        )
        for hit in res:
            q = hit.get("query")
            if not q or hit.get("notfound"):
                continue
            # Prefer hit with Swiss-Prot or higher score if duplicate query appears
            prev = out.get(q)
            if prev is None or (hit.get("uniprot", {}).get("Swiss-Prot") and not prev.get("uniprot", {}).get("Swiss-Prot")):
                out[q] = hit
        time.sleep(0.15)
    return out


def fetch_uniprot_by_accessions(accs):
    """Fetch curated Swiss-Prot annotations (diseases, subcellular location, protein name, BioCyc/EcoCyc) in batches."""
    accs = sorted({a.split("-")[0] for a in accs if a and isinstance(a, str)})
    fields = "accession,protein_name,cc_subcellular_location,cc_disease,xref_mim,xref_biocyc"
    out = {}
    batch = 80
    for i in range(0, len(accs), batch):
        chunk = accs[i : i + batch]
        url = (
            "https://rest.uniprot.org/uniprotkb/accessions?"
            + urllib.parse.urlencode({"accessions": ",".join(chunk), "fields": fields, "format": "json"})
        )
        data = http_json(url)
        for entry in data.get("results", []):
            acc = entry.get("primaryAccession")
            if acc:
                out[acc] = entry
        time.sleep(0.12)
    return out


def extract_sp(mg_hit, allow_trembl=False):
    up = mg_hit.get("uniprot")
    if isinstance(up, dict):
        sp = up.get("Swiss-Prot")
        if isinstance(sp, list) and sp:
            return sp[0]
        if isinstance(sp, str) and sp:
            return sp
        if allow_trembl:
            tr = up.get("TrEMBL")
            if isinstance(tr, list) and tr:
                return tr[0]
            if isinstance(tr, str) and tr:
                return tr
    return None


def first_scalar(val):
    if isinstance(val, list):
        return str(val[0]) if val else None
    if val is not None and val != "":
        return str(val)
    return None


def extract_ensembl(mg_hit, prefix=None):
    ens = mg_hit.get("ensembl")
    items = ens if isinstance(ens, list) else ([ens] if isinstance(ens, dict) else [])
    ids = [x.get("gene") for x in items if isinstance(x, dict) and x.get("gene")]
    if not ids:
        return None
    if prefix:
        for eid in ids:
            if str(eid).startswith(prefix):
                return eid
    return ids[0]


def extract_chr_and_pos(mg_hit):
    gp = mg_hit.get("genomic_pos")
    if isinstance(gp, list):
        # Prefer primary chromosome assembly (no patch/scaffold)
        gp = next((x for x in gp if isinstance(x, dict) and len(str(x.get("chr", ""))) <= 4), gp[0] if gp else None)
    if not isinstance(gp, dict):
        return None, None
    chrom = gp.get("chr")
    start, end, strand = gp.get("start"), gp.get("end"), gp.get("strand")
    pos = None
    if isinstance(start, int) and isinstance(end, int):
        s_kb = start / 1000.0
        e_kb = end / 1000.0
        st = "+" if strand == 1 else "−" if strand == -1 else ""
        pos = f"{s_kb:,.1f}–{e_kb:,.1f} kb" + (f" ({st})" if st else "")
    return (str(chrom) if chrom is not None else None), pos


def extract_uniprot_fields(entry):
    """Extract compact protein name, subcellular locations, curated diseases and EcoCyc ID."""
    if not entry:
        return {}
    res = {}
    # Recommended protein name
    pd = entry.get("proteinDescription") or {}
    rn = (pd.get("recommendedName") or {}).get("fullName") or {}
    if rn.get("value"):
        res["name"] = rn["value"]

    # Subcellular locations (up to 3 unique clean values)
    locs = []
    diseases = []
    for c in entry.get("comments", []):
        ct = c.get("commentType")
        if ct == "SUBCELLULAR LOCATION":
            for sl in c.get("subcellularLocations", []):
                val = (sl.get("location") or {}).get("value")
                if val and val not in locs:
                    locs.append(val)
        elif ct == "DISEASE":
            d = c.get("disease") or {}
            dname = d.get("diseaseId")
            acr = d.get("acronym")
            xref = d.get("diseaseCrossReference") or {}
            mim = xref.get("id") if xref.get("database") == "MIM" else None
            if dname:
                label = f"{dname} ({acr})" if acr and acr not in dname else dname
                if not any(x[0] == label for x in diseases):
                    diseases.append([label, mim] if mim else [label])
    if locs:
        res["sub"] = locs[:3]
    if diseases:
        res["dis"] = diseases[:6]

    # Cross-references (BioCyc/EcoCyc, MIM gene)
    for xr in entry.get("uniProtKBCrossReferences", []):
        db = xr.get("database")
        if db in ("EcoCyc", "BioCyc") and "ecocyc" not in res:
            xid = xr.get("id", "")
            if xid.startswith("EcoCyc:"):
                res["ecocyc"] = xid.split(":", 1)[1]
            elif db == "EcoCyc" and xid:
                res["ecocyc"] = xid
        elif db == "MIM" and "mim" not in res:
            props = {p.get("key"): p.get("value") for p in xr.get("properties", [])}
            if props.get("Type") in ("gene", "gene+phenotype"):
                res["mim"] = xr.get("id")
    return res


def build_organism(slug):
    model_path = ROOT / "data" / slug / "model.json"
    model = json.loads(model_path.read_text(encoding="utf-8"))
    raw_genes = model.get("genes", [])
    print(f"[{slug}] {len(raw_genes)} genes in model.json", flush=True)

    allow_trembl = slug in ("rat-gem", "zebrafish-gem", "fruitfly-gem", "worm-gem", "yeast-gem")
    if slug == "human-gem":
        ids = [g[0] for g in raw_genes]
        mg = query_mygene(
            ids,
            scopes="ensembl.gene,symbol",
            species="human",
            fields="symbol,name,alias,map_location,genomic_pos.chr,MIM,entrezgene,uniprot.Swiss-Prot",
        )
    elif slug == "mouse-gem":
        ids = [g[1] or g[0] for g in raw_genes]
        mg = query_mygene(
            ids,
            scopes="symbol,alias",
            species="mouse",
            fields="symbol,name,alias,map_location,genomic_pos.chr,MGI,ensembl.gene,entrezgene,uniprot.Swiss-Prot",
        )
    elif slug == "rat-gem":
        ids = [g[1] or g[0] for g in raw_genes]
        mg = query_mygene(
            ids,
            scopes="symbol,alias,ensembl.gene",
            species="rat",
            fields="symbol,name,alias,map_location,genomic_pos,RGD,ensembl.gene,entrezgene,uniprot",
        )
    elif slug == "zebrafish-gem":
        ids = [g[1] or g[0] for g in raw_genes]
        mg = query_mygene(
            ids,
            scopes="symbol,alias,ensembl.gene",
            species="zebrafish",
            fields="symbol,name,alias,map_location,genomic_pos,ZFIN,ensembl.gene,entrezgene,uniprot",
        )
    elif slug == "fruitfly-gem":
        ids = [g[1] or g[0] for g in raw_genes]
        mg = query_mygene(
            ids,
            scopes="symbol,alias,locus_tag,FLYBASE,ensembl.gene",
            species="7227",
            fields="symbol,name,alias,map_location,genomic_pos,FLYBASE,ensembl.gene,entrezgene,uniprot",
        )
    elif slug == "worm-gem":
        ids = [g[1] or g[0] for g in raw_genes]
        mg = query_mygene(
            ids,
            scopes="symbol,alias,locus_tag,ensembl.gene",
            species="6239",
            fields="symbol,name,alias,map_location,genomic_pos,WormBase,ensembl.gene,entrezgene,uniprot",
        )
    elif slug == "yeast-gem":
        ids = [g[0] for g in raw_genes]
        mg = query_mygene(
            ids,
            scopes="locus_tag,symbol,alias,ensembl.gene",
            species="559292,4932",
            fields="symbol,name,alias,map_location,genomic_pos,SGD,ensembl.gene,entrezgene,uniprot",
        )
    elif slug == "ecoli-gem":
        ids = [g[0] for g in raw_genes]
        mg = query_mygene(
            ids,
            scopes="locus_tag,symbol",
            species="511145,83333",
            fields="symbol,name,alias,genomic_pos,entrezgene,uniprot.Swiss-Prot",
        )
    else:
        raise ValueError(f"Unsupported slug: {slug}")

    print(f"[{slug}] MyGene matched {len(mg)}/{len(raw_genes)} genes", flush=True)

    sp_accs = [extract_sp(h, allow_trembl=allow_trembl) for h in mg.values()]
    up_map = fetch_uniprot_by_accessions(sp_accs)
    print(f"[{slug}] UniProt fetched {len(up_map)} entries", flush=True)

    out_genes = {}
    n_dis = 0
    for g in raw_genes:
        gid, sym, gname = g[0], g[1], (g[2] if len(g) > 2 else "")
        qkey = (sym or gid) if slug in ("mouse-gem", "rat-gem", "zebrafish-gem", "fruitfly-gem", "worm-gem") else gid
        hit = mg.get(qkey)
        if not hit:
            continue
        sp = extract_sp(hit, allow_trembl=allow_trembl)
        up = extract_uniprot_fields(up_map.get(sp))
        rec = {}

        # Protein name (only store if missing in model.json or cleaner from UniProt/MyGene)
        full_name = up.get("name") or hit.get("name")
        if full_name and not gname:
            rec["name"] = full_name

        chrom, pos = extract_chr_and_pos(hit)
        if slug == "ecoli-gem":
            if pos:
                rec["loc"] = f"K-12 chromosome · {pos}"
        else:
            if chrom:
                rec["chr"] = chrom
            ml = hit.get("map_location")
            if ml:
                rec["loc"] = str(ml).split("|", 1)[0].strip()
            elif chrom and pos:
                rec["loc"] = f"Chr {chrom} · {pos}"

        # Aliases (excluding symbol & gid; include MyGene symbol if model uses systematic ORF/sequence name)
        al = hit.get("alias")
        if isinstance(al, str):
            al = [al]
        al_list = list(al) if isinstance(al, list) else []
        mg_sym = hit.get("symbol")
        if mg_sym and str(mg_sym).lower() not in (sym.lower(), gid.lower()):
            al_list.insert(0, str(mg_sym))
        al_clean = []
        for a in al_list:
            sa = str(a)
            if sa and sa.lower() not in (sym.lower(), gid.lower()) and sa not in al_clean:
                al_clean.append(sa)
            if len(al_clean) >= 5:
                break
        if al_clean:
            rec["al"] = al_clean

        if up.get("sub"):
            rec["sub"] = up["sub"]
        if sp:
            rec["up"] = sp
        if hit.get("entrezgene"):
            rec["eg"] = str(hit["entrezgene"])

        # Organism-specific IDs
        if slug == "human-gem":
            mim = first_scalar(hit.get("MIM")) or up.get("mim")
            if mim:
                rec["mim"] = mim
            if up.get("dis"):
                rec["dis"] = up["dis"]
                n_dis += 1
        elif slug == "mouse-gem":
            ens = extract_ensembl(hit, prefix="ENSMUSG")
            if ens:
                rec["ens"] = ens
            mgi = first_scalar(hit.get("MGI"))
            if mgi:
                rec["mgi"] = mgi
        elif slug == "rat-gem":
            ens = extract_ensembl(hit, prefix="ENSRNOG")
            if ens:
                rec["ens"] = ens
            rgd = first_scalar(hit.get("RGD"))
            if rgd:
                rec["rgd"] = rgd.replace("RGD:", "")
        elif slug == "zebrafish-gem":
            ens = extract_ensembl(hit, prefix="ENSDARG")
            if ens:
                rec["ens"] = ens
            zfin = first_scalar(hit.get("ZFIN"))
            if zfin:
                rec["zfin"] = zfin
        elif slug == "fruitfly-gem":
            fb = first_scalar(hit.get("FLYBASE")) or extract_ensembl(hit, prefix="FBgn")
            if fb:
                rec["fb"] = fb
                rec["ens"] = fb
        elif slug == "worm-gem":
            wb = first_scalar(hit.get("WormBase")) or extract_ensembl(hit, prefix="WBGene")
            if wb:
                rec["wb"] = wb
                rec["ens"] = wb
        elif slug == "yeast-gem":
            sgd = first_scalar(hit.get("SGD"))
            if sgd:
                rec["sgd"] = sgd.replace("SGD:", "")
        elif slug == "ecoli-gem":
            if up.get("ecocyc"):
                rec["ecocyc"] = up["ecocyc"]

        if rec:
            out_genes[gid] = rec

    payload = {
        "meta": {
            "slug": slug,
            "sources": [
                "MyGene.info v3 (NCBI Gene / Ensembl / MODs)",
                "UniProtKB (CC BY 4.0)",
            ],
            "generated": datetime.date.today().isoformat(),
            "nGenes": len(raw_genes),
            "nAnnotated": len(out_genes),
            **({"nWithDiseases": n_dis} if slug == "human-gem" else {}),
        },
        "genes": out_genes,
    }
    out_path = ROOT / "data" / slug / "gene_info.json"
    out_path.write_text(json.dumps(payload, separators=(",", ":"), ensure_ascii=False), encoding="utf-8")
    kb = out_path.stat().st_size / 1024
    print(f"[{slug}] wrote {out_path.relative_to(ROOT)} ({kb:.1f} KB, {len(out_genes)}/{len(raw_genes)} annotated, diseases={n_dis})", flush=True)


ALL_SLUGS = ["human-gem", "mouse-gem", "rat-gem", "zebrafish-gem", "fruitfly-gem", "worm-gem", "yeast-gem", "ecoli-gem"]


def main():
    slugs = sys.argv[1:] or ALL_SLUGS
    for s in slugs:
        build_organism(s)


if __name__ == "__main__":
    main()
