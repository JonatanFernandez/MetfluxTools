# C. elegans regulons from CelEsT

```
python3 tools/wormreg/build_worm_regulons.py <workdir>                   # full, benchmarked
python3 tools/wormreg/build_worm_regulons.py <workdir> --min-sources 2   # corroborated only
node    tools/validate_regulons.mjs tools/wormreg/regulons_worm_draft.json worm-gem daf-16 nhr-49
```

`<workdir>` must hold `CelEsT_annotated_v1pt1.txt`, `worm_seqnames.json`, `celest_public.json`
and `celest_tfnames.json`. Not installed into `data/`. A proposal.

---

## 1. Source

**CelEsT** — Perez MF, *"A unified gene regulatory network for the estimation of transcription
factor activity in Caenorhabditis elegans"*, **Genetics 229(3):iyae189, 2025**,
[doi:10.1093/genetics/iyae189](https://doi.org/10.1093/genetics/iyae189).

| | |
|---|---|
| edge table | `CelEsT_annotated_v1pt1.txt`, [github.com/IBMB-MFP/CelEsT-MS](https://github.com/IBMB-MFP/CelEsT-MS) |
| shape | 371 128 edges · 485 TFs · 14 613 targets |
| columns | `source`, `target`, `weight`, `with_motif`, `in_ChIP`, `in_eY1H` |
| weights | 0.333 → 364 902 edges (1 source) · 0.667 → 6 175 (2) · 1.0 → 51 (3) |
| evidence | motif only 242 528 (65 %) · ChIP only 102 418 (28 %) · eY1H only 19 956 (5 %) |
| license | code **CC0 1.0**; supplementary tables **CC BY 4.0** ([figshare](https://doi.org/10.25386/genetics.27612672.v1)) |

This is not a binding database we reinterpret. It was built for exactly our use — estimating TF
activity with decoupleR — and benchmarked for it: DESeq2 over **90 TF-perturbation RNA-seq
experiments** (45 TFs, 73 studies; 87 experiments and 42 TFs after excluding HOT), with
developmental-age correction by RAPToR. AUPRC 0.719, AUROC 0.638, comparable to DoRothEA.

### Why not TFLink

TFLink v1.0 *C. elegans* (316 018 rows, 255 TFs) reaches 67.0 % of Worm-GEM but has the fly's
promiscuity problem: `daf-16` alone takes **711 of the 1604 model genes (44 %)**, `pha-4` 669,
`dpl-1` 589, `pqm-1` 568. `Small-scale.evidence = Yes` leaves **0 TFs** with ≥3 metabolic targets.

And the CelEsT authors already did the filtering that **failed for the fly**: HOT regions excluded,
operon-downstream genes removed, expression required in 2/3 of CeNDR wild isolates, TFs with <15
targets dropped. They also tested and *rejected* WormBase curated interactions and SJARACNe
coexpression as not improving performance.

---

## 2. Result

| | full (shipped) | ≥2 sources |
|---|---|---|
| TFs with ≥3 metabolic targets | **463** | 69 |
| model genes covered | **1 254 / 1 604 = 78.2 %** | 422 = 26.3 % |
| metabolic edges / all edges | 40 586 / 370 688 | 778 / 5 131 |
| regulon size, metabolic (median / p90 / max) | 93 / 156 / 303 (19 % of model) | 8 / 24 / 46 |
| file (raw / gzip) | 2.8 MB / **831 KB** | 72 KB / 24 KB |

The full network is shipped because that is the network the paper benchmarks. 78.2 % is second only
to yeast (81.3 %) and E. coli (74.5 %) among the bundled organisms, and the size distribution is
homogeneous rather than having a promiscuous tail — unlike the fly, where `dsx` reached 14 % of the
model at a median of 12.

**Open question for review: file size.** 831 KB gzipped is 7.5× the largest bundled regulons file
(human, 111 KB). **89 % of the edges are non-metabolic targets**, which exist only to feed the
genome-wide ULM of mode B. Dropping them gives 262 KB raw / **66 KB gzip** with the same 463 TFs
and the same metabolic coverage, at the cost of that mode. Keeping them is the right default —
CelEsT's genome-wide power is the point of using it — but it is a deliberate 765 KB.

---

## 3. Identifiers

The engineering problem was namespaces, not data. CelEsT uses WormBase **sequence names**
(`R13H8.1`, `B0304.1`); Worm-GEM uses **public names** for 1265 of its 1604 genes (`gpd-1`,
`pyk-1`); and `data/worm-gem/gene_info.json` carries **no alias lists at all**.

| map | direction | method | yield |
|---|---|---|---|
| `worm_seqnames.json` | GEM gene → sequence name | Ensembl `POST /lookup/id?expand=1`, sequence name extracted from transcript ids (`R13H8.1a.1` → `R13H8.1`) | **1 563 / 1 604** |
| `celest_tfnames.json` | 485 TFs → public name | `GET /xrefs/symbol/caenorhabditis_elegans/<name>` | **485 / 485**, 438 readable (`R13H8.1` → `daf-16`) |
| `celest_public.json` | 14 613 targets → public name | same, one id at a time | **14 584 / 14 613 = 99.8 %** |

### One locus, two model genes

`ZC416.8` is the sequence name of **both** `cha-1` (choline acetyltransferase) and `unc-17` (the
vesicular acetylcholine transporter) — one locus, two gene products, and Worm-GEM carries both as
separate genes. A CelEsT edge on that name is genuinely ambiguous, so the builder attaches it to
**every** model gene the name can mean, exactly as a zebrafish edge is attached to both ohnologs.
Picking one silently is what the first build did, and which one it picked depended on the order
Ensembl happened to return synonyms in — two runs of the resolver disagreed on `ZC416.8`
(`unc-17` vs `cha-1`), `Y105E8A.7` (`lev-10` vs `eat-18`) and `B0564.1` (`tin-9.2` vs `exos-4.1`).
Only the first of those three touches the model, but the non-determinism is the point.

> **Separate finding, in the model and not in CelEsT:** `data/worm-gem/model.json` contains the
> same gene **twice** — once as `F44G3.2` with no `gene_info.json` entry, and once as `argk-1`
> (arginine kinase, WBGene00009706). F44G3.2 *is* the sequence name of argk-1. It is the only such
> duplicate in the model (41 of 1604 genes are unannotated, 36 of them sequence-named), so this is
> an isolated defect rather than a systemic one, but it inflates the gene count by one and shows a
> bare, unannotated gene in the UI. Worth an upstream report.

Three dead ends, recorded so nobody repeats them: **MyGene.info** resolved only 6 227 of 14 613
(43 %) and **Ensembl batch `POST /lookup/symbol`** was no better — both match only genes whose
*symbol* is the sequence name. The single-id `/xrefs/symbol/` endpoint does search synonyms, which
is why it takes ~2 h at ~1 id/s. **Ensembl BioMart `martservice`** returned 0 bytes and the
**WormBase FTP mirror at ftp.ebi.ac.uk** reset the connection.

---

## 4. Signs and weights

CelEsT is **unsigned by design, not by limitation.** Verbatim: *"an unsigned network that does not
assign a mode of regulation (i.e. activator, repressor or bifunctional) to each TF"*. The authors
labelled mode of regulation from WormBase and UniProt, put it into the network, and removed it
because it *"did not consistently improve network performance"*. The labels remain in their Table
S1. So `meta.signed: false`, as for `fruitfly-gem` — but here it is a published, validated choice
rather than a gap in the source.

The weight slot carries the **number of supporting sources: 1, 2 or 3**. This works today with no
code change:

* `ulm()` reads `flat[k+1]` as the regression weight with no `meta.signed` check, and accumulates
  `sumX2 += w*w` with `sxx = sumX2 − N·meanX²` (`js/core/reginfer.js:177`–`:189`);
* `buildIndex()` forces `sign = 0` for unsigned networks (`:1134`), so no direction-dependent path
  ever reads these magnitudes as a direction;
* the knockdown is already disabled for unsigned networks (`:1226`).

Integers rather than CelEsT's 0.333 / 0.667 / 1.0 because **the ULM correlation r is invariant to a
global rescale of w** — `sxx` scales as c², `sxy` as c, so r is unchanged — and 1/3 : 2/3 : 1 is
exactly 1 : 2 : 3. Verified empirically: rescaling every weight by 1/3 moves r by at most
**1.6 × 10⁻¹⁶**. It saves 34 % of the file.

> Do not filter on the raw weight. The file stores `0.6666…`, so `w < 0.667` silently drops every
> 2-source edge — it cut the high-confidence variant from 6 226 edges to 51. `--min-sources` exists
> for this reason.

---

## 5. Limitations

Written into `meta.limitations` as well.

1. **98.3 % of edges rest on a single source** (weight 0.333). The network is mostly motif
   prediction. Raising the cut to ≥2 sources leaves 69 TFs and 26.2 % coverage, so the benchmarked
   full network is shipped instead — but the coverage figure should be read with this in mind.
2. **The authors recommend `mlm`, not `ulm`** — *"mlm consistently performed best"*. Their AUPRC
   0.719 / AUROC 0.638 is an **mlm** figure over 87 experiments. MetfluxLive has only ULM, so
   performance here is expected to be somewhat worse, and **that benchmark must not be quoted as
   ours.**
3. **No direction.** A strong ULM score says the regulon moved, not whether the TF drove it up or
   down. `reginfer.js:524` flags `broad` above 10 % of the measurable universe, which fires for
   `daf-16` (24 %), `lin-54` (24 %) and `crh-2` (23 %) — correctly.
4. **Not tissue-specific.** CelEsT is assembled from whole-animal data across developmental stages,
   while *C. elegans* metabolism is strongly tissue-partitioned (intestine, hypodermis, germline).

---

## 6. Validation

```
network is UNSIGNED (weights are confidence, not direction)
structure: 463 TFs, 14615 genes (nMet 1254), min metabolic targets 3
planted daf-16 -> rank 1/463 | top: daf-16 t=106.7, nhr-28 t=19.7, nhr-80 t=19.7
planted nhr-49 -> rank 1/463 | top: nhr-49 t=142.0, nhr-204 t=7.2, nhr-34 t=5.6
planted hlh-30 -> rank 1/463 | top: hlh-30 t=90.7,  mxl-3 t=14.8, sma-9 t=14.1
planted skn-1  -> rank 1/463 | top: skn-1 t=106.3,  gmeb-1 t=8.7, lin-15B t=8.7
planted pha-4  -> rank 1/463 | top: pha-4 t=185.5,  nhr-129 t=10.2, dpl-1 t=9.5
null runs (5 seeds): 21, 23, 18, 19, 35 of 463 at p<0.05 (expect ~23)
weight scale-invariance: max |dr| on rescaling w by 1/3 = 2.2e-16 (ok)
all checks passed
```

The co-regulators ranked second are **not planted**, and are a real check on the network:
`hlh-30` (the TFEB ortholog) → `mxl-3`, its partner in lipolysis and autophagy; `daf-16` → `nhr-28`
and `nhr-80`, both NHRs of its longevity pathway; `nhr-49` → other NHRs of the same family; and
`pha-4` → `dpl-1`, which share lifespan control. One seed of the null run gave 35 rather than ~23,
which is what a dense network with nested regulons does; the mean over the five is 23.2.

---

## 7. What is kept here, and why

`worm_seqnames.json`, `celest_public.json` and `celest_tfnames.json` are kept beside the
builder because they cost **~2 h of one-id-at-a-time Ensembl calls** and cannot be regenerated any
faster. `CelEsT_annotated_v1pt1.txt` (19.7 MB) is **not** kept: re-download it with

```
curl -L -o CelEsT_annotated_v1pt1.txt \
  https://raw.githubusercontent.com/IBMB-MFP/CelEsT-MS/HEAD/CelEsT_annotated_v1pt1.txt
```
