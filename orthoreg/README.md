# Orthology-projected regulons — zebrafish and rat

Builds a `regulons.json` for GEMs that have no usable transcription-factor network of their own,
by projecting the human CollecTRI network through **curated model-organism-database orthology**.

```
python3 tools/orthoreg/build_ortho_regulons.py zebrafish <human_orthos.txt>
python3 tools/orthoreg/build_ortho_regulons.py rat       <ORTHOLOGS_RAT.txt>
node    tools/validate_regulons.mjs tools/orthoreg/regulons_zebrafish_draft.json zebrafish-gem
```

Neither draft is installed into `data/`. Both are proposals.

---

## 1. Why these two organisms

### zebrafish-gem had nothing

TFLink v1.0 *Danio rerio* (25 960 rows) was measured against Zebrafish-GEM's 2705 genes:

| | |
|---|---|
| distinct TFs in the whole file | **17** |
| TFs with ≥3 metabolic targets | 12 |
| with `Small-scale.evidence = Yes` | **0** |

The twelve are embryonic pluripotency ChIP-seq — `nanog` 1206 targets, `foxh1` 620, `sall4` 392,
`smad2` 322, `pou5f1`, `sox2`, `eomesa` — plus two architectural proteins, `ctcf` and `rad21a`.
`nanog` alone accounts for 67 % of the genes covered. There is **no metabolic TF in the file**.
Unusable; not a threshold that can be tuned.

### rat-gem had something worse than it needed to

`data/rat-gem/regulons.json` already ships from *CollecTRI (OmniPath orthology)*, but reaches only
**425 of 2804 model genes (15.2 %)**, against **1069 of 2846 (37.6 %)** for mouse built the same
way. Same network, same method, same clade — so the gap is not CollecTRI. It is OmniPath's generic
homology translation. Replacing it with RGD's curated orthology **triples the coverage**.

---

## 2. Result

| | zebrafish (new) | rat (new) | rat (shipped) |
|---|---|---|---|
| TFs with ≥3 metabolic targets | 393 | 407 | 837 \* |
| model genes covered | **1140 / 2705 = 42.1 %** | **1274 / 2804 = 45.4 %** | 425 / 2804 = 15.2 % |
| metabolic edges | 7 597 | 8 215 | 2 609 |
| regulon size, metabolic (median / p90 / max) | 8 / 44 / 328 | 8 / 47 / 352 | — |
| signed | yes, 17.0 % repressing | yes, 16.6 % repressing | yes |
| merged paralog entries | 160 | 2 | — |

\* not comparable: the shipped file counts TFs by *total* targets, not metabolic ones.

Where zebrafish would land among the bundled organisms:

| organism | genes | TFs | covered | % | signed |
|---|---|---|---|---|---|
| yeast-gem | 1143 | 145 | 929 | 81.3 % | yes |
| ecoli-gem | 1516 | 239 | 1129 | 74.5 % | yes |
| fruitfly-gem | 1738 | 89 | 1155 | 66.5 % | **no** |
| human-gem | 2870 | 917 | 1327 | 46.2 % | yes |
| **rat-gem (proposed)** | 2804 | 407 | 1274 | **45.4 %** | yes |
| **zebrafish-gem (proposed)** | 2705 | 393 | 1140 | **42.1 %** | yes |
| mouse-gem | 2846 | 838 | 1069 | 37.6 % | yes |
| rat-gem (shipped) | 2804 | 837 | 425 | 15.2 % | yes |

Every metabolic TF that matters survives, with its paralogs: `hnf4a`, `pparaa/pparab`,
`pparda/ppardb`, `pparg`, `srebf1`, `srebf2`, `nr1h3`, `hif1aa/hif1ab`, `mlxipl`, `ppargc1a`,
`nfe2l2a/nfe2l2b`, `atf4a/atf4b`, `foxo1a/foxo1b`, `esrra`, `tfeb`, `cebpa`, `rxraa/rxrab`.
Only `NR1H2` (LXRβ) and `NR1I3` (CAR) are absent, and both are real teleost gene losses.

---

## 3. Sources

| what | source | license | cite |
|---|---|---|---|
| TF→target edges and signs | CollecTRI via OmniPath, as shipped in `data/human-gem/regulons.json` | open academic/research via OmniPath | Müller-Dott S *et al.*, *Nucleic Acids Res* 51(20):10934, 2023 |
| human↔zebrafish orthology | [ZFIN `human_orthos.txt`](https://zfin.org/downloads) — 17 254 pairs, one row per assertion+publication | **CC BY 4.0** for data and annotations ([terms](https://zfin.atlassian.net/wiki/spaces/general/pages/1942160112)) | Bradford YM *et al.*, *Genetics* 220(4):iyac016, 2022 |
| human↔rat orthology | [RGD `ORTHOLOGS_RAT.txt`](https://download.rgd.mcw.edu/data_release/RAT/ORTHOLOGS_RAT.txt) — 19 085 human genes | free for academic and commercial use with attribution | Vedi M *et al.*, *Nucleic Acids Res* 53(D1):D1057, 2025 |
| (rejected) zebrafish TF binding | TFLink v1.0 *D. rerio* | free for non-commercial use | Liska O *et al.*, *Database* 2022:baac083 |

ZFIN's own terms page states CC BY 4.0 for data and annotations and BSD-3 for software, with no
commercial restriction. Note that third-party catalogues (data.gov) list ZFIN under ODbL and an
older Confluence revision carried a non-commercial clause; the current terms page is the one cited.

---

## 4. Method, and the four decisions inside it

1. **Signs carry over unchanged.** CollecTRI is signed, so these files are `signed: true` — unlike
   `fruitfly-gem`, which is a binding network with `signed: false`.
2. **Targets keep every paralog.** A human edge genuinely applies to each ohnolog and nothing here
   can choose between them. This is what makes the coverage usable, and it is also why the
   coverage is generous (see Limitations).
3. **Complexes emit one entry.** CollecTRI's 25 complexes (`FOS_JUN`, `REL_RELA`, …) would expand
   combinatorially — `FOS_JUN` alone becomes six zebrafish names — pushing total edges from 59 625
   to 89 439 and the p90 regulon from 44 to 101 metabolic targets. Each complex instead emits a
   single entry built from the **highest-ZFIN-evidence ortholog of each subunit**.
4. **Indistinguishable regulons are merged.** After paralog expansion, `myca` and `mycb` hold
   byte-identical target sets, so the ULM must return the same *t* for both for ever. 583 such TFs
   were merged into 274 entries named `myca/mycb`, of which 160 survive the ≥3-metabolic-target
   filter. `meta.ohnologs` keeps the membership.

   **This needs no application code.** A TF name is only a display label and an identity key:
   `ulm()` never looks it up (`zRna` is the ULM *t* statistic, not the TF's own mRNA), the
   knockdown at `reginfer.js:1226` uses the entry's `metGenes`, and `app.js` uses `.tf` only for
   the `data-marktf` chip and for selection identity.

Edges whose signs conflict after projection cancel and are dropped, matching `compileRegulons()`
in `tools/build_regulons.mjs` (32 cancelled for zebrafish, 2 for rat). TFs with fewer than 3
metabolic targets are dropped. **No upper cap is applied**, matching the human, mouse and rat
files; the broadest regulon is `sp1` at 28 % of the measurable universe, and `reginfer.js:524`
already exposes `universePct` for interpretation.

---

## 5. Limitations

These belong in the UI, not just here. They are also written into `meta.limitations`.

1. **This is not a measurement in either organism.** No TF-binding or TF-perturbation experiment
   from zebrafish or rat contributed a single edge. The evidence is human, the orthology is
   curated, and the conservation of regulatory wiring is **assumed**.
2. **Coverage is generous.** Paralog expansion duplicates one human edge onto every ohnolog, so
   42.1 % overstates the independent evidence behind it. For zebrafish the honest figure is closer
   to the number of distinct *human* genes behind those 1140 — a one-to-one network would cover
   less.
3. **A merged `a/b` entry means indistinguishable, not interchangeable.** `myca` and `mycb` have
   diverged in expression domain; this network cannot tell them apart, and says so.
4. **Lineage-specific regulation is missing by construction**, in both directions: human-specific
   regulation is imported wholesale, and teleost- or rodent-specific regulation is absent.
   Divergence is expected to be largest for stress- and immune-responsive TFs.
5. **The same caveat already applies to the shipped mouse and rat files**, which are built the same
   way. This is not a new compromise for the project — but zebrafish is further from human than
   mouse is, so it bites harder.

---

## 6. Validation

`../validate_regulons.mjs` imports the real `ulm()` from `js/core/reginfer.js` and checks:

* structure — index ranges, duplicate targets, duplicate TF names, `nMet` partition correctness
  (every index below `nMet` is in `model.json` and every index above it is not), weights in {+1,−1};
* that **no two shipped regulons are identical** (i.e. the merge actually worked);
* `meta.ohnologs` consistency against the shipped TF names;
* **planted-signal recovery** — set one TF's targets to ±2 over noise and confirm it ranks first;
* **null calibration** — pure noise over five seeds.

```
zebrafish: planted hnf4a  -> rank 1/393 | top: hnf4a t=154.4, hnf1a t=11.1, onecut1/onecutl t=8.8
           planted srebf1 -> rank 1/393 | top: srebf1 t=147.1, srebf2 t=15.9, mlxipl t=6.6
           planted pparg  -> rank 1/393 | top: pparg t=186.6, pparaa/pparab t=7.9, rxraa/rxrab t=7.4
           null runs (5 seeds): 22, 27, 13, 25, 14 of 393 at p<0.05 (expect ~20)
rat:       planted Hnf4a  -> rank 1/407 | top: Hnf4a t=166.2, Hnf1a t=10.8, Onecut1 t=8.4
           planted Hif1a  -> rank 1/407 | top: Hif1a t=186.8, Jun t=7.5, Epas1 t=6.7
           null runs (5 seeds): 34, 19, 28, 17, 17 of 407 at p<0.05 (expect ~20)
```

The co-regulators that come second are not planted and are a real check on the projection:
`hnf4a`→`hnf1a`/`onecut1` is the hepatocyte network, `srebf1`→`srebf2`/`mlxipl` the lipogenic one,
`pparg`→`rxraa/rxrab` is PPARγ's obligate heterodimer partner, and `Hif1a`→`Epas1` is HIF-2α.
