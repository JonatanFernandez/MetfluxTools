# Cordero lab ISC/EB RNA-seq -> MetfluxLive (Fruitfly-GEM)

Source: GSE253624 (Bellec et al. 2026, Cell Rep; PMC13201213). Salmon `quant.sf` TPM,
FACS-sorted esg+ ISCs/EBs, 2 replicates x 4 conditions:
control vs aub-RNAi  x  5 % sucrose (mock) vs *Pseudomonas entomophila* (16 h).

## Files

- `metfluxlive_session_cordero_isc.json` — import with the app's **Import** button.
  Carries the medium (haemolymph of an adult fly after 16 h on 5 % sucrose only, 58
  components, saved as a named user medium) and the objective (MAR13082, generic cell
  biomass, pFBA). Verified before writing: status optimal, growth 2.7656e-2 /h.
  Does NOT carry a cell-type context: build that in the app from the TPM table.
- `fruitfly_isc_tpm.tsv` — 1664 Fruitfly-GEM genes as FlyBase symbols, TPM per
  condition (replicates averaged). Drop into
  Interpret > Gene expression > Build cell type from your RNA-seq.

## How the TPM table was made

FBtr -> FBgn via Ensembl REST (`/lookup/id?expand=1`), TPM summed per gene, FBgn mapped
to the model's gene symbols through `data/fruitfly-gem/gene_info.json`.

## Why MAR13082 and not the default objective

Fruitfly-GEM's own objective MAR00021 takes one unit of each of 33 precursors and needs
`cofactors and vitamins` (MAR00022). Measured: 1.587e-4 regardless of the medium — not a
growth rate. MAR13082 and MFL_biomass_nocof both give 3.554e-2 /h on Schneider's.

## Measured facts about this medium

| run | growth /h |
|---|---|
| Schneider's preset (reference) | 3.554e-2 |
| this medium | 2.766e-2 |
| no amino acids at all | infeasible |
| O2 = 0 | infeasible |
| trehalose only, or glucose only | 2.771e-2 (either) |

Essential amino acids by single removal: His, Lys, Arg, Val, Leu, Ile, Thr, Met, Phe, Trp
(exactly the ten Drosophila cannot synthesise). Tyrosine is limiting, not essential.

## Known limits of Fruitfly-GEM for this experiment

- Sterol auxotrophy is NOT represented: squalene (MAR01715) and lanosterol (MAR01498)
  synthesis carry no GPR, so neither the medium nor the TPM cut-off can switch them off.
- Trehalose transport (MAR10481) carries no GPR, so the collapse of `Tret1-2`
  (12.2 -> 0.26 TPM on infection) is invisible to the model.
- Thermodynamic tables are fixed at 310.15 K; the flies were at 29 C.
- No `regulons.json` for fruitfly-gem, so no TF activity inference.
