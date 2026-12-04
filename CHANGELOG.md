# Changelog — MetfluxTools

All notable changes to **MetfluxTools** (the offline preprocessing, validation and automated regression-test companion repository for [MetfluxLive](https://github.com/JonatanFernandez/MetfluxLive)) are documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), aligned with MetfluxLive `vMAJOR.MINOR` releases.

---

## [1.3] - 2026-12-04

### Added
- **Offline gene metadata builder (`build_gene_info.py`)**: zero-dependency Python 3 script that queries **MyGene.info v3** (NCBI Gene / HGNC / Ensembl / MGI, CC0 / Apache 2.0) and **UniProtKB/Swiss-Prot** (CC BY 4.0) offline to generate compact bundled `data/<slug>/gene_info.json` files for **Human-GEM**, **Mouse-GEM**, and ***E. coli* iML1515** — providing chromosomal location / coordinates, aliases, curated protein names, subcellular localisations, EcoCyc/MGI/Ensembl/OMIM cross-references, and curated human genetic diseases (with MIM IDs) while keeping MetfluxLive 100 % local and private.
- **Pool accumulation & depletion validation suite (`validation/pool_predict_validate.mjs`)**: Node.js benchmark validating L1 MOMA-slack (`S·v = δ`) and two-pass Thermodynamic MDF (Noor et al. 2014 + L1 centering) on:
  - ***E. coli* iML1515** (M9 glucose): 5/5 canonical top-5 hits on active central knockouts (`ΔsdhA`, `ΔpfkA+pfkB`, `Δzwf`, `Δicd`, `Δgnd`), and single-state MDF (`B* = 1.53 kJ/mol`) Spearman ρ = 0.633 against real absolute intracellular concentrations in Metabolomics Workbench `ST002076` (*n* = 18).
  - **Human-GEM**: 4/4 canonical top-3 hits on active knockouts (`SDHB`-KO → `succinate ↑ / malate ↓ / fumarate ↓`, `FH`-KO, `DHODH`-KO, `ASS1`-KO) and two-pass MDF `B* = 0.84 kJ/mol`.
- **Automated layout, scene, multi-omics, pool-predictor, map-layers & i18n regression suite (`test_layouts.mjs`)**: verifies cell-layout geometry across all 7 GEMs, membrane/OxPhos/focus/regulon/pathquery scenes, atom-conserving pathfinding, reaction tagging, RNA-seq testable metabolites & conflict rescue, Seahorse XF conversion, physiological sensors, thermodynamic coherence, MOMA-slack/MDF pool prediction (`byMet`/`byBase`), map layer builders (`maplayers.js`) & Dark/Light theme + Appearance colour adaptation (`layerColors()`, `deltaColor()`), non-overlapping HUD structure (`#stageTop` / `#mapFocusBar`), curated pathway & gene external links, offline `gene_info.json` integrity, 7-language `#<lang>-pools` docs anchors, and 363 v1.3 i18n keys across all 7 languages.

### Changed
- **Worked-example verification (`test_demos.mjs`)**: expanded to verify all 8 worked examples (including `ko` with `Combined MOMA-slack + MDF` and `pools` with single-condition `Thermodynamic MDF`), desktop & mobile general walkthroughs (including `#secPools`), Docs anchors, and organism/medium consistency across all 7 languages.
