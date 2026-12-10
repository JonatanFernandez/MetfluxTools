// Reproducible generator for the 8 classic static worked-example sessions under data/demos/.
// Uses MetfluxLive's own core modules (medium, measured, tracerlib, tasks, ctxbuild + HiGHS WASM)
// so every worked example ships as a real `metfluxlive-session` v1 JSON file.
//
// Run: node tools/build_demo_sessions.mjs

import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";
import loadHighs from "../vendor/highs/highs.mjs";
import { findExchanges, presetMedium } from "../js/core/medium.js";
import { MEASURED_SETS, DEFAULT_TOL, measuredPreset, measuredNgam } from "../js/core/measured.js";
import { tracerLabel } from "../js/core/tracerlib.js";
import { parseTasks, TaskRunner } from "../js/core/tasks.js";
import { ContextBuilder } from "../js/core/ctxbuild.js";
import { editsFile } from "../js/core/edits.js";
import { FbaProblem } from "../js/core/fba.js";
import { Simulator } from "../js/sim.js";
import { ModelIndex } from "../js/modelindex.js";
import { offGenes, blockedReactions } from "../js/core/contexts.js";
import { IsotopologueSampler } from "../js/core/isotopologues.js";
import { EXO_TABLE, MTB_TABLE, RNA_TABLE, REG_TABLE } from "../js/ui/demos.js";

globalThis.atob ??= (s) => Buffer.from(s, "base64").toString("binary");

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const ROOT = path.resolve(__dirname, "..");
const OUT_DIR = path.join(ROOT, "data", "demos");

function loadModel(slug) {
  return JSON.parse(fs.readFileSync(path.join(ROOT, "data", slug, "model.json"), "utf8"));
}

function mediumComponents(model, mediumId, overrides = {}) {
  const supplies = presetMedium(model, mediumId);
  return supplies.map((it) => {
    const m = model.mets[it.met];
    const baseName = model.bases[m.b].n;
    const ov = overrides[baseName] || overrides[m.id] || null;
    return {
      met: m.id,
      conc: ov?.conc ?? it.conc,
      conc0: ov?.conc0 ?? ov?.conc ?? it.conc0 ?? it.conc,
      vmax: ov?.vmax ?? it.vmax,
      km: ov?.km ?? it.km,
      unlimited: ov?.unlimited !== undefined ? !!ov.unlimited : !!it.unlimited,
      hold: ov?.hold !== undefined ? !!ov.hold : !!it.hold,
      forced: ov?.forced !== undefined ? !!ov.forced : !!it.forced,
      label: ov?.label ?? null,
      fraction: ov?.fraction ?? 1,
    };
  });
}

function buildMeasured(model, exchanges, setId) {
  if (!setId || setId === "none") {
    return { set: "none", tol: DEFAULT_TOL, ngam: 0, userName: null, edited: false, items: [] };
  }
  const meta = MEASURED_SETS.find((s) => s.id === setId);
  const items = measuredPreset(model, exchanges, setId).map((x) => ({
    met: model.mets[x.met].id,
    rate: x.rate,
  }));
  const out = {
    set: setId,
    tol: DEFAULT_TOL,
    ngam: measuredNgam(setId),
    userName: null,
    edited: false,
    items,
  };
  if (meta?.trace !== undefined) out.trace = meta.trace;
  return out;
}

function makeSettings({
  model,
  exchanges,
  mediumId,
  mediumOverrides = {},
  extraSupplies = [],
  measuredId = "none",
  context = { id: null, mode: "complex", user: null },
  perturbations = [],
  objectiveRxnId,
  poolMode = "both",
  mode = "steady",
  dynamic = { hours: 24, biomass: 0.5, pool: 0.5 },
  events = [],
  omics = null,
  layer = "flux",
  grouping = "cell",
}) {
  const comps = mediumComponents(model, mediumId, mediumOverrides);
  const have = new Set(comps.map((c) => c.met));
  for (const ex of extraSupplies) if (ex && !have.has(ex.met)) { comps.push(ex); have.add(ex.met); }
  return {
    mode,
    medium: {
      id: mediumId,
      name: mediumId,
      saved: null,
      components: comps,
    },
    measured: buildMeasured(model, exchanges, measuredId),
    context,
    perturbations,
    objective: {
      reaction: objectiveRxnId,
      maximize: true,
      parsimonious: true,
      secondary: null,
    },
    pools: { mode: poolMode },
    dynamic,
    omics: omics || { exo: null, mtb: null, rna: null, rnaBasal: null, prot: null, mapping: {} },
    events,
    view: {
      grouping,
      filter: "all",
      quantity: "carbon",
      layer,
      inactive: true,
      blocked: true,
      particles: true,
      adaptive: false,
      cbEl: "C",
      cofTab: "ATP",
    },
  };
}

function wrapSession({ slug, model, edits = [], settings, scenarios = [], compareWith = null }) {
  const meta = model.meta || {};
  return {
    format: "metfluxlive-session",
    version: 1,
    app: "MetfluxLive",
    created: new Date().toISOString(),
    model: { slug, id: meta.id || "", version: meta.version || "" },
    model_edits: editsFile(model, edits),
    settings,
    scenarios,
    compare_with: compareWith,
  };
}

function writeSession(filename, obj) {
  const outPath = path.join(OUT_DIR, filename);
  fs.writeFileSync(outPath, JSON.stringify(obj, null, 2) + "\n", "utf8");
  const kb = (fs.statSync(outPath).size / 1024).toFixed(1);
  console.log(`wrote ${path.relative(ROOT, outPath)} (${kb} KB)`);
}

async function main() {
  const onlyIdx = process.argv.indexOf("--only");
  const only = onlyIdx >= 0 ? process.argv[onlyIdx + 1] : null;
  const want = (id) => !only || only === id;

  const human = (!only || ["trace", "exo", "mtb", "rna", "dynPulse", "xenoApap", "xenoApapDyn"].includes(only)) ? loadModel("human-gem") : null;
  const humanEx = human ? findExchanges(human) : null;
  const mouse = want("ko") ? loadModel("mouse-gem") : null;
  const mouseEx = mouse ? findExchanges(mouse) : null;
  const ecoli = (!only || ["reg", "multi", "pools", "dynEcoli", "editButyrate"].includes(only)) ? loadModel("ecoli-gem") : null;
  const ecoliEx = ecoli ? findExchanges(ecoli) : null;
  const ecoliBio = ecoli ? ecoli.rxns.find((r) => r.obj)?.id : null;
  if (ecoli && !ecoliBio) throw new Error("Could not find E. coli biomass objective reaction");
  const yeast = (!only || ["dynYeast"].includes(only)) ? loadModel("yeast-gem") : null;
  const yeastEx = yeast ? findExchanges(yeast) : null;
  const yeastBio = yeast ? yeast.rxns.find((r) => r.obj)?.id : null;
  if (yeast && !yeastBio) throw new Error("Could not find Yeast biomass objective reaction");

  // 1. ko — Sdhb knockout vs. WT in mouse renal proximal tubule (Mouse-GEM, Cardaci et al. 2015)
  if (want("ko")) {
    const mouseCtx = { id: "bgee:UBERON:0004134", mode: "complex", user: null };
    const wtSettings = makeSettings({
      model: mouse, exchanges: mouseEx, mediumId: "defaultSerum", measuredId: "none",
      context: mouseCtx, objectiveRxnId: "MFL_biomass_nocof", poolMode: "both",
    });
    const koSettings = makeSettings({
      model: mouse, exchanges: mouseEx, mediumId: "defaultSerum", measuredId: "none",
      context: mouseCtx, objectiveRxnId: "MFL_biomass_nocof", poolMode: "both",
      perturbations: [{ type: "gene", target: "Sdhb", activity: 0 }],
    });
    writeSession("session_ko.json", wrapSession({
      slug: "mouse-gem", model: mouse, settings: koSettings,
      scenarios: [{ name: "WT", model_edits: [], settings: wtSettings }],
      compareWith: "WT",
    }));
  }

  // 2. trace — [U-13C6]glucose Hypoxia vs. Normoxia (Human-GEM + NCI-60)
  if (want("trace")) {
    const structs = JSON.parse(fs.readFileSync(path.join(ROOT, "data/human-gem/structures.json"), "utf8"));
    const tracers = JSON.parse(fs.readFileSync(path.join(ROOT, "data/tracers.json"), "utf8")).tracers;
    const glcU = tracers.find((t) => t.id === "glc_u");
    const glcBase = human.bases.find((b) => b.n.toLowerCase() === "glucose");
    const lbl = tracerLabel(glcU, structs[glcBase.id]);
    const labelIdx = [];
    lbl.label.forEach((v, i) => { if (v > 0) labelIdx.push(i); });

    const a549Ctx = { id: "hpa_line:A-549", mode: "complex", user: null };
    const normSettings = makeSettings({
      model: human, exchanges: humanEx, mediumId: "defaultSerum",
      mediumOverrides: { glucose: { label: labelIdx, fraction: 1 } },
      measuredId: "nci60", context: a549Ctx, objectiveRxnId: "MFL_biomass_nocof", poolMode: "both",
    });
    const hypSettings = makeSettings({
      model: human, exchanges: humanEx, mediumId: "defaultSerum",
      mediumOverrides: {
        glucose: { label: labelIdx, fraction: 1 },
        O2: { conc: 0.0005, conc0: 0.0005 },
      },
      measuredId: "nci60", context: a549Ctx, objectiveRxnId: "MFL_biomass_nocof", poolMode: "both",
    });
    writeSession("session_trace.json", wrapSession({
      slug: "human-gem", model: human, settings: hypSettings,
      scenarios: [{ name: "Normoxia", model_edits: [], settings: normSettings }],
      compareWith: "Normoxia",
    }));

    // Precomputed Optimal Tracer Design preset (Mode B on G6PD / MAR04304) so Step 14 renders instantly
    // unless the user modifies the simulation or design controls.
    {
      const atommaps = JSON.parse(fs.readFileSync(path.join(ROOT, "data/human-gem/atommaps.json"), "utf8"));
      const layout = JSON.parse(fs.readFileSync(path.join(ROOT, "data/human-gem/layout.json"), "utf8"));
      const ctxData = JSON.parse(fs.readFileSync(path.join(ROOT, "data/human-gem/contexts.json"), "utf8"));
      const a549Entry = ctxData.contexts.find((c) => c.id === "hpa_line:A-549");
      const highs = await loadHighs({ print: () => {}, printErr: () => {} });
      let problem = null;
      const backend = async (msg) => {
        if (msg.type === "init") { problem = new FbaProblem(highs, msg.net); return true; }
        return problem.solve(msg.params);
      };
      const sim = new Simulator(human, structs, atommaps, backend);
      const index = new ModelIndex(human, layout);
      const supplies = presetMedium(human, "defaultSerum").map((it) => {
        const bName = human.bases[human.mets[it.met].b].n;
        if (bName === "O2") return { ...it, conc: 0.0005, conc0: 0.0005 };
        if (bName.toLowerCase() === "glucose") return { ...it, label: lbl.label, fraction: 1 };
        return it;
      });
      const objIdx = human.rxns.findIndex((r) => r.id === "MFL_biomass_nocof");
      const cfg = {
        objective: objIdx, maximize: true, parsimonious: true,
        measured: {
          items: measuredPreset(human, sim.exchanges, "nci60").map((x) => ({ met: x.met, rate: x.rate })),
          tol: DEFAULT_TOL, ngam: measuredNgam("nci60"),
        },
        context: { id: "hpa_line:A-549", mode: "complex", block: blockedReactions(human, offGenes(a549Entry, human.genes)) },
      };
      const baseRun = await sim.runSteady(cfg, supplies, structs);
      const rxnIdx = index.rxnIndex.get("MAR08971");
      const fva = await sim.fluxRanges(cfg, supplies, [rxnIdx], baseRun.frames[0]?.ref?.v, { solutions: true, cycles: 0.05 });
      const [vmin, vmax] = fva.solutions[0];
      const range = fva.ranges[0];
      const inMedium = new Set(supplies.filter((it) => sim.exchanges.has(it.met)).map((it) => human.bases[human.mets[it.met].b].n));
      const TRACER_IDS = ["glc_u", "glc_12", "glc_1", "gln_u", "gln_5", "lac_u"]
        .filter((id) => { const tr = tracers.find((x) => x.id === id); return tr && inMedium.has(tr.met); });
      const MEASURED_NAMES = ["L-lactate", "pyruvate", "alanine", "serine", "glycine", "citrate", "AKG", "succinate", "fumarate", "malate", "aspartate", "glutamate", "glutamine", "ribose-5-phosphate", "palmitate"];
      const nameToBase = new Map(human.bases.map((b, i) => [b.n.toLowerCase(), i]));
      const bases = MEASURED_NAMES.map((n) => [n, nameToBase.get(n.toLowerCase())]).filter(([, b]) => b !== undefined);
      const wholeCellMid = (sampler, v, base) => {
        const mets = index.metsOfBase[base].filter((m) => !human.mets[m].removed);
        const acc = []; let wsum = 0;
        for (const m of mets) {
          let prod = 0;
          for (let p = index.rxnStart[m]; p < index.rxnStart[m + 1]; p++) {
            const x = v[index.rxnList[p]] * index.rxnCoef[p];
            if (x > 0) prod += x;
          }
          if (!(prod > 1e-9)) continue;
          const r = sampler.mid(m, 1200, 120);
          if (!r) continue;
          r.dist.forEach((p, k) => { acc[k] = (acc[k] || 0) + prod * p; });
          wsum += prod;
        }
        return wsum > 0 ? acc.map((x) => Math.round(((x || 0) / wsum) * 1e5) / 1e5) : null;
      };
      const mids = {};
      const src = baseRun.frames[0];
      for (const tid of TRACER_IDS) {
        const tr = tracers.find((x) => x.id === tid);
        const base = human.bases.findIndex((b) => b.n === tr.met);
        const lab = tracerLabel(tr, structs[human.bases[base].id]);
        const per = [];
        for (const v of [vmin, vmax]) {
          const labels = new Map();
          for (const it of supplies) if (human.mets[it.met].b === base) labels.set(it.met, lab.label);
          const tr2 = sim.traceFlux(v, src, labels);
          const sampler = new IsotopologueSampler(sim.tracer, index, v, tr2.inputs, tr2.e, lab.elements);
          const obj = {};
          for (const [n, b] of bases) {
            const d = wholeCellMid(sampler, v, b);
            if (d) obj[n] = d;
          }
          per.push(obj);
        }
        mids[tid] = per;
      }
      const preset = {
        format: "metfluxlive-design-preset",
        version: 1,
        slug: "human-gem",
        mode: "B",
        rxnId: "MAR08971",
        contextId: "hpa_line:A-549",
        contextMode: "complex",
        measuredSet: "nci60",
        objectiveId: "MFL_biomass_nocof",
        o2Conc: 0.0005,
        sdPct: 1,
        nat: false,
        tracers: TRACER_IDS,
        measured: bases.map(([n]) => n),
        range: [Math.round(range[0] * 1e6) / 1e6, Math.round(range[1] * 1e6) / 1e6],
        mids,
      };
      const outPath = path.join(OUT_DIR, "design_trace_g6pd.json");
      fs.writeFileSync(outPath, JSON.stringify(preset));
      console.log(`wrote design_trace_g6pd.json (${(fs.statSync(outPath).size / 1024).toFixed(1)} KB, MAR08971 FVA [${preset.range[0]}, ${preset.range[1]}], tracers: ${TRACER_IDS.join(",")})`);
    }
  }

  // 3. exo — Spent-medium exometabolomics (HEK293, Dietmair 2012)
  if (want("exo")) {
    const settings = makeSettings({
      model: human, exchanges: humanEx, mediumId: "dmem", measuredId: "none",
      context: { id: "hpa_line:HEK293", mode: "complex", user: null },
      objectiveRxnId: "MFL_biomass_nocof", poolMode: "both",
      omics: {
        exo: { table: EXO_TABLE, condition: "hek293", gdwPerCell: "514", mu: "", muSd: "", applied: false },
        mtb: null, rna: null, rnaBasal: null, prot: null, mapping: {},
      },
    });
    writeSession("session_exo.json", wrapSession({ slug: "human-gem", model: human, settings }));
  }

  // 4. mtb — Intracellular metabolomics (HEK293 producer vs. parent, Dietmair 2012)
  if (want("mtb")) {
    const settings = makeSettings({
      model: human, exchanges: humanEx, mediumId: "defaultSerum", measuredId: "hek293",
      context: { id: "hpa_line:HEK293", mode: "complex", user: null },
      objectiveRxnId: "MFL_biomass_nocof", poolMode: "both", layer: "mtb",
      omics: {
        exo: null,
        mtb: {
          table: MTB_TABLE, mode: "matrix", patternA: "producer", patternB: "parent",
          matrixUnit: "rel", matrixPinMdf: true, absUnit: "mM", diffCenter: false, absPinMdf: true, overlay: true,
        },
        rna: null, rnaBasal: null, prot: null, mapping: {},
      },
    });
    writeSession("session_mtb.json", wrapSession({ slug: "human-gem", model: human, settings }));
  }

  // 5. rna — Custom cell-type context from DepMap 26Q3 HCT116 TPM table (real ContextBuilder + 57-task rescue)
  if (want("rna")) {
    const highs = await loadHighs({ print: () => {}, printErr: () => {} });
    const tasksText = fs.readFileSync(path.join(ROOT, "data/tasks/metabolicTasks_Essential.txt"), "utf8");
    const tr = new TaskRunner(highs, human, parseTasks(tasksText));
    const cb = new ContextBuilder(tr, human);
    const tasks = tr.tasks.filter((t) => !t.shouldFail && !t.bad);
    const levels = new Map();
    for (const line of RNA_TABLE.trim().split(/\r?\n/).slice(1)) {
      const [gene, val] = line.split("\t");
      if (gene && Number.isFinite(+val)) levels.set(gene, +val);
    }
    const r = cb.build(levels, 1, tasks);
    const gi = new Map(human.genes.map((g, i) => [g[1], i]));
    const bytes = new Uint8Array(Math.ceil(human.genes.length / 8));
    for (const g of r.off) {
      const i = gi.get(g);
      if (i !== undefined) bytes[i >> 3] |= 1 << (i & 7);
    }
    const ctx = {
      id: "user:HCT116_DepMap26Q3",
      name: "HCT116_DepMap26Q3",
      group: "user",
      src: "user",
      info: {
        file: "HCT116_DepMap26Q3.tsv",
        column: "HCT116_TPM",
        matched: levels.size,
        thr: 1,
        log: false,
        created: new Date().toISOString(),
      },
      off: Buffer.from(bytes).toString("base64"),
      nOff0: r.nOff0,
      rescued: r.rescued.map(([g, task]) => [gi.get(g), task]).filter(([i]) => i !== undefined),
      nBlocked: r.nBlocked,
      failed: r.failed,
      pairs: [],
    };
    console.log(`HCT116 context built: nOff0=${r.nOff0}, finalOff=${r.off.size}, rescued=${r.rescued.length}, nBlocked=${r.nBlocked}, failed=${r.failed}`);
    const settings = makeSettings({
      model: human, exchanges: humanEx, mediumId: "defaultSerum", measuredId: "none",
      context: { id: ctx.id, mode: "complex", user: ctx },
      objectiveRxnId: "MFL_biomass_nocof", poolMode: "both",
      omics: {
        exo: null, mtb: null, rna: null,
        rnaBasal: { table: RNA_TABLE, file: "HCT116_DepMap26Q3.tsv", column: "HCT116_TPM", thr: 1, log: false },
        prot: null, mapping: {},
      },
    });
    writeSession("session_rna.json", wrapSession({ slug: "human-gem", model: human, settings }));
  }

  // 6. reg — Transcription factor inference (E. coli ΔarcA vs. WT, GSE153906)
  if (want("reg")) {
    const settings = makeSettings({
      model: ecoli, exchanges: ecoliEx, mediumId: "m9glcAnaer", measuredId: "ecoliGlcAnaer",
      context: { id: "strain:MG1655", mode: "complex", user: null },
      objectiveRxnId: ecoliBio, poolMode: "both", layer: "rna",
      omics: {
        exo: null, mtb: null,
        rna: { table: REG_TABLE, fluxMethod: "", condA: "", condB: "", file: "ecoli_dArcA_GSE153906.tsv", overlay: true, markedTf: "ArcA" },
        rnaBasal: null, prot: null, mapping: {},
      },
    });
    writeSession("session_reg.json", wrapSession({ slug: "ecoli-gem", model: ecoli, settings }));
  }

  // 7. multi — Paired multi-omics in anaerobic E. coli ΔarcA ΔihfA (GSE195954 + ST002076)
  if (want("multi")) {
    const mtbTable = fs.readFileSync(path.join(OUT_DIR, "ecoli_arcA_ihf_metabolomics.tsv"), "utf8");
    const rnaTable = fs.readFileSync(path.join(OUT_DIR, "ecoli_arcA_ihf_rnaseq.tsv"), "utf8");
    const settings = makeSettings({
      model: ecoli, exchanges: ecoliEx, mediumId: "m9glcAnaer", measuredId: "ecoliGlcAnaer",
      context: { id: "strain:MG1655", mode: "complex", user: null },
      objectiveRxnId: ecoliBio, poolMode: "both", layer: "multiomics",
      omics: {
        exo: null,
        mtb: {
          table: mtbTable, mode: "matrix", patternA: "arcA_ihf", patternB: "wildtype",
          matrixUnit: "rel", matrixPinMdf: true, absUnit: "mM", diffCenter: false, absPinMdf: true, overlay: true,
        },
        rna: { table: rnaTable, fluxMethod: "", condA: "", condB: "", file: "ecoli_arcA_ihf_rnaseq.tsv", overlay: true, markedTf: "ArcA" },
        rnaBasal: null, prot: null, mapping: {},
      },
    });
    writeSession("session_multi.json", wrapSession({ slug: "ecoli-gem", model: ecoli, settings }));
  }

  // 8. pools — Single-condition Thermodynamic MDF in aerobic E. coli M9 glucose
  if (want("pools")) {
    const settings = makeSettings({
      model: ecoli, exchanges: ecoliEx, mediumId: "m9glc", measuredId: "none",
      context: { id: "strain:MG1655", mode: "complex", user: null },
      objectiveRxnId: ecoliBio, poolMode: "mdf", layer: "pools",
    });
    writeSession("session_pools.json", wrapSession({ slug: "ecoli-gem", model: ecoli, settings }));
  }

  // 16. dynPulse — Kinetic 13C pulse-chase in human A-549 cells (Yuan et al. 2008; Munger et al. 2008)
  if (want("dynPulse")) {
    const structs = JSON.parse(fs.readFileSync(path.join(ROOT, "data/human-gem/structures.json"), "utf8"));
    const tracers = JSON.parse(fs.readFileSync(path.join(ROOT, "data/tracers.json"), "utf8")).tracers;
    const glcU = tracers.find((t) => t.id === "glc_u");
    const glcBase = human.bases.find((b) => b.n.toLowerCase() === "glucose");
    const lbl = tracerLabel(glcU, structs[glcBase.id]);
    const labelIdx = [];
    lbl.label.forEach((v, i) => { if (v > 0) labelIdx.push(i); });
    const settings = makeSettings({
      model: human, exchanges: humanEx, mediumId: "defaultSerum",
      mediumOverrides: { glucose: { conc: 5.5, conc0: 5.5, label: labelIdx, fraction: 1 } },
      measuredId: "none", context: { id: "hpa_line:A-549", mode: "complex", user: null },
      objectiveRxnId: "MFL_biomass_nocof", poolMode: "none",
      mode: "dynamic", dynamic: { hours: 16, biomass: 0.5, pool: 5 },
      events: [{ t: 6, type: "medium", medium: "defaultSerum", saved: null }],
    });
    writeSession("session_dyn_pulse.json", wrapSession({ slug: "human-gem", model: human, settings }));
  }

  // 17. dynEcoli — E. coli W3110 aerobic overflow & diauxic shift Glucose -> Acetate (Varma & Palsson 1994; Enjalbert 2015)
  if (want("dynEcoli")) {
    const findExId = (rx) => {
      const m = [...ecoliEx.keys()].find((mi) => rx.test(ecoli.bases[ecoli.mets[mi].b].n));
      if (m === undefined) throw new Error(`E. coli exchange not found: ${rx}`);
      return ecoli.mets[m].id;
    };
    const glcId = findExId(/glucose/i), o2Id = findExId(/^o2$|^oxygen$/i), acId = findExId(/^acetate$/i);
    const settings = makeSettings({
      model: ecoli, exchanges: ecoliEx, mediumId: "m9glc",
      mediumOverrides: {
        [glcId]: { conc: 8, conc0: 8, vmax: 10.5, km: 0.2 },
        [o2Id]: { conc: 0.2, conc0: 0.2, vmax: 15, km: 0.001, hold: true, unlimited: false },
      },
      extraSupplies: [{ met: acId, conc: 0, conc0: 0, vmax: 10, km: 0.5, unlimited: false, hold: false, label: null, fraction: 1 }],
      measuredId: "none", context: { id: "strain:W3110", mode: "complex", user: null },
      objectiveRxnId: ecoliBio, poolMode: "none",
      mode: "dynamic", dynamic: { hours: 3.3, biomass: 0.15, pool: 5 },
      events: [],
    });
    writeSession("session_dyn_ecoli.json", wrapSession({ slug: "ecoli-gem", model: ecoli, settings }));
  }

  // 18. dynYeast — S. cerevisiae CEN.PK113-7D Crabtree -> Ethanol respiration & fed-batch pulse (van Hoek 1998; Zampar 2013)
  if (want("dynYeast")) {
    const findExId = (rx) => {
      const m = [...yeastEx.keys()].find((mi) => rx.test(yeast.bases[yeast.mets[mi].b].n));
      if (m === undefined) throw new Error(`Yeast exchange not found: ${rx}`);
      return yeast.mets[m].id;
    };
    const glcId = findExId(/^d-glucose$|^glucose$/i), o2Id = findExId(/^oxygen$|^o2$/i), ethId = findExId(/^ethanol$/i);
    const settings = makeSettings({
      model: yeast, exchanges: yeastEx, mediumId: "verduyn",
      mediumOverrides: {
        [glcId]: { conc: 15, conc0: 15, vmax: 22, km: 1 },
        [o2Id]: { conc: 0.2, conc0: 0.2, vmax: 8, km: 0.001, hold: true, unlimited: false },
      },
      extraSupplies: [{ met: ethId, conc: 0, conc0: 0, vmax: 12, km: 1, unlimited: false, hold: false, label: null, fraction: 1 }],
      measuredId: "none", context: { id: "strain:CEN.PK113-7D", mode: "complex", user: null },
      objectiveRxnId: yeastBio, poolMode: "none",
      mode: "dynamic", dynamic: { hours: 13.0, biomass: 0.08, pool: 5 },
      events: [{ t: 11, type: "add", met: glcId, conc: 10, label: null, fraction: 1 }],
    });
    writeSession("session_dyn_yeast.json", wrapSession({ slug: "yeast-gem", model: yeast, settings }));
  }

  // 19. editButyrate — Gap-filling butyrate synthesis & Glucose -> Butyrate diauxic shift (Katz, Grajeda-Iglesias et al., PLOS Genetics 2023)
  if (want("editButyrate")) {
    const findExId = (rx) => {
      const m = [...ecoliEx.keys()].find((mi) => rx.test(ecoli.bases[ecoli.mets[mi].b].n));
      if (m === undefined) throw new Error(`E. coli exchange not found: ${rx}`);
      return ecoli.mets[m].id;
    };
    const glcId = findExId(/glucose/i), o2Id = findExId(/^o2$|^oxygen$/i), butId = findExId(/^butyrate$/i);
    const edits = [
      { op: "addMet", id: "4hbcoa_c", comp: "c", name: "4-hydroxybutyryl-CoA", formula: "C25H38N7O18P3S", charge: -4 },
      { op: "addRxn", id: "HBCT4", name: "4-hydroxybutyrate CoA-transferase", subsystem: "Alternate Carbon Metabolism", mets: [["ghb_c", -1], ["accoa_c", -1], ["4hbcoa_c", 1], ["ac_c", 1]], lb: 0, ub: 1000, gpr: "cat2", ec: "2.8.3.a" },
      { op: "addRxn", id: "HBDH4", name: "4-hydroxybutyryl-CoA dehydratase", subsystem: "Alternate Carbon Metabolism", mets: [["4hbcoa_c", -1], ["b2coa_c", 1], ["h2o_c", 1]], lb: 0, ub: 1000, gpr: "abfD", ec: "4.2.1.120" },
      { op: "editRxn", id: "BUTCT", lb: -1000, ub: 1000 },
      { op: "addRxn", id: "BTE", name: "Butyryl-CoA thioesterase", subsystem: "Alternate Carbon Metabolism", mets: [["btcoa_c", -1], ["h2o_c", -1], ["but_c", 1], ["coa_c", 1], ["h_c", 1]], lb: 0, ub: 1000, gpr: "tesB", ec: "3.1.2.20" },
    ];
    const mgCtx = { id: "strain:MG1655", mode: "complex", user: null };
    const sharedOverrides = {
      [glcId]: { conc: 10, conc0: 10, vmax: 12, km: 0.2 },
      [o2Id]: { conc: 0.001, conc0: 0.001, vmax: 15, km: 0.015, hold: true, unlimited: false },
    };
    const butSlot = [{ met: butId, conc: 0, conc0: 0, vmax: 10, km: 0.5, unlimited: false, hold: false, label: null, fraction: 1 }];
    const aerEvent = [{ t: 2.5, type: "add", met: o2Id, conc: 0.2, label: null, fraction: 1 }];
    const mainSettings = makeSettings({
      model: ecoli, exchanges: ecoliEx, mediumId: "m9glc",
      mediumOverrides: sharedOverrides, extraSupplies: butSlot,
      measuredId: "none", context: mgCtx, objectiveRxnId: ecoliBio, poolMode: "none",
      mode: "dynamic", dynamic: { hours: 3.4, biomass: 0.2, pool: 5 },
      events: aerEvent,
    });
    const origSettings = makeSettings({
      model: ecoli, exchanges: ecoliEx, mediumId: "m9glc",
      mediumOverrides: sharedOverrides, extraSupplies: butSlot,
      measuredId: "none", context: mgCtx, objectiveRxnId: ecoliBio, poolMode: "none",
      mode: "dynamic", dynamic: { hours: 3.0, biomass: 0.2, pool: 5 },
      events: aerEvent,
    });
    const adaptSettings = makeSettings({
      model: ecoli, exchanges: ecoliEx, mediumId: "m9glc",
      mediumOverrides: { [glcId]: { conc: 0, conc0: 0, vmax: 0, km: 0.2, unlimited: false } },
      extraSupplies: [{ met: butId, conc: 10, conc0: 10, vmax: 10, km: 0.5, unlimited: false, hold: false, label: null, fraction: 1 }],
      measuredId: "none", context: mgCtx, objectiveRxnId: ecoliBio, poolMode: "none",
      mode: "steady", events: [],
    });
    const scenarios = [
      { name: "Original iML1515 (no edits)", model_edits: [], settings: origSettings },
      { name: "Adapted fadR+atoC (M9 + Butyrate)", model_edits: [], settings: adaptSettings },
    ];
    writeSession("session_edit_butyrate.json", wrapSession({
      slug: "ecoli-gem", model: ecoli, edits, settings: mainSettings, scenarios, compareWith: null,
    }));
  }

  // Shared Human-GEM acetaminophen (APAP) curation edits (Ghrayeb et al., Cell Metabolism 2024, PMC10777734)
  // Exact 20-atom bijection GSH (MAM02026) -> acetaminophen-glutathione-conjugate (MAM03404)
  const gshToApapGshPairs = [0,19,1,18,2,17,3,16,4,14,5,15,6,13,7,12,8,11,9,10,10,23,11,24,12,25,13,26,14,27,15,28,16,29,17,20,18,21,19,22];
  const apapBaseEdits = [
    { op: "addRxn", id: "APAP_GST", name: "NAPQI glutathione conjugation (GST)", subsystem: "Drug metabolism", mets: [["MAM03779r", -1], ["MAM02026r", -1], ["MAM03404r", 1]], lb: 0, ub: 1000, gpr: "GSTM1 or GSTP1 or GSTA1", ec: "2.5.1.18", atommap: { k: "user", s: [[1, 2, gshToApapGshPairs]] } },
    { op: "editRxn", id: "MAR13001", gpr: "CYP2E1 or CYP1A2 or CYP3A4" },
    { op: "editRxn", id: "MAR05114", lb: -1000, ub: 1000 },
    { op: "editRxn", id: "MAR12993", ub: 0 },
    { op: "editRxn", id: "MAR12996", ub: 0 },
  ];

  // 20. xenoApap — Approach A: Steady-state APAP detoxification capacity, reversed SHMT2 & [U-13C2]glycine tracing (Ghrayeb et al. 2024)
  if (want("xenoApap")) {
    const hepCtx = { id: "hpa_cell:hepatocytes", mode: "complex", user: null };
    const masldEdits = [...apapBaseEdits, { op: "editRxn", id: "MAR04792", lb: 0.10, ub: 1000 }];
    const apapSupply = [{ met: "MAM03402e", conc: 5.0, conc0: 5.0, vmax: 1.2, km: 1.0, unlimited: false, hold: false, forced: false, label: null, fraction: 1 }];
    const glyLabel = { label: [1, 2], fraction: 1 }; // [U-13C2]glycine
    const baseOverrides = {
      cystine: { conc: 0.2, conc0: 0.2, vmax: 0.5, km: 0.05 },
      methionine: { conc: 0.1, conc0: 0.1, vmax: 0.5, km: 0.05 },
    };
    const healthySettings = makeSettings({
      model: human, exchanges: humanEx, mediumId: "defaultSerum",
      mediumOverrides: { ...baseOverrides, glycine: { conc: 0.30, conc0: 0.30, vmax: 0.45, km: 0.1, ...glyLabel }, serine: { conc: 0.15, conc0: 0.15, vmax: 0.15, km: 0.1 } },
      extraSupplies: apapSupply, measuredId: "none", context: hepCtx,
      objectiveRxnId: "APAP_GST", poolMode: "both",
    });
    const masldSettings = makeSettings({
      model: human, exchanges: humanEx, mediumId: "defaultSerum",
      mediumOverrides: { ...baseOverrides, glycine: { conc: 0.04, conc0: 0.04, vmax: 0.45, km: 0.1, ...glyLabel }, serine: { conc: 0.0, conc0: 0.0, vmax: 0.0, km: 0.1 } },
      extraSupplies: apapSupply, measuredId: "none", context: hepCtx,
      perturbations: [{ type: "gene", target: "PHGDH", activity: 0 }],
      objectiveRxnId: "APAP_GST", poolMode: "both",
    });
    const rescueGlySettings = makeSettings({
      model: human, exchanges: humanEx, mediumId: "defaultSerum",
      mediumOverrides: { ...baseOverrides, glycine: { conc: 0.80, conc0: 0.80, vmax: 0.45, km: 0.1, ...glyLabel }, serine: { conc: 0.0, conc0: 0.0, vmax: 0.0, km: 0.1 } },
      extraSupplies: apapSupply, measuredId: "none", context: hepCtx,
      perturbations: [{ type: "gene", target: "PHGDH", activity: 0 }],
      objectiveRxnId: "APAP_GST", poolMode: "both",
    });
    const shmt2KoSettings = makeSettings({
      model: human, exchanges: humanEx, mediumId: "defaultSerum",
      mediumOverrides: { ...baseOverrides, glycine: { conc: 0.04, conc0: 0.04, vmax: 0.45, km: 0.1, ...glyLabel }, serine: { conc: 0.0, conc0: 0.0, vmax: 0.0, km: 0.1 } },
      extraSupplies: apapSupply, measuredId: "none", context: hepCtx,
      perturbations: [{ type: "gene", target: "PHGDH", activity: 0 }, { type: "rxn", target: "MAR04792", activity: 0 }],
      objectiveRxnId: "APAP_GST", poolMode: "both",
    });
    const scenarios = [
      { name: "Healthy liver", model_edits: apapBaseEdits, settings: healthySettings },
      { name: "MASLD + Glycine rescue", model_edits: masldEdits, settings: rescueGlySettings },
      { name: "MASLD + SHMT2 KO", model_edits: apapBaseEdits, settings: shmt2KoSettings },
    ];
    writeSession("session_xeno_apap.json", wrapSession({
      slug: "human-gem", model: human, edits: masldEdits, settings: masldSettings, scenarios, compareWith: "Healthy liver",
    }));
  }

  // 21. xenoApapDyn — Approach B: Dynamic PK-dFBA with Forced APAP bolus & Phase II saturation (Ghrayeb et al. 2024)
  if (want("xenoApapDyn")) {
    const liverCtx = { id: "hpa_tissue:liver", mode: "complex", user: null };
    const pkEdits = [
      ...apapBaseEdits,
      { op: "editRxn", id: "MAR12387", ub: 0.02 },
      { op: "editRxn", id: "MAR12468", ub: 0.15 },
      { op: "editRxn", id: "MAR12462", ub: 0.35 },
    ];
    const pkOverrides = {
      glycine: { conc: 2.0, conc0: 2.0, vmax: 0.60, km: 0.1 },
      cystine: { conc: 0.4, conc0: 0.4, vmax: 0.5, km: 0.05, hold: true },
      methionine: { conc: 0.2, conc0: 0.2, vmax: 0.5, km: 0.05, hold: true },
    };
    const forcedApap = [{ met: "MAM03402e", conc: 0, conc0: 0, vmax: 0.90, km: 1.0, unlimited: false, hold: false, forced: true, label: null, fraction: 1 }];
    const overdoseSettings = makeSettings({
      model: human, exchanges: humanEx, mediumId: "defaultSerum",
      mediumOverrides: { ...pkOverrides, glucose: { label: [1, 2, 4, 6, 8, 10], fraction: 1 } }, extraSupplies: forcedApap,
      measuredId: "none", context: liverCtx, objectiveRxnId: "MAR03964", poolMode: "none",
      mode: "dynamic", dynamic: { hours: 12, biomass: 0.8, pool: 5 },
      events: [{ t: 2.0, type: "add", met: "MAM03402e", conc: 5.0, label: null, fraction: 1 }],
    });
    const therapeuticSettings = makeSettings({
      model: human, exchanges: humanEx, mediumId: "defaultSerum",
      mediumOverrides: pkOverrides, extraSupplies: forcedApap,
      measuredId: "none", context: liverCtx, objectiveRxnId: "MAR03964", poolMode: "none",
      mode: "dynamic", dynamic: { hours: 12, biomass: 0.8, pool: 5 },
      events: [{ t: 2.0, type: "add", met: "MAM03402e", conc: 0.5, label: null, fraction: 1 }],
    });
    const approachASettings = makeSettings({
      model: human, exchanges: humanEx, mediumId: "defaultSerum",
      mediumOverrides: pkOverrides,
      extraSupplies: [{ met: "MAM03402e", conc: 5.0, conc0: 5.0, vmax: 0.90, km: 1.0, unlimited: false, hold: false, forced: false, label: null, fraction: 1 }],
      measuredId: "none", context: liverCtx, objectiveRxnId: "APAP_GST", poolMode: "none",
      mode: "steady", events: [],
    });
    const scenarios = [
      { name: "Therapeutic dose (0.5 mM bolus)", model_edits: pkEdits, settings: therapeuticSettings },
      { name: "Approach A (Max APAP-GSH steady)", model_edits: pkEdits, settings: approachASettings },
    ];
    writeSession("session_xeno_apap_dyn.json", wrapSession({
      slug: "human-gem", model: human, edits: pkEdits, settings: overdoseSettings, scenarios, compareWith: null,
    }));
  }
}

main().catch((err) => { console.error(err); process.exit(1); });
