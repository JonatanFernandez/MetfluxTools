// Assemble the importable MetfluxLive sessions for the Cordero-lab ISC/EB 2x2, and verify every scenario
// with the real Simulator (js/sim.js) before writing anything.
//   node session2.mjs <contexts.json> <diffdir> <outdir>
import fs from "node:fs";
const R = "/home/ouuiea/Projects/MetfluxLive/";
const { default: loadHighs } = await import(R + "vendor/highs/highs.mjs");
const { FbaProblem } = await import(R + "js/core/fba.js");
const { presetMedium } = await import(R + "js/core/medium.js");
const { Simulator } = await import(R + "js/sim.js");
const { offGenes, blockedReactions } = await import(R + "js/core/contexts.js");
const { parseRnaDiffTable, inferRegulatorsMultiOmic } = await import(R + "js/core/reginfer.js");
globalThis.atob ??= (s) => Buffer.from(s, "base64").toString("binary");

const CTXF = process.argv[2], DIFF = process.argv[3], OUT = process.argv[4];
const SLUG = "fruitfly-gem", MEDIUM = "drosHemolymph";
const rd = (f) => JSON.parse(fs.readFileSync(R + `data/${SLUG}/` + f));
const model = rd("model.json"), structures = rd("structures.json"), atommaps = rd("atommaps.json");
const contexts = JSON.parse(fs.readFileSync(CTXF, "utf8"));
const rnaText = fs.readFileSync(DIFF + "/rna_control_Pe_vs_sucrose.tsv", "utf8");
// The basal expression table every cell type was built from (one column each), so the session can show and
// re-search it instead of only naming the file. Read next to the contexts file it was used to build.
const BASALF = CTXF.replace(/[^/]*$/, "isc_tpm_model_4cells.tsv");
const basalText = fs.readFileSync(BASALF, "utf8");

const highs = await loadHighs({ print: () => {}, printErr: () => {} });
let problem = null;
const backend = async (msg) => { if (msg.type === "init") { problem = new FbaProblem(highs, msg.net); return true; } return problem.solve(msg.params); };
const sim = new Simulator(model, structures, atommaps, backend);
const supplies = presetMedium(model, MEDIUM);
const mid = (m) => model.mets[m].id;
const rxnIdx = new Map(model.rxns.map((r, j) => [r.id, j]));

const CELLS = [
  { ctx: "user:cordero-ctrl-suc",    name: "1 · control · sacarosa 5 % (homeostasis)" },
  { ctx: "user:cordero-ctrl-pe",     name: "2 · control · P. entomophila (regeneración)" },
  { ctx: "user:cordero-aubrnai-suc", name: "3 · aub-RNAi · sacarosa 5 %" },
  { ctx: "user:cordero-aubrnai-pe",  name: "4 · aub-RNAi · P. entomophila" },
];
const byId = new Map(contexts.map((c) => [c.id, c]));
const blocks = CELLS.map((c) => blockedReactions(model, offGenes(byId.get(c.ctx), model.genes), { complexes: true }));

const VARIANTS = [
  { file: "metfluxlive_session_cordero_isc_biomass.json", obj: "MAR13082",
    note: "generic cell biomass (growth rate, h^-1)" },
  { file: "metfluxlive_session_cordero_isc_dntp.json", obj: "MAR09296",
    note: "deoxycytidine / dNTP demand (DNA-replication capacity, mmol/gDW/h)" },
];

function settingsFor(ctxId, objId, withRna, markedTf, withTable = false) {
  const c = byId.get(ctxId);
  return {
    mode: "steady",
    medium: { id: MEDIUM, name: "Drosophila hemolymph", saved: null,
      components: supplies.map((it) => ({ met: mid(it.met), conc: it.conc, conc0: it.conc0, vmax: it.vmax,
        km: it.km, unlimited: !!it.unlimited, hold: !!it.hold, label: null, fraction: 1 })) },
    measured: { set: "none", tol: 0, ngam: 0, userName: null, edited: false, items: [] },
    context: { id: c.id, mode: "complex", user: c, rescued: [] },
    perturbations: [],
    objective: { reaction: objId, maximize: true, parsimonious: true, secondary: null },
    pools: { mode: "both" },
    dynamic: { hours: 24, biomass: 0.5, pool: 0.5 },
    omics: { exo: null, mtb: null,
      rna: withRna ? { table: rnaText, fluxMethod: "", condA: "", condB: "", overlay: true, markedTf } : null,
      // `withTable` only on the settings that carry the text: the four scenarios share one table and an entry
      // without it keeps the one already loaded (js/app.js applySettings), which keeps the file a third the size.
      rnaBasal: { ...(withTable ? { table: basalText } : {}), file: c.info.file, column: c.info.column, thr: c.info.thr, log: !!c.info.log },
      prot: null, mapping: {} },
    events: [],
  };
}

// ---- regulator inference, for every differential table we ship ----------------------------------
const regulons = rd("regulons.json");
const off2 = new Set([...offGenes(byId.get("user:cordero-ctrl-pe"), model.genes)].map((g) => g.toLowerCase()));
const regOut = {};
for (const f of fs.readdirSync(DIFF).filter((x) => x.endsWith(".tsv"))) {
  const parsed = parseRnaDiffTable(fs.readFileSync(DIFF + "/" + f, "utf8"));
  const reg = inferRegulatorsMultiOmic(model, null, regulons, null, null, parsed.map, { offGenes: off2 });
  regOut[f] = { nGenes: parsed.map.size, nTfs: reg.tfs.length,
    nQ05: reg.tfs.filter((e) => e.qRna < 0.05).length,
    top: reg.tfs.slice(0, 8).map((e) => ({ tf: e.tf, z: +e.zRna.toFixed(2), q: e.qRna,
      nObs: e.nObsRna, nTotal: e.nTotalRna, nMet: e.nMetTargets,
      universePct: +(100 * e.universePct).toFixed(1), broad: !!e.broad })) };
  console.error(`${f.padEnd(34)} ${parsed.map.size} genes, TFs q<0.05 ${regOut[f].nQ05}/${reg.tfs.length}: `
    + regOut[f].top.slice(0, 6).map((t) => `${t.tf}(${t.z})`).join(" "));
}
const markedTf = regOut["rna_control_Pe_vs_sucrose.tsv"].top[0].tf;
console.error(`marked TF: ${markedTf}\n`);

// ---- verify + write ------------------------------------------------------------------------------
const now = new Date().toISOString(), meta = model.meta;
const verification = { verified: now, model: `${meta.id} ${meta.version}`, medium: MEDIUM,
  cells: CELLS.map((c, k) => ({ name: c.name, context: c.ctx,
    nGenesOff: offGenes(byId.get(c.ctx), model.genes).size, nBlocked: blocks[k].size ?? blocks[k].length,
    nRescued: byId.get(c.ctx).rescued.length, tasksFailed: byId.get(c.ctx).failed.length })),
  variants: [], regulators: regOut };

fs.mkdirSync(OUT, { recursive: true });
for (const v of VARIANTS) {
  const j = rxnIdx.get(v.obj);
  if (j === undefined) throw new Error("no " + v.obj);
  const vals = [], vecs = [];
  for (let k = 0; k < CELLS.length; k++) {
    const cfg = { objective: j, maximize: true, parsimonious: true, measured: { items: [], tol: 0, ngam: 0 },
      context: { id: CELLS[k].ctx, mode: "complex", block: blocks[k] } };
    const fr = (await sim.runSteady(cfg, supplies, structures)).frames[0];
    if (fr.status !== "optimal") throw new Error(`${v.obj} cell ${k + 1}: ${fr.status}`);
    vals.push(fr.v[j]); vecs.push(fr.v);
  }
  const free = (await sim.runSteady({ objective: j, maximize: true, parsimonious: true,
    measured: { items: [], tol: 0, ngam: 0 } }, supplies, structures)).frames[0].v[j];
  const pairs = [];
  for (let a = 0; a < 4; a++) for (let b = a + 1; b < 4; b++) {
    let diff = 0, onOff = 0;
    for (let q = 0; q < vecs[a].length; q++) {
      const x = vecs[a][q], y = vecs[b][q];
      if (Math.abs(x - y) > 1e-6 * Math.max(1, Math.abs(x), Math.abs(y))) diff++;
      if ((Math.abs(x) > 1e-9) !== (Math.abs(y) > 1e-9)) onOff++;
    }
    pairs.push({ a: a + 1, b: b + 1, differ: diff, onOff });
  }
  const eB = ((vals[1] - vals[0]) / vals[0]) * 100, eBa = ((vals[3] - vals[2]) / vals[2]) * 100;
  verification.variants.push({ file: v.file, objective: v.obj, note: v.note, freeNoCellType: free,
    perCell: vals, active: vecs.map((x) => x.reduce((s, y) => s + (Math.abs(y) > 1e-9 ? 1 : 0), 0)),
    infectionEffectControlPct: +eB.toFixed(1), infectionEffectAubRnaiPct: +eBa.toFixed(1), fluxPairs: pairs });
  console.error(`${v.obj}  free ${free.toExponential(4)}  cells ` + vals.map((x) => x.toExponential(4)).join(" ")
    + `  Pe effect: control ${eB.toFixed(1)} %, aub-RNAi ${eBa.toFixed(1)} %`);

  const session = {
    format: "metfluxlive-session", version: 1, app: "MetfluxLive", created: now,
    model: { slug: SLUG, id: meta.id, version: meta.version },
    model_edits: { format: "metfluxlive-model-edits", version: 1,
      model: { id: meta.id, version: meta.version, slug: meta.slug }, created: now, operations: [] },
    settings: settingsFor("user:cordero-ctrl-pe", v.obj, true, markedTf, true),   // the one copy of the basal table
    scenarios: CELLS.map((c) => ({ name: c.name, created: now, model_edits: [],
      settings: settingsFor(c.ctx, v.obj, false, null) })),
    compare_with: CELLS[0].name,
  };
  fs.writeFileSync(OUT + "/" + v.file, JSON.stringify(session));
  console.error(`  wrote ${v.file} (${(fs.statSync(OUT + "/" + v.file).size / 1024).toFixed(0)} KB)`);
}
fs.writeFileSync(OUT + "/verification.json", JSON.stringify(verification, null, 1));
