// Which objective, if any, separates the four cells of the 2x2 once their RNA-seq cell types are applied?
// And how far apart are the pFBA flux distributions at equal growth?
import fs from "node:fs";
const R = "/home/ouuiea/Projects/MetfluxLive/";
const { default: loadHighs } = await import(R + "vendor/highs/highs.mjs");
const { FbaProblem } = await import(R + "js/core/fba.js");
const { presetMedium, MEDIA } = await import(R + "js/core/medium.js");
const { Simulator } = await import(R + "js/sim.js");
const { offGenes, blockedReactions } = await import(R + "js/core/contexts.js");
const { OBJECTIVES } = await import(R + "js/core/objectives.js");
globalThis.atob ??= (s) => Buffer.from(s, "base64").toString("binary");
const SLUG = "fruitfly-gem";
const rd = (f) => JSON.parse(fs.readFileSync(R + `data/${SLUG}/` + f));
const model = rd("model.json"), structures = rd("structures.json"), atommaps = rd("atommaps.json");
const contexts = JSON.parse(fs.readFileSync(process.argv[2], "utf8"));
const MEDIUM = process.argv[3] || "drosHemolymph";
const highs = await loadHighs({ print: () => {}, printErr: () => {} });
let problem = null;
const backend = async (msg) => { if (msg.type === "init") { problem = new FbaProblem(highs, msg.net); return true; } return problem.solve(msg.params); };
const sim = new Simulator(model, structures, atommaps, backend);
const supplies = presetMedium(model, MEDIUM);
const blocks = contexts.map((c) => blockedReactions(model, offGenes(c, model.genes), { complexes: true }));
const rxnIdx = new Map(model.rxns.map((r, j) => [r.id, j]));
const bioOwn = model.rxns.findIndex((r) => r.obj);

async function run(j, k) {
  const cfg = { objective: j, maximize: true, parsimonious: true, measured: { items: [], tol: 0, ngam: 0 } };
  if (k >= 0) cfg.context = { id: contexts[k].id, mode: "complex", block: blocks[k] };
  const res = await sim.runSteady(cfg, supplies, structures);
  return res.frames[0];
}

console.log(`medium ${MEDIUM}`);
const cands = OBJECTIVES.filter((o) => !o.orgs || o.orgs.includes(SLUG));
for (const o of cands) {
  const id = o.rxn === null ? model.rxns[bioOwn].id : (Array.isArray(o.rxn) ? o.rxn.find((x) => rxnIdx.has(x)) : o.rxn);
  const j = rxnIdx.get(id);
  if (j === undefined) { console.log(`${o.id.padEnd(16)} (not in model)`); continue; }
  const vals = [];
  for (let k = 0; k < contexts.length; k++) vals.push((await run(j, k)).v[j]);
  const free = (await run(j, -1)).v[j];
  const mx = Math.max(...vals), mn = Math.min(...vals);
  const spread = mx > 0 ? (mx - mn) / mx : 0;
  console.log(`${o.id.padEnd(16)} ${id.padEnd(18)} free ${free.toExponential(3)}  cells `
    + vals.map((v) => v.toExponential(3)).join(" ") + `   spread ${(100 * spread).toFixed(1)} %`);
}
// flux-distribution distance between the four cells at the generic biomass objective
const jb = rxnIdx.get("MAR13082");
const vs = [];
for (let k = 0; k < contexts.length; k++) vs.push((await run(jb, k)).v);
const nz = (v) => v.reduce((s, x) => s + (Math.abs(x) > 1e-9 ? 1 : 0), 0);
console.log(`\nMAR13082 pFBA: active reactions per cell ${vs.map(nz).join(" ")}`);
for (let a = 0; a < 4; a++) for (let b = a + 1; b < 4; b++) {
  let diff = 0, onOff = 0;
  for (let j = 0; j < vs[a].length; j++) {
    const x = vs[a][j], y = vs[b][j];
    if (Math.abs(x - y) > 1e-6 * Math.max(1, Math.abs(x), Math.abs(y))) diff++;
    if ((Math.abs(x) > 1e-9) !== (Math.abs(y) > 1e-9)) onOff++;
  }
  console.log(`  cell ${a + 1} vs ${b + 1}: ${diff} reactions differ, ${onOff} on/off`);
}
