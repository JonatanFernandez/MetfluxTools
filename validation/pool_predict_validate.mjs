// Prototype & Validation Suite v2: Inferring Intracellular Metabolite Accumulations & Depletions
// from Metabolic Simulations via:
//   1. MOMA-slack (S·v = δ): transient enzyme-inertia accumulation/depletion after KO or nutrient drop
//   2. Thermodynamic MDF + L1-centered log-concentrations (Noor et al. 2014) using eQuilibrator dG'm
//   3. Combined MOMA-slack + MDF consensus
//
// Run: node tools/validation/pool_predict_validate.mjs

import fs from "node:fs";
import { performance } from "node:perf_hooks";

const R = new URL("../../", import.meta.url).pathname;
const { default: loadHighs } = await import(R + "vendor/highs/highs.mjs");
const { FbaProblem, packNetwork } = await import(R + "js/core/fba.js");
const { presetMedium, applyMedium } = await import(R + "js/core/medium.js");
const { Simulator } = await import(R + "js/sim.js");
const { gprActivity } = await import(R + "js/core/gpr.js");
const { ModelIndex } = await import(R + "js/modelindex.js");
const { contrast, normaliseByMedian } = await import(R + "js/core/metcontrast.js");
const { buildMetIndex, resolveMetabolite } = await import(R + "js/core/metnames.js");

const INF = 1e30;
const RT = 8.314462618e-3 * 310.15; // kJ/mol at 310.15 K (~2.5787)
const FIXED_AQUEOUS = /^(h2o|water|h\+|proton|oh-)$/i;
const GAS_INORGANIC = /^(h2o|water|h\+|proton|oh-|o2|co2|hco3-|pi|ppi|nh4\+|nh3|h2o2|so4|cl-|na\+|k\+|ca2\+|mg2\+|fe2\+|fe3\+)$/i;
// Macromolecules, biomass pseudo-pools, tRNA/ACP/protein carriers, and quinone/heme electron carriers
// should stay mass-balanced (δ = 0) so imbalances are reported on real small-molecule metabolites.
const PSEUDO_OR_MACRO = /(?:biomass|_pool|^\[protein|protein|tRNA|mRNA|^RNA$|^DNA$|glycogen|acyl-CoA pool|ubiquino|menaquino|cytochrome|ferredoxin|thioredoxin|glutaredoxin|flavodoxin|scaffold|ACP\b|lipoyl|porphyrin|heme\b|hemes\b|temp00)/i;

const COFACTOR_BOUNDS_MM = [
  [/^ATP$/i, [1.0, 10.0]],
  [/^ADP$/i, [0.1, 2.0]],
  [/^AMP$/i, [0.02, 0.5]],
  [/^GTP$/i, [0.2, 2.0]],
  [/^GDP$/i, [0.05, 0.5]],
  [/^NAD\+$/i, [0.3, 3.0]],
  [/^NADH$/i, [0.005, 0.2]],
  [/^NADP\+$/i, [0.002, 0.1]],
  [/^NADPH$/i, [0.05, 0.5]],
  [/^FAD$/i, [0.01, 0.2]],
  [/^FADH2$/i, [0.005, 0.2]],
  [/^CoA$/i, [0.05, 1.0]],
  [/^Pi$|orthophosphate/i, [1.0, 10.0]],
  [/^PPi$|diphosphate/i, [0.01, 0.5]],
  [/^CO2$/i, [0.01, 2.0]],
  [/^HCO3-$/i, [1.0, 25.0]],
  [/^O2$/i, [0.01, 0.3]],
  [/^NH4\+$|^NH3$/i, [0.1, 5.0]],
];

const highs = await loadHighs({ print: () => {}, printErr: () => {} });

function loadGem(slug) {
  const rd = (f) => JSON.parse(fs.readFileSync(R + `data/${slug}/${f}`, "utf8"));
  const model = rd("model.json"), layout = rd("layout.json"), st = rd("structures.json"), am = rd("atommaps.json");
  let thermo = null;
  try { thermo = rd("thermo.json").rxns; } catch { thermo = null; }
  let pb;
  const backend = async (m) => {
    if (m.type === "init") { pb = new FbaProblem(highs, m.net); return true; }
    const r = pb.solve(m.params); r.ms = 0; return r;
  };
  const sim = new Simulator(model, st, am, backend);
  const index = new ModelIndex(model, layout);
  const net = packNetwork(model);
  return { slug, model, layout, thermo, sim, index, net };
}

function rxnsLostByGenes(model, genes) {
  const levels = new Map(genes.map((g) => [g, 0]));
  const lost = new Set();
  for (let j = 0; j < model.rxns.length; j++) {
    const g = model.rxns[j].g;
    if (!g) continue;
    if (genes.some((sym) => g.toLowerCase().includes(sym.toLowerCase())) && gprActivity(g, levels) === 0) lost.add(j);
  }
  return lost;
}

function makeBounds(gem, sup, pertGenes = [], capScale = 0) {
  const { lb, ub } = applyMedium(gem.model, gem.sim.exchanges, sup, gem.net.lb0, gem.net.ub0);
  if (pertGenes.length) {
    const lost = rxnsLostByGenes(gem.model, pertGenes);
    for (const j of lost) { lb[j] *= capScale; ub[j] *= capScale; }
  }
  return { lb, ub };
}

function dropNutrient(sup, model, regex) {
  return sup.map((s) => (regex.test(model.bases[model.mets[s.met].b].n) ? { ...s, conc: 0, unlimited: false } : s));
}

async function solvePfba(gem, sup, objIdx, pertGenes = []) {
  const pert = [];
  for (const j of rxnsLostByGenes(gem.model, pertGenes)) pert.push([j, 0]);
  const res = await gem.sim.runSteady({ objective: objIdx, maximize: true, parsimonious: true, perturb: pert }, sup, null);
  return res.frames[0];
}

// =========================================================================
// METHOD 1: MOMA-slack (S·v = δ)
// =========================================================================
function solveMomaSlack(gem, vRef, lbB, ubB, opts = {}) {
  const t0 = performance.now();
  const { lambda = 2.0, idleWeight = 4.0, allowCurrency = false, freeExchanges = false } = opts;
  const { model, index, net } = gem;
  const { nMets, nRxns, rxnMets, rxnCoefs } = net;

  const slackMets = [];
  for (let i = 0; i < nMets; i++) {
    const m = model.mets[i];
    if (m.removed || m.c === "e") continue;
    const b = model.bases[m.b];
    if (!b || GAS_INORGANIC.test(b.n) || GAS_INORGANIC.test(b.f || "") || PSEUDO_OR_MACRO.test(b.n)) continue;
    if (!allowCurrency && index.currency[m.b]) continue;
    slackMets.push(i);
  }
  const nSl = slackMets.length;
  const numCols = 2 * nRxns + 2 * nSl;
  const numRows = nMets;

  let nnz = 2 * nSl;
  for (let j = 0; j < nRxns; j++) nnz += 2 * rxnMets[j].length;
  const starts = new Int32Array(numCols + 1);
  const indices = new Int32Array(nnz);
  const values = new Float64Array(nnz);
  const colCost = new Float64Array(numCols);
  const colLower = new Float64Array(numCols);
  const colUpper = new Float64Array(numCols);

  const exRxns = new Set([...gem.sim.exchanges.values()].map((e) => e.rxn));
  let k = 0;
  for (let half = 0; half < 2; half++) {
    const sign = half === 0 ? 1 : -1;
    for (let j = 0; j < nRxns; j++) {
      const col = half * nRxns + j;
      starts[col] = k;
      const ms = rxnMets[j], cs = rxnCoefs[j];
      for (let q = 0; q < ms.length; q++) { indices[k] = ms[q]; values[k] = sign * cs[q]; k++; }
      const v0 = vRef[j] || 0;
      const lb = lbB[j], ub = ubB[j];
      let w = Math.abs(v0) > 1e-7 ? 1.0 : idleWeight;
      if (freeExchanges && exRxns.has(j)) w = 0.25;
      colCost[col] = w;
      if (half === 0) {
        if (v0 < lb) { colLower[col] = lb - v0; colUpper[col] = Math.max(lb - v0, ub - v0); }
        else if (v0 > ub) { colLower[col] = 0; colUpper[col] = 0; }
        else { colLower[col] = 0; colUpper[col] = Math.max(0, ub - v0); }
      } else {
        if (v0 > ub) { colLower[col] = v0 - ub; colUpper[col] = Math.max(v0 - ub, v0 - lb); }
        else if (v0 < lb) { colLower[col] = 0; colUpper[col] = 0; }
        else { colLower[col] = 0; colUpper[col] = Math.max(0, v0 - lb); }
      }
    }
  }
  for (let s = 0; s < nSl; s++) {
    const col = 2 * nRxns + s;
    starts[col] = k; indices[k] = slackMets[s]; values[k] = -1; k++;
    colCost[col] = lambda; colLower[col] = 0; colUpper[col] = 1000;
  }
  for (let s = 0; s < nSl; s++) {
    const col = 2 * nRxns + nSl + s;
    starts[col] = k; indices[k] = slackMets[s]; values[k] = 1; k++;
    colCost[col] = lambda; colLower[col] = 0; colUpper[col] = 1000;
  }
  starts[numCols] = k;

  const M = highs.createModel({
    numCols, numRows, sense: highs.constants.objectiveSense.minimize,
    colCost, colLower, colUpper,
    rowLower: new Float64Array(numRows), rowUpper: new Float64Array(numRows),
    matrix: { format: "csc", numRows, numCols, starts, indices: indices.subarray(0, k), values: values.subarray(0, k) },
  });
  M.options.set({ output_flag: false, presolve: "on" });
  M.run();
  const st = M.getModelStatus();
  const sol = M.getSolution();
  const ms = performance.now() - t0;
  M.dispose();

  if (st !== highs.constants.modelStatus.optimal || !sol?.colValue) {
    return { ok: false, status: st, ms, byMet: new Map(), byBase: new Map(), v: null, ranked: [] };
  }
  const x = sol.colValue;
  const v = new Float64Array(nRxns);
  for (let j = 0; j < nRxns; j++) v[j] = (vRef[j] || 0) + x[j] - x[nRxns + j];

  const byMet = new Map(), byBase = new Map();
  for (let s = 0; s < nSl; s++) {
    const d = x[2 * nRxns + s] - x[2 * nRxns + nSl + s];
    if (Math.abs(d) < 1e-6) continue;
    const mi = slackMets[s], b = model.mets[mi].b;
    byMet.set(mi, d);
    byBase.set(b, (byBase.get(b) || 0) + d);
  }
  const ranked = [...byBase.entries()].map(([b, delta]) => ({
    base: b, name: model.bases[b].n, delta,
  })).sort((a, b) => Math.abs(b.delta) - Math.abs(a.delta));

  return { ok: true, ms, v, byMet, byBase, ranked };
}

// =========================================================================
// METHOD 2: Two-Pass Clean Thermodynamic MDF + L1-Centered Pressures
// =========================================================================
function solveMdf(gem, v, opts = {}) {
  const t0 = performance.now();
  const { minFlux = 1e-6, cMin = 1e-3, cMax = 10.0, cBase = 0.1, relaxTol = 0.5, useSd = true } = opts;
  const { model, thermo } = gem;
  if (!thermo) return { ok: false, reason: "no_thermo", ms: 0, byBase: new Map(), ranked: [] };

  const xMinDef = Math.log(cMin), xMaxDef = Math.log(cMax), xBaseDef = Math.log(cBase);
  const boundsFor = (b) => {
    const nm = (model.bases[b]?.n || "").trim();
    const hit = COFACTOR_BOUNDS_MM.find(([rx]) => rx.test(nm));
    if (hit) return { lo: Math.log(hit[1][0]), hi: Math.log(hit[1][1]), ref: 0.5 * (Math.log(hit[1][0]) + Math.log(hit[1][1])), cof: true };
    return { lo: xMinDef, hi: xMaxDef, ref: xBaseDef, cof: false };
  };

  const actRxns = [];
  const metSet = new Set();
  let nSkippedSingle = 0;
  for (let j = 0; j < model.rxns.length; j++) {
    const vj = v[j];
    if (!Number.isFinite(vj) || Math.abs(vj) <= minFlux) continue;
    const r = model.rxns[j];
    if (r.removed || r.m.length < 2) continue;
    const dg = thermo[r.id];
    if (!Array.isArray(dg) || !Number.isFinite(dg[0])) continue;
    const ss = model.subsystems[r.ss] || "";
    if (/transport|exchange|biomass|artificial/i.test(ss)) continue;
    const netStoich = new Map();
    for (let q = 0; q < r.m.length; q++) {
      const b = model.mets[r.m[q]].b;
      const bn = (model.bases[b]?.n || "").trim();
      const bf = (model.bases[b]?.f || "").trim();
      if (FIXED_AQUEOUS.test(bn) || FIXED_AQUEOUS.test(bf)) continue;
      netStoich.set(b, (netStoich.get(b) || 0) + r.c[q]);
    }
    const entries = [...netStoich.entries()].filter(([, c]) => Math.abs(c) > 1e-12);
    if (entries.length < 2) continue;
    const dir = vj > 0 ? 1 : -1;
    const sd = useSd && Number.isFinite(dg[1]) ? Math.min(10, Math.abs(dg[1])) : 0;
    const dgEff = dir * dg[0] - sd;
    // Check if individually thermodynamically feasible within physiological bounds
    let minPossible = dgEff;
    for (const [b, c] of entries) {
      const bnd = boundsFor(b);
      minPossible += RT * (dir * c > 0 ? dir * c * bnd.lo : dir * c * bnd.hi);
    }
    if (minPossible > 0.5) { nSkippedSingle++; continue; }
    actRxns.push({ j, id: r.id, name: r.n, dir, dg0: dir * dg[0], dgEff, sd, entries });
    for (const [b] of entries) metSet.add(b);
  }
  if (!actRxns.length) return { ok: false, reason: "no_active_thermo", ms: 0, byBase: new Map(), ranked: [] };

  const bases = [...metSet];
  const baseToIdx = new Map(bases.map((b, i) => [b, i]));
  const nB = bases.length, nR = actRxns.length;
  const xLo = new Float64Array(nB), xHi = new Float64Array(nB), xRef = new Float64Array(nB), isCofactor = new Uint8Array(nB);
  for (let i = 0; i < nB; i++) {
    const bnd = boundsFor(bases[i]);
    xLo[i] = bnd.lo; xHi[i] = bnd.hi; xRef[i] = bnd.ref; isCofactor[i] = bnd.cof ? 1 : 0;
  }

  const solveStage = (stage, bTarget, dropRxns = new Set()) => {
    const kept = actRxns.filter((_, r) => !dropRxns.has(r));
    const nK = kept.length;
    const numCols = stage === 0 ? (nB + nK) : stage === 1 ? (nB + 1) : (3 * nB + nK);
    const numRows = stage === 2 ? (nK + nB) : nK;
    const colTrips = Array.from({ length: numCols }, () => []);
    const colCost = new Float64Array(numCols);
    const colLower = new Float64Array(numCols);
    const colUpper = new Float64Array(numCols);
    const rowLower = new Float64Array(numRows).fill(-INF);
    const rowUpper = new Float64Array(numRows);

    for (let i = 0; i < nB; i++) { colLower[i] = xLo[i]; colUpper[i] = xHi[i]; }
    for (let r = 0; r < nK; r++) {
      const ar = kept[r];
      rowUpper[r] = stage === 2 ? (-ar.dgEff - bTarget) : -ar.dgEff;
      for (const [b, c] of ar.entries) colTrips[baseToIdx.get(b)].push([r, ar.dir * RT * c]);
      if (stage === 0) {
        colTrips[nB + r].push([r, -1]);
        colCost[nB + r] = 1; colLower[nB + r] = 0; colUpper[nB + r] = 200;
      } else if (stage === 1) {
        colTrips[nB].push([r, 1]);
      } else {
        colTrips[3 * nB + r].push([r, -1]);
        colCost[3 * nB + r] = 500; colLower[3 * nB + r] = 0; colUpper[3 * nB + r] = 200;
      }
    }
    if (stage === 1) { colCost[nB] = -1; colLower[nB] = -10; colUpper[nB] = 40; }
    if (stage === 2) {
      for (let i = 0; i < nB; i++) {
        const row = nK + i;
        rowLower[row] = xRef[i]; rowUpper[row] = xRef[i];
        colTrips[i].push([row, 1]);
        colTrips[nB + i].push([row, -1]);
        colTrips[2 * nB + i].push([row, 1]);
        colCost[nB + i] = 1; colLower[nB + i] = 0; colUpper[nB + i] = 20;
        colCost[2 * nB + i] = 1; colLower[2 * nB + i] = 0; colUpper[2 * nB + i] = 20;
      }
    }
    let nnz = 0;
    for (const t of colTrips) nnz += t.length;
    const starts = new Int32Array(numCols + 1), indices = new Int32Array(nnz), values = new Float64Array(nnz);
    let k = 0;
    for (let c = 0; c < numCols; c++) {
      starts[c] = k;
      for (const [row, val] of colTrips[c]) { indices[k] = row; values[k] = val; k++; }
    }
    starts[numCols] = k;
    const M = highs.createModel({
      numCols, numRows, sense: highs.constants.objectiveSense.minimize,
      colCost, colLower, colUpper, rowLower, rowUpper,
      matrix: { format: "csc", numRows, numCols, starts, indices, values },
    });
    M.options.set({ output_flag: false, presolve: "on" });
    M.run();
    const st = M.getModelStatus();
    const sol = M.getSolution();
    M.dispose();
    return { ok: st === highs.constants.modelStatus.optimal && !!sol?.colValue, x: sol?.colValue || null };
  };

  // Stage 0: find minimal set of globally conflicting reactions (infeasible loops/cycles)
  const s0 = solveStage(0, 0);
  if (!s0.ok) return { ok: false, reason: "s0_fail", ms: performance.now() - t0, byBase: new Map(), ranked: [] };
  const drop = new Set();
  for (let r = 0; r < nR; r++) if (s0.x[nB + r] > 0.1) drop.add(r);

  // Stage 1: pure exact MDF (maximize B) on the thermodynamically consistent active core
  const s1 = solveStage(1, 0, drop);
  if (!s1.ok) return { ok: false, reason: "s1_fail", ms: performance.now() - t0, byBase: new Map(), ranked: [] };
  const Bstar = s1.x[nB];
  const bTarget = Math.max(0.1, Bstar - relaxTol);

  // Stage 2: minimum L1 deviation from 0.1 mM neutral baseline preserving B >= bTarget
  const s2 = solveStage(2, bTarget, drop);
  const ms = performance.now() - t0;
  if (!s2.ok) return { ok: false, reason: "s2_fail", ms, byBase: new Map(), ranked: [] };

  const byBase = new Map();
  for (let i = 0; i < nB; i++) {
    if (isCofactor[i]) continue;
    const dev = s2.x[i] - xRef[i];
    byBase.set(bases[i], { lnC: s2.x[i], cMm: Math.exp(s2.x[i]), log2Dev: dev / Math.LN2 });
  }
  const ranked = [...byBase.entries()]
    .filter(([, o]) => Math.abs(o.log2Dev) > 0.15)
    .map(([b, o]) => ({ base: b, name: model.bases[b].n, ...o }))
    .sort((a, b) => Math.abs(b.log2Dev) - Math.abs(a.log2Dev));

  return { ok: true, ms, Bstar, bTarget, nRxns: nR - drop.size, nOutliers: nSkippedSingle + drop.size, byBase, ranked };
}

function spearman(xs, ys) {
  const rank = (arr) => {
    const idx = arr.map((v, i) => [v, i]).sort((a, b) => a[0] - b[0]);
    const r = new Float64Array(arr.length);
    for (let i = 0; i < idx.length; ) {
      let j = i + 1; while (j < idx.length && idx[j][0] === idx[i][0]) j++;
      const avg = (i + 1 + j) / 2;
      for (let k = i; k < j; k++) r[idx[k][1]] = avg;
      i = j;
    }
    return r;
  };
  const rx = rank(xs), ry = rank(ys);
  const n = xs.length, mx = rx.reduce((s, x) => s + x, 0) / n, my = ry.reduce((s, x) => s + x, 0) / n;
  let num = 0, dx = 0, dy = 0;
  for (let i = 0; i < n; i++) { num += (rx[i] - mx) * (ry[i] - my); dx += (rx[i] - mx) ** 2; dy += (ry[i] - my) ** 2; }
  return dx > 0 && dy > 0 ? num / Math.sqrt(dx * dy) : 0;
}

function mwtab(filePath) {
  const txt = fs.readFileSync(filePath, "utf8");
  const factors = new Map();
  for (const line of txt.split(/\r?\n/)) {
    const m = /^SUBJECT_SAMPLE_FACTORS\s+(.*)$/.exec(line);
    if (!m) continue;
    const f = m[1].split("\t").map((x) => x.trim());
    if (f.length >= 3) factors.set(f[1], f[2]);
  }
  const block = txt.split("MS_METABOLITE_DATA_START")[1];
  if (!block) return null;
  const lines = block.split(/\r?\n/).filter((l) => l.trim());
  const samples = lines[0].split("\t").slice(1).map((x) => x.trim());
  const rows = [];
  for (const line of lines.slice(1)) {
    if (/^MS_METABOLITE_DATA_END/.test(line)) break;
    if (/^(Samples|Factors|#)/i.test(line)) continue;
    const cells = line.split("\t");
    const label = cells[0]?.trim();
    if (!label) continue;
    rows.push({ label, values: cells.slice(1).map((x) => Number(x)) });
  }
  return { samples, factors, rows };
}

function getRealContrast(filePath, gem, isTreat, isCtrl) {
  const tab = mwtab(filePath);
  const idx = buildMetIndex(gem.model);
  const iA = tab.samples.map((s, i) => [s, i]).filter(([s]) => isTreat(tab.factors.get(s) || s)).map(([, i]) => i);
  const iB = tab.samples.map((s, i) => [s, i]).filter(([s]) => isCtrl(tab.factors.get(s) || s)).map(([, i]) => i);
  const rows = tab.rows.map((r) => {
    const { base } = resolveMetabolite(r.label, idx);
    return { label: r.label, bases: base === undefined ? [] : [base], a: iA.map((i) => r.values[i]), b: iB.map((i) => r.values[i]) };
  });
  const raw = contrast(rows);
  const norm = Math.abs(raw.panelMedian) > 0.3 ? normaliseByMedian(rows) : { rows };
  const c = Math.abs(raw.panelMedian) > 0.3 ? contrast(norm.rows) : raw;
  const fcByBase = new Map(), qByBase = new Map();
  for (const r of c.rows) if (r.bases.length) { fcByBase.set(r.bases[0], r.log2fc); qByBase.set(r.bases[0], r.q); }
  return { c, fcByBase, qByBase, nA: iA.length, nB: iB.length };
}

const fmtTop = (arr, n = 6) => arr.slice(0, n).map((x) => `${x.name} (${x.delta > 0 ? "+" : ""}${x.delta.toFixed(3)})`).join(", ");
const fmtMdfTop = (arr, n = 8) => arr.slice(0, n).map((x) => `${x.name} (${x.log2Dev > 0 ? "+" : ""}${x.log2Dev.toFixed(1)} log2, ${x.cMm.toFixed(3)} mM)`).join(", ");

// =========================================================================
// PART A: E. coli iML1515
// =========================================================================
console.log("======================================================================");
console.log("PART A: E. coli iML1515 (M9 glucose) — 6 Knockouts + MDF vs ST002076");
console.log("======================================================================");
const ecoli = loadGem("ecoli-gem");
const eSup = presetMedium(ecoli.model, "m9glc");
const eObj = ecoli.model.rxns.findIndex((r) => /BIOMASS.*core/i.test(r.id));
const eWt = await solvePfba(ecoli, eSup, eObj);
const eMdfWt = solveMdf(ecoli, eWt.v);
console.log(`WT growth=${eWt.objective.toFixed(4)} h^-1 | MDF: B*=${eMdfWt.Bstar?.toFixed(2)} kJ/mol (feasible core=${eMdfWt.nRxns}, outliers=${eMdfWt.nOutliers}, ${eMdfWt.ms.toFixed(0)} ms)`);
console.log(`  WT MDF top constrained: ${fmtMdfTop(eMdfWt.ranked, 8)}`);

// Cross-check E. coli WT MDF against REAL absolute intracellular pools from ST002076 (anaerobic M9 glucose)
const eSupAn = dropNutrient(eSup, ecoli.model, /^O2$/i);
const eWtAn = await solvePfba(ecoli, eSupAn, eObj);
const eMdfAn = solveMdf(ecoli, eWtAn.v);
const st2076 = mwtab(`${R}tools/validation/metabolomics/ST002076.mwtab`);
const eIdx = buildMetIndex(ecoli.model);
const wtCols = st2076.samples.map((s, i) => [s, i]).filter(([s]) => /^WT_/i.test(s)).map(([, i]) => i);
const mdfObs = [], mdfPred = [], mdfPairs = [];
for (const r of st2076.rows) {
  const { base } = resolveMetabolite(r.label, eIdx);
  if (base === undefined || !eMdfAn.byBase.has(base)) continue;
  const vals = wtCols.map((i) => r.values[i]).filter(Number.isFinite);
  if (!vals.length) continue;
  const obsMean = vals.reduce((a, b) => a + b, 0) / vals.length;
  const pred = eMdfAn.byBase.get(base);
  mdfObs.push(obsMean); mdfPred.push(pred.cMm);
  mdfPairs.push({ n: r.label, obs: obsMean, pred: pred.cMm, dev: pred.log2Dev });
}
const rho = mdfObs.length >= 4 ? spearman(mdfObs, mdfPred) : NaN;
console.log(`\n  MDF vs ST002076 real E. coli absolute pools (n=${mdfObs.length}, B*=${eMdfAn.Bstar?.toFixed(2)} kJ/mol): Spearman rho = ${rho.toFixed(3)}`);
for (const p of mdfPairs.filter((x) => Math.abs(x.dev) > 0.2)) {
  console.log(`    ${p.n.padEnd(16)} obs=${p.obs.toFixed(2).padStart(6)} umol/gDW   MDF=${p.pred.toFixed(3)} mM (${p.dev > 0 ? "+" : ""}${p.dev.toFixed(1)} log2)`);
}

const ECOLI_TESTS = [
  { name: "ΔsdhA (Succinate dehydrogenase)", genes: ["sdhA"], expectUp: [/succinate/i], expectDown: [/fumarate|malate/i] },
  { name: "ΔpfkA+pfkB (Phosphofructokinase)", genes: ["pfkA", "pfkB"], expectUp: [/fructose-6-phosphate|glucose-6-phosphate/i], expectDown: [/fructose-1,6-bisphosphate/i] },
  { name: "Δzwf (G6PDH / PPP entry)", genes: ["zwf"], expectUp: [/glucose-6-phosphate/i], expectDown: [/glucono-1,5-lactone-6-phosphate|6-phospho-D-gluconate/i] },
  { name: "Δicd (Isocitrate dehydrogenase)", genes: ["icd"], expectUp: [/isocitrate|cis-aconitate/i], expectDown: [/^AKG$/i] },
  { name: "Δgnd (6PGDH)", genes: ["gnd"], expectUp: [/6-phospho-D-gluconate/i], expectDown: [/ribulose-5-phosphate/i] },
  { name: "ΔpykF+pykA (Pyruvate kinase)", genes: ["pykF", "pykA"], expectUp: [/^PEP$/i], expectDown: [/^pyruvate$/i] },
];

console.log("\n--- E. coli MOMA-slack (lambda=2.0, idleWeight=4.0, macromolecules balanced) ---");
let eUp = 0, eDown = 0;
for (const tc of ECOLI_TESTS) {
  const { lb, ub } = makeBounds(ecoli, eSup, tc.genes, 0);
  const ms = solveMomaSlack(ecoli, eWt.v, lb, ub, { lambda: 2.0, idleWeight: 4.0 });
  const top5 = ms.ranked.slice(0, 5);
  const gotUp = top5.some((x) => x.delta > 0 && tc.expectUp.some((rx) => rx.test(x.name)));
  const gotDown = top5.some((x) => x.delta < 0 && tc.expectDown.some((rx) => rx.test(x.name)));
  if (gotUp) eUp++; if (gotDown) eDown++;
  console.log(`  ${tc.name} [${ms.ms.toFixed(0)} ms] -> UP:${gotUp ? "OK" : "miss"} DOWN:${gotDown ? "OK" : "miss"} | ${fmtTop(ms.ranked, 5)}`);
}
console.log(`  E. COLI TOP-5 HIT RATE: UP ${eUp}/${ECOLI_TESTS.length}, DOWN ${eDown}/${ECOLI_TESTS.length}`);

// =========================================================================
// PART B: Human-GEM (canonical knockouts in appropriate media)
// =========================================================================
console.log("\n======================================================================");
console.log("PART B: Human-GEM — SDHB, FH, DHODH, PHGDH (-Ser), ASS1 (-Arg)");
console.log("======================================================================");
const human = loadGem("human-gem");
const hSup = presetMedium(human.model, "defaultSerum");
const hObj = human.model.rxns.findIndex((r) => r.id === "MFL_biomass_nocof");
const hWt = await solvePfba(human, hSup, hObj);
const hMdfWt = solveMdf(human, hWt.v);
console.log(`Human WT MDF: B*=${hMdfWt.Bstar?.toFixed(2)} kJ/mol (feasible core=${hMdfWt.nRxns}, outliers=${hMdfWt.nOutliers}, ${hMdfWt.ms.toFixed(0)} ms)`);

const HUMAN_TESTS = [
  { name: "SDHB-KO (Cardaci 2015)", genes: ["SDHB"], sup: hSup, wt: hWt, expectUp: [/^succinate$/i], expectDown: [/fumarate|malate|aspartate/i] },
  { name: "FH-KO (Fumarate hydratase)", genes: ["FH"], sup: hSup, wt: hWt, expectUp: [/^fumarate$/i], expectDown: [/malate/i] },
  { name: "DHODH-KO (Pyrimidine synth)", genes: ["DHODH"], sup: hSup, wt: hWt, expectUp: [/dihydroorotate/i], expectDown: [/orotate|UMP/i] },
  { name: "PHGDH-KO (Serine-free medium)", genes: ["PHGDH"], sup: dropNutrient(hSup, human.model, /^serine$/i), wt: null, expectUp: [/3-phospho-D-glycerate/i], expectDown: [/phosphohydroxypyruvate|phosphoserine|serine/i] },
  { name: "ASS1-KO (Arginine-free medium)", genes: ["ASS1"], sup: dropNutrient(hSup, human.model, /^arginine$/i), wt: null, expectUp: [/citrulline/i], expectDown: [/argininosuccinate|arginine/i] },
];

let hUp = 0, hDown = 0;
for (const tc of HUMAN_TESTS) {
  const wt = tc.wt || await solvePfba(human, tc.sup, hObj);
  const { lb, ub } = makeBounds(human, tc.sup, tc.genes, 0);
  const ms = solveMomaSlack(human, wt.v, lb, ub, { lambda: 2.0, idleWeight: 4.0 });
  const top5 = ms.ranked.slice(0, 5);
  const gotUp = top5.some((x) => x.delta > 0 && tc.expectUp.some((rx) => rx.test(x.name)));
  const gotDown = top5.some((x) => x.delta < 0 && tc.expectDown.some((rx) => rx.test(x.name)));
  if (gotUp) hUp++; if (gotDown) hDown++;
  console.log(`  ${tc.name} [${ms.ms.toFixed(0)} ms] -> UP:${gotUp ? "OK" : "miss"} DOWN:${gotDown ? "OK" : "miss"} | ${fmtTop(ms.ranked, 5)}`);
}
console.log(`  HUMAN TOP-5 HIT RATE: UP ${hUp}/${HUMAN_TESTS.length}, DOWN ${hDown}/${HUMAN_TESTS.length}`);

// =========================================================================
// PART C: Rat-GEM vs REAL LC-MS ST004339 (BSO inhibiting GCLC)
// Use standard biomass (which includes GSH in cofactor pool, so GCLC carries flux!)
// =========================================================================
console.log("\n======================================================================");
console.log("PART C: Rat-GEM (standard biomass with GSH) vs REAL ST004339 (BSO / GCLC)");
console.log("======================================================================");
const rat = loadGem("rat-gem");
const rSup = presetMedium(rat.model, "defaultSerum");
const rObjFull = rat.model.rxns.findIndex((r) => /MAR13082|biomass_human|biomass/i.test(r.id) && r.id !== "MFL_biomass_nocof");
const rWtFull = await solvePfba(rat, rSup, rObjFull);
const rBsoReal = getRealContrast(`${R}tools/validation/metabolomics/ST004339.mwtab`, rat,
  (f) => /BSO/i.test(f) && !/2-ME/i.test(f), (f) => /control/i.test(f) && !/2-ME/i.test(f));
const { lb: rLb, ub: rUb } = makeBounds(rat, rSup, ["Gclc"], 0);
const rMoma = solveMomaSlack(rat, rWtFull.v, rLb, rUb, { lambda: 2.0, idleWeight: 4.0 });
console.log(`  Rat standard biomass WT=${rWtFull.objective.toFixed(4)} | Gclc-KO MOMA-slack [${rMoma.ms.toFixed(0)} ms]: ${fmtTop(rMoma.ranked, 6)}`);
for (const r of rMoma.ranked.slice(0, 8)) {
  if (rBsoReal.fcByBase.has(r.base)) {
    const obs = rBsoReal.fcByBase.get(r.base);
    console.log(`    overlap ST004339: ${r.name} pred=${r.delta > 0 ? "+" : ""}${r.delta.toFixed(4)} vs real log2FC=${obs > 0 ? "+" : ""}${obs.toFixed(2)}`);
  }
}

// =========================================================================
// PART D: Mouse-GEM vs REAL LC-MS ST004848 (Methionine restriction at 48h)
// =========================================================================
console.log("\n======================================================================");
console.log("PART D: Mouse-GEM vs REAL ST004848 (Methionine restriction 48h, 118 mets)");
console.log("======================================================================");
const mouse = loadGem("mouse-gem");
const mSup = presetMedium(mouse.model, "defaultSerum");
const mObj = mouse.model.rxns.findIndex((r) => r.id === "MFL_biomass_nocof");
const mWt = await solvePfba(mouse, mSup, mObj);
const mMetReal = getRealContrast(`${R}tools/validation/metabolomics/ST004848.mwtab`, mouse,
  (f) => /MetR/i.test(f) && /48h/i.test(f), (f) => /Control/i.test(f) && /48h/i.test(f));
console.log(`ST004848 real contrast (${mMetReal.nA} MetR vs ${mMetReal.nB} Ctrl at 48h), mapped bases=${mMetReal.fcByBase.size}`);
const mSigReal = [...mMetReal.fcByBase.entries()]
  .map(([b, fc]) => ({ b, n: mouse.model.bases[b].n, fc, q: mMetReal.qByBase.get(b) }))
  .sort((a, b) => Math.abs(b.fc) - Math.abs(a.fc)).slice(0, 8);
console.log(`  Real top shifted: ${mSigReal.map((x) => `${x.n} (${x.fc > 0 ? "+" : ""}${x.fc.toFixed(2)})`).join(", ")}`);

const mSupMR = mSup.map((s) => (/^methionine$/i.test(mouse.model.bases[mouse.model.mets[s.met].b].n)
  ? { ...s, conc: (s.conc || 0.1) * 0.05, vmax: (s.vmax || 0.2) * 0.05, unlimited: false } : s));
const { lb: mLb, ub: mUb } = applyMedium(mouse.model, mouse.sim.exchanges, mSupMR, mouse.net.lb0, mouse.net.ub0);
const mMoma = solveMomaSlack(mouse, mWt.v, mLb, mUb, { lambda: 2.0, idleWeight: 4.0 });
console.log(`  Met-restriction MOMA-slack [${mMoma.ms.toFixed(0)} ms]: ${fmtTop(mMoma.ranked, 8)}`);

let agree = 0, disagree = 0;
const pairs = [];
for (const r of mMoma.ranked) {
  if (!mMetReal.fcByBase.has(r.base)) continue;
  const obs = mMetReal.fcByBase.get(r.base);
  if (Math.abs(obs) < 0.2) continue;
  const ok = Math.sign(r.delta) === Math.sign(obs);
  if (ok) agree++; else disagree++;
  pairs.push(`${r.name}: pred=${r.delta > 0 ? "↑" : "↓"}(${r.delta.toFixed(4)}) obs=${obs > 0 ? "+" : ""}${obs.toFixed(2)} ${ok ? "OK" : "X"}`);
}
console.log(`  Direction concordance vs real ST004848: ${agree}/${agree + disagree} (${pairs.join("; ")})`);
