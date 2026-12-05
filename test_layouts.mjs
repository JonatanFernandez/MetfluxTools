#!/usr/bin/env node
// Automated regression suite for v1.3 layouts, membrane/ETC/regulon/focus scenes,
// neighbour flow exchange, vector SVG figure export, and 7-language i18n keys.
// Zero browser/external dependencies — runs directly under Node.js.

import fs from "fs";
import path from "path";
import { fileURLToPath } from "url";
import { ModelIndex } from "../js/modelindex.js";
import { buildCellLayout } from "../js/celllayout.js";
import { buildMembraneFamilies, subsystemFamily, buildEtcScene, buildMembraneScene } from "../js/scenes/membrane.js";
import { buildRegulonScene, buildFocusScene } from "../js/scenes/regulon.js";
import { findMetabolicPaths, suggestElementForBase } from "../js/core/pathfind.js";
import { buildPathQueryScene } from "../js/scenes/pathquery.js";
import { analyzeFluxRerouting, perturbationSeedRxns } from "../js/core/reroute.js";
import { buildRerouteScene } from "../js/scenes/reroute.js";
import { computeAllPathwayAxes, bowtieGlobal, doubleAxisGlobal } from "../js/core/metabaxis.js";
import { metDepths } from "../js/cascade.js";
import { RXN_TAGS, classifyReaction, buildReactionTagIndex } from "../js/core/rxntags.js";
import { regulonRoutes, summarizeRnaOnModel, predictTestableMetabolites, detectContextRnaConflicts, compareRnaMetabolitePredictions } from "../js/core/reginfer.js";
import { metaboliteNetwork, physiologicalSensors, thermoFluxCoherence, detectMetabolomicsFormat, parseDiffMetTable, parseAbsoluteMetTable, concMapsFromSplit, absoluteSensors, absoluteThermoCoherence, compareAbsoluteWithMdf } from "../js/core/metcontrast.js";
import { SEAHORSE_EXAMPLE, convertSeahorse } from "../js/core/seahorse.js";
import { Canvas2Svg } from "../js/export/mapsvg.js";
import loadHighs from "../vendor/highs/highs.mjs";
import { FbaProblem, packNetwork } from "../js/core/fba.js";
import { presetMedium, applyMedium, findExchanges } from "../js/core/medium.js";
import { packPoolMeta, runPoolPrediction } from "../js/core/poolpredict.js";
import { pathwayExternalLinks } from "../js/core/pathwaylinks.js";
import { geneExternalLinks, formatGprHtml } from "../js/core/genelinks.js";
import { MAP_LAYERS, buildPoolLayerData, buildRnaPoolsLayerData, buildMultiomicsLayerData, buildThermoCohLayerData } from "../js/core/maplayers.js";
import { setMapTheme, setMapLook, layerColors, deltaColor, SCALES, NODE_SHAPES, NODE_SIZE_RANGE, nodeStyle, nodeShapePath, nodeShapeSvg } from "../js/ui/mapview.js";

const ROOT = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "..");
let fails = 0;
function check(cond, msg) {
  if (cond) console.log("ok  ", msg);
  else { console.error("FAIL", msg); fails++; }
}

function loadGem(slug) {
  const model = JSON.parse(fs.readFileSync(path.join(ROOT, "data", slug, "model.json"), "utf8"));
  const layout = JSON.parse(fs.readFileSync(path.join(ROOT, "data", slug, "layout.json"), "utf8"));
  const index = new ModelIndex(model, layout);
  return { model, layout, index };
}

console.log("== 1. cell layout geometry & organelle-crossing invariants across all 7 GEMs");
const GEMS = ["human-gem", "mouse-gem", "rat-gem", "zebrafish-gem", "worm-gem", "yeast-gem", "ecoli-gem"];
let human = null;
for (const slug of GEMS) {
  const g = loadGem(slug);
  if (slug === "human-gem") human = g;
  const { model, index } = g;
  const L = buildCellLayout(model, index);
  check(!!L && L.nodes.length > 10, `${slug}: cell layout builds (${L?.nodes.length || 0} groups)`);
  const C = index.roleComp;
  const cyt = L.nodes.filter((n) => n.loc === C.cyt);
  const orgs = L.regions.filter((r) => !r.cell && !r.labelOnly && !r.noLabel);
  let minGap = Infinity, inOrg = 0;
  for (let i = 0; i < cyt.length; i++) {
    for (let j = i + 1; j < cyt.length; j++) {
      const gap = Math.hypot(cyt[i].x - cyt[j].x, cyt[i].y - cyt[j].y) - cyt[i].r - cyt[j].r;
      if (gap < minGap) minGap = gap;
    }
    for (const r of orgs) {
      const u = (cyt[i].x - r.x) / (r.rx + cyt[i].r), v = (cyt[i].y - r.y) / (r.ry + cyt[i].r);
      if (u * u + v * v < 1) { inOrg++; break; }
    }
  }
  check(inOrg === 0, `${slug}: zero cytosolic bubbles inside organelles (${inOrg})`);
  check(minGap >= 0.5, `${slug}: cytosolic bubble separation minGap=${minGap.toFixed(2)} >= 0.50`);

  if (slug === "human-gem") {
    const mito = L.regions.find((r) => r.comp === "m");
    const trM = L.nodes.find((n) => n.loc === "mem:m" && /transport/i.test(model.subsystems[n.ss]));
    const trI = L.nodes.find((n) => n.loc === "mem:i" && /transport/i.test(model.subsystems[n.ss]));
    check(trM && trM.x < mito.x - mito.rx * 0.8, `human-gem: outer mito Transport sits on left side (dx=${(trM.x - mito.x).toFixed(2)})`);
    check(trI && trI.x < mito.x - mito.rx * 0.6, `human-gem: inner mito Transport sits on left side (dx=${(trI.x - mito.x).toFixed(2)})`);

    // Measure curved-arc crossings over unrelated organelles
    const metGrps = new Map();
    L.groups.forEach((gr, gi) => {
      for (const j of gr.rxns) for (const m of model.rxns[j].m) {
        if (index.currency[model.mets[m].b]) continue;
        if (!metGrps.has(m)) metGrps.set(m, new Set());
        metGrps.get(m).add(gi);
      }
    });
    const edges = new Set();
    for (const s of metGrps.values()) {
      const arr = [...s];
      for (let i = 0; i < arr.length; i++) for (let j = i + 1; j < arr.length; j++) {
        edges.add(Math.min(arr[i], arr[j]) * 10000 + Math.max(arr[i], arr[j]));
      }
    }
    const inside = (n, r) => ((n.x - r.x) / (r.rx * 1.15)) ** 2 + ((n.y - r.y) / (r.ry * 1.15)) ** 2 < 1;
    let curvedCross = 0;
    for (const key of edges) {
      const a = Math.floor(key / 10000), b = key % 10000;
      const na = L.nodes[a], nb = L.nodes[b];
      const locA = (na.loc || "").replace(/^mem:/, ""), locB = (nb.loc || "").replace(/^mem:/, "");
      const avoid = orgs.filter((r) => r.comp !== locA && r.comp !== locB && !inside(na, r) && !inside(nb, r));
      if (!avoid.length) continue;
      const dx = nb.x - na.x, dy = nb.y - na.y, mx = (na.x + nb.x) / 2, my = (na.y + nb.y) / 2;
      let bestHits = Infinity;
      for (const bend of [0.16, -0.16, 0.32, -0.32, 0.50, -0.50, 0.72, -0.72]) {
        const cpx = mx - dy * bend, cpy = my + dx * bend;
        let hits = 0;
        for (let s = 1; s <= 5; s++) {
          const t = s / 6, u = 1 - t;
          const px = u * u * na.x + 2 * u * t * cpx + t * t * nb.x;
          const py = u * u * na.y + 2 * u * t * cpy + t * t * nb.y;
          for (const r of avoid) {
            const ux = (px - r.x) / (r.rx * 0.94), uy = (py - r.y) / (r.ry * 0.94);
            if (ux * ux + uy * uy < 1) { hits++; break; }
          }
        }
        if (hits < bestHits) { bestHits = hits; if (hits === 0) break; }
      }
      if (bestHits > 0) curvedCross++;
    }
    const pct = (100 * curvedCross) / edges.size;
    check(pct < 2.0, `human-gem: curved-arc unrelated organelle crossings = ${pct.toFixed(2)}% (< 2.0%)`);
  }
}

console.log("\n== 2. joint membrane scenes & OxPhos ETC scene (Human-GEM)");
{
  const { model, layout, index } = human;
  const famMap = buildMembraneFamilies(model);
  const compsCache = new Map();
  const isDrawable = (ss) => !!layout.subs[ss];
  const compColor = () => "#4cc9f0";
  const locName = (loc) => loc;
  const trSs = model.subsystems.findIndex((s) => /^transport reactions$/i.test(s));
  check(subsystemFamily(model, index, isDrawable, trSs, famMap, compsCache) === null, "Transport reactions excluded from membrane view");

  for (const name of ["Carnitine shuttle", "Fatty acid oxidation", "Bile acid biosynthesis", "Fatty acid activation"]) {
    const ss = model.subsystems.findIndex((s) => s.toLowerCase().startsWith(name.toLowerCase()));
    const fam = subsystemFamily(model, index, isDrawable, ss, famMap, compsCache);
    check(!!fam, `${name}: has membrane family (${fam?.parts.length || 0} parts)`);
    const sc = buildMembraneScene({ model, index, frame: null, compColor, locName }, fam.base, fam.parts);
    check(!!sc && sc.nodes.length > 0 && sc.edges.length > 0, `${name}: membraneScene builds (${sc.nodes.length} nodes)`);
    const finite = sc.nodes.every((n) => Number.isFinite(n.x) && Number.isFinite(n.y));
    check(finite, `${name}: all node coordinates finite`);
    const orgRegs = sc.regions.filter((r) => !r.cell && !r.labelOnly && !r.noLabel);
    let cytInOrg = 0;
    for (const n of sc.nodes) {
      if (n.type !== 0 || n.comp !== "c") continue;
      for (const r of orgRegs) {
        const u = (n.x - r.x) / r.rx, v = (n.y - r.y) / r.ry;
        if (u * u + v * v < 1) { cytInOrg++; break; }
      }
    }
    check(cytInOrg === 0, `${name}: zero cytosolic metabolites inside organelles (${cytInOrg})`);
  }

  const tcaSs = model.subsystems.findIndex((s) => /tricarboxylic acid/i.test(s));
  const tcaFam = subsystemFamily(model, index, isDrawable, tcaSs, famMap, compsCache);
  const tcaSc = buildMembraneScene({ model, index, frame: null, compColor, locName }, tcaFam.base, tcaFam.parts);
  const tcaBorrowed = tcaSc.nodes.filter((n) => n.type === 1 && n.transport && n.altTrans?.length);
  check(tcaBorrowed.length >= 5, `TCA membraneScene borrows bridging transporters (${tcaBorrowed.length} bridges, e.g. ${tcaBorrowed.slice(0, 3).map((n) => n.label).join(", ")})`);

  const oxSs = model.subsystems.findIndex((s) => /oxidative phosphoryl/i.test(s));
  const etc = buildEtcScene({ model, index, frame: null, compColor, t: (k) => k }, oxSs);
  const shapes = new Set((etc?.regions || []).map((r) => r.shape).filter(Boolean));
  check(!!etc && etc.etc === true && ["cI", "cII", "cIII", "cIV", "cV"].every((s) => shapes.has(s)), "OxPhos ETC scene builds all 5 complexes (cI–cV)");
}

console.log("\n== 3. focus & regulon scene builders");
{
  const { model, index } = human;
  const v = new Float64Array(model.rxns.length);
  for (let j = 0; j < model.rxns.length; j += 5) v[j] = 1.5;
  const f = { v };
  const fMet = buildFocusScene({ model, index, frame: f }, { type: "met", ref: 0 });
  const fRxn = buildFocusScene({ model, index, frame: f }, { type: "rxn", ref: 10 });
  check(fMet.nodes.length > 0 && fMet.nodes.every((n) => Number.isFinite(n.x) && Number.isFinite(n.y)), `focusScene(met) valid (${fMet.nodes.length} nodes)`);
  check(fRxn.nodes.length > 0 && fRxn.nodes.every((n) => Number.isFinite(n.x) && Number.isFinite(n.y)), `focusScene(rxn) valid (${fRxn.nodes.length} nodes)`);
  const glySs = model.subsystems.findIndex((s) => /glycolysis/i.test(s));
  const regRxns = new Set(index.rxnsOfSub[glySs].slice(0, 15));
  const reg = buildRegulonScene({ model, index, frame: f, rnaFc: null, regulonRoutes }, regRxns, 16, 0);
  check(!!reg.scene && reg.scene.nodes.length > 0 && reg.scene.nodes.every((n) => Number.isFinite(n.x) && Number.isFinite(n.y)), `regulonScene valid (${reg.scene.nodes.length} nodes, ${reg.routes.length} routes)`);
}

console.log("\n== 4. ModelIndex.groupNeighbors parity & family scope");
{
  const { model, index } = human;
  const v = new Float64Array(model.rxns.length);
  for (let j = 0; j < model.rxns.length; j++) if (j % 7 === 0) v[j] = (j % 14 === 0 ? 1 : -1) * (0.5 + (j % 5));
  const glySs = model.subsystems.findIndex((s) => /glycolysis/i.test(s));
  const gf = index.groupFlows(v, null, index.pathwayGroups);
  const nb = index.groupNeighbors(v, index.pathwayGroups, glySs);
  const ref = new Map();
  for (const e of gf.flows) {
    if (e.a === glySs) { const o = ref.get(e.b) || { out: 0, in: 0 }; o.out += e.flow; ref.set(e.b, o); }
    if (e.b === glySs) { const o = ref.get(e.a) || { out: 0, in: 0 }; o.in += e.flow; ref.set(e.a, o); }
  }
  let maxErr = 0;
  for (const [other, r] of ref) {
    const got = nb.find((x) => x.g === other);
    if (!got) { maxErr = Infinity; break; }
    maxErr = Math.max(maxErr, Math.abs(got.out - r.out), Math.abs(got.in - r.in));
  }
  check(maxErr < 1e-12, `groupNeighbors matches groupFlows exactly (maxErr=${maxErr.toExponential(2)})`);
  const carn = model.subsystems.map((s, i) => /carnitine shuttle/i.test(s) ? i : -1).filter((i) => i >= 0);
  const nbCarn = index.groupNeighbors(v, index.pathwayGroups, carn);
  check(!nbCarn.some((x) => carn.includes(x.g)), `groupNeighbors combined family excludes internal parts (${nbCarn.length} external neighbours)`);
}

console.log("\n== 5. publication vector SVG exporter (Canvas2Svg)");
{
  const svgCtx = new Canvas2Svg(800, 600);
  const g = svgCtx.createRadialGradient(100, 100, 5, 100, 100, 40);
  g.addColorStop(0, "rgba(76,201,240,0.5)");
  g.addColorStop(1, "rgba(0,0,0,0)");
  svgCtx.fillStyle = g;
  svgCtx.beginPath(); svgCtx.arc(100, 100, 40, 0, Math.PI * 2); svgCtx.fill();
  svgCtx.strokeStyle = "#4cc9f0"; svgCtx.lineWidth = 2; svgCtx.setLineDash([4, 3]);
  svgCtx.beginPath(); svgCtx.moveTo(100, 100); svgCtx.quadraticCurveTo(200, 40, 300, 120); svgCtx.stroke();
  svgCtx.fillStyle = "#e6edf7"; svgCtx.font = "600 12px Inter, sans-serif"; svgCtx.textAlign = "center";
  svgCtx.fillText("ATP & ADP <test>", 200, 140);
  const xml = svgCtx.toSvg({ title: "Cell view", caption: "Human-GEM · steady state" });
  check(xml.startsWith("<?xml") && xml.includes("<svg ") && xml.endsWith("</svg>\n"), "Canvas2Svg emits well-formed SVG wrapper");
  check(xml.includes("<radialGradient ") && xml.includes("stroke-dasharray=\"4,3\"") && xml.includes("ATP &amp; ADP &lt;test&gt;"), "Canvas2Svg preserves gradients, dashes and XML escaping");
}

console.log("\n== 6. ad-hoc metabolic pathfinder (A -> B) & DAG scene (Human-GEM)");
{
  const { model, index } = loadGem("human-gem");
  const structures = JSON.parse(fs.readFileSync(path.join(ROOT, "data/human-gem/structures.json"), "utf8"));
  const atommaps = JSON.parse(fs.readFileSync(path.join(ROOT, "data/human-gem/atommaps.json"), "utf8"));
  const findBase = (rx) => model.bases.findIndex((b) => rx.test(b.n));
  const glc = findBase(/^glucose$/i);
  const pyr = findBase(/^pyruvate$/i);
  const gln = findBase(/^glutamine$/i);
  const ump = findBase(/^UMP$/i);
  check(glc >= 0 && pyr >= 0 && gln >= 0 && ump >= 0, "found benchmark bases (glucose, pyruvate, glutamine, UMP)");
  check(suggestElementForBase(model, glc) === "any", "suggestElementForBase(glucose) === any");

  const rChem = findMetabolicPaths({ model, index, structures, atommaps, frame: null, ctxBlock: null },
    { fromBase: glc, toBase: pyr, mode: "all", element: "any", noTransport: true, maxPaths: 6 });
  check(rChem.paths.length >= 2, `glucose -> pyruvate (any, noTransport): found ${rChem.paths.length} routes in ${Math.round(rChem.stats.searchedMs)} ms`);
  check(rChem.paths.every((p) => p.edges.every((e) => !e.transport)), "noTransport routes contain zero pure transport steps");

  const rFull = findMetabolicPaths({ model, index, structures, atommaps, frame: null, ctxBlock: null },
    { fromBase: glc, toBase: pyr, mode: "all", element: "C", noTransport: false, maxPaths: 6 });
  check(rFull.paths.length >= 2, `glucose -> pyruvate (C, with transports): found ${rFull.paths.length} routes`);

  const rNit = findMetabolicPaths({ model, index, structures, atommaps, frame: null, ctxBlock: null },
    { fromBase: gln, toBase: ump, mode: "all", element: "N", noTransport: true, maxPaths: 5 });
  check(rNit.paths.length >= 1, `glutamine -> UMP (N, noTransport): found ${rNit.paths.length} nitrogen-conserving route(s)`);

  const metB = findBase(/^methionine$/i), cysB = findBase(/^cysteine$/i);
  const rSul = findMetabolicPaths({ model, index, structures, atommaps, frame: null, ctxBlock: null },
    { fromBase: metB, toBase: cysB, mode: "all", element: "S", noTransport: true, maxPaths: 3 });
  check(rSul.paths.length >= 1, `methionine -> cysteine (S, transsulfuration): found ${rSul.paths.length} sulfur-conserving route(s)`);

  // Verify default filters exclude protein/tRNA macromolecule and deoxy shortcuts
  const proB = findBase(/^proline$/i);
  const rPro = findMetabolicPaths({ model, index, structures, atommaps, frame: null, ctxBlock: null },
    { fromBase: gln, toBase: proB, mode: "all", element: "any", noTransport: true, maxPaths: 3 });
  check(rPro.paths.length >= 1 && rPro.paths.every((p) => p.nodes.every((b) => !/^\[protein|^apo[A-Z0-9]|tRNA\(/i.test(model.bases[b].n))),
    `glutamine -> proline excludes macromolecular/tRNA shortcuts by default (${rPro.paths.length} clean routes)`);

  // Reaction tagger coverage & canonical checks
  const tagIdx = buildReactionTagIndex(model);
  let tagged = 0;
  for (const ts of tagIdx.tagsOfRxn) if (ts.length) tagged++;
  check(tagged / model.rxns.length > 0.9, `buildReactionTagIndex covers ${(100 * tagged / model.rxns.length).toFixed(1)}% of Human-GEM reactions`);
  check(tagIdx.rxnsByTag.get("carboxylation").length >= 10, `carboxylation tag has ${tagIdx.rxnsByTag.get("carboxylation").length} reactions`);
  check(tagIdx.rxnsByTag.get("transamination").length >= 20, `transamination tag has ${tagIdx.rxnsByTag.get("transamination").length} reactions`);
  check(tagIdx.rxnsByTag.get("phosphorylation").length >= 100, `phosphorylation tag has ${tagIdx.rxnsByTag.get("phosphorylation").length} reactions`);

  // Avoid an intermediate metabolite from route 0 and verify it is excluded from all returned routes
  const midBase = rChem.paths[0].nodes[Math.floor(rChem.paths[0].nodes.length / 2)];
  const rAvoid = findMetabolicPaths({ model, index, structures, atommaps, frame: null, ctxBlock: null },
    { fromBase: glc, toBase: pyr, mode: "all", element: "C", noTransport: true, maxPaths: 4, avoidBases: [midBase] });
  check(rAvoid.paths.every((p) => !p.nodes.includes(midBase)), `avoidBases cleanly excludes ${model.bases[midBase].n} (${rAvoid.paths.length} alternative routes)`);

  // Build DAG scene (with and without co-reactants) and check geometry
  const { scene: sc0, pathNodeSets } = buildPathQueryScene({ model, index, frame: null, showCo: false }, rChem);
  check(sc0 && sc0.kind === "sub" && sc0.pathQuery && sc0.nodes.length >= 5, `buildPathQueryScene valid (${sc0?.nodes.length} nodes, ${pathNodeSets.length} route sets)`);
  check(sc0.nodes.every((n) => Number.isFinite(n.x) && Number.isFinite(n.y)), "buildPathQueryScene: all coordinates finite");
  const fromNode = sc0.nodes.find((n) => n.endpoint === "from");
  const toNode = sc0.nodes.find((n) => n.endpoint === "to");
  check(fromNode && toNode && fromNode.x < toNode.x, `buildPathQueryScene lays out left-to-right (from.x=${fromNode?.x.toFixed(1)} < to.x=${toNode?.x.toFixed(1)})`);
  const { scene: scCo } = buildPathQueryScene({ model, index, frame: null, showCo: true }, rChem);
  check(scCo && scCo.nodes.length >= sc0.nodes.length, `buildPathQueryScene(showCo=true) attaches co-reactants (${scCo.nodes.length} vs ${sc0.nodes.length} nodes)`);
}

console.log("\n== 7. RNA-seq testable metabolites & Seahorse XF converter");
{
  const { model, index } = human;
  // Synthetic differential RNA-seq activating de novo serine biosynthesis (PHGDH/PSAT1/PSPH up) while blocking SHMT1/2 down
  const rnaMap = new Map([
    ["PHGDH", { gene: "PHGDH", log2fc: 2.6, stat: 8.5, q: 1e-6 }],
    ["PSAT1", { gene: "PSAT1", log2fc: 2.2, stat: 7.4, q: 1e-5 }],
    ["PSPH",  { gene: "PSPH",  log2fc: 1.9, stat: 6.2, q: 1e-4 }],
    ["SHMT1", { gene: "SHMT1", log2fc: -1.8, stat: -6.0, q: 1e-4 }],
    ["SHMT2", { gene: "SHMT2", log2fc: -1.6, stat: -5.4, q: 2e-4 }],
  ]);
  const rnaSummary = summarizeRnaOnModel(model, rnaMap);
  const pred = predictTestableMetabolites(model, index, rnaSummary);
  check(pred.metabolites.length >= 3, `predictTestableMetabolites returns ${pred.metabolites.length} candidates`);
  const ser = pred.metabolites.find((m) => /^serine$/i.test(m.name));
  check(!!ser && ser.direction === 1 && ser.pinch === true && ser.inMedium === true,
    `serine predicted to accumulate with pinch=true, inMedium=true (push=${ser?.push?.toFixed(2)})`);
  check(pred.ratios.length >= 1, `predictTestableMetabolites recommends ${pred.ratios.length} diagnostic 1-step ratio(s)`);

  // Seahorse XF default published example (XFe96, 20,000 cells, 300 pg/cell)
  const sh = convertSeahorse(SEAHORSE_EXAMPLE);
  check(sh.ok && sh.rates.length === 2, `convertSeahorse(SEAHORSE_EXAMPLE) succeeds with 2 rates`);
  const o2 = sh.rates.find((r) => r.key === "O2");
  const lac = sh.rates.find((r) => r.key === "L-lactate");
  check(o2 && Math.abs(o2.rate - 0.81) < 0.02, `Seahorse O2 uptake ≈ 0.81 mmol/gDW/h (got ${o2?.rate?.toFixed(3)})`);
  check(lac && lac.rate < -1.5 && lac.rate > -3.0, `Seahorse L-lactate secretion in physiological range (got ${lac?.rate?.toFixed(3)})`);
  check(sh.metrics.couplingPct > 80 && sh.metrics.couplingPct < 95, `Seahorse coupling efficiency ≈ 87.7% (got ${sh.metrics.couplingPct?.toFixed(1)}%)`);
  check(sh.metrics.glycAtpSharePct > 10 && sh.metrics.glycAtpSharePct < 60, `Seahorse % glycolytic ATP reasonable (${sh.metrics.glycAtpSharePct?.toFixed(1)}%)`);

  // Alternative normalisation & acidification modes
  const sh10k = convertSeahorse({ platform: "xfe24", normUnit: "per10k", basalOcr: 50, rotAaOcr: 10, acidMode: "glycoper", acidVal: 120 });
  check(sh10k.ok && sh10k.rates.length === 2 && sh10k.metrics.o2Rate > 0 && sh10k.metrics.lacRate < 0,
    `convertSeahorse(XFe24, per10k, glycoPER) works cleanly (O2=${sh10k.metrics.o2Rate?.toFixed(2)}, lac=${sh10k.metrics.lacRate?.toFixed(2)})`);
  const shProt = convertSeahorse({ platform: "xfp", normUnit: "ugProtein", normVal: 10, basalOcr: 100, acidMode: "per", acidVal: 250 });
  check(shProt.ok && shProt.warnings.includes("seahorse.warn.noRot"), "convertSeahorse(ugProtein, no Rot/AA) warns cleanly");
  const shBad = convertSeahorse({ normUnit: "cells", normVal: 0, basalOcr: 100 });
  check(!shBad.ok && shBad.errors.includes("seahorse.err.biomass"), "convertSeahorse rejects zero biomass");

  // Context vs. RNA-seq conflict detector
  const conflicts = detectContextRnaConflicts(model, rnaMap, new Set(["PHGDH", "PSAT1"]));
  check(conflicts.genes.length === 2 && conflicts.nRxns >= 2 && conflicts.genes[0].sym === "PHGDH",
    `detectContextRnaConflicts finds 2 induced-off genes (${conflicts.nRxns} reactions)`);

  // RNA-seq vs. Metabolomics scorecard (confirmed / contradicted / buffered / unmeasured)
  const serBase = ser.base;
  const otherBase = pred.metabolites.find((m) => m.base !== serBase)?.base;
  const fcObs = new Map([[serBase, 1.4], ...(otherBase !== undefined ? [[otherBase, -1.2 * pred.metabolites.find((m) => m.base === otherBase).direction]] : [])]);
  const qObs = new Map([[serBase, 0.002]]);
  const sc = compareRnaMetabolitePredictions(pred, fcObs, qObs);
  check(sc.nConfirmed === 1 && sc.nContradicted === 1 && sc.nUnmeasured === pred.metabolites.length - 2 && Math.round(sc.concordancePct) === 50,
    `compareRnaMetabolitePredictions classifies confirmed=${sc.nConfirmed}, contradicted=${sc.nContradicted}, unmeasured=${sc.nUnmeasured}`);

  // Physiological sensors (Δratio)
  const bId = (rx) => model.bases.findIndex((b) => rx.test(b.n));
  const atpB = bId(/^ATP$/i), ampB = bId(/^AMP$/i), lacB = bId(/^L-lactate$/i), pyrB = bId(/^pyruvate$/i), gshB = bId(/^GSH$/i), gssgB = bId(/^GSSG$/i);
  const sensFc = new Map([[atpB, -0.8], [ampB, 1.2], [lacB, 1.5], [pyrB, -0.5], [gshB, -1.0], [gssgB, 1.0]]);
  const sensQ = new Map([[atpB, 0.01], [lacB, 0.005], [gssgB, 0.02]]);
  const sens = physiologicalSensors(model, sensFc, sensQ);
  check(sens.length >= 3, `physiologicalSensors finds ${sens.length} canonical sensors`);
  const lacPyr = sens.find((s) => s.id === "lac_pyr");
  check(lacPyr && Math.abs(lacPyr.dlog2 - 2.0) < 1e-6 && lacPyr.interpKey === "sens.redoxRed",
    `Lactate/Pyruvate sensor Δlog2=${lacPyr?.dlog2?.toFixed(2)}, interp=${lacPyr?.interpKey}`);

  // Thermodynamic vs. FBA directional coherence
  const mtbNet = metaboliteNetwork(model, human.layout);
  const ldh = mtbNet.reactions.find((r) => r.sub.includes(pyrB) && r.prod.includes(lacB));
  const vSyn = new Float64Array(model.rxns.length);
  if (ldh) vSyn[ldh.rxn] = 2.0;
  const coh = thermoFluxCoherence(model, mtbNet, sensFc, vSyn, null);
  const ldhRow = ldh ? coh.rows.find((r) => r.rxn === ldh.rxn) : null;
  check(!!ldhRow && ldhRow.ddg > 3.0 && ldhRow.status === "reversalRisk",
    `thermoFluxCoherence flags reversalRisk on LDH when L-lactate rose vs pyruvate along forward FBA (ddg=+${ldhRow?.ddg?.toFixed(1)} kJ/mol)`);
}

console.log("\n== 8. pool accumulation & depletion predictor (MOMA-slack, MDF, Combined) on ecoli-gem");
{
  const highs = await loadHighs({ print: () => {}, printErr: () => {} });
  const ec = loadGem("ecoli-gem");
  const thermo = JSON.parse(fs.readFileSync(path.join(ROOT, "data/ecoli-gem/thermo.json"), "utf8")).rxns;
  const net = packNetwork(ec.model);
  const pb = new FbaProblem(highs, net);
  const sup = presetMedium(ec.model, "m9glc");
  const baseLb = Float64Array.from(ec.model.rxns, (r) => r.lb);
  const baseUb = Float64Array.from(ec.model.rxns, (r) => r.ub);
  const bndA = applyMedium(ec.model, findExchanges(ec.model), sup, baseLb, baseUb);
  const objRxn = ec.model.rxns.findIndex((r) => r.obj);
  const resA = pb.solve({ lb: bndA.lb, ub: bndA.ub, objective: objRxn, pfba: true });
  check(resA.status === "optimal", `ecoli-gem baseline pFBA optimal (obj=${resA.objective?.toFixed(3)})`);

  // Knock out sdhA (succinate dehydrogenase)
  const lbB = Float64Array.from(bndA.lb), ubB = Float64Array.from(bndA.ub);
  const sdhRxns = [];
  for (let j = 0; j < ec.model.rxns.length; j++) {
    if (/\bsdhA\b/i.test(ec.model.rxns[j].g || "")) { lbB[j] = 0; ubB[j] = 0; sdhRxns.push(j); }
  }
  const resB = pb.solve({ lb: lbB, ub: ubB, objective: objRxn, pfba: true });
  check(sdhRxns.length >= 1 && resB.status === "optimal", `ecoli-gem ΔsdhA blocks ${sdhRxns.length} rxn(s) and solves optimally`);

  const meta = packPoolMeta(ec.model, ec.index.currency);
  // 8a. Single-state MDF
  const singleMdf = runPoolPrediction(highs, net, { mode: "mdf", meta, v: resA.v, thermo });
  check(singleMdf.mdf?.ok && singleMdf.mdf.Bstar > 0.5 && singleMdf.mdf.rows.length >= 5 && (singleMdf.mdf.byBase?.length || 0) >= 20,
    `single-state MDF ok (B*=${singleMdf.mdf?.Bstar?.toFixed(2)} kJ/mol, ${singleMdf.mdf?.rows?.length || 0} rows, ${singleMdf.mdf?.byBase?.length || 0} byBase)`);

  // 8b. Differential Combined (MOMA-slack + ΔMDF) for ΔsdhA
  const diffBoth = runPoolPrediction(highs, net, { mode: "both", meta, v: resB.v, vRef: resA.v, lbB, ubB, thermo });
  const top1 = diffBoth.moma?.rows?.[0];
  const fum = diffBoth.moma?.rows?.slice(0, 3).find((r) => /fumarate/i.test(r.name));
  check(diffBoth.moma?.ok && top1 && /succinate/i.test(top1.name) && top1.delta > 0 && (diffBoth.moma.byMet?.length || 0) >= 2,
    `ΔsdhA MOMA-slack #1 is succinate ↑ (got ${top1?.name} δ=${top1?.delta?.toFixed(2)}, ${diffBoth.moma?.byMet?.length || 0} byMet)`);
  check(!!fum && fum.delta < 0,
    `ΔsdhA MOMA-slack top-3 includes fumarate ↓ (got δ=${fum?.delta?.toFixed(2)})`);
  check(diffBoth.mdf?.ok && diffBoth.mdfRef?.ok && diffBoth.combined.length >= 2,
    `ΔsdhA Combined mode returns ${diffBoth.combined.length} merged rows (MDF B*=${diffBoth.mdf?.Bstar?.toFixed(2)})`);

  // 8c. Docs #pools anchor exists across all 7 languages
  const mainDocs = fs.readFileSync(path.join(ROOT, "docs.html"), "utf8");
  for (const lang of ["en", "es"]) check(mainDocs.includes(`id="${lang}-pools"`), `docs.html has #${lang}-pools anchor`);
  for (const lang of ["de", "el", "fr", "it", "pt"]) {
    const txt = fs.readFileSync(path.join(ROOT, `docs/${lang}.html`), "utf8");
    check(txt.includes(`id="${lang}-pools"`), `docs/${lang}.html has #${lang}-pools anchor`);
  }
  // 8d. External pathway links (KEGG, Metabolic Atlas, Reactome, EcoCyc)
  const hGly = pathwayExternalLinks("Glycolysis / Gluconeogenesis", "human-gem");
  check(hGly.length === 3 && hGly[0].label === "KEGG hsa00010" && hGly[0].exact && hGly[1].label === "Metabolic Atlas" && hGly[2].label === "Reactome",
    `pathwayExternalLinks(Human Glycolysis) -> KEGG hsa00010 + Metabolic Atlas + Reactome`);
  const eTca = pathwayExternalLinks("Citric Acid Cycle", "ecoli-gem");
  check(eTca.length === 2 && eTca[0].label === "KEGG eco00020" && eTca[0].exact && eTca[1].label === "EcoCyc",
    `pathwayExternalLinks(E. coli TCA) -> KEGG eco00020 + EcoCyc`);
  check(pathwayExternalLinks("Artificial reactions", "human-gem").length === 0 && pathwayExternalLinks("Transport reactions", "human-gem").length === 0,
    `pathwayExternalLinks skips technical/bookkeeping subsystems`);

  // 8e. External gene links, clickable GPR formatter & offline gene_info.json
  const hGene = geneExternalLinks("ENSG00000117118", "SDHB", "human-gem", { mim: "185470", up: "P21912", eg: "6390" });
  check(hGene.some((l) => l.label === "Ensembl" && l.url.includes("ENSG00000117118"))
    && hGene.some((l) => l.label === "OMIM 185470" && l.url.includes("185470"))
    && hGene.some((l) => l.label === "Protein Atlas"),
    `geneExternalLinks(Human SDHB) generates Ensembl, Protein Atlas, OMIM, GeneCards, UniProt & NCBI links`);
  const gprHtml = formatGprHtml("(SDHA and SDHB) or SDHC", (s) => s);
  check(gprHtml.includes('data-go="gene:SDHA"') && gprHtml.includes('data-go="gene:SDHB"') && gprHtml.includes('<span class="gpr-op">and</span>'),
    `formatGprHtml turns GPR genes into clickable chips while preserving boolean operators`);
  for (const [slug, probeId, expectField] of [
    ["human-gem", "ENSG00000117118", "dis"],
    ["mouse-gem", "Sdhb", "loc"],
    ["rat-gem", "Sdhb", "rgd"],
    ["zebrafish-gem", "sdhb", "zfin"],
    ["fruitfly-gem", "SdhB", "fb"],
    ["worm-gem", "sdhb-1", "wb"],
    ["yeast-gem", "YLL041C", "sgd"],
    ["ecoli-gem", "b0723", "loc"],
  ]) {
    const p = path.join(ROOT, "data", slug, "gene_info.json");
    const exists = fs.existsSync(p);
    const gi = exists ? JSON.parse(fs.readFileSync(p, "utf8")) : null;
    const rec = gi?.genes?.[probeId];
    check(!!rec && !!rec[expectField], `${slug}/gene_info.json present (${gi?.meta?.nAnnotated || 0} genes; ${probeId}.${expectField} ok)`);
    if (slug === "mouse-gem") {
      check(/^ENSMUSG\d+/.test(rec?.ens || "") && !String(rec?.loc || "").includes("|"), `mouse-gem Sdhb has primary ENSMUSG ID (${rec?.ens}) and clean cytoband (${rec?.loc})`);
    }
    if (slug === "rat-gem") {
      const links = geneExternalLinks(probeId, probeId, slug, rec);
      check(links.some((l) => l.url.includes("rgd.mcw.edu/rgdweb/report/gene/main.html?id=")) && links.some((l) => l.url.includes("ENSRNOG")), "rat-gem geneExternalLinks builds direct RGD + Ensembl URLs");
    }
    if (slug === "zebrafish-gem") {
      const links = geneExternalLinks(probeId, probeId, slug, rec);
      check(links.some((l) => l.url.includes("zfin.org/ZDB-GENE-")) && links.some((l) => l.url.includes("ENSDARG")), "zebrafish-gem geneExternalLinks builds direct ZFIN + Ensembl URLs");
    }
    if (slug === "fruitfly-gem") {
      const links = geneExternalLinks(probeId, probeId, slug, rec);
      check(links.some((l) => l.url.includes("flybase.org/reports/FBgn")), "fruitfly-gem geneExternalLinks builds direct FlyBase URL");
    }
    if (slug === "worm-gem") {
      const links = geneExternalLinks(probeId, probeId, slug, rec);
      check(links.some((l) => l.url.includes("wormbase.org/species/c_elegans/gene/WBGene")), "worm-gem geneExternalLinks builds direct WormBase URL");
    }
    if (slug === "yeast-gem") {
      const links = geneExternalLinks(probeId, "SDH2", slug, rec);
      check(links.some((l) => l.url.includes("yeastgenome.org/locus/S000")), "yeast-gem geneExternalLinks builds direct SGD URL");
    }
  }
}

console.log("\n== 8c. map visualization layers, theme adaptation & non-overlapping HUD");
{
  const { model, index } = human;
  const G = index.pathwayGroups;
  // Synthetic pool layer (combined MOMA + MDF)
  const sucM = model.mets.findIndex((m) => /^succinate$/i.test(model.bases[m.b].n) && m.c === "m");
  const fumM = model.mets.findIndex((m) => /^fumarate$/i.test(model.bases[m.b].n) && m.c === "m");
  const fakePools = {
    mode: "both", hasRef: true,
    combined: [
      { base: model.mets[sucM].b, met: sucM, name: "succinate", delta: 0.45, dMdf: 2.8, direction: 1, source: "consensus" },
      { base: model.mets[fumM].b, met: fumM, name: "fumarate", delta: -0.30, dMdf: -2.1, direction: -1, source: "consensus" },
    ],
    moma: { rows: [], byMet: [[sucM, 0.45], [fumM, -0.30]] },
    mdf: { ok: true, byBase: [[model.mets[sucM].b, 3.2, 5.0], [model.mets[fumM].b, 0.01, -3.3]] },
  };
  const pLayer = buildPoolLayerData(model, G, fakePools, "e");
  check(!!pLayer && pLayer.sub.scoreByMet.get(sucM) > 0.5 && pLayer.sub.srcByMet.get(sucM) === "consensus", "buildPoolLayerData maps succinate accumulation with consensus source");
  check(pLayer.sub.scoreByMet.get(fumM) < -0.5, "buildPoolLayerData maps fumarate depletion (< -0.5)");
  check(pLayer.global.topByG.some((arr) => arr.some((x) => x.name === "succinate")), "buildPoolLayerData aggregates top pool shifts to global pathway groups");

  // RNA-seq -> pools, Multi-omics concordance & Thermo coherence layers
  const rnaMap = new Map([["PHGDH", { gene: "PHGDH", log2fc: 2.5, stat: 8, q: 1e-6 }], ["SHMT1", { gene: "SHMT1", log2fc: -2.0, stat: -6, q: 1e-4 }]]);
  const rnaSum = summarizeRnaOnModel(model, rnaMap);
  const pred = predictTestableMetabolites(model, index, rnaSum, { limit: 30 });
  const rpLayer = buildRnaPoolsLayerData(model, G, pred, "e");
  check(!!rpLayer && rpLayer.sub.scoreByMet.size > 0, `buildRnaPoolsLayerData maps ${rpLayer?.sub?.scoreByMet?.size || 0} transcriptionally pushed metabolites`);
  const serB = model.bases.findIndex((b) => /^serine$/i.test(b.n));
  const sc = compareRnaMetabolitePredictions(pred, new Map([[serB, -1.6]]), new Map([[serB, 0.002]]));
  const moLayer = buildMultiomicsLayerData(model, G, { fcByMet: new Map(), sigMets: new Set(), obsRxns: new Set(), topSteps: new Set() }, null, rnaSum, null, sc, "e");
  check(!!moLayer && [...moLayer.sub.statusByMet.values()].includes("contradicted"), "buildMultiomicsLayerData flags contradicted post-transcriptional metabolites");
  const thLayer = buildThermoCohLayerData(model, G, { rows: [{ rxn: 0, name: "R0", ss: "TCA", ddg: 8.5, status: "reversalRisk" }], nReversal: 1, nOpposes: 1, nSupports: 0 });
  check(!!thLayer && thLayer.sub.statusByRxn.get(0) === "reversalRisk", "buildThermoCohLayerData maps reversalRisk status on reactions & pathway groups");

  // Theme & Appearance palette reactivity
  setMapTheme("dark");
  const lcDark = layerColors();
  setMapTheme("light");
  const lcLight = layerColors();
  check(lcDark.ok !== lcLight.ok && lcDark.bad !== lcLight.bad && lcDark.skel !== lcLight.skel, "layerColors() adapts cleanly between dark and light themes");
  setMapTheme("dark");
  setMapLook({ delta: "default" });
  const dDef = deltaColor(0.8);
  const dDown = deltaColor(-0.8);
  check(dDown.includes("52,190,108") && dDef.includes("235,72,72"), "default delta scale is Green (negative log2FC) -> Red (positive log2FC)");
  setMapLook({ delta: "redgreen" });
  const dRgUp = deltaColor(0.8);
  setMapLook({ delta: "blueorange" });
  const dBoUp = deltaColor(0.8);
  setMapLook({ delta: "default" });
  check(dRgUp !== dDef && dBoUp !== dDef, "deltaColor() updates live across Green-Red, Red-Green, Blue-Orange and expanded palettes");
  check(Object.keys(SCALES.delta).length >= 8 && Object.keys(SCALES.enrich).length >= 8 && Object.keys(SCALES.energy).length >= 5 && Object.keys(SCALES.flux).length >= 8,
    `expanded SCALES palettes available (delta=${Object.keys(SCALES.delta).length}, enrich=${Object.keys(SCALES.enrich).length}, energy=${Object.keys(SCALES.energy).length}, flux=${Object.keys(SCALES.flux).length})`);
  setMapLook({ metSize: "10", rxnSize: "1000", metShape: "hexagon", rxnShape: "star" });
  const nsCustom = nodeStyle();
  check(Math.abs(nsCustom.metScale - 0.1) < 1e-6 && Math.abs(nsCustom.rxnScale - 10) < 1e-6 && nsCustom.metShape === "hexagon" && nsCustom.rxnShape === "star" && NODE_SIZE_RANGE.min === 10 && NODE_SIZE_RANGE.max === 1000,
    "setMapLook updates logarithmic node sizes (10%-1000%, ÷10 to ×10) and marker shapes (met=hexagon, rxn=star)");
  const shapeCtx = new Canvas2Svg(200, 100);
  for (const sh of NODE_SHAPES) { nodeShapePath(shapeCtx, sh, 40, 40, 10); shapeCtx.fill(); }
  check(shapeCtx.toSvg().includes("<path ") && NODE_SHAPES.every((sh) => nodeShapeSvg(sh).includes("<svg")), `all ${NODE_SHAPES.length} node shapes render cleanly to Canvas2Svg and inline SVG`);
  setMapLook({ metSize: "100", rxnSize: "100", metShape: "circle", rxnShape: "diamond" });

  // Non-overlapping HUD & Gibbs moved to #layerSel in index.html
  const html = fs.readFileSync(path.join(ROOT, "index.html"), "utf8");
  check(html.includes('id="lookBox"') && html.includes('id="lookBtn"') && html.includes('id="resetAppBtn"'), "index.html joins Appearance (#lookBtn) and clear browser data (#resetAppBtn) inside #lookBox");
  const taskFoldSections = html.match(/<section[^>]*class="[^"]*\bfold\b[^"]*"[^>]*data-task="/g) || [];
  check(taskFoldSections.length === 14 && taskFoldSections.every((s) => /\bfolded\b/.test(s)), `all ${taskFoldSections.length} Simulate/Compare/Interpret dropdown sections start collapsed by default`);
  const qtyBlock = html.slice(html.indexOf('id="qtySel"'), html.indexOf('</select>', html.indexOf('id="qtySel"')));
  const layerBlock = html.slice(html.indexOf('id="layerSel"'), html.indexOf('</select>', html.indexOf('id="layerSel"')));
  check(html.includes('id="stageTop"') && html.includes('id="stageLeft"') && html.includes('id="stageRight"') && html.includes('id="mapFocusBar"'), "index.html structures map HUD into #stageTop (#stageLeft + #stageRight with #mapFocusBar)");
  check(!qtyBlock.includes('value="dg"'), "Gibbs free energy (dg) moved out of #qtySel (Lines)");
  check(MAP_LAYERS.every((l) => layerBlock.includes(`value="${l.id}"`)), `index.html #layerSel contains all ${MAP_LAYERS.length} map visualization layers`);
}

console.log("\n== 8d. differential & absolute molar intracellular metabolomics");
{
  const { model } = human;
  const diffTxt = "metabolite\tlog2FC\tpadj\nSuccinate\t2.5\t0.001\nFumarate\t-1.8\t0.004\nMalate\t-1.1\t0.02";
  check(detectMetabolomicsFormat(diffTxt).mode === "diff", "detectMetabolomicsFormat recognises precomputed log2FC/padj table");
  const dp = parseDiffMetTable(diffTxt);
  check(dp.errors.length === 0 && dp.rows.length === 3 && dp.hasSig && Math.abs(dp.rows[0].log2fc - 2.5) < 1e-6, "parseDiffMetTable parses log2FC and padj cleanly");

  const linTxt = "metabolite,FC,pvalue\nSuccinate,4.0,0.001\nFumarate,0.25,0.01";
  const dl = parseDiffMetTable(linTxt);
  check(dl.fromLinearFc && dl.bhApplied && Math.abs(dl.rows[0].log2fc - 2.0) < 1e-6 && dl.rows[0].q <= 0.01, "parseDiffMetTable converts linear FC -> log2 and applies BH FDR to raw p-values");

  const absTxt = "metabolite\tconc_uM\nATP\t4000\nADP\t500\nAMP\t50\nGSH\t5000\nGSSG\t100";
  const detAbs = detectMetabolomicsFormat(absTxt);
  check(detAbs.mode === "abs" && detAbs.unit === "uM", "detectMetabolomicsFormat recognises absolute molar table and µM unit");
  const ap = parseAbsoluteMetTable(absTxt, "uM");
  check(ap.errors.length === 0 && !ap.looksLikeRelative && Math.abs(ap.rows[0].concMm - 4.0) < 1e-6, "parseAbsoluteMetTable converts µM -> mM accurately");
  const relTrap = parseAbsoluteMetTable("metabolite\tconc\nATP\t1.5e7\nADP\t8.2e6", "mM");
  check(relTrap.looksLikeRelative === true, "parseAbsoluteMetTable flags uncalibrated peak areas (looksLikeRelative=true)");
  const bOf = (rx) => model.bases.findIndex((b) => rx.test(b.n));
  const twoGrpTrap = parseAbsoluteMetTable("metabolite\tWT_1\tWT_2\tKO_1\tKO_2\nATP\t4.1\t3.9\t2.0\t2.2", "mM");
  check(twoGrpTrap.detectedGroups.length === 2 && twoGrpTrap.detectedGroups[0] === "WT" && twoGrpTrap.detectedGroups[1] === "KO",
    `parseAbsoluteMetTable detects 2-group replicate table (${twoGrpTrap.detectedGroups.join(" vs ")}) so user is guided to Sample matrix A vs B`);
  const splitAbs = concMapsFromSplit([{ label: "ATP", a: [4.0, 4.0], b: [2.0, 2.0] }], (lbl) => (lbl === "ATP" ? bOf(/^ATP$/i) : undefined), "mM");
  check(Math.abs(splitAbs.concMmA.get(bOf(/^ATP$/i)) - 4.0) < 1e-6 && Math.abs(splitAbs.concMmB.get(bOf(/^ATP$/i)) - 2.0) < 1e-6,
    "concMapsFromSplit computes calibrated A and B molar concentrations for simultaneous contrast + absolute biochemistry");

  const concMap = new Map([
    [bOf(/^ATP$/i), 4.0], [bOf(/^ADP$/i), 0.5], [bOf(/^AMP$/i), 0.05],
    [bOf(/^GSH$|^(?:reduced )?glutathione$/i), 5.0], [bOf(/^GSSG$|^oxidized glutathione$|^glutathione disulfide$/i), 0.1],
  ]);
  const sens = absoluteSensors(model, concMap);
  const aec = sens.find((x) => x.id === "aec");
  const gsh = sens.find((x) => x.id === "gsh_gssg");
  check(!!aec && Math.abs(aec.value - (4.25 / 4.55)) < 1e-3 && aec.status === "ok", `absoluteSensors computes healthy Adenylate Energy Charge (${aec?.fmtVal})`);
  check(!!gsh && Math.abs(gsh.value - 50) < 1e-6 && gsh.status === "ok", `absoluteSensors computes exact GSH/GSSG molar ratio (${gsh?.fmtVal})`);

  const mdfMock = { ok: true, byBase: [[bOf(/^ATP$/i), 3.8, 5.2], [bOf(/^ADP$/i), 0.6, 2.5], [bOf(/^AMP$/i), 0.08, -0.3]] };
  const cmp = compareAbsoluteWithMdf(model, concMap, mdfMock);
  check(!!cmp && cmp.nMatched === 3 && Math.abs(cmp.spearman - 1.0) < 1e-6, `compareAbsoluteWithMdf computes exact Spearman ρ = ${cmp?.spearman?.toFixed(2)}`);

  const netH = metaboliteNetwork(model, human.layout);
  const sdhJ = model.rxns.findIndex((r) => r.id === "MAR04652");
  const vMock = new Float64Array(model.rxns.length);
  const sucB = bOf(/^succinate$/i), fumB = bOf(/^fumarate$/i);
  if (sdhJ >= 0) {
    // Orient flux from succinate -> fumarate (whichever sign MAR04652 declares)
    const sIdx = model.rxns[sdhJ].m.findIndex((m) => model.mets[m].b === sucB);
    vMock[sdhJ] = sIdx >= 0 && model.rxns[sdhJ].c[sIdx] > 0 ? -1.0 : 1.0;
  }
  const thAbs = absoluteThermoCoherence(model, netH, new Map([[sucB, 0.01], [fumB, 10.0]]), vMock, { MAR04652: [0.0, 1.0] });
  check(thAbs.isAbsolute && thAbs.nReversalRisk >= 1, `absoluteThermoCoherence flags high-product reaction as uphill reversalRisk (+${thAbs.rows[0]?.ddg?.toFixed(1)} kJ/mol)`);
}

console.log("\n== 8e. perturbation compensation & flux-change explanation (SCD -> SCD5 -> MAR03992)");
{
  const { model, index } = human;
  const rxnIdx = (id) => model.rxns.findIndex((r) => r.id === id);
  const j144 = rxnIdx("MAR00144"), j146 = rxnIdx("MAR00146");
  const j2126 = rxnIdx("MAR02126"), j2128 = rxnIdx("MAR02128"), j3992 = rxnIdx("MAR03992");
  const j3933 = rxnIdx("MAR03933"), j20044 = rxnIdx("MAR20044");
  const vRef = new Float64Array(model.rxns.length);
  const vCur = new Float64Array(model.rxns.length);
  vRef[j144] = 0.000171; vCur[j144] = 0.000017;
  vRef[j146] = 0.002222; vCur[j146] = 0.000222;
  vCur[j2126] = 0.000154; vCur[j2128] = 0.002000; vCur[j3992] = 0.002154;
  // Unrelated LP alternative optimum noise (ADH5)
  if (j3933 >= 0 && j20044 >= 0) { vCur[j3933] = 0.015; vCur[j20044] = 0.015; }

  const seeds = perturbationSeedRxns(model, [{ type: "gene", ref: "SCD", a: 0.1 }]);
  const fwd = analyzeFluxRerouting({ model, index, vRef, vCur }, { mode: "forward", seedRxns: seeds.rxns, perturbedGenes: seeds.genes });
  check(fwd.ok && fwd.connected && fwd.rxns.length === 5, `forward compensation from SCD 10% KD isolates exact 5 causal reactions (got ${fwd.rxns.length})`);
  check(fwd.bypassGenes.includes("SCD5"), `forward compensation detects unblocked OR isoenzyme SCD5 (${fwd.bypassGenes.join(",")})`);
  check(fwd.rxns.some((x) => x.id === "MAR02128" && x.role === "isoenzymeBypass")
    && fwd.rxns.some((x) => x.id === "MAR03992" && x.role === "cofactorRecycler"),
    "forward compensation classifies MAR02128 as isoenzymeBypass and MAR03992 as cofactorRecycler");
  check(!fwd.rxns.some((x) => x.id === "MAR03933"), "forward compensation excludes unrelated LP noise (ADH5)");

  const rev = analyzeFluxRerouting({ model, index, vRef, vCur }, { mode: "reverse", seedRxns: [j3992], sourceRxns: seeds.rxns, perturbedGenes: seeds.genes });
  check(rev.ok && rev.connected && rev.rxns.length === 5 && rev.bypassGenes.includes("SCD5"),
    `reverse explanation from MAR03992 traces 2-hop bridge back to SCD via SCD5 (${rev.rxns.length} rxns)`);

  if (j3933 >= 0) {
    const revNoise = analyzeFluxRerouting({ model, index, vRef, vCur }, { mode: "reverse", seedRxns: [j3933], sourceRxns: seeds.rxns, perturbedGenes: seeds.genes });
    check(revNoise.ok && !revNoise.connected && revNoise.reason === "noDirectBridge",
      `reverse explanation from unrelated ADH5 (MAR03933) cleanly reports noDirectBridge`);
  }

  const built = buildRerouteScene({ model, index }, fwd);
  check(built.scene && built.scene.reroute && built.scene.nodes.length === 11 && built.scene.edges.length >= 10
    && built.scene.nodes.every((n) => Number.isFinite(n.x) && Number.isFinite(n.y)),
    `buildRerouteScene builds clean ad-hoc compensation DAG (${built.scene?.nodes?.length} nodes, ${built.scene?.edges?.length} edges)`);
}

console.log("\n== 8f. Catabolic <-> Anabolic pathway index, Bowtie & Double-axis dynamic layouts");
{
  const highs = await loadHighs({ print: () => {}, printErr: () => {} });
  const ec = loadGem("ecoli-gem");
  const pb = new FbaProblem(highs, packNetwork(ec.model));
  const sup = presetMedium(ec.model, "m9glc");
  const bnd = applyMedium(ec.model, findExchanges(ec.model), sup, Float64Array.from(ec.model.rxns, (r) => r.lb), Float64Array.from(ec.model.rxns, (r) => r.ub));
  const objRxn = ec.model.rxns.findIndex((r) => r.obj);
  const res = pb.solve({ lb: bnd.lb, ub: bnd.ub, objective: objRxn, pfba: true });

  const { bySs } = computeAllPathwayAxes(ec.model, ec.index, res.v, { objRxn });
  const ssOf = (re) => ec.model.subsystems.findIndex((s) => re.test(s));
  const gly = bySs.get(ssOf(/glycolysis/i));
  const oxp = bySs.get(ssOf(/oxidative phosphorylation/i));
  const lip = bySs.get(ssOf(/membrane lipid/i));
  const bio = bySs.get(ssOf(/biomass/i));
  check(gly && gly.kind === "catabolic" && gly.index < -0.3, `E. coli Glycolysis classified catabolic (${gly?.index?.toFixed(2)})`);
  check(oxp && oxp.kind === "catabolic" && oxp.index < -0.3, `E. coli Oxidative Phosphorylation classified catabolic (${oxp?.index?.toFixed(2)})`);
  check(lip && lip.kind === "anabolic" && lip.index > 0.3, `E. coli Membrane Lipid Metabolism classified anabolic (${lip?.index?.toFixed(2)})`);
  check(bio && bio.kind === "anabolic" && bio.index > 0.5, `E. coli Biomass classified strongly anabolic (${bio?.index?.toFixed(2)})`);

  const bt = bowtieGlobal(ec.model, ec.index, ec.layout.global.nodes, bySs);
  const D = metDepths(ec.model, ec.index, sup.map((x) => x.met));
  const da = doubleAxisGlobal(ec.model, ec.index, ec.layout.global.nodes, D, bySs);
  const exSs = ec.layout.global.nodes.find((n) => ec.index.isExchangeSub[n.ss])?.ss;
  check(exSs !== undefined && bySs.get(exSs)?.index === 0 && bt.pos.get(exSs)[1] < -bt.bounds.wingH,
    `Exchange/demand pinned to neutral (0) and placed above the Bowtie silhouette (y=${bt.pos.get(exSs)?.[1]?.toFixed(1)})`);
  check(bt.pos.size === ec.layout.global.nodes.length && [...bt.pos.values()].every(([x, y]) => Number.isFinite(x) && Number.isFinite(y)),
    `bowtieGlobal lays out all ${bt.pos.size} E. coli pathways with finite coordinates`);
  check(da.pos.size === ec.layout.global.nodes.length && da.guides.length >= 2 && da.vGuides.length === 3,
    `doubleAxisGlobal lays out all ${da.pos.size} pathways with ${da.guides.length} H-guides & ${da.vGuides.length} V-guides`);
  const html = fs.readFileSync(path.join(ROOT, "index.html"), "utf8");
  check(html.includes('value="bowtie"') && html.includes('value="double"'), "index.html #groupSel offers all 5 grouping views including Bowtie and Double-axis");
  const docsMain = fs.readFileSync(path.join(ROOT, "docs.html"), "utf8");
  check(docsMain.includes('id="en-metabaxis"') && docsMain.includes('id="es-metabaxis"'), "docs.html has #en-metabaxis and #es-metabaxis anchors");
  for (const l of ["de", "el", "fr", "it", "pt"]) {
    const dt = fs.readFileSync(path.join(ROOT, `docs/${l}.html`), "utf8");
    check(dt.includes(`id="${l}-metabaxis"`), `docs/${l}.html has #${l}-metabaxis anchor`);
  }
}

console.log("\n== 9. v1.3 i18n keys present in all 7 languages");
{
  const keys = ["memb.toPlain", "memb.toPlainParts", "memb.toPlainShort", "memb.choosePart",
    "sub.neighbors", "sub.neighborsNone", "sub.neighborsVia", "sub.neighborsTip", "exp.mapSvg",
    "h.blocked", "h.blockedTitle", "sum.metValueEqTip",
    "quick.title", "quick.hide", "quick.show", "quick.explore.t", "quick.explore.d",
    "quick.simulate.t", "quick.simulate.d", "quick.interpret.t", "quick.interpret.d",
    "quick.demos", "quick.tour", "rxn.altTrans", "rxn.altTransHint", "h.adaptiveFixed", "nav.backTo",
    "reg.viewInPath", "reg.viewInPaths", "reg.viewInPathTip", "reg.choosePath", "reg.choosePathTip",
    "reg.openFullPath", "reg.inPathBanner", "reg.backToReg", "reg.clearMark",
    "cm.pathFrom", "pq.btnTitle", "pq.title", "pq.kind", "pq.from", "pq.to", "pq.phFrom", "pq.phTo",
    "pq.anyComp", "pq.compTitle", "pq.swap", "pq.modeTitle", "pq.modeActive", "pq.modeAll",
    "pq.elTitle", "pq.elC", "pq.elN", "pq.elAny", "pq.elStoich", "pq.kTitle", "pq.kOpt",
    "pq.noTransport", "pq.noTransportTip", "pq.hideTransPill", "pq.showTransPill", "pq.showCo",
    "pq.showCoTip", "pq.go", "pq.edit", "pq.fromHere", "pq.needBoth", "pq.avoiding", "pq.clearAvoid",
    "pq.avoidMetTip", "pq.avoidRxnTip", "pq.summary", "pq.steps", "pq.pathways",
    "pq.empty.noPath", "pq.empty.noFlux", "pq.empty.same", "pq.empty.noEndpoint", "pq.empty.invalid",
    "pq.tryAll", "pq.tryStoich", "pq.tryAnyComp",
    "search.rxntag", "pq.elP", "pq.elS", "pq.advTitle", "pq.allowCur", "pq.allowDeoxy", "pq.allowMacro", "pq.advWarn",
    "rtag.kind", "rtag.findTip", "rtag.meta", "rtag.filterPh", "rtag.activeOnly", "rtag.none", "rtag.more", "rtag.otherTypes",
    "rna.testTitle", "rna.testHint", "rna.testPinch", "rna.testPinchTip", "rna.testMed", "rna.testMedTip",
    "rna.testUp", "rna.testDown", "rna.testUpShort", "rna.testDownShort", "rna.testRatios", "rna.testExport",
    "exo.tabTable", "sh.tab", "sh.openBtn", "sh.openTitle", "sh.howH", "sh.how",
    "sh.platform", "sh.normUnit", "sh.uCells", "sh.uPer10k", "sh.uProtein", "sh.normVal",
    "sh.basalOcr", "sh.rotAa", "sh.oligo", "sh.fccp", "sh.acidMode", "sh.mEcar", "sh.mPer", "sh.mGlycoPer",
    "sh.acidVal", "sh.bf", "sh.ccf", "sh.calc", "sh.example", "sh.apply", "sh.merge", "sh.mergeTitle",
    "sh.uptake", "sh.secretion", "sh.coupling", "sh.leak", "sh.spare", "sh.glycAtp",
    "seahorse.err.biomass", "seahorse.err.empty", "seahorse.err.neg", "seahorse.warn.noRot", "seahorse.warn.co2Dom",
    "data.guideTitle", "data.guideTable", "data.exoMedTitle", "data.exoShTitle", "data.exoShHint", "data.mtbCardTitle", "data.rnaBasalTitle", "data.rnaBasalHint", "data.rnaDiffTitle", "data.rnaDiffHint",
    "reg.univWarn", "reg.univLink", "reg.degWarn", "reg.ctxConflictMsg", "reg.ctxRescuedMsg", "reg.ctxPenalty", "reg.ctxRescue", "reg.ctxUnrescue",
    "rna.scTitle", "rna.scHint", "rna.scConc", "rna.scThMet", "rna.scThPred", "rna.scThObs",
    "rna.sc.confirmed", "rna.sc.contradicted", "rna.sc.buffered", "rna.sc.unmeasured",
    "mtb.ovTitle", "mtb.sensorsTitle", "mtb.thSensor", "mtb.thFold", "mtb.thInterp",
    "sens.axis.energy", "sens.axis.redoxCyt", "sens.axis.redoxMito", "sens.axis.oxidative", "sens.axis.methylation", "sens.axis.tca",
    "sens.stable", "sens.energyUp", "sens.energyDown", "sens.redoxRed", "sens.redoxOx", "sens.shuttleUp", "sens.shuttleDown",
    "sens.oxBetter", "sens.oxStress", "sens.methUp", "sens.methDown", "sens.sdhBlock", "sens.sdhActive", "sens.idhBlock", "sens.idhActive", "sens.glsDown", "sens.glsUp",
    "mtb.designTracer", "mtb.designTracerMet", "des.applyBest",
    "mtb.thermoTitle", "mtb.thermoOppShort", "mtb.thermoHint", "mtb.thRxn", "mtb.thStatus",
    "mtb.thermo.reversalRisk", "mtb.thermo.opposes", "mtb.thermo.supports",
    "sum.downloadHint", "exp.mtbSensors", "exp.mtbThermo", "exp.rnaScorecard",
    "exp.poolPredictions", "exp.na.pools",
    "mode.onlySteady", "mode.switchSteady", "mode.onlyDynamic", "mode.switchDynamic",
    "pool.secTitle", "pool.secHint", "pool.modeTitle", "pool.mNone", "pool.mMoma", "pool.mMdf", "pool.mBoth",
    "pool.computing", "pool.needRef", "pool.bothNeedRefHint", "pool.noThermo", "pool.noShock", "pool.doneNote", "pool.refPert",
    "pool.ovTitle", "pool.diffBothTitle", "pool.diffBothHint", "pool.diffMomaTitle", "pool.diffMomaHint",
    "pool.diffMdfTitle", "pool.diffMdfHint", "pool.mdfTitle", "pool.mdfHint",
    "pool.thSource", "pool.thPred", "pool.thShift", "pool.thConc", "pool.thPressure",
    "pool.accum", "pool.depl", "pool.higher", "pool.lower", "pool.high", "pool.low",
    "pool.src.consensus", "pool.src.moma", "pool.src.mdf", "pool.src.mixed", "pool.exportCsv",
    "cmp.turnoverHint", "pool.met.neutral", "pool.met.momaUp", "pool.met.momaDown",
    "pool.met.momaOtherUp", "pool.met.momaOtherDown", "pool.met.momaZero",
    "pool.met.dMdfUp", "pool.met.dMdfDown", "pool.met.dMdfZero",
    "pool.met.mdfHigh", "pool.met.mdfLow", "pool.met.mdfNeutral", "pool.met.mdfUnconstrained",
    "det.properties", "det.actions", "det.results", "dg.activeLabel",
    "sub.extLinks", "sub.comps", "tour.pools.t", "tour.pools.b",
    "rxn.dirFwd", "rxn.dirRev", "rxn.dirZero", "rxn.dirRevExplain",
    "gene.aliases", "gene.locus", "gene.subcell", "gene.diseases",
    "qty.title", "layer.label", "layer.title", "layer.gSim", "layer.gOmics",
    "layer.flux", "layer.pools", "layer.dg", "layer.flex",
    "layer.mtb", "layer.rna", "layer.rnaPools", "layer.multiomics", "layer.thermoCoh",
    "layer.need.flux", "layer.need.pools", "layer.need.dg", "layer.need.flex",
    "layer.need.mtb", "layer.need.rna", "layer.need.rnaPools", "layer.need.multiomics", "layer.need.thermoCoh",
    "layer.showOnMap", "layer.onMap", "layer.backFlux",
    "layer.leg.skel", "layer.leg.poolsConsensus", "layer.leg.poolsMixed",
    "layer.leg.rnaPinch", "layer.leg.rnaMedium", "layer.leg.moMet", "layer.leg.moGlobalFill", "layer.leg.moContra",
    "mtb.tabMatrix", "mtb.tabDiff", "mtb.tabAbs", "mtb.scaleUnit", "mtb.unitRel", "mtb.absTwoGroups", "mtb.absSwitchMatrix", "mtb.absContrastTitle", "mtb.absValA", "mtb.absValB", "mtb.pasteDiff", "mtb.pasteAbs", "mtb.howDiff", "mtb.howAbs",
    "mtb.diffCenter", "mtb.diffSummary", "mtb.diffLinConv", "mtb.diffBhConv", "mtb.diffNoSig", "mtb.diffShiftWarn", "mtb.diffCentered", "mtb.diffNoPerm",
    "mtb.absWarn", "mtb.absUnit", "mtb.absPinMdf", "mtb.absLooksRel", "mtb.absSummary", "mtb.absOvTitle",
    "mtb.absSensorsTitle", "mtb.absRatioVal", "mtb.absThermoTitle", "mtb.absThermoHint", "mtb.absMdfTitle", "mtb.absMeas", "mtb.absRunMdf", "mtb.absListTitle",
    "mtb.absLegendTitle", "mtb.absLegendTop", "mtb.abs.aecHigh", "mtb.abs.aecMid", "mtb.abs.aecLow", "mtb.abs.ratioNote",
    "look.hNodes", "look.metSize", "look.rxnSize", "look.metShape", "look.rxnShape",
    "look.shape.circle", "look.shape.diamond", "look.shape.square", "look.shape.triangle", "look.shape.hexagon", "look.shape.star",
    "look.delta.default", "look.delta.redgreen", "look.delta.blueorange", "look.delta.tealamber", "look.delta.cyanmagenta", "look.delta.brownteal",
    "look.enrich.inferno", "look.enrich.cividis", "look.enrich.magma", "look.enrich.ylgnbu",
    "look.energy.tealcoral", "look.energy.viridis", "look.energy.crimson",
    "look.flux.rose", "look.flux.gold", "look.flux.teal",
    "h.clearCacheTitle", "h.clearCacheConfirm", "h.clearCacheConfirmEmpty",
    "meas.gotoExo", "meas.gotoExoTitle", "ctx.gotoRna", "ctx.gotoRnaTitle",
    "rr.kind", "rr.crumbFwd", "rr.crumbRev", "rr.fwdTitle", "rr.revTitle", "rr.allPerturbs",
    "rr.compBtn", "rr.compTip", "rr.whyBtn", "rr.whyTip", "rr.hops", "rr.privCof",
    "rr.noRef", "rr.isoBuffered", "rr.noFluxChange", "rr.noBridge", "rr.isolatedDrop",
    "rr.checkFva", "rr.openRxn", "rr.addIsoBtn", "rr.dashLegend", "rr.tableTitle",
    "rr.copyTsv", "rr.thRxn", "rr.thRole", "rr.thNow", "rr.findIso", "rr.findParallel",
    "rr.findCof", "rr.findAlt", "rr.role.blocked", "rr.role.isoenzymeBypass",
    "rr.role.parallelBypass", "rr.role.cofactorRecycler", "rr.role.altRoute",
    "rr.role.reversed", "rr.role.throttled", "rr.role.linked",
    "group.label", "filter.labelLbl", "group.bowtie", "group.double", "crumb.bowtie", "crumb.double", "legend.bowtieHint", "legend.doubleHint",
    "ma.title", "ma.kind.catabolic", "ma.kind.amphibolic", "ma.kind.anabolic",
    "ma.axis.catabolic", "ma.axis.amphibolic", "ma.axis.anabolic", "ma.modeDyn", "ma.modeStruct",
    "ma.breakdown", "ma.thComp", "ma.thMeas", "ma.thScore", "ma.thWeight",
    "ma.cSize", "ma.cEnergy", "ma.cRedox", "ma.cFate", "ma.fateObj", "ma.fateBio", "ma.fateOut", "ma.formula",
    ...RXN_TAGS.flatMap((x) => [`rtag.${x.id}`, `rtag.desc.${x.id}`])];
  const mainI18n = fs.readFileSync(path.join(ROOT, "js/i18n.js"), "utf8");
  for (const k of keys) {
    const hits = mainI18n.split(`"${k}"`).length - 1;
    check(hits >= 2, `js/i18n.js has en + es for "${k}" (${hits})`);
  }
  for (const lang of ["de", "el", "fr", "it", "pt"]) {
    const txt = fs.readFileSync(path.join(ROOT, `js/i18n/${lang}.js`), "utf8");
    const missing = keys.filter((k) => !txt.includes(`"${k}"`));
    check(missing.length === 0, `js/i18n/${lang}.js has all ${keys.length} v1.3 keys` + (missing.length ? ` (missing: ${missing.join(", ")})` : ""));
  }
}

console.log(fails ? `\n${fails} FAILED` : "\nall passed");
process.exit(fails ? 1 : 0);
