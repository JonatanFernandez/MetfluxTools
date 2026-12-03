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
import { regulonRoutes } from "../js/core/reginfer.js";
import { Canvas2Svg } from "../js/export/mapsvg.js";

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

console.log("\n== 6. v1.3 i18n keys present in all 7 languages");
{
  const keys = ["memb.toPlain", "memb.toPlainParts", "memb.toPlainShort", "memb.choosePart",
    "sub.neighbors", "sub.neighborsNone", "sub.neighborsVia", "sub.neighborsTip", "exp.mapSvg",
    "h.blocked", "h.blockedTitle", "sum.metValueEqTip",
    "quick.title", "quick.hide", "quick.show", "quick.explore.t", "quick.explore.d",
    "quick.simulate.t", "quick.simulate.d", "quick.interpret.t", "quick.interpret.d",
    "quick.demos", "quick.tour", "rxn.altTrans", "rxn.altTransHint", "h.adaptiveFixed"];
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
