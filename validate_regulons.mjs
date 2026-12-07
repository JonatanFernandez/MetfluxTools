// Structural + end-to-end check of a draft regulons.json against js/core/reginfer.js.
// Usage: node tools/validate_regulons.mjs <draft regulons.json> <slug> [TF names to plant...]
import fs from "node:fs";
import { ulm } from "../js/core/reginfer.js";

const [file, slug, ...probeArgs] = process.argv.slice(2);
const R = JSON.parse(fs.readFileSync(file, "utf8"));
const model = JSON.parse(fs.readFileSync(`data/${slug}/model.json`, "utf8"));
const canon = new Set(model.genes.map((g) => g[1] || g[0]));

let bad = 0;
const fail = (m) => { console.log("  FAIL " + m); bad++; };

// --- structure
if (!Array.isArray(R.genes) || !Array.isArray(R.tfs)) fail("genes/tfs missing");
if (new Set(R.genes).size !== R.genes.length) fail("duplicate gene symbols");
for (let i = 0; i < R.nMet; i++) if (!canon.has(R.genes[i])) fail(`genes[${i}]=${R.genes[i]} < nMet but not in model`);
for (let i = R.nMet; i < R.genes.length; i++) if (canon.has(R.genes[i])) fail(`genes[${i}]=${R.genes[i]} >= nMet but IS in model`);
const names = new Set();
const signedNet = R.meta?.signed !== false;
let minMet = Infinity, signsOk = true;
for (const [tf, flat] of R.tfs) {
  if (names.has(tf)) fail(`duplicate TF ${tf}`);
  names.add(tf);
  if (flat.length % 2) fail(`${tf}: odd flat length`);
  let nm = 0;
  const seen = new Set();
  for (let k = 0; k < flat.length; k += 2) {
    const gi = flat[k], w = flat[k + 1];
    if (!(gi >= 0 && gi < R.genes.length)) fail(`${tf}: index ${gi} out of range`);
    if (seen.has(gi)) fail(`${tf}: target ${R.genes[gi]} twice`);
    seen.add(gi);
    if (signedNet) { if (w !== 1 && w !== -1) signsOk = false; }
    else if (!(Number.isFinite(w) && w > 0)) signsOk = false;
    if (gi < R.nMet) nm++;
  }
  minMet = Math.min(minMet, nm);
}
if (!signsOk) fail(signedNet ? "a weight is not +/-1" : "a weight is not a positive number");
console.log(`network is ${signedNet ? "SIGNED" : "UNSIGNED (weights are confidence, not direction)"}`);
console.log(`structure: ${R.tfs.length} TFs, ${R.genes.length} genes (nMet ${R.nMet}), min metabolic targets ${minMet}`);

// --- identical regulons must all be merged already
const sig = new Map();
for (const [tf, flat] of R.tfs) {
  const k = flat.join(",");
  if (sig.has(k)) fail(`${tf} and ${sig.get(k)} still have identical regulons`);
  sig.set(k, tf);
}
console.log(`no two regulons are identical: ok`);

// --- meta.ohnologs consistency
const oh = R.meta.ohnologs || {};
for (const [name, members] of Object.entries(oh)) {
  if (!names.has(name)) fail(`meta.ohnologs has ${name}, not a shipped TF`);
  if (!Array.isArray(members) || members.length < 2) fail(`meta.ohnologs ${name} must list >=2 members`);
  const joined = members.join("/");
  if (joined.length <= 40 && joined !== name) fail(`meta.ohnologs ${name} != members ${joined}`);
}
console.log(`meta.ohnologs: ${Object.keys(oh).length} merged entries, all consistent`);

// --- end-to-end: plant a signal on one TF's targets and check it ranks first
function planted(tfName) {
  const entry = R.tfs.find(([t]) => t === tfName);
  if (!entry) return `(${tfName} not in file)`;
  const tgt = new Map();
  for (let k = 0; k < entry[1].length; k += 2) tgt.set(R.genes[entry[1][k]], entry[1][k + 1]);
  // background: every metabolic gene at a deterministic pseudo-random small value
  const vals = new Map();
  let s = 12345;
  for (let i = 0; i < R.nMet; i++) {
    s = (s * 1103515245 + 12345) & 0x7fffffff;
    vals.set(R.genes[i], ((s / 0x7fffffff) - 0.5) * 0.4);
  }
  for (const [g, w] of tgt) if (vals.has(g)) vals.set(g, (signedNet ? Math.sign(w) : 1) * 2.0); // TF switched on
  const res = ulm(R, vals, { metabolicOnly: true });
  const rank = res.findIndex((x) => x.tf === tfName);
  const top = res.slice(0, 3).map((x) => `${x.tf} t=${x.score.toFixed(1)}`).join(", ");
  return `rank ${rank + 1}/${res.length} | top: ${top}`;
}
const probes = probeArgs.length ? probeArgs : ["hnf4a", "srebf1", "pparg", "myca/mycb", "hif1aa/hif1ab", "mlxipl"];
for (const t of probes) {
  console.log(`planted ${t.padEnd(14)} -> ${planted(t)}`);
}

// --- null calibration over several seeds: how many TFs reach p<0.05 on pure noise
const fps = [];
for (const seed of [999, 4242, 70707, 123457, 8675309]) {
  let s2 = seed;
  const flat = new Map();
  for (let i = 0; i < R.nMet; i++) { s2 = (s2 * 1103515245 + 12345) & 0x7fffffff; flat.set(R.genes[i], ((s2 / 0x7fffffff) - 0.5) * 2); }
  fps.push(ulm(R, flat, { metabolicOnly: true }).filter((x) => x.p < 0.05).length);
}
const nScored = ulm(R, new Map(R.genes.slice(0, R.nMet).map((g, i) => [g, Math.sin(i)])), { metabolicOnly: true });
console.log(`null runs (5 seeds): ${fps.join(", ")} TFs with p<0.05 of ${nScored.length} scored (expect ~${(0.05 * nScored.length).toFixed(0)})`);
console.log(`universePct of the broadest: ${nScored.slice().sort((a,b)=>b.universePct-a.universePct).slice(0,3).map(x=>`${x.tf} ${(100*x.universePct).toFixed(0)}%`).join(", ")}`);

// --- weights: r must be invariant to a global rescale of w (sxx ~ c^2, sxy ~ c)
if (!signedNet) {
  const scaled = { ...R, tfs: R.tfs.map(([t, f]) => [t, f.map((x, i) => (i % 2 ? x / 3 : x))]) };
  let sp = 111; const v = new Map();
  for (let i = 0; i < R.nMet; i++) { sp = (sp * 1103515245 + 12345) & 0x7fffffff; v.set(R.genes[i], ((sp / 0x7fffffff) - 0.5) * 2); }
  const A = ulm(R, v, { metabolicOnly: true }), B = ulm(scaled, v, { metabolicOnly: true });
  const mb = new Map(B.map((x) => [x.tf, x.r]));
  const worst = Math.max(...A.map((x) => Math.abs(x.r - (mb.get(x.tf) ?? NaN))));
  if (!(worst < 1e-12)) fail(`rescaling w by 1/3 changed r by ${worst}`);
  console.log(`weight scale-invariance: max |dr| on rescaling w by 1/3 = ${worst.toExponential(1)} (ok)`);
  const uniq = new Set(R.tfs.flatMap(([, f]) => f.filter((_, i) => i % 2)));
  console.log(`distinct weights in file: ${[...uniq].sort((a,b)=>a-b).join(", ")}`);
}

console.log(bad ? `\n${bad} FAILURES` : "\nall checks passed");
process.exit(bad ? 1 : 0);
