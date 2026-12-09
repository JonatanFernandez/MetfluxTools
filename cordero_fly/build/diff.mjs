// TPM (8 samples, 2x2) -> differential RNA tables in the app's own format.
// Statistics from js/core/metcontrast.js (studentTP, fdr): the same code the app runs.
//   node diff2.mjs <tpm.tsv> <outdir> [--s0q 0.5] [--minTpm 1] [--grid]
import fs from "node:fs";
const R = "/home/ouuiea/Projects/MetfluxLive/";
const { studentTP, fdr } = await import(R + "js/core/metcontrast.js");

const IN = process.argv[2], OUT = process.argv[3];
const arg = (k, d) => { const i = process.argv.indexOf(k); return i > 0 ? +process.argv[i + 1] : d; };
const S0Q = arg("--s0q", 0.5);          // quantile of the SE distribution used as the s0 offset
const MINTPM = arg("--minTpm", 1);      // a gene must reach this in at least one cell of the 2x2
const GRID = process.argv.includes("--grid");
const PC = 1;                           // pseudocount in TPM (the app's own detection cut-off)

const lines = fs.readFileSync(IN, "utf8").trim().split("\n");
const head = lines[0].split("\t").slice(1);
const all = lines.slice(1).map((l) => { const c = l.split("\t"); return { gene: c[0], x: c.slice(1).map(Number) }; });

const CELL = [[0, 1], [2, 3], [4, 5], [6, 7]];     // [a0b0, a0b1, a1b0, a1b1], index = 2*A + B
const lg = (v) => Math.log2(v + PC);
for (const r of all) {
  r.cell = CELL.map((idx) => idx.reduce((s, i) => s + r.x[i], 0) / idx.length);     // linear TPM per cell
  r.m = CELL.map((idx) => idx.reduce((s, i) => s + lg(r.x[i]), 0) / idx.length);    // log2 mean per cell
  let ss = 0;
  for (const idx of CELL) {
    const mu = idx.reduce((s, i) => s + lg(r.x[i]), 0) / idx.length;
    for (const i of idx) ss += (lg(r.x[i]) - mu) ** 2;
  }
  r.mse = ss / 4;                                   // pooled within-cell variance, df = 8 - 4 = 4
}
const rows = all.filter((r) => Math.max(...r.cell) >= MINTPM);
console.error(`${all.length} genes -> ${rows.length} expressed (max cell mean >= ${MINTPM} TPM)`);

const quant = (a, p) => { const s = [...a].sort((x, y) => x - y); return s[Math.min(s.length - 1, Math.floor(p * s.length))]; };

const COEF = {
  A:  { c: [-0.5, -0.5, +0.5, +0.5], df: 4, file: "rna_effect_A_aubRNAi.tsv" },
  B:  { c: [-0.5, +0.5, -0.5, +0.5], df: 4, file: "rna_effect_B_infection.tsv" },
  AB: { c: [+1, -1, -1, +1],          df: 4, file: "rna_effect_AxB_interaction.tsv" },
};

/** One effect: estimate, SE, s0-moderated t, BH q. */
function effect(c, s0q) {
  const sc = c.reduce((s, x) => s + (x * x) / 2, 0);
  const est = rows.map((r) => c.reduce((s, x, k) => s + x * r.m[k], 0));
  const se = rows.map((r) => Math.sqrt(r.mse * sc));
  const s0 = quant(se, s0q);
  const recs = est.map((e, i) => ({ p: studentTP(se[i] + s0 > 0 ? e / (se[i] + s0) : 0, 4) }));
  fdr(recs);
  return { est, se, s0, t: est.map((e, i) => e / (se[i] + s0)), q: recs.map((r) => r.q), sc };
}

/** The pairwise contrast the session puts on screen: control flies, Pe vs sucrose (df = 2). */
function pairwise(s0q) {
  const est = [], se = [];
  for (const r of rows) {
    const a = [0, 1].map((i) => lg(r.x[i])), b = [2, 3].map((i) => lg(r.x[i]));
    const ma = (a[0] + a[1]) / 2, mb = (b[0] + b[1]) / 2;
    const sp = (((a[0] - ma) ** 2 + (a[1] - ma) ** 2) + ((b[0] - mb) ** 2 + (b[1] - mb) ** 2)) / 2;
    est.push(mb - ma);
    se.push(Math.sqrt(sp));
  }
  const s0 = quant(se, s0q);
  const recs = est.map((e, i) => ({ p: studentTP(e / (se[i] + s0), 2) }));
  fdr(recs);
  return { est, se, s0, t: est.map((e, i) => e / (se[i] + s0)), q: recs.map((r) => r.q) };
}

function report(name, r) {
  const ord = r.q.map((q, i) => i).sort((a, b) => r.q[a] - r.q[b]);
  const n5 = r.q.filter((q) => q < 0.05).length;
  const med = ord.slice(0, 30).map((i) => Math.abs(r.est[i])).sort((a, b) => a - b)[14];
  console.error(`  ${name.padEnd(10)} s0=${r.s0.toFixed(4)}  q<0.05 ${String(n5).padStart(5)}  `
    + `median|log2FC| of top30 ${med.toFixed(2)}  top: `
    + ord.slice(0, 5).map((i) => `${rows[i].gene}(${r.est[i].toFixed(2)})`).join(" "));
  return { n5, med };
}

if (GRID) {
  for (const s0q of [0, 0.1, 0.25, 0.5, 0.75, 0.9]) {
    console.error(`s0 quantile ${s0q}`);
    report("pairwise", pairwise(s0q));
    for (const [k, v] of Object.entries(COEF)) report(k, effect(v.c, s0q));
  }
  process.exit(0);
}

fs.mkdirSync(OUT, { recursive: true });
function write(file, r, withStat) {
  const out = [withStat ? "gene\tlog2FC\tstat\tpadj" : "gene\tlog2FC\tpadj"];
  rows.forEach((x, i) => out.push(withStat
    ? `${x.gene}\t${r.est[i].toFixed(4)}\t${r.t[i].toFixed(3)}\t${r.q[i].toExponential(3)}`
    : `${x.gene}\t${r.est[i].toFixed(4)}\t${r.q[i].toExponential(3)}`));
  fs.writeFileSync(OUT + "/" + file, out.join("\n") + "\n");
  console.error(`wrote ${file}`);
}
const pw = pairwise(S0Q);
report("pairwise", pw); write("rna_control_Pe_vs_sucrose.tsv", pw, false);
const stats = { nGenesAll: all.length, nGenesExpressed: rows.length, minTpm: MINTPM, s0Quantile: S0Q,
  pseudocount: PC, samples: head, pairwise: { s0: pw.s0, df: 2, nQ05: pw.q.filter((q) => q < 0.05).length } };
for (const [k, v] of Object.entries(COEF)) {
  const r = effect(v.c, S0Q);
  report(k, r); write(v.file, r, true);
  stats[k] = { s0: r.s0, df: 4, sumC2: v.c.reduce((s, x) => s + x * x, 0), seScale: Math.sqrt(r.sc),
    nQ05: r.q.filter((q) => q < 0.05).length };
}
fs.writeFileSync(OUT + "/diff_stats.json", JSON.stringify(stats, null, 1));
