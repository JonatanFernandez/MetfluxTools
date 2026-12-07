// CLI for a 2x2 factorial contrast. This is the shape the "prepare the code for CLI" idea takes:
// the statistics live in js/core/ (pure, no DOM) and this file only parses argv and prints.
//
// Usage:
//   node tools/factorial/contrast2x2.mjs <table.tsv> \
//        --a "<name>:<patLow>,<patHigh>" --b "<name>:<patLow>,<patHigh>" \
//        [--alpha 0.05] [--top 12] [--regulons <regulons.json>] [--json out.json]
//
// Example (GSE253624, Cordero lab, a real 2x2):
//   --a "aub-RNAi:ctrl,aubRNAi" --b "infection:Suc,Pe"
import fs from "node:fs";
import { parseWideTable } from "./metcontrast_shim.mjs";
import { splitByFactors, factorialContrast } from "./factorial.mjs";
import { ulm } from "../../js/core/reginfer.js";

const argv = process.argv.slice(2);
const arg = (k, d = null) => { const i = argv.indexOf(k); return i >= 0 ? argv[i + 1] : d; };
const file = argv[0];
if (!file || !arg("--a") || !arg("--b")) {
  console.error("usage: contrast2x2.mjs <table.tsv> --a \"name:lo,hi\" --b \"name:lo,hi\" [--alpha 0.05] [--top 12] [--regulons f.json] [--json out.json]");
  process.exit(2);
}
const spec = (s) => { const [name, lv] = s.split(":"); const levels = lv.split(","); return { name, levels }; };
const alpha = +arg("--alpha", "0.05"), top = +arg("--top", "12");
const minValue = +arg("--min-value", "0"), s0q = +arg("--s0", "0.05");

const table = parseWideTable(fs.readFileSync(file, "utf8"));
const split = splitByFactors(table, { a: spec(arg("--a")), b: spec(arg("--b")) });
const res = factorialContrast(split, { alpha, minValue, s0Quantile: s0q });

const fa = split.factors;
console.log(`table: ${table.rows.length} rows x ${table.samples.length} samples`);
console.log(`design: ${fa.a.name} [${fa.a.levels.join(" | ")}]  x  ${fa.b.name} [${fa.b.levels.join(" | ")}]`);
console.log(`cells (n): ${split.n.join(", ")}   df error = ${res.dfError}   labels usable = ${res.nLabels}   s0 = ${res.s0.toFixed(4)}`);
split.names.forEach((ns, k) => console.log(`   cell ${k} [${["lo,lo","lo,hi","hi,lo","hi,hi"][k]}] n=${ns.length}  ${ns.join(", ")}`));
for (const w of res.warnings) console.log(`   ! ${w}`);
console.log(`\ninteraction SE / main-effect SE = ${res.seRatio.toFixed(3)}  ` +
            `(so an interaction needs ${(res.seRatio ** 2).toFixed(0)}x the effect size of a main effect to reach the same q)`);

for (const key of ["a", "b", "ab"]) {
  const e = res[key];
  console.log(`\n=== ${e.label}  [${key}]`);
  console.log(`    ${e.nSignificant} of ${e.rows.length} at q < ${alpha};  panel median ${e.panelMedian.toFixed(3)} log2`);
  const best = e.rows.slice().sort((x, y) => (x.q - y.q) || (Math.abs(y.log2fc) - Math.abs(x.log2fc))).slice(0, top);
  for (const r of best) {
    console.log(`    ${r.label.padEnd(14)} ${r.log2fc >= 0 ? "+" : ""}${r.log2fc.toFixed(2)} log2   ` +
                `t=${r.t.toFixed(2)}  q=${r.q < 1e-4 ? r.q.toExponential(1) : r.q.toFixed(4)}`);
  }
}

// Each effect is a plain (label -> value) map, which is exactly what ulm() already takes: proof
// that no consumer downstream needs to know a factorial design happened.
const regFile = arg("--regulons");
if (regFile) {
  const R = JSON.parse(fs.readFileSync(regFile, "utf8"));
  console.log(`\n=== TF activity per effect (ULM over ${R.tfs.length} TFs, ${R.meta?.signed === false ? "unsigned" : "signed"})`);
  for (const key of ["a", "b", "ab"]) {
    const vals = new Map(res[key].rows.map((r) => [r.label, r.log2fc]));
    const hits = ulm(R, vals, { metabolicOnly: true }).slice(0, 5);
    console.log(`  ${res[key].label}`);
    for (const h of hits) {
      console.log(`     ${h.tf.padEnd(12)} t=${h.score.toFixed(2)}  q=${h.q.toFixed(3)}  ` +
                  `nObs=${h.nObs}/${h.nTotal}  universe=${(100 * h.universePct).toFixed(0)}%`);
    }
  }
}

const outJson = arg("--json");
if (outJson) {
  fs.writeFileSync(outJson, JSON.stringify({
    design: split.factors, n: split.n, dfError: res.dfError, warnings: res.warnings,
    seRatio: res.seRatio,
    effects: Object.fromEntries(["a", "b", "ab"].map((k) => [k, { label: res[k].label, panelMedian: res[k].panelMedian, nSignificant: res[k].nSignificant, rows: res[k].rows }])),
    cellMeans: res.cellMeans,
  }, null, 1));
  console.log(`\n-> ${outJson}`);
}
