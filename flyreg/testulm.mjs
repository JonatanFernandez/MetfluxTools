// End-to-end check: run js/core/reginfer.js ulm() on the draft fly regulons with the
// Pe-vs-sucrose log2FC of GSE253624 sorted ISCs/EBs.
//   node tools/flyreg/testulm.mjs <dir with fruitfly_isc_tpm.tsv>
import fs from "node:fs";
import { ulm } from "/home/ouuiea/Projects/MetfluxLive/js/core/reginfer.js";
const dir = process.argv[2];
const reg = JSON.parse(fs.readFileSync("/home/ouuiea/Projects/MetfluxLive/tools/flyreg/regulons_fruitfly_draft.json"));
const rows = fs.readFileSync(`${dir}/fruitfly_isc_tpm.tsv`, "utf8").trim().split("\n").map((l) => l.split("\t"));
const h = rows[0], iS = h.indexOf("esg-Gal4_Sucrose"), iP = h.indexOf("esg-Gal4_Pe");
const fc = new Map();
for (const r of rows.slice(1)) fc.set(r[0], Math.log2((+r[iP] + 1) / (+r[iS] + 1)));
console.log(`red: ${reg.meta.nTFs} TFs, ${reg.meta.nMetGenes} genes metabolicos, signed=${reg.meta.signed}`);
console.log(`log2FC para ${fc.size} genes del GEM\n`);
const res = ulm(reg, fc, { minTargets: 3, metabolicOnly: true });
const byP = [...res].sort((a, b) => a.p - b.p);
byP.forEach((e, i) => { e.q = Math.min(1, (e.p * byP.length) / (i + 1)); });
for (let i = byP.length - 2; i >= 0; i--) byP[i].q = Math.min(byP[i].q, byP[i + 1].q);
const show = (list, title) => {
  console.log(title);
  console.log("  TF".padEnd(16) + "t".padStart(7) + "r".padStart(8) + "q".padStart(10) + "  nObs");
  for (const e of list.slice(0, 10))
    console.log("  " + e.tf.padEnd(14) + e.score.toFixed(2).padStart(7) + e.r.toFixed(3).padStart(8) +
      e.q.toExponential(1).padStart(10) + `  ${e.nObs}`);
  console.log();
};
show(byP, `${res.length} TFs puntuados. Ordenado por p (= por |t|):`);
show([...res].sort((a, b) => Math.abs(b.r) - Math.abs(a.r)), "Ordenado por |r| (tamano del efecto):");
console.log(`q < 0.05: ${byP.filter((e) => e.q < 0.05).length} TFs`);
