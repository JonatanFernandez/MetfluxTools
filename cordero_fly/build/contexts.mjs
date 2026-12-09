// Four user cell-type contexts (one per cell of the 2x2) from the ISC/EB TPM table, built with the SAME
// code path the app uses (js/core/ctxbuild.js + the essential metabolic tasks), so the result is
// byte-identical to "Interpret > Cell type > Build from your RNA-seq".
//   node contexts.mjs <isc_tpm_model_4cells.tsv> <out.json>
import fs from "node:fs";
const R = "/home/ouuiea/Projects/MetfluxLive/";
const { default: loadHighs } = await import(R + "vendor/highs/highs.mjs");
const { parseTasks, TaskRunner } = await import(R + "js/core/tasks.js");
const { ContextBuilder } = await import(R + "js/core/ctxbuild.js");

const IN = process.argv[2], OUT = process.argv[3];
const THR = 1;                      // the app's own default cut-off (index.html #rnaThr value="1")
const FILE = "isc_tpm_model_4cells.tsv";

const CELLS = [
  { col: "ctrl_Suc",    name: "ISC/EB · control · sacarosa 5 %" },
  { col: "ctrl_Pe",     name: "ISC/EB · control · P. entomophila" },
  { col: "aubRNAi_Suc", name: "ISC/EB · aub-RNAi · sacarosa 5 %" },
  { col: "aubRNAi_Pe",  name: "ISC/EB · aub-RNAi · P. entomophila" },
];

const model = JSON.parse(fs.readFileSync(R + "data/fruitfly-gem/model.json", "utf8"));
const tasksText = fs.readFileSync(R + "data/tasks/metabolicTasks_Essential.txt", "utf8");
const highs = await loadHighs({ print: () => {}, printErr: () => {} });
const tr = new TaskRunner(highs, model, parseTasks(tasksText));
const cb = new ContextBuilder(tr, model);
const tasks = tr.tasks.filter((t) => !t.shouldFail && !t.bad);
console.error(`model ${model.genes.length} genes, ${model.rxns.length} reactions; ${tasks.length} essential tasks`);

const lines = fs.readFileSync(IN, "utf8").trim().split("\n");
const head = lines[0].split("\t");
const body = lines.slice(1).map((l) => l.split("\t"));
const gi = new Map(model.genes.map((g, i) => [g[1], i]));

const out = [];
for (const cell of CELLS) {
  const k = head.indexOf(cell.col);
  if (k < 0) throw new Error("no column " + cell.col);
  const level = new Map();
  for (const r of body) { const v = +r[k]; if (gi.has(r[0]) && Number.isFinite(v)) level.set(r[0], v); }
  const t0 = Date.now();
  const res = cb.build(level, THR, tasks, () => {});
  const b = new Uint8Array(Math.ceil(model.genes.length / 8));
  for (const g of res.off) { const i = gi.get(g); if (i !== undefined) b[i >> 3] |= 1 << (i & 7); }
  const ctx = {
    id: "user:cordero-" + cell.col.toLowerCase().replace(/_/g, "-"),
    name: cell.name, group: "user", src: "user",
    info: { file: FILE, column: cell.col, matched: level.size, thr: THR, log: false,
            created: new Date().toISOString() },
    off: Buffer.from(b).toString("base64"),
    nOff0: res.nOff0,
    rescued: res.rescued.map(([g, task]) => [gi.get(g), task]).filter(([i]) => i !== undefined),
    nBlocked: res.nBlocked,
    failed: res.failed,
    pairs: [],
  };
  out.push(ctx);
  const below = [...level.values()].filter((x) => x < THR).length;
  console.error(`${cell.col.padEnd(13)} matched ${level.size}  <${THR} TPM ${below}  `
    + `off ${res.off.size} (raw ${res.nOff0})  rescued ${res.rescued.length}  blocked ${res.nBlocked}  `
    + `tasks failed ${res.failed.length}  ${((Date.now() - t0) / 1000).toFixed(1)} s`);
}
fs.writeFileSync(OUT, JSON.stringify(out, null, 1));
console.error("wrote", OUT);
