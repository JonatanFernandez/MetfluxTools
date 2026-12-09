// Structural validation of an importable session: every id must resolve on the real model, and
// js/core/session.js must be able to summarise it (that is what the import modal does).
import fs from "node:fs";
const R = "/home/ouuiea/Projects/MetfluxLive/";
const { readEditsFile } = await import(R + "js/core/edits.js");
const { summarizeSessionState, diffMediumComponents } = await import(R + "js/core/session.js");
const { presetMedium, MEDIA } = await import(R + "js/core/medium.js");
const { offGenes, blockedReactions } = await import(R + "js/core/contexts.js");
const { OBJECTIVES } = await import(R + "js/core/objectives.js");
const { parseRnaDiffTable } = await import(R + "js/core/reginfer.js");
globalThis.atob ??= (s) => Buffer.from(s, "base64").toString("binary");
globalThis.localStorage ??= { getItem: () => null, setItem: () => {}, removeItem: () => {} };

let bad = 0;
const ok = (c, m) => { console.log((c ? "ok   " : "FAIL ") + m); if (!c) bad++; };

for (const file of process.argv.slice(2)) {
  console.log("\n=== " + file.split("/").pop());
  const o = JSON.parse(fs.readFileSync(file, "utf8"));
  ok(o.format === "metfluxlive-session" && o.version === 1, `format ${o.format} v${o.version}`);
  const model = JSON.parse(fs.readFileSync(R + `data/${o.model.slug}/model.json`, "utf8"));
  ok(o.model.id === model.meta.id && o.model.version === model.meta.version,
    `model ${o.model.id} ${o.model.version} matches the bundled ${model.meta.id} ${model.meta.version}`);
  ok(readEditsFile(o.model_edits).ops.length === 0, "model_edits parses, 0 operations");

  const metIds = new Set(model.mets.map((m) => m.id));
  const rxnIds = new Set(model.rxns.filter((r) => !r.removed).map((r) => r.id));
  const geneSyms = new Set(model.genes.map((g) => g[1]));
  const all = [["settings", o.settings], ...o.scenarios.map((s, i) => [`scenario ${i + 1}`, s.settings])];
  for (const [tag, s] of all) {
    const missMet = s.medium.components.filter((c) => !metIds.has(c.met));
    ok(missMet.length === 0, `${tag}: ${s.medium.components.length} medium components all resolve`);
    ok(MEDIA.some((m) => m.id === s.medium.id), `${tag}: medium preset "${s.medium.id}" exists`);
    const pre = presetMedium(model, s.medium.id);
    const d = diffMediumComponents(
      s.medium.components.map((c) => ({ ...c, met: c.met })),
      pre.map((it) => ({ ...it, met: model.mets[it.met].id })));
    ok(!d.changed, `${tag}: medium is the unmodified "${s.medium.id}" preset (added ${d.added.length}, removed ${d.removed.length}, modified ${d.modified.length})`);
    ok(rxnIds.has(s.objective.reaction), `${tag}: objective ${s.objective.reaction} exists and is not removed`);
    ok(OBJECTIVES.some((x) => x.rxn === s.objective.reaction), `${tag}: objective is in the built-in list`);
    const c = s.context.user;
    ok(!!c && c.id === s.context.id, `${tag}: carries its own cell type (${c?.name})`);
    const offs = offGenes(c, model.genes);
    ok(offs.size > 0 && [...offs].every((g) => geneSyms.has(g)),
      `${tag}: ${offs.size} genes off, every symbol known to the model`);
    const blk = blockedReactions(model, offs, { complexes: true });
    ok((blk.size ?? blk.length) > 0, `${tag}: ${blk.size ?? blk.length} reactions blocked`);
    ok(c.failed.length === 0, `${tag}: 0 essential metabolic tasks fail`);
    ok(c.rescued.every(([i]) => i >= 0 && i < model.genes.length), `${tag}: ${c.rescued.length} rescued gene indices in range`);
    ok(["complex", "block", "penalty"].includes(s.context.mode), `${tag}: context mode "${s.context.mode}"`);
    ok(s.measured.set === "none" && s.measured.items.length === 0, `${tag}: no measured exchange fluxes`);
    ok(s.perturbations.length === 0 && s.events.length === 0, `${tag}: no perturbations, no events`);
  }
  const names = o.scenarios.map((s) => s.name);
  ok(new Set(names).size === names.length, `${names.length} scenario names, all distinct`);
  ok(names.includes(o.compare_with), `compare_with "${o.compare_with}" is one of them`);
  ok(new Set(all.map(([, s]) => s.context.id)).size === 4, "4 distinct cell types across the file");
  const rna = o.settings.omics.rna;
  const p = parseRnaDiffTable(rna.table);
  ok(p.map.size > 1500 && p.warnings.length === 0,
    `RNA table: ${p.map.size} genes parsed, ${p.warnings.length} warnings (>1500 avoids the "DEG list" heuristic)`);
  ok(o.scenarios.every((s) => s.settings.omics.rna === null), "scenarios carry no copy of the RNA table");
  const sum = summarizeSessionState({ model, baseModel: model, slug: o.model.slug,
    modelLabel: o.model.id, captured: o.settings, defaults: {}, edits: [], scenarios: o.scenarios,
    compareWith: o.compare_with, omicsLive: {}, meta: null });
  ok(!!sum, `session.js summarises it (${Object.keys(sum).length} sections)`);
}
console.log(bad ? `\n${bad} FAILED` : "\nall checks passed");
process.exit(bad ? 1 : 0);
