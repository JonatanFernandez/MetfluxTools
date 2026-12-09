import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";
import { buildAndVerifySession } from "../build_session_helper.mjs";

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const read = (f) => fs.readFileSync(path.join(__dirname, f), "utf8");

const report = await buildAndVerifySession({
  slug: "human-gem",
  contextId: "hpa_tissue:lung",
  outSessionPath: path.join(__dirname, "metfluxlive_session_ccle_keap1.json"),
  scenarioA: { name: "NSCLC KEAP1-WT (RPMI-1640)", mediumId: "rpmi1640", mediumName: "RPMI-1640" },
  scenarioB: { name: "NSCLC KEAP1-mut (RPMI-1640)", mediumId: "rpmi1640", mediumName: "RPMI-1640" },
  omics: {
    protDiffText: read("proteomics_diff.tsv"),
    mtbDiffText: read("metabolomics_diff.tsv"),
    rnaDiffText: read("rnaseq_diff.tsv"),
    capsApplied: false,
  },
  layer: "pools",
});

console.log(JSON.stringify(report, null, 2));
