import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";
import { buildAndVerifySession } from "../build_session_helper.mjs";

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const read = (f) => fs.readFileSync(path.join(__dirname, f), "utf8");

const report = await buildAndVerifySession({
  slug: "ecoli-gem",
  contextId: "strain:BW25113",
  outSessionPath: path.join(__dirname, "metfluxlive_session_schmidt2016_acetate.json"),
  scenarioA: { name: "E. coli M9 Glucose", mediumId: "m9glc", mediumName: "M9 Glucose" },
  scenarioB: { name: "E. coli M9 Acetate", mediumId: "m9ace", mediumName: "M9 Acetate" },
  omics: {
    protDiffText: read("proteomics_diff.tsv"),
    protBasalText: read("proteomics_basal_glc.tsv"),
    capsApplied: false,
  },
  layer: "pools",
});

console.log(JSON.stringify(report, null, 2));
