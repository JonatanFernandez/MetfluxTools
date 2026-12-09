import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";
import { buildAndVerifySession } from "../build_session_helper.mjs";

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const read = (f) => fs.readFileSync(path.join(__dirname, f), "utf8");

const report = await buildAndVerifySession({
  slug: "human-gem",
  contextId: "hpa_tissue:kidney",
  outSessionPath: path.join(__dirname, "metfluxlive_session_cptac_ccrcc.json"),
  scenarioA: { name: "Kidney NAT (Plasmax)", mediumId: "plasmax", mediumName: "Plasmax" },
  scenarioB: { name: "ccRCC Tumor (Plasmax)", mediumId: "plasmax", mediumName: "Plasmax" },
  omics: {
    protDiffText: read("proteomics_diff.tsv"),
    phosphoText: read("phosphoproteomics.tsv"),
    mtbDiffText: read("metabolomics_diff.tsv"),
    rnaDiffText: read("rnaseq_diff.tsv"),
    capsApplied: false,
  },
  layer: "pools",
});

console.log(JSON.stringify(report, null, 2));
