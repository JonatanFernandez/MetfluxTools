import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";
import { buildAndVerifySession } from "../build_session_helper.mjs";

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const read = (f) => fs.readFileSync(path.join(__dirname, f), "utf8");

const report = await buildAndVerifySession({
  slug: "yeast-gem",
  contextId: "strain:CEN.PK113-7D",
  outSessionPath: path.join(__dirname, "metfluxlive_session_gecko_yeast.json"),
  scenarioA: { name: "S. cerevisiae Verduyn Glucose", mediumId: "verduyn", mediumName: "Verduyn Glucose" },
  scenarioB: { name: "S. cerevisiae YNB Ethanol", mediumId: "ynbEth", mediumName: "YNB Ethanol" },
  omics: {
    protBasalText: read("proteomics_basal.tsv"),
    capsApplied: false,
  },
  layer: "pools",
});

console.log(JSON.stringify(report, null, 2));
