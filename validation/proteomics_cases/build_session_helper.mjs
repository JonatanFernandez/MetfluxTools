// Shared pure-MetfluxLive session builder and verifier for the 5 proteomics case studies.
// Generates exact `metfluxlive-session` v1 JSON files that import cleanly in the browser UI,
// and runs MetfluxLive's own core modules (HiGHS pFBA, proteomics, phosphoproteomics,
// metabolomics, RNA-seq, pool prediction, session summary) to verify coverage & results.

import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";
import loadHighs from "../../../vendor/highs/highs.mjs";
import { ModelIndex } from "../../../js/modelindex.js";
import { packNetwork, FbaProblem } from "../../../js/core/fba.js";
import { findExchanges, presetMedium, applyMedium } from "../../../js/core/medium.js";
import {
  parseProteomicsTable,
  projectProteomicsToReactions,
  buildProteomicsFluxCaps,
  compareRnaAndProteomics,
  annotatePhosphosites,
  classifyBottlenecksMultiLayer,
} from "../../../js/core/proteomics.js";
import {
  parseDiffMetTable,
  parseAbsoluteMetTable,
  metaboliteNetwork,
  bottlenecks,
} from "../../../js/core/metcontrast.js";
import { buildMetIndex, resolveMetabolite } from "../../../js/core/metnames.js";
import { parseRnaDiffTable } from "../../../js/core/reginfer.js";
import { packPoolMeta, runPoolPrediction } from "../../../js/core/poolpredict.js";
import { summarizeSessionState } from "../../../js/core/session.js";

const __dirname = path.dirname(fileURLToPath(import.meta.url));
export const ROOT = path.resolve(__dirname, "../../..");

let _highsPromise = null;
export function getHighs() {
  if (!_highsPromise) _highsPromise = loadHighs({ print: () => {}, printErr: () => {} });
  return _highsPromise;
}

export function loadGemBundle(slug) {
  const dir = path.join(ROOT, "data", slug);
  const model = JSON.parse(fs.readFileSync(path.join(dir, "model.json"), "utf8"));
  const layout = JSON.parse(fs.readFileSync(path.join(dir, "layout.json"), "utf8"));
  const geneInfo = fs.existsSync(path.join(dir, "gene_info.json"))
    ? JSON.parse(fs.readFileSync(path.join(dir, "gene_info.json"), "utf8"))
    : null;
  const thermo = fs.existsSync(path.join(dir, "thermo.json"))
    ? JSON.parse(fs.readFileSync(path.join(dir, "thermo.json"), "utf8"))
    : null;
  const index = new ModelIndex(model, layout);
  return { model, layout, geneInfo, thermo, index };
}

function suppliesToSessionComponents(model, supplies) {
  return supplies.map((it) => ({
    met: model.mets[it.met].id,
    conc: it.conc,
    conc0: it.conc0 ?? it.conc,
    vmax: it.vmax,
    km: it.km,
    unlimited: !!it.unlimited,
    hold: !!it.hold,
    label: null,
    fraction: it.fraction ?? 1,
  }));
}

function buildSettings({
  model,
  mediumId,
  mediumName,
  supplies,
  objectiveRxnId,
  contextId = null,
  contextMode = "complex",
  omics = null,
  layer = "flux",
  poolMode = "both",
}) {
  return {
    mode: "steady",
    medium: {
      id: mediumId,
      name: mediumName || mediumId,
      saved: null,
      components: suppliesToSessionComponents(model, supplies),
    },
    measured: {
      set: "none",
      tol: 0.25,
      ngam: 0,
      trace: false,
      userName: null,
      edited: false,
      items: [],
    },
    context: {
      id: contextId,
      mode: contextMode,
      rescued: [],
    },
    perturbations: [],
    objective: {
      reaction: objectiveRxnId,
      maximize: true,
      parsimonious: true,
      secondary: null,
    },
    pools: { mode: poolMode },
    dynamic: { hours: 24, biomass: 0.5, pool: 0.5 },
    omics: omics || { exo: null, mtb: null, rna: null, prot: null, mapping: {} },
    events: [],
    view: {
      grouping: "cell",
      filter: "all",
      quantity: "carbon",
      layer,
      inactive: true,
      blocked: true,
      particles: true,
      adaptive: false,
      cbEl: "C",
      cofTab: "ATP",
    },
  };
}

/**
 * Build, verify with HiGHS & MetfluxLive core modules, and write a `metfluxlive-session` v1 JSON.
 */
export async function buildAndVerifySession(spec) {
  const {
    slug,
    outSessionPath,
    scenarioA, // { name, mediumId, mediumName, modifySupplies?(supplies, model) }
    scenarioB, // { name, mediumId, mediumName, modifySupplies?(supplies, model) }
    objectiveRxnId: forcedObjId = null,
    contextId = null,
    contextMode = "complex",
    omics = {}, // { protDiffText, protBasalText, phosphoText, mtbDiffText, mtbAbsText, mtbAbsUnit, rnaDiffText, capsApplied }
    layer = "pools",
  } = spec;

  const { model, layout, geneInfo, thermo, index } = loadGemBundle(slug);
  const highs = await getHighs();
  const net = packNetwork(model);
  const pb = new FbaProblem(highs, net);
  const exchanges = findExchanges(model);
  const baseLb = Float64Array.from(model.rxns, (r) => r.lb);
  const baseUb = Float64Array.from(model.rxns, (r) => r.ub);

  const objIdx = forcedObjId
    ? model.rxns.findIndex((r) => r.id === forcedObjId)
    : model.rxns.findIndex((r) => r.obj);
  if (objIdx < 0) throw new Error(`Objective reaction not found for ${slug}`);
  const objRxnId = model.rxns[objIdx].id;

  // Build supplies for A and B
  const supA = presetMedium(model, scenarioA.mediumId);
  if (scenarioA.modifySupplies) scenarioA.modifySupplies(supA, model);
  const supB = presetMedium(model, scenarioB.mediumId);
  if (scenarioB.modifySupplies) scenarioB.modifySupplies(supB, model);

  // Solve pFBA for A and B
  const bndA = applyMedium(model, exchanges, supA, baseLb, baseUb);
  const resA = pb.solve({ lb: bndA.lb, ub: bndA.ub, objective: objIdx, pfba: true });
  if (resA.status !== "optimal") throw new Error(`Scenario A (${scenarioA.name}) infeasible: ${resA.status}`);

  const bndB = applyMedium(model, exchanges, supB, baseLb, baseUb);
  const resB = pb.solve({ lb: bndB.lb, ub: bndB.ub, objective: objIdx, pfba: true });
  if (resB.status !== "optimal") throw new Error(`Scenario B (${scenarioB.name}) infeasible: ${resB.status}`);

  const report = {
    slug,
    modelId: model.meta?.id || slug,
    modelVersion: model.meta?.version || "",
    objectiveRxnId: objRxnId,
    scenarioA: { name: scenarioA.name, mediumId: scenarioA.mediumId, status: resA.status, objective: resA.objective },
    scenarioB: { name: scenarioB.name, mediumId: scenarioB.mediumId, status: resB.status, objective: resB.objective },
    proteomics: null,
    phospho: null,
    metabolomics: null,
    rna: null,
    rnaVsProt: null,
    pools: null,
    bottlenecks: null,
    protCappedObjective: null,
  };

  // Run MetfluxLive proteomics
  let protDiffParsed = null, protDiffProj = null, protCaps = null;
  if (omics.protDiffText) {
    protDiffParsed = parseProteomicsTable(omics.protDiffText, model, geneInfo, { mode: "diff" });
    protDiffProj = projectProteomicsToReactions(model, protDiffParsed);
    protCaps = buildProteomicsFluxCaps(model, protDiffProj, resA.v);
    report.proteomics = {
      nRows: protDiffParsed.nRows,
      matchedGenes: protDiffParsed.matchedGenes.size,
      unmapped: protDiffParsed.unmapped.length,
      projectedRxns: protDiffProj.byRxn?.size || 0,
      cappedRxns: protCaps.nCapped || 0,
      totalDownRxns: protCaps.nTotalDown || 0,
    };
    // Test pFBA with proteomics flux caps applied on B
    if (protCaps.caps?.size) {
      const lbC = Float64Array.from(bndB.lb), ubC = Float64Array.from(bndB.ub);
      for (const [j, activity] of protCaps.caps.entries()) {
        const cap = Math.abs(resA.v[j] || 0) * activity;
        if (resA.v[j] > 1e-9 && cap < ubC[j]) ubC[j] = Math.max(lbC[j], cap);
        else if (resA.v[j] < -1e-9 && -cap > lbC[j]) lbC[j] = Math.min(ubC[j], -cap);
      }
      const resCap = pb.solve({ lb: lbC, ub: ubC, objective: objIdx, pfba: true });
      report.protCappedObjective = { status: resCap.status, objective: resCap.objective };
    }
  }

  // Run MetfluxLive phosphoproteomics
  let phosphoAnn = null;
  if (omics.phosphoText) {
    const pParsed = parseProteomicsTable(omics.phosphoText, model, geneInfo, { mode: "phospho" });
    phosphoAnn = annotatePhosphosites(pParsed, model, { slug });
    report.phospho = {
      nRows: pParsed.nRows,
      matchedGenes: pParsed.matchedGenes.size,
      annotatedSites: phosphoAnn.annotated?.length || 0,
      signedHits: (phosphoAnn.annotated || []).filter((x) => x.regSign).map((x) => ({
        gene: x.gene, site: x.site, log2fc: +x.log2fc.toFixed(2), regSign: x.regSign, effect: x.effect, kinase: x.kinase, note: x.note,
      })),
    };
  }

  // Run MetfluxLive metabolomics
  let mtbResult = null;
  const metIdx = buildMetIndex(model);
  const mtbSessionObj = (() => {
    if (omics.mtbDiffText) {
      const parsed = parseDiffMetTable(omics.mtbDiffText);
      const fcByBase = new Map(), qByBase = new Map();
      let mappedCount = 0, unresCount = 0;
      for (const row of parsed.rows) {
        const hit = resolveMetabolite(row.label, metIdx);
        if (hit && hit.base !== undefined && hit.base >= 0) {
          mappedCount++;
          if (!fcByBase.has(hit.base)) {
            fcByBase.set(hit.base, row.log2fc);
            if (Number.isFinite(row.q)) qByBase.set(hit.base, row.q);
          }
        } else unresCount++;
      }
      const mNet = metaboliteNetwork(model, layout);
      const hasSig = [...qByBase.values()].some((q) => q < 0.05);
      const steps = bottlenecks(mNet, fcByBase, qByBase, { thermo: thermo?.rxns || null, flux: resB.v, minSupport: hasSig ? 1 : 0 });
      mtbResult = { mode: "diff", parsed, fcByBase, qByBase, steps };
      report.metabolomics = {
        mode: "diff",
        nRows: parsed.rows.length,
        mapped: mappedCount,
        uniqueBases: fcByBase.size,
        unresolved: unresCount,
        steps: steps?.length || 0,
        topSteps: (steps || []).slice(0, 8).map((s) => ({
          rxnId: model.rxns[s.rxn]?.id,
          name: model.rxns[s.rxn]?.n,
          score: +s.score.toFixed(2),
          dir: s.direction,
        })),
      };
      return {
        table: omics.mtbDiffText,
        mode: "diff",
        patternA: "",
        patternB: "",
        matrixUnit: "rel",
        matrixPinMdf: true,
        absUnit: "mM",
        diffCenter: false,
        absPinMdf: true,
        overlay: true,
      };
    }
    if (omics.mtbAbsText) {
      const unit = omics.mtbAbsUnit || "mM";
      const parsed = parseAbsoluteMetTable(omics.mtbAbsText, unit);
      let mappedCount = 0, unresCount = 0;
      for (const row of parsed.rows) {
        const hit = resolveMetabolite(row.label, metIdx);
        if (hit && hit.base !== undefined && hit.base >= 0) mappedCount++;
        else unresCount++;
      }
      mtbResult = { mode: "abs", parsed };
      report.metabolomics = {
        mode: "abs",
        unit,
        nRows: parsed.rows.length,
        mapped: mappedCount,
        unresolved: unresCount,
      };
      return {
        table: omics.mtbAbsText,
        mode: "abs",
        patternA: "",
        patternB: "",
        matrixUnit: "rel",
        matrixPinMdf: true,
        absUnit: unit,
        diffCenter: false,
        absPinMdf: true,
        overlay: true,
      };
    }
    return null;
  })();

  // Run MetfluxLive RNA-seq
  let rnaParsed = null;
  if (omics.rnaDiffText) {
    rnaParsed = parseRnaDiffTable(omics.rnaDiffText);
    report.rna = { nGenes: rnaParsed.map.size };
    if (protDiffParsed) {
      const cmp = compareRnaAndProteomics(rnaParsed.map, protDiffParsed.byGene);
      report.rnaVsProt = {
        nBoth: cmp.nBoth ?? cmp.n ?? 0,
        pearsonR: cmp.r !== undefined ? +cmp.r.toFixed(4) : null,
        nDiscordant: cmp.discordant?.length || 0,
        topDiscordant: (cmp.discordant || []).slice(0, 8).map((x) => ({
          gene: x.gene, rnaFc: +x.rnaFc.toFixed(2), protFc: +x.protFc.toFixed(2), kind: x.kind,
        })),
      };
    }
  }

  // Run Pool Predictions (MOMA-slack + MDF)
  const meta = packPoolMeta(model, index.currency);
  const pools = runPoolPrediction(highs, net, {
    mode: "both",
    meta,
    v: resB.v,
    vRef: resA.v,
    lbB: bndB.lb,
    ubB: bndB.ub,
    thermo: thermo?.rxns || null,
  });
  report.pools = {
    ms: Math.round(pools.ms || 0),
    momaRows: pools.moma?.rows?.length || 0,
    mdfBstar: pools.mdf?.Bstar ?? null,
    combinedRows: pools.combined?.length || 0,
  };

  // Multi-layer bottleneck classification when metabolomics steps exist
  if (mtbResult?.steps?.length && (protDiffParsed || phosphoAnn || rnaParsed)) {
    const ml = classifyBottlenecksMultiLayer(model, mtbResult.steps, {
      protByGene: protDiffParsed?.byGene || null,
      phosphoByRxn: phosphoAnn?.byRxn || null,
      rnaByGene: rnaParsed?.map || null,
    });
    const counts = {};
    for (const row of ml || []) {
      const k = row.verdict || row.kind || row.class || "unknown";
      counts[k] = (counts[k] || 0) + 1;
    }
    report.bottlenecks = { total: ml?.length || 0, byClass: counts };
  }

  // Build exact metfluxlive-session JSON
  const protSessionObj = (omics.protDiffText || omics.protBasalText || omics.phosphoText)
    ? {
        mode: omics.protDiffText ? "diff" : omics.phosphoText ? "phospho" : "basal",
        diffTable: omics.protDiffText || "",
        basalTable: omics.protBasalText || "",
        phosphoTable: omics.phosphoText || "",
        capsApplied: !!omics.capsApplied,
      }
    : null;

  const rnaSessionObj = omics.rnaDiffText
    ? {
        table: omics.rnaDiffText,
        fluxMethod: "compare",
        condA: scenarioA.name,
        condB: scenarioB.name,
        overlay: false,
        markedTf: null,
      }
    : null;

  const settingsA = buildSettings({
    model,
    mediumId: scenarioA.mediumId,
    mediumName: scenarioA.mediumName || scenarioA.name,
    supplies: supA,
    objectiveRxnId: objRxnId,
    contextId,
    contextMode,
    layer: "flux",
  });

  const settingsB = buildSettings({
    model,
    mediumId: scenarioB.mediumId,
    mediumName: scenarioB.mediumName || scenarioB.name,
    supplies: supB,
    objectiveRxnId: objRxnId,
    contextId,
    contextMode,
    omics: {
      exo: null,
      mtb: mtbSessionObj,
      rna: rnaSessionObj,
      prot: protSessionObj,
      mapping: {},
    },
    layer,
  });

  const now = new Date().toISOString();
  const sessionObj = {
    format: "metfluxlive-session",
    version: 1,
    app: "MetfluxLive",
    created: now,
    model: {
      slug,
      id: model.meta?.id || slug,
      version: model.meta?.version || "",
    },
    model_edits: {
      format: "metfluxlive-model-edits",
      version: 1,
      model: {
        id: model.meta?.id || slug,
        version: model.meta?.version || "",
        slug,
      },
      created: now,
      operations: [],
    },
    settings: settingsB,
    scenarios: [
      {
        name: scenarioA.name,
        created: now,
        summary: {
          mode: "steady",
          objective: resA.objective,
          status: resA.status,
        },
        model_edits: [],
        settings: settingsA,
      },
    ],
    compare_with: scenarioA.name,
  };

  // Validate with summarizeSessionState
  const defBio = model.rxns.find((r) => r.obj)?.id || objRxnId;
  const defMed = suppliesToSessionComponents(model, presetMedium(model, "default"));
  const sum = summarizeSessionState({
    model,
    baseModel: model,
    slug,
    modelLabel: model.meta?.id || slug,
    captured: sessionObj.settings,
    defaults: {
      mediumId: "default",
      mediumName: "Default",
      mediumComponents: defMed,
      measuredSet: "none",
      measuredTol: 0.25,
      measuredNgam: 0,
      objectiveRxnId: defBio,
      grouping: "cell",
      filter: "all",
      quantity: "carbon",
      layer: "flux",
    },
  });
  report.sessionSummary = {
    modified: sum.counts.modified,
    dataLoaded: sum.counts.dataLoaded,
  };

  fs.writeFileSync(outSessionPath, JSON.stringify(sessionObj, null, 1) + "\n", "utf8");
  pb.dispose();
  return report;
}
