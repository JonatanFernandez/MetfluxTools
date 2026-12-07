// PROTOTYPE of the 2x2 factorial extension, written as it would land in js/core/metcontrast.js.
// Pure ES module, no DOM: runs in the browser and in Node, like the module it would join.
//
// The whole point: a 2x2 design is not a new kind of analysis. It is THREE one-dimensional
// contrasts, each of exactly the shape `contrast()` already returns, so every consumer downstream
// -- bottlenecks(), pathwayShifts(), physiologicalSensors(), deltaDeltaG(), thermoFluxCoherence(),
// observability(), and ulm() in reginfer.js -- keeps working untouched. They all consume a
// (log2fc, q) pair per label and nothing else.
//
//   effect A   (main)         mean over B of the A step
//   effect B   (main)         mean over A of the B step
//   effect AB  (interaction)  the difference of the two A steps = how much B changes A's effect
//
// Cell order is fixed as [a0b0, a0b1, a1b0, a1b1], i.e. index = 2*levelA + levelB.

import { studentTP, fdr } from "./metcontrast_shim.mjs";

const mean = (a) => a.reduce((s, x) => s + x, 0) / a.length;
const median = (a) => { const s = [...a].sort((x, y) => x - y); const h = s.length >> 1; return s.length % 2 ? s[h] : (s[h - 1] + s[h]) / 2; };

/**
 * Assign every sample column to one of the four cells of a 2x2 design.
 *
 * @param table  from parseWideTable: { samples, groups, rows: [{label, bases, values}] }
 * @param factors { a: { name, levels: [patLow, patHigh] }, b: { name, levels: [patLow, patHigh] } }
 *                patterns are matched case-insensitively against "<group> <sample>", exactly as
 *                splitByPattern does, so the two functions agree on what a pattern means.
 * @returns { rows, n, names, unassigned, ambiguous, factors }
 */
export function splitByFactors(table, factors) {
  const norm = (p) => String(p || "").trim().toLowerCase();
  const hay = (i) => `${table.groups?.[i] || ""} ${table.samples[i]}`.toLowerCase();
  const lv = (f, i) => {
    const hit = factors[f].levels.map((p, k) => (norm(p) && hay(i).includes(norm(p)) ? k : -1)).filter((k) => k >= 0);
    return hit.length === 1 ? hit[0] : (hit.length > 1 ? -2 : -1);   // -1 none, -2 both
  };
  const cells = [[], [], [], []];
  const unassigned = [], ambiguous = [];
  for (let i = 0; i < table.samples.length; i++) {
    const ia = lv("a", i), ib = lv("b", i);
    if (ia === -2 || ib === -2) { ambiguous.push(table.samples[i]); continue; }
    if (ia < 0 || ib < 0) { unassigned.push(table.samples[i]); continue; }
    cells[2 * ia + ib].push(i);
  }
  const rows = table.rows.map((r) => ({
    label: r.label, bases: r.bases || [],
    cells: cells.map((ix) => ix.map((i) => r.values[i])),
  }));
  return {
    rows, n: cells.map((c) => c.length),
    names: cells.map((ix) => ix.map((i) => table.samples[i])),
    unassigned, ambiguous, factors,
  };
}

/** One contrast of the four cell means, with a pooled error variance. */
function effectRow(label, bases, cm, coef, mse, dfErr, nk) {
  let est = 0, sc = 0;
  for (let k = 0; k < 4; k++) { est += coef[k] * cm[k]; sc += (coef[k] * coef[k]) / nk[k]; }
  const se = Math.sqrt(mse * sc);
  const t = se > 0 ? est / se : 0;
  return { label, bases, log2fc: est, t, df: dfErr, se, p: se > 0 ? studentTP(t, dfErr) : 1 };
}

export const COEF = {
  // main effects average over the other factor; the interaction is the difference of differences,
  // which is the quantity people actually want to read (a delta of log2 fold changes).
  a:  [-0.5, -0.5, +0.5, +0.5],
  b:  [-0.5, +0.5, -0.5, +0.5],
  ab: [+1.0, -1.0, -1.0, +1.0],
};

/**
 * Two-way ANOVA per label, returned as three independent contrast results.
 *
 * Deliberate differences from contrast():
 *   · the error variance is POOLED over the four cells (Welch does not generalise to an
 *     interaction), so homoscedasticity across cells is assumed, not tested. With the 2-4
 *     replicates per cell that real designs have, it cannot be tested either. `warnings` says so.
 *   · df = N - 4 for all three effects.
 *   · FDR is computed WITHIN each effect, never pooled across the three: they answer different
 *     questions and pooling them would silently triple the multiplicity.
 *
 * @returns { a, b, ab, cellMeans, dfError, warnings, seRatio }
 *          each of a/b/ab is { rows, panelMedian, nSignificant, effect, label }
 */
export function factorialContrast(split, { alpha = 0.05, logScale = "auto", s0Quantile = 0.05, minValue = 0 } = {}) {
  const nk = split.n;
  const warnings = [];
  if (nk.some((n) => n === 0)) warnings.push(`empty cell: n = [${nk.join(", ")}]`);
  if (nk.reduce((s, n) => s + n, 0) - 4 < 1) warnings.push("no residual degrees of freedom: at least one cell needs a replicate");
  if (nk.some((n) => n < 2)) warnings.push("a cell has no replicate: the pooled error variance rests on the other cells");
  if (split.unassigned.length) warnings.push(`${split.unassigned.length} sample(s) matched no level and were dropped: ${split.unassigned.join(", ")}`);
  if (split.ambiguous.length) warnings.push(`${split.ambiguous.length} sample(s) matched both levels of a factor and were dropped: ${split.ambiguous.join(", ")}`);

  // ---- pass 1: cell means and a pooled within-cell variance for every usable label
  // A fold change needs a positive denominator, so contrast() skips a label unless BOTH of its
  // group means are > 0. The factorial version of that rule is ALL FOUR cell means > 0, and it is
  // not cosmetic: on GSE253624 it is what removes Hdc and Csgalnact, which have three cells at
  // exactly 0.0000 and one at 0.17, and which otherwise rank first on q with an estimate of
  // 0.09 -- a 6 % change reported as the top hit because its variance is zero.
  const usable = [], cellMeans = [];
  let dfErr = 0, nDroppedZero = 0, nDroppedDf = 0;
  for (const r of split.rows) {
    const cl = r.cells.map((c) => c.filter(Number.isFinite));
    if (cl.some((c) => !c.length)) continue;
    if (!cl.every((c) => mean(c) > minValue)) { nDroppedZero++; continue; }
    const allPos = cl.every((c) => c.every((x) => x > 0));
    const onLog = logScale === "always" || (logScale === "auto" && allPos);
    const use = onLog ? cl.map((c) => c.map(Math.log2)) : cl;
    const cm = use.map(mean);
    let ss = 0, df = 0;
    for (let k = 0; k < 4; k++) {
      if (use[k].length < 2) continue;
      for (const x of use[k]) ss += (x - cm[k]) ** 2;
      df += use[k].length - 1;
    }
    if (!(df > 0)) { nDroppedDf++; continue; }
    dfErr = df;
    usable.push({ label: r.label, bases: r.bases, cm, mse: ss / df, df, nn: use.map((c) => c.length), onLog });
    cellMeans.push({ label: r.label, means: cm, onLog });
  }
  if (nDroppedZero) warnings.push(`${nDroppedZero} label(s) dropped: a cell mean was <= ${minValue}` +
    (minValue > 0 ? " (detection floor)" : ", so no fold change exists there"));
  if (nDroppedDf) warnings.push(`${nDroppedDf} label(s) dropped: no within-cell replication at all`);
  const nLinear = usable.filter((u) => !u.onLog).length;
  if (nLinear) warnings.push(`${nLinear} label(s) have a zero in some replicate and were kept on the LINEAR scale: their estimate is not a log2 fold change (see row.onLog)`);

  // ---- variance moderation (SAM-style offset s0, added to the pooled variance)
  // With 2 replicates per cell the pooled MSE is routinely ~0 by chance, and t = effect / sqrt(MSE)
  // then ranks the flattest genes first regardless of effect size. Adding a constant s0^2, taken as
  // a low quantile of the panel's own MSE distribution, bounds that. s0Quantile = 0 disables it.
  let s0sq = 0;
  if (s0Quantile > 0 && usable.length) {
    const sorted = usable.map((u) => u.mse).sort((x, y) => x - y);
    s0sq = sorted[Math.min(sorted.length - 1, Math.floor(s0Quantile * sorted.length))];
  }

  // ---- pass 2: the three effects
  const out = { a: [], b: [], ab: [] };
  for (const u of usable) {
    const mse = u.mse + s0sq;
    for (const key of ["a", "b", "ab"]) {
      const row = effectRow(u.label, u.bases, u.cm, COEF[key], mse, u.df, u.nn);
      row.onLog = u.onLog;
      row.mseRaw = u.mse;
      out[key].push(row);
    }
  }
  const pack = (rows, effect, label) => {
    fdr(rows);
    return { rows, effect, label,
      panelMedian: rows.length ? median(rows.map((x) => x.log2fc)) : 0,
      nSignificant: rows.filter((x) => x.q < alpha).length };
  };
  const fa = split.factors;
  // Σc²: 1 for a main effect, 4 for the interaction -> the interaction's SE is exactly twice as
  // large at equal n, so it needs FOUR times the effect size to reach the same significance.
  const sc = (c) => c.reduce((s, x) => s + x * x, 0);
  return {
    a: pack(out.a, "a", `main effect of ${fa.a.name}`),
    b: pack(out.b, "b", `main effect of ${fa.b.name}`),
    ab: pack(out.ab, "ab", `${fa.a.name} x ${fa.b.name} interaction`),
    cellMeans, dfError: dfErr, warnings,
    seRatio: Math.sqrt(sc(COEF.ab) / sc(COEF.a)),
    s0: Math.sqrt(s0sq), nLabels: out.a.length, nDroppedZero, nLinear, minValue, s0Quantile,
  };
}
