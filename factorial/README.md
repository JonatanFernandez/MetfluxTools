# 2×2 factorial contrasts — prototype and measurements

A working prototype of two-way (A × B) designs, plus what measuring it on a real 2×2 revealed.
Nothing in `js/` is modified. `factorial.mjs` is written as it would land in `js/core/metcontrast.js`.

```
node tools/factorial/contrast2x2.mjs <wide table.tsv> \
     --a "aub-RNAi:ctrl,aubRNAi" --b "infection:Suc,Pe" \
     --min-value 1 --s0 0 --top 10 [--regulons data/fruitfly-gem/regulons.json] [--json out.json]
```

Demo data: GSE253624 (Cordero lab), gene-level TPM for the 1655 Fruitfly-GEM genes across the 8
samples of a real 2 × 2 — control vs `aub-RNAi` × 5 % sucrose vs *P. entomophila*, 2 replicates
per cell.

---

## 1. The architectural claim

**A 2×2 is not a new analysis. It is three one-dimensional contrasts of exactly the shape
`contrast()` already returns**, so every consumer downstream keeps working untouched:
`bottlenecks()`, `pathwayShifts()`, `physiologicalSensors()`, `deltaDeltaG()`,
`thermoFluxCoherence()`, `observability()` and `ulm()` in `reginfer.js` all consume a
`(log2fc, q)` pair per label and nothing else.

Cell order is fixed as `[a0b0, a0b1, a1b0, a1b1]`, index `= 2·levelA + levelB`. Contrast vectors:

| effect | coefficients | Σc² | meaning |
|---|---|---|---|
| A (main) | −½ −½ +½ +½ | 1 | the A step, averaged over B |
| B (main) | −½ +½ −½ +½ | 1 | the B step, averaged over A |
| A×B | +1 −1 −1 +1 | **4** | how much B changes A's effect (a Δ of log2 fold changes) |

Pooled error variance over the four cells, `df = N − 4`; FDR within each effect, never pooled
across the three.

---

## 2. What measuring it on real data found

### The interaction's standard error is exactly twice a main effect's

`√(Σc²_AB / Σc²_A) = √(4/1) = 2`, confirmed by the prototype as `seRatio = 2.000`. So **an
interaction needs four times the effect size of a main effect to reach the same q.** This is
structural, not a property of this dataset.

### Minimum detectable effect, from this dataset's own noise

Within-cell MSE on the log2 scale, TPM > 1: median 0.2015, p75 0.6316 — a typical replicate SD of
**0.449 log2 = 36 %**. At raw p < 0.05 (FDR is stricter):

| n per cell | N | df | t\* | main effect | interaction |
|---|---|---|---|---|---|
| **2** | 8 | 4 | 2.78 | 0.88 log2 (1.8×) | **1.76 log2 (3.4×)** |
| 3 | 12 | 8 | 2.31 | 0.60 log2 (1.5×) | 1.20 log2 (2.3×) |
| 4 | 16 | 12 | 2.18 | 0.49 log2 (1.4×) | 0.98 log2 (2.0×) |
| 6 | 24 | 20 | 2.09 | 0.38 log2 (1.3×) | 0.76 log2 (1.7×) |
| 8 | 32 | 28 | 2.05 | 0.33 log2 (1.3×) | 0.65 log2 (1.6×) |

**This table belongs in the UI**, next to the effect selector. It is the honest answer to "why is
my interaction not significant".

### The interaction was never significant, under any setting

A 4 × 5 grid over the detection floor and the variance-moderation offset — 20 combinations:

```
minTPM  s0q   s0      usable  sigA  sigB  sigAB
0       0     0.0000   1353     41   263    0
0       0.05  0.1465   1353      0   103    0
1       0     0.0000   1160     23   245    0
1       0.05  0.1418   1160      0   109    0
5       0     0.0000    947     52   228    0
5       0.1   0.1655    947      0    73    0
```

**sigAB = 0 in 20 of 20.** With n = 2 this design cannot detect an interaction at FDR 5 %. The
prototype must say so rather than show an empty table.

### Two traps that a naive port walks straight into

1. **Zero cells.** `contrast()` skips a label unless both group means are > 0. The factorial
   version of that rule is *all four* cell means > 0 — and it is not cosmetic. Without it, `Hdc`
   ranked **first by q** on the A main effect with an estimate of **+0.09** and t = 35, because
   three of its four cells are exactly `0.0000` and the fourth is 0.17/0.18, so the pooled variance
   is ~0. `Csgalnact` did the same. A 6 % change as the top hit.
2. **A silent change of scale.** With a zero in any replicate, `logScale: "auto"` falls back to the
   linear scale, and the first version of this prototype still called the field `log2fc`. Rows now
   carry `onLog`, and a warning counts them (115 of 1353 here).
3. A **detection floor is also needed**, separately: labels whose cell means are positive but near
   zero produce |estimates| of 14–31 log2. `--min-value 1` brings the maxima from 14.0/19.1/31.2
   down to 6.0/9.6/15.7.
4. **Variance moderation needs calibrating, and the window is narrow.** A SAM-style offset s0 taken
   as a quantile of the panel's own MSE distribution works, but s0 ≥ 0.1 log2 erases every effect.
   Usable range is `s0Quantile` ≈ 0.02–0.05 (s0 ≈ 0.10–0.14 log2). The default here is 0.05, and
   `0` disables it. **This is a threshold that has to be measured per dataset, not fixed.**

### The three effects do give different answers

ULM over the 89-TF `fruitfly-gem` network, unsigned:

```
main effect of aub-RNAi   CHES-1-like t=3.91 q=0.008 | cyc t=2.86 | Clk t=2.49 | Pdp1 t=-2.31
main effect of infection  Spps t=-4.06 q=0.003 | Adf1 t=-3.96 q=0.003 | dsx t=-3.34 q=0.024
interaction               en t=2.76 q=0.498 | Adf1 t=2.18 q=0.732 | dsx t=2.00 q=0.732
```

`cyc`, `Clk` and `Pdp1` are the circadian clock, and they come up only on the `aub-RNAi` axis.
`Adf1` and `dsx` are **negative** on the infection axis and **positive** on the interaction, which
is what a blunted response looks like — but at q = 0.73 it is a hypothesis, not a finding, and the
tool should present it as one.

---

## 3. What would have to change in the app

| file | change | size |
|---|---|---|
| `js/core/metcontrast.js` | add `splitByFactors()` + `factorialContrast()` beside `splitByPattern()`/`contrast()`. Nothing existing changes. | ~120 lines |
| `js/app.js:2060`–`2126` | the pipeline is `split → contrast → fcByBase/qByBase → everything`. Wrap it in a loop over three effects; store `MTB.result.effects = {a,b,ab}` and keep `MTB.result` pointing at the selected one. | ~30 lines |
| UI | **one selector with three options**, reusing the whole existing panel. No new panel, no new chart. | 1 control |
| `js/core/session.js`, `capture()` | persist the two factor names, the four patterns and the selected effect. | small |
| `js/i18n.js` | ~6 keys. | small |
| `js/core/proteomics.js` | **nothing**, if omics arrives as three DESeq2 tables tagged A/B/AB (which is how it actually arrives). Only a per-sample omics matrix would need the factorial path. | 0 |
| `js/core/reginfer.js`, `bottlenecks`, `pathwayShifts`, `physiologicalSensors`, `deltaDeltaG`, `thermoFluxCoherence`, `observability` | **nothing.** | 0 |

### Stop at 2×2

Agreed, and for a countable reason: a k-factor design has 2^k − 1 effects. 2×2 gives 3, which is
one selector. 2×2×2 gives 7, and a three-way interaction has Σc² = 16 — **four times** the SE of a
main effect, needing 16× the effect size. It would never be significant in a real experiment.

---

## 4. The real argument for the feature

It is **not** that users will find interactions — on n = 2 they will not, and the table above says
why. It is that right now the only way to look at a 2×2 in MetfluxLive is to run two separate
A-vs-B contrasts and eyeball them, which is precisely how people conclude "the response is lost in
the mutant" without ever testing it. Giving the interaction a name, a q value and an explicit
power statement replaces a confident mis-reading with a measured uncertainty.
