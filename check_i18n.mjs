#!/usr/bin/env node
// Interface-string audit. Two independent checks, because they fail in opposite directions:
//
//   1. Keys USED in the source but defined in no dictionary. t() falls back to returning the key itself, so these
//      do not throw -- they quietly print "sess.f.mode" at the user. This is the check that matters.
//   2. Keys defined in English but missing from a translation. t() falls back to English, so the app works; the
//      count is how much of the interface a speaker of that language still reads in English.
//
// Run: node tools/check_i18n.mjs [--list <lang>] [--strict]
//   --list <lang>   print the untranslated keys of one language (en values included, ready to translate)
//   --strict        exit 1 when a language has untranslated keys, not only on check 1
//
// Keys assembled at run time ("ctx.mode." + mode) cannot be resolved statically: their prefixes are listed
// separately so they can be eyeballed, and are never reported as missing.

import { readFileSync, readdirSync, statSync } from "node:fs";
import { join, relative } from "node:path";
import { fileURLToPath } from "node:url";

const ROOT = join(fileURLToPath(new URL(".", import.meta.url)), "..");
const args = process.argv.slice(2);
const listLang = args.includes("--list") ? args[args.indexOf("--list") + 1] : null;
const strict = args.includes("--strict");

const { DICT, LANGS } = await import(new URL("../js/i18n.js", import.meta.url));
const langs = LANGS.map(([c]) => c).filter((c) => c !== "en");
const enKeys = Object.keys(DICT.en);
const enSet = new Set(enKeys);

// ---------------------------------------------------------------- sources ----
const SKIP = new Set(["node_modules", ".git", "data", "docs", "tools", ".venv", "cache"]);
function walk(dir, out = []) {
  for (const name of readdirSync(dir)) {
    if (SKIP.has(name)) continue;
    const p = join(dir, name);
    const st = statSync(p);
    if (st.isDirectory()) walk(p, out);
    else if (/\.(js|html|mjs)$/.test(name) && !/^js\/i18n/.test(relative(ROOT, p))) out.push(p);
  }
  return out;
}

// t("k"), t('k'), t(`k`) and the data-i18n family in the markup.
const STATIC = [
  /\bt\(\s*["'`]([A-Za-z0-9_.\-]+)["'`]\s*[),]/g,
  /data-i18n(?:-html|-title|-ph|-aria|-label)?\s*=\s*"([A-Za-z0-9_.\-]+)"/g,
  /\bdata-docs\s*=\s*"([A-Za-z0-9_.\-]+)"/g,            // documentation anchors, not dictionary keys
];
const DYNAMIC = /\bt\(\s*["'`]([A-Za-z0-9_.\-]*\.)["'`]\s*\+/g;

// A key is often not written next to t(): it travels as data (a column spec, a ternary, an array of ids) and is
// translated later. Catching only t("…") misses exactly those and lets a raw key reach the screen. So every
// string literal shaped like a key is collected too, and kept only when its namespace is one the dictionary
// already uses -- which makes a false positive (a CSS selector, a path) very unlikely.
const NAMESPACES = new Set(enKeys.map((k) => k.slice(0, k.indexOf("."))).filter(Boolean));
const KEYISH = /["'`]([a-z][A-Za-z0-9]*(?:\.[A-Za-z0-9_-]+)+)["'`]/g;

const used = new Map();       // key -> Set(file): passed to t() or data-i18n, so certainly a dictionary key
const maybe = new Map();      // key -> Set(file): only key-shaped, so a candidate to look at
const dynamic = new Map();    // prefix -> Set(file)
const files = walk(ROOT);
const add = (map, k, rel) => { if (!map.has(k)) map.set(k, new Set()); map.get(k).add(rel); };
for (const f of files) {
  const src = readFileSync(f, "utf8"), rel = relative(ROOT, f);
  for (const re of STATIC.slice(0, 2)) for (const m of src.matchAll(re)) add(used, m[1], rel);
  for (const m of src.matchAll(DYNAMIC)) add(dynamic, m[1], rel);
  for (const m of src.matchAll(KEYISH)) {
    const k = m[1];
    if (NAMESPACES.has(k.slice(0, k.indexOf(".")))) add(maybe, k, rel);
  }
}

// A key is covered by a dynamic prefix when some run-time concatenation could produce it.
const prefixes = [...dynamic.keys()];
const covered = (k) => prefixes.some((p) => k.startsWith(p));
// An id that appears inside a real key ("demo.ko.1" within "tour.demo.ko.1.t") is a step id, not a missing key.
const insideAKey = (k) => { const re = new RegExp(`(^|\\.)${k.replace(/[.*+?^${}()|[\]\\]/g, "\\$&")}(\\.|$)`); return enKeys.some((x) => re.test(x)); };

console.log(`Dictionary: ${enKeys.length} keys in English, ${LANGS.length} languages.`);
console.log(`Scanned ${files.length} source files; ${used.size} keys at a t() call, ${prefixes.length} run-time prefixes.\n`);

// --------------------------------- 1. passed to t() but defined nowhere ----
const undef = [...used.keys()].filter((k) => !enSet.has(k) && !covered(k)).sort();
if (undef.length) {
  console.log(`✗ ${undef.length} key(s) passed to t() but defined nowhere — these print raw at the user:`);
  for (const k of undef) console.log(`    ${k}   (${[...used.get(k)].join(", ")})`);
  console.log("");
} else {
  console.log("✓ Every key at a t() call is defined in English.\n");
}

// ------------------- 2. key-shaped literals that resolve to nothing -------
// Keys often travel as data (a column spec, a ternary, an array of ids) and are translated far from where they
// are written, so they are worth listing -- but element ids, file names and CSS selectors look the same, so this
// tier is advisory and never fails the run.
const suspect = [...maybe.keys()].filter((k) => !enSet.has(k) && !used.has(k) && !covered(k) && !insideAKey(k)).sort();
if (suspect.length) {
  console.log(`? ${suspect.length} key-shaped literal(s) with no entry — real keys travelling as data, or just ids:`);
  for (const k of suspect) console.log(`    ${k}   (${[...maybe.get(k)].join(", ")})`);
  console.log("");
}

// ----------------------------------------------- 3. defined but unused -----
const unused = enKeys.filter((k) => !used.has(k) && !maybe.has(k) && !covered(k)).sort();
if (unused.length) console.log(`· ${unused.length} English key(s) never referenced statically (run-time prefixes aside) — probably dead.\n`);

// ------------------------------------------------- 3. translation cover ----
const rows = [];
for (const l of langs) {
  const miss = enKeys.filter((k) => !(k in DICT[l]));
  rows.push({ lang: l, have: Object.keys(DICT[l]).length, missing: miss.length, pct: (100 * (1 - miss.length / enKeys.length)).toFixed(1), keys: miss });
}
const w = Math.max(...rows.map((r) => r.lang.length), 4);
console.log(`${"lang".padEnd(w)}  ${"keys".padStart(6)}  ${"missing".padStart(7)}  cover`);
for (const r of rows) console.log(`${r.lang.padEnd(w)}  ${String(r.have).padStart(6)}  ${String(r.missing).padStart(7)}  ${r.pct.padStart(5)} %`);
console.log("\nA missing key falls back to English at run time (js/i18n.js t()), so nothing breaks — the number is\nhow much of the interface that language still shows in English.");

if (listLang) {
  const r = rows.find((x) => x.lang === listLang);
  if (!r) { console.error(`\nUnknown language "${listLang}". Known: ${langs.join(", ")}`); process.exit(2); }
  console.log(`\n--- ${r.missing} key(s) missing from ${listLang}, with the English text ---`);
  for (const k of r.keys) console.log(`  ${JSON.stringify(k)}: ${JSON.stringify(DICT.en[k])},`);
}

if (undef.length) process.exit(1);
if (strict && rows.some((r) => r.missing)) process.exit(1);
