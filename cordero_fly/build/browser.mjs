// Import the session in the real app (headless Firefox) and read back what it produced.
//   PLAYWRIGHT_BROWSERS_PATH=~/.cache/ms-playwright node browser.mjs <session.json> <shot.png>
import { firefox } from "/tmp/claude-1000/-home-ouuiea-Projects/395e5e4d-7819-46fe-8bca-9019f176403b/scratchpad/pw/node_modules/playwright/index.mjs";
const FILE = process.argv[2], SHOT = process.argv[3];
const URL = "http://127.0.0.1:8099/index.html";

const browser = await firefox.launch();
const page = await browser.newPage({ viewport: { width: 1500, height: 940 } });
const errs = [];
page.on("console", (m) => { if (m.type() === "error") errs.push(m.text()); });
page.on("pageerror", (e) => errs.push("pageerror: " + e.message));
page.on("dialog", async (d) => { console.log("  dialog:", d.type(), JSON.stringify(d.message().slice(0, 160))); await d.accept(); });

await page.goto(URL, { waitUntil: "load" });
await page.waitForFunction(() => document.getElementById("runBtn") && !document.getElementById("runBtn").disabled, { timeout: 120000 });
// dismiss the first-run walkthrough
const close = page.locator(".tour-pop button", { hasText: /close|cerrar/i });
if (await close.count()) { await close.first().click(); }
await page.waitForTimeout(500);

// the Import button takes a file through its hidden <input type=file>
const inputs = await page.locator('input[type=file]').all();
let used = null;
for (const inp of inputs) {
  const id = await inp.getAttribute("id");
  if (/imp|session|file$/i.test(id || "") && !used) { used = id; await inp.setInputFiles(FILE); break; }
}
if (!used) { console.log("file inputs:", await Promise.all(inputs.map((i) => i.getAttribute("id")))); throw new Error("no import input"); }
console.log("  used input #" + used);

await page.waitForFunction(() => {
  const s = document.getElementById("status");
  return s && /scenario|escenario|import|session/i.test(s.textContent || "");
}, { timeout: 60000 }).catch(() => console.log("  (status never mentioned the import)"));
await page.waitForTimeout(45000);

const out = await page.evaluate(() => {
  const g = (id) => document.getElementById(id);
  return {
    status: g("status")?.textContent?.trim().slice(0, 300),
    scenarioList: g("scenarioList")?.textContent?.replace(/\s+/g, " ").trim().slice(0, 400),
    cmpShow: [...(g("cmpShow")?.options || [])].map((o) => o.text),
    cmpShowSel: g("cmpShow")?.selectedOptions?.[0]?.text,
    cmpRefSel: g("cmpRef")?.selectedOptions?.[0]?.text,
    cmpPickHidden: g("cmpPick")?.hidden,
    objValue: (() => { const el = document.querySelector("#objVal, #objValue, .obj-value"); return el?.textContent?.trim(); })(),
    summaryCards: [...document.querySelectorAll("#sumBody .sum-row, .sum-card")].length,
    ctxChip: document.querySelector(".ctx-chip")?.textContent?.replace(/\s+/g, " ").trim().slice(0, 300),
    regBarHidden: g("regBar")?.hidden,
    regOut: g("regOut")?.textContent?.replace(/\s+/g, " ").trim().slice(0, 700),
    objective: g("objSel")?.selectedOptions?.[0]?.text,
    medium: g("mediumSel")?.selectedOptions?.[0]?.text,
    layer: g("layerSel")?.value ?? null,
    summaryOpen: document.querySelector("dialog[open]")?.id,
    summary: document.querySelector("dialog[open]")?.textContent?.replace(/\s+/g, " ").trim().slice(0, 1200),
  };
});
console.log(JSON.stringify(out, null, 1));
console.log("console errors:", errs.length ? errs.slice(0, 8) : "none");
await page.screenshot({ path: SHOT, fullPage: false });
await browser.close();
