// tests/browser/check_cutoff_panel.js
//
// Drives the interactive cutoff panel in a headless browser on the synthetic
// pages make_cutoff_panel_fixture.R writes, and checks what a reader sees:
//   - the default state (Reset) reproduces the pipeline's calls exactly,
//     including features on the p-value and fold-change cutoffs;
//   - switching the p-value type and moving the cutoffs recompute the calls
//     (the bug of #521: a pass-flag gate froze them);
//   - a missing adjusted p-value is never replaced by the raw one, and the
//     adjusted option is disabled when no plot has adjusted p-values;
//   - a consensus flag (proteomics) still gates every setting, and with
//     consensus_gate Reset keeps calls whose pooled fold change is under the
//     cutoff;
//   - nothing but the registered plots and the count beside Reset changes.
//
// Local only: this is not part of CI and adds nothing to renv.lock. It needs
// Node and Playwright with its Chromium, installed outside the repository:
//   cd "$(mktemp -d)" && npm init -y >/dev/null && npm install playwright \
//     && npx playwright install chromium && export NODE_PATH="$PWD/node_modules"
// Then, from the repository root:
//   Rscript tests/browser/make_cutoff_panel_fixture.R /tmp/cutoff-fixture
//   node tests/browser/check_cutoff_panel.js /tmp/cutoff-fixture
// Exits 0 when every check passes, 1 otherwise.

"use strict";
const path = require("path");
const assert = require("assert");
const { chromium } = require("playwright");

const fixtureDir = path.resolve(process.argv[2] || ".");
const DEBOUNCE_MS = 300; // the panel redraws 100 ms after the last change

let failures = 0;
async function check(name, fn) {
  try {
    await fn();
    console.log("PASS  " + name);
  } catch (err) {
    failures += 1;
    console.log("FAIL  " + name + "\n      " + String(err.message).split("\n").join("\n      "));
  }
}

// The calls the panel drew for one registered plot: { name: "Up" | "Down" | "NS" }.
// Points the panel does not draw (no fold change) are absent.
async function calls(page, plotId) {
  return page.evaluate((id) => {
    let el = document.getElementById(id);
    if (!el.data && !el._fullLayout) {
      const child = el.querySelector(".js-plotly-plot");
      if (child) el = child;
    }
    if (!el.data) return null;
    const out = {};
    el.data.forEach((trace) => {
      const dir = trace.name.split(" ")[0];
      trace.text.forEach((t) => { out[t.split("<br>")[0].split(": ")[1]] = dir; });
    });
    return out;
  }, plotId);
}

// Every expected call, with "not drawn" read as NS.
function assertCalls(got, expected, label) {
  assert.ok(got, label + ": the panel drew nothing");
  const mismatched = Object.keys(expected)
    .filter((k) => (got[k] || "NS") !== expected[k])
    .map((k) => k + " expected " + expected[k] + ", got " + (got[k] || "not drawn"));
  assert.deepStrictEqual(mismatched, [], label);
}

const summary = (page) => page.$eval("#cp-global-summary", (el) => el.textContent);
const settle = (page) => page.waitForTimeout(DEBOUNCE_MS);
async function setBox(page, id, value) {
  await page.fill("#" + id, String(value)); // fires the input event
  await settle(page);
}
async function setType(page, type) {
  await page.check("input[name='cp-ptype'][value='" + type + "']");
  await settle(page);
}
async function reset(page) {
  await page.click("button.cp-reset");
  await settle(page);
}

async function open(browser, file) {
  const page = await browser.newPage();
  const errors = [];
  page.on("pageerror", (e) => errors.push(e.message));
  await page.goto("file://" + path.join(fixtureDir, file));
  await page.waitForLoadState("domcontentloaded");
  page.__errors = errors;
  return page;
}

(async () => {
  const browser = await chromium.launch();
  try {
    // ---- metabolomics-style, adjusted p configured -------------------------
    const page = await open(browser, "recompute_adjusted.html");
    const fx = await page.evaluate(() => window.__fixture);
    const snapshot = () => page.evaluate(() => ({
      registry: JSON.stringify(window.__cutoffPlots),
      img: document.getElementById("static-volcano").getAttribute("src"),
      exec: document.getElementById("exec-summary").innerHTML,
      other: document.getElementById("unregistered-plot").innerHTML,
    }));
    const before = await snapshot();

    await check("before any interaction the panel redraws nothing and shows no count", async () => {
      assert.strictEqual(await calls(page, "volcano_plot_AvsB"), null);
      assert.strictEqual((await summary(page)).trim(), "");
    });

    await check("Reset reproduces the pipeline's adjusted-p calls, boundaries included", async () => {
      await reset(page);
      assertCalls(await calls(page, "volcano_plot_AvsB"), fx.expected_adj, "volcano");
      assertCalls(await calls(page, "ma_plot_AvsB"), fx.expected_adj, "MA");
      const s = await summary(page);
      assert.match(s, /^2 Up · 1 Down · 3 Total/, s);   // the volcano only, not volcano + MA
      assert.match(s, /adj\. p < 0\.0500/, s);           // the strict comparison is the one shown
    });

    await check("switching to raw p recomputes the calls (the frozen-panel bug)", async () => {
      await setType(page, "pval");
      assertCalls(await calls(page, "volcano_plot_AvsB"), fx.expected_raw, "volcano, raw p");
      assert.match(await summary(page), /^5 Up · 1 Down · 6 Total/);
    });

    await check("switching back never colours a point by its raw p-value", async () => {
      await setType(page, "padj");
      const got = await calls(page, "volcano_plot_AvsB");
      assert.strictEqual(got.F06, "NS", "F06 has no adjusted p-value but a raw p of 0.001");
      assertCalls(got, fx.expected_adj, "volcano, adjusted again");
    });

    await check("loosening the cutoffs adds features the pipeline did not flag", async () => {
      await setBox(page, "cp-lfc-num", 0.2);
      assert.strictEqual((await calls(page, "volcano_plot_AvsB")).F09, "Up");
      await setBox(page, "cp-lfc-num", 0);
      assert.strictEqual((await calls(page, "volcano_plot_AvsB")).F12, "Up",
                         "an exact zero fold change is Up, as the pipeline stores it");
      await setBox(page, "cp-pval-num", 0.5);
      const got = await calls(page, "volcano_plot_AvsB");
      for (const f of ["F03", "F07", "F10"]) assert.strictEqual(got[f], "Up", f);
      assert.strictEqual(got.F08, "Down");
      assert.strictEqual(got.F06, "NS", "still no adjusted p-value");
    });

    await check("tightening removes them, strictly at the p-value cutoff", async () => {
      await setBox(page, "cp-pval-num", 0.01);
      const got = await calls(page, "volcano_plot_AvsB");
      assert.strictEqual(got.F01, "NS", "adjusted p exactly 0.01 is not < 0.01");
      assert.strictEqual(got.F09, "Up", "adjusted p 0.001");
    });

    await check("Reset restores the pipeline's calls and the boxes' defaults", async () => {
      await setType(page, "pval");
      await reset(page);
      assertCalls(await calls(page, "volcano_plot_AvsB"), fx.expected_adj, "volcano after Reset");
      const boxes = await page.evaluate(() => [
        document.getElementById("cp-lfc-num").value,
        document.getElementById("cp-pval-num").value,
        document.getElementById("cp-linfc-num").value,
        document.querySelector("input[name='cp-ptype'][value='padj']").checked,
      ]);
      assert.deepStrictEqual(boxes, ["0.585", "0.05", "1.500", true]);
    });

    await check("the controls change nothing but the registered plots and their count", async () => {
      const after = await snapshot();
      assert.strictEqual(after.registry, before.registry, "registered data was modified");
      assert.strictEqual(after.img, before.img, "static image changed");
      assert.strictEqual(after.exec, before.exec, "Executive Summary changed");
      assert.strictEqual(after.other, before.other, "an unregistered element changed");
      assert.deepStrictEqual(page.__errors, []);
    });
    await page.close();

    // ---- lipidomics-style, raw p configured ---------------------------------
    const raw = await open(browser, "recompute_raw.html");
    const fxRaw = await raw.evaluate(() => window.__fixture);
    await check("raw-p run: the panel opens on raw p and Reset reproduces its calls", async () => {
      assert.ok(await raw.isChecked("input[name='cp-ptype'][value='pval']"));
      await reset(raw);
      assertCalls(await calls(raw, "volcano_plot_A_vs_B"), fxRaw.expected_raw, "volcano");
      assert.match(await summary(raw), /p < 0\.0500/);
      assert.deepStrictEqual(raw.__errors, []);
    });
    await raw.close();

    // ---- proteomics-style consensus gate ------------------------------------
    const gate = await open(browser, "consensus_gate.html");
    await check("a consensus flag still gates every setting", async () => {
      await reset(gate);
      let got = await calls(gate, "volcano_plot_gate");
      assert.deepStrictEqual(got, { G1: "Up", G2: "NS", G3: "NS", G4: "NS", G5: "Up" });
      assert.match(await summary(gate), /adj\. p ≤ 0\.0500/);   // p <= cutoff for this pipeline
      await setBox(gate, "cp-pval-num", 0.9);
      await setBox(gate, "cp-lfc-num", 0);
      got = await calls(gate, "volcano_plot_gate");
      assert.strictEqual(got.G4, "Up", "flagged, so a looser cutoff may call it");
      assert.strictEqual(got.G2, "NS", "a null flag is not a pass");
      assert.strictEqual(got.G3, "NS", "an unflagged feature stays unflagged");
      await setType(gate, "pval");
      got = await calls(gate, "volcano_plot_gate");
      assert.strictEqual(got.G2, "NS");
      assert.strictEqual(got.G3, "NS");
      assert.deepStrictEqual(gate.__errors, []);
    });
    await gate.close();

    // ---- proteomics multiple imputation: Reset with consensus_gate ---------
    const cons = await open(browser, "consensus_reset.html");
    const fxCons = await cons.evaluate(() => window.__fixture);
    await check("consensus Reset keeps calls whose pooled fold change is under the cutoff", async () => {
      await reset(cons);
      assertCalls(await calls(cons, "volcano_plot_cons"), fxCons.expected, "volcano, Reset");
      assertCalls(await calls(cons, "ma_plot_cons"), fxCons.expected, "MA, Reset");
      assert.match(await summary(cons), /^2 Up · 1 Down · 3 Total/);
    });
    await check("consensus: a stricter fold-change cutoff narrows on the pooled value", async () => {
      await setBox(cons, "cp-lfc-num", 0.7);
      const got = await calls(cons, "volcano_plot_cons");
      assert.strictEqual(got.C1, "NS", "pooled |log2FC| 0.485 < 0.7");
      assert.strictEqual(got.C4, "Up");
      assert.strictEqual(got.C2, "Down");
    });
    await check("consensus: loosening or raw p never adds a protein that failed the vote", async () => {
      await setBox(cons, "cp-lfc-num", 0);
      await setBox(cons, "cp-pval-num", 0.9);
      let got = await calls(cons, "volcano_plot_cons");
      assert.strictEqual(got.C3, "NS");
      assert.strictEqual(got.C1, "Up");
      await setType(cons, "pval");
      got = await calls(cons, "volcano_plot_cons");
      assert.strictEqual(got.C3, "NS");
    });
    await check("consensus: Reset after exploring restores the initial calls and counts", async () => {
      await setBox(cons, "cp-lfc-num", 2);
      await reset(cons);
      assertCalls(await calls(cons, "volcano_plot_cons"), fxCons.expected, "volcano");
      assertCalls(await calls(cons, "ma_plot_cons"), fxCons.expected, "MA");
      assert.match(await summary(cons), /^2 Up · 1 Down · 3 Total/);
      assert.deepStrictEqual(cons.__errors, []);
    });
    await cons.close();

    // ---- adjusted-p run, adjusted column all missing ------------------------
    const padjna = await open(browser, "adjusted_all_missing.html");
    const fxNa = await padjna.evaluate(() => window.__fixture);
    await check("an adjusted-p run with no adjusted values keeps its rule: Reset shows none", async () => {
      const state = await padjna.evaluate(() => {
        const padj = document.querySelector("input[name='cp-ptype'][value='padj']");
        const note = document.getElementById("cp-ptype-note");
        return { disabled: padj.disabled, padjChecked: padj.checked,
                 noteShown: !note.hidden, note: note.textContent };
      });
      assert.strictEqual(state.disabled, false);
      assert.strictEqual(state.padjChecked, true);
      assert.strictEqual(state.noteShown, true);
      assert.match(state.note, /no feature is significant/);
      await reset(padjna);
      assertCalls(await calls(padjna, "volcano_plot_padjna"), fxNa.expected_adj, "volcano, Reset");
      assert.ok(Object.values(fxNa.expected_adj).every((d) => d === "NS"), "pipeline flags none");
      assert.match(await summary(padjna), /^0 Up · 0 Down · 0 Total/);
      // Raw p only when the reader picks it.
      await setType(padjna, "pval");
      assertCalls(await calls(padjna, "volcano_plot_padjna"), fxNa.expected_raw, "volcano, raw p");
      await reset(padjna);
      assert.ok(await padjna.isChecked("input[name='cp-ptype'][value='padj']"));
      assert.deepStrictEqual(padjna.__errors, []);
    });
    await padjna.close();

    // ---- no adjusted p-values, raw-p run ------------------------------------
    const noadj = await open(browser, "no_adjusted.html");
    const fxNoadj = await noadj.evaluate(() => window.__fixture);
    await check("a raw-p run without adjusted p-values disables the adjusted option", async () => {
      const state = await noadj.evaluate(() => {
        const padj = document.querySelector("input[name='cp-ptype'][value='padj']");
        const pval = document.querySelector("input[name='cp-ptype'][value='pval']");
        return { disabled: padj.disabled, padjChecked: padj.checked, pvalChecked: pval.checked,
                 noteShown: !document.getElementById("cp-ptype-note").hidden };
      });
      assert.deepStrictEqual(state, { disabled: true, padjChecked: false, pvalChecked: true,
                                      noteShown: true });
      await reset(noadj);
      assertCalls(await calls(noadj, "volcano_plot_noadj"), fxNoadj.expected_raw, "volcano");
      assert.ok(await noadj.isChecked("input[name='cp-ptype'][value='pval']"));
      assert.deepStrictEqual(noadj.__errors, []);
    });
    await noadj.close();
  } finally {
    await browser.close();
  }
  console.log(failures === 0 ? "\nAll cutoff-panel browser checks passed."
                             : "\n" + failures + " cutoff-panel browser check(s) failed.");
  process.exit(failures === 0 ? 0 : 1);
})().catch((err) => {
  console.error(err);
  process.exit(1);
});
