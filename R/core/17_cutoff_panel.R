# ============================================================================
# 17_cutoff_panel.R — Interactive cutoff controls for HTML reports
#
# Provides an inline control panel at the top of the DE section that lets
# users adjust log2FC and p-value cutoffs in the browser, AND switch between
# raw p-value and adjusted p-value for significance.  Volcano plots, MA plots,
# and DE summary counts update live via Plotly.react().
# ============================================================================

#' Emit the inline cutoff control panel (HTML + CSS + JS engine)
#'
#' Place this at the beginning of the Differential Expression section.
#'
#' @param default_lfc   Numeric; default log2FC cutoff (e.g. 1)
#' @param default_p     Numeric; default p-value cutoff (e.g. 0.05)
#' @param default_ptype Character; "pval" or "padj" — which p-value type is
#'                      selected by default
#' @param note          Character; the note under the controls (plain text,
#'                      escaped), for a report whose live counts are not where
#'                      the default note says. NULL keeps the default note.
#' @param p_strict      Logical; TRUE when the pipeline behind the report calls
#'                      a feature significant at p < cutoff (metabolomics and
#'                      lipidomics, \code{build_de_summary()}), FALSE when at
#'                      p <= cutoff. The panel classifies, and labels its rule,
#'                      with the same comparison so that its default state
#'                      reproduces the pipeline exactly at the boundary.
#' @param consensus_gate Logical; TRUE when the registered \code{passFlag} is
#'                      a vote across imputation runs whose fold-change cutoff
#'                      was applied within each run, never to the pooled log2FC
#'                      the plots show (proteomics multiple imputation). A
#'                      flagged point then passes the fold-change test at any
#'                      cutoff up to the default, so the default state and
#'                      Reset reproduce the pipeline's calls; a stricter cutoff
#'                      still narrows on the pooled value. FALSE (the default)
#'                      changes nothing.
#' @return Raw HTML string (use cat(...) in an asis chunk)
#' @examples
#' html <- cutoff_panel_html(default_lfc = log2(1.5), default_p = 0.05,
#'                           default_ptype = "padj", p_strict = TRUE)
cutoff_panel_html <- function(default_lfc = 1, default_p = 0.05,
                               default_ptype = "padj", note = NULL,
                               p_strict = FALSE, consensus_gate = FALSE) {
  note_html <- if (is.null(note)) {
    "Note: All primary analyses (DE tables, enrichment, exports) use the cutoffs configured at pipeline run-time. Adjusting the controls here only affects the interactive Volcano / MA plots and the live counts above."
  } else {
    htmltools::htmlEscape(paste(note, collapse = " "))
  }
  # Rounded values are for the input boxes only. The panel classifies with the
  # exact cutoffs: a |log2FC| cutoff of log2(1.5) shown as 0.585 would make the
  # default state drop features between 0.58496 and 0.585 that the pipeline
  # flagged.
  lfc_r    <- round(default_lfc, 4)
  linfc_r  <- round(2 ^ default_lfc, 4)
  p_r      <- signif(default_p, 4)
  lfc_js   <- cutoff_js_number(default_lfc)
  p_js     <- cutoff_js_number(default_p)
  strict_js <- if (isTRUE(p_strict)) "true" else "false"
  consensus_js <- if (isTRUE(consensus_gate)) "true" else "false"
  ptype    <- match.arg(default_ptype, c("pval", "padj"))
  pval_checked <- if (ptype == "pval") "checked" else ""
  padj_checked <- if (ptype == "padj") "checked" else ""

  paste0(
'<!-- ===== Cutoff Control Panel (inline, top of DE section) ===== -->
<style>
#cutoff-panel {
  margin: 16px 0 24px 0; padding: 16px 22px;
  border: 1px solid #d0d7de; border-radius: 8px;
  background: #f6f8fa;
  font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif;
  font-size: 14px;
}
#cutoff-panel .cp-title {
  margin: 0 0 12px 0; font-size: 15px; font-weight: 600; color: #24292f;
}
#cutoff-panel .cp-grid {
  display: flex; flex-wrap: wrap; gap: 20px; align-items: flex-end;
}
#cutoff-panel .cp-field { display: flex; flex-direction: column; gap: 4px; }
#cutoff-panel .cp-field > label {
  font-size: 12px; font-weight: 600; color: #57606a; text-transform: uppercase;
  letter-spacing: 0.3px;
}
#cutoff-panel .cp-radio-group {
  display: flex; gap: 14px; padding-top: 2px;
}
#cutoff-panel .cp-radio-group label {
  font-size: 13px; font-weight: 400; color: #24292f; cursor: pointer;
  display: flex; align-items: center; gap: 5px;
}
#cutoff-panel .cp-radio-group input[type="radio"] {
  accent-color: #0969da; margin: 0;
}
#cutoff-panel .cp-radio-group input[type="radio"]:disabled + span {
  color: #8c959f; text-decoration: line-through;
}
#cutoff-panel .cp-ptype-note {
  font-size: 12px; color: #9a6700;
}
#cutoff-panel input[type="number"] {
  width: 100px; padding: 5px 8px; border: 1px solid #d0d7de; border-radius: 5px;
  background: #fff; font-size: 13px; color: #24292f;
}
#cutoff-panel input[type="number"]:focus {
  outline: none; border-color: #0969da; box-shadow: 0 0 0 3px rgba(9,105,218,0.15);
}
#cutoff-panel .cp-actions {
  display: flex; align-items: center; gap: 16px; margin-top: 14px;
  padding-top: 10px; border-top: 1px solid #d8dee4;
}
#cutoff-panel button.cp-reset {
  padding: 5px 14px; border: 1px solid #d0d7de; border-radius: 5px;
  background: #fff; color: #24292f; cursor: pointer; font-size: 12px;
  font-weight: 500;
}
#cutoff-panel button.cp-reset:hover { background: #f3f4f6; }
#cutoff-panel .cp-summary {
  font-size: 13px; color: #57606a;
}
#cutoff-panel .cp-summary .de-up   { color: #cf222e; font-weight: 600; }
#cutoff-panel .cp-summary .de-down { color: #0969da; font-weight: 600; }
#cutoff-panel .cp-summary .de-total { font-weight: 600; color: #24292f; }
#cutoff-panel .cp-note {
  margin: 12px 0 0 0; padding: 8px 12px;
  font-size: 12px; color: #57606a; font-style: italic;
  background: #fff8e1; border-left: 3px solid #f0b429; border-radius: 4px;
}
</style>

<div id="cutoff-panel">
<div class="cp-title">DE Cutoff Controls</div>
<div class="cp-grid">
<div class="cp-field">
<label>Significance metric</label>
<div class="cp-radio-group">
<label><input type="radio" name="cp-ptype" value="pval" ', pval_checked, '><span>P-value</span></label>
<label><input type="radio" name="cp-ptype" value="padj" ', padj_checked, '><span>Adjusted P-value</span></label>
</div>
<span class="cp-ptype-note" id="cp-ptype-note" hidden>Adjusted p-values are not available for these plots, so that option is disabled.</span>
</div>
<div class="cp-field">
<label>P-value threshold</label>
<input type="number" id="cp-pval-num" min="0.0001" max="1" step="0.005" value="', p_r, '">
</div>
<div class="cp-field">
<label>|log2FC| threshold</label>
<input type="number" id="cp-lfc-num" min="0" max="10" step="0.1" value="', lfc_r, '">
</div>
<div class="cp-field">
<label>Linear FC threshold</label>
<input type="number" id="cp-linfc-num" min="1" max="1024" step="0.1" value="', linfc_r, '">
</div>
</div>
<div class="cp-actions">
<button class="cp-reset" onclick="window.__cutoffReset()">Reset to defaults</button>
<span class="cp-summary" id="cp-global-summary"></span>
</div>
<p class="cp-note">', note_html, '</p>
</div>

<script>
(function() {
  "use strict";

  // --- Registry ---
  window.__cutoffPlots = window.__cutoffPlots || {};

  var DEFAULT_LFC   = ', lfc_js, ';
  var DEFAULT_PVAL  = ', p_js, ';
  var DEFAULT_PTYPE = "', ptype, '";
  // What the input boxes show for the defaults; the state keeps the exact values.
  var DEFAULT_LFC_SHOWN  = ', lfc_r, ';
  var DEFAULT_PVAL_SHOWN = ', p_r, ';
  // p < cutoff (true) or p <= cutoff (false): the comparison of the pipeline
  // behind this report.
  var P_STRICT      = ', strict_js, ';
  // The pass flag is a vote across imputation runs (see classify()).
  var CONSENSUS_GATE = ', consensus_js, ';
  var currentLfc    = DEFAULT_LFC;
  var currentPval   = DEFAULT_PVAL;
  var currentPtype  = DEFAULT_PTYPE;  // "pval" or "padj"
  var debounceTimer = null;

  // --- DOM refs ---
  var lfcNum, linfcNum, pvalNum;

  // --- Sync helpers between |log2FC| and Linear FC fields ---
  // currentLfc is the |log2FC| magnitude (always >= 0). The two helpers
  // simply mirror currentLfc into the corresponding input box — they do
  // NOT recompute, since the input handlers already converted/clamped.
  //   |log2FC| = log2(linearFC)   (always >= 0 when linearFC >= 1)
  //   linearFC = 2^|log2FC|       (always >= 1)
  function syncLinearFromLog() {
    if (linfcNum) linfcNum.value = Math.pow(2, Math.abs(currentLfc)).toFixed(3);
  }
  function syncLogFromLinear() {
    if (lfcNum) lfcNum.value = Math.abs(currentLfc).toFixed(3);
  }

  function initControls() {
    lfcNum   = document.getElementById("cp-lfc-num");
    linfcNum = document.getElementById("cp-linfc-num");
    pvalNum  = document.getElementById("cp-pval-num");
    if (!lfcNum) return;

    lfcNum.addEventListener("input", function() {
      var v = parseFloat(this.value);
      currentLfc = isFinite(v) ? Math.abs(v) : 0;
      syncLinearFromLog();
      debouncedUpdate();
    });
    if (linfcNum) {
      linfcNum.addEventListener("input", function() {
        var lin = parseFloat(this.value);
        if (!isFinite(lin) || lin <= 0) return;
        // Threshold semantics: linearFC < 1 is meaningless; clamp.
        var linClamped = Math.max(lin, 1);
        currentLfc = Math.log(linClamped) / Math.LN2;
        syncLogFromLinear();
        debouncedUpdate();
      });
    }
    pvalNum.addEventListener("input", function() {
      currentPval = parseFloat(this.value) || 0.05;
      debouncedUpdate();
    });

    // Radio buttons for pval/padj
    var radios = document.querySelectorAll("input[name=\'cp-ptype\']");
    for (var r = 0; r < radios.length; r++) {
      radios[r].addEventListener("change", function() {
        currentPtype = this.value;
        debouncedUpdate();
      });
    }

    // No adjusted p-value in any registered plot (no column, or one that is
    // all missing): on the adjusted rule nothing can be significant. Where
    // that is not the configured rule, disable the option. Where it is, keep
    // it, so that the default state and Reset still show the result of the
    // pipeline, in which no feature passed; raw p is then only ever picked by
    // the reader, never a silent substitute. Say which, either way.
    if (!adjustedAvailable()) {
      var ptypeNote = document.getElementById("cp-ptype-note");
      if (DEFAULT_PTYPE === "pval") {
        for (var k = 0; k < radios.length; k++) {
          radios[k].disabled = (radios[k].value === "padj");
        }
      } else if (ptypeNote) {
        ptypeNote.textContent = "No adjusted p-values are available for these plots: on the " +
          "adjusted p-value, the rule this run was configured with, no feature is significant.";
      }
      if (ptypeNote) ptypeNote.hidden = false;
    }
  }

  // --- Is any adjusted p-value registered? ---
  // True when nothing is registered yet, so a report without plots keeps its
  // controls as they are.
  function adjustedAvailable() {
    var anyPlot = false;
    for (var plotId in window.__cutoffPlots) {
      anyPlot = true;
      var adj = window.__cutoffPlots[plotId].data.adjPval;
      if (!adj) continue;
      for (var i = 0; i < adj.length; i++) {
        if (adj[i] !== null) return true;
      }
    }
    return !anyPlot;
  }

  function debouncedUpdate() {
    clearTimeout(debounceTimer);
    debounceTimer = setTimeout(updateAllPlots, 100);
  }

  // --- Get the p-value for a point based on current ptype ---
  // With the adjusted p-value selected, a point without one has no p-value and
  // is not significant. The raw p-value is never used in its place: it is
  // smaller, so it would call features the adjusted rule excludes.
  function getPval(data, idx) {
    if (currentPtype === "padj") {
      return data.adjPval ? data.adjPval[idx] : null;
    }
    return data.pval[idx];
  }

  function passesP(pval, pCut) {
    return P_STRICT ? pval < pCut : pval <= pCut;
  }

  // --- Classify a point ---
  // When passFlag is available (imputation-consensus pipelines), a point must
  // also have passFlag===1 to be called significant. The flag is a hard gate at
  // every setting, so a report sends it only for a criterion the panel cannot
  // recompute (a vote across imputation runs), never for a flag that is only
  // the configured cutoffs: that would stop the controls from adding anything.
  //
  // passFlag is undefined only when the pipeline supplied no flag column at all.
  // A null element is NOT the same thing: the pipeline wrote NA there, which
  // means "did not pass". Treating null as "no flag available" let a feature
  // qualify on its p-value alone and made the live counts disagree with the
  // static table by one.
  //
  // Under a consensus gate the pipeline applied the fold-change cutoff within
  // each imputation run, never to the pooled log2FC registered here. Up to the
  // default cutoff a flagged point therefore passes that test, so the default
  // state and Reset show the calls of the pipeline; a stricter cutoff narrows on
  // the pooled value. The gate itself never opens.
  function classify(logFC, pval, lfcCut, pCut, passFlag) {
    if (passFlag !== undefined && passFlag !== 1) return "NS";
    var lfcOk = Math.abs(logFC) >= lfcCut ||
      (CONSENSUS_GATE && passFlag === 1 && lfcCut <= DEFAULT_LFC);
    if (pval !== null && pval !== undefined && !isNaN(pval) && passesP(pval, pCut) && lfcOk) {
      // An exact zero is "Up", as the pipelines store it (signed linear FC +1).
      return logFC >= 0 ? "Up" : "Down";
    }
    return "NS";
  }

  // --- Rebuild a single plot ---
  function rebuildPlot(plotId) {
    var reg = window.__cutoffPlots[plotId];
    if (!reg) return { up: 0, down: 0 };

    var el = document.getElementById(plotId);
    if (!el) return { up: 0, down: 0 };
    // Wrapper div fallback (metabolomics wraps plotly in a container div)
    if (!el.data && !el._fullLayout) {
      var child = el.querySelector(".js-plotly-plot");
      if (child) el = child;
    }
    if (!el || typeof Plotly === "undefined") return { up: 0, down: 0 };

    var data  = reg.data;
    var type  = reg.plotType;     // "volcano" or "ma"
    var label = reg.entityLabel;  // "Protein", "Gene", "Metabolite"
    var ycap  = reg.ycap || null;

    // Separate points into 3 groups
    var groups = { NS: [], Down: [], Up: [] };
    for (var i = 0; i < data.name.length; i++) {
      var lfc_i = data.logFC[i];
      if (lfc_i === null || isNaN(lfc_i)) continue;
      var pval_i = getPval(data, i);
      // Only report "no flag" when the whole array is absent; a null element is
      // a real NA from the pipeline and must reach classify() as null.
      var pf_i = data.passFlag ? data.passFlag[i] : undefined;
      var dir = classify(lfc_i, pval_i, currentLfc, currentPval, pf_i);
      groups[dir].push(i);
    }

    var colors = { NS: "rgba(179,179,179,0.6)", Down: "rgba(0,0,255,0.6)", Up: "rgba(255,0,0,0.6)" };
    var traces = [];

    // Determine y-axis p-value label
    var pLabel = currentPtype === "padj" ? "adj.P.Val" : "P.Value";

    ["NS", "Down", "Up"].forEach(function(dir) {
      var idx = groups[dir];
      var x = [], y = [], text = [];
      for (var j = 0; j < idx.length; j++) {
        var ii = idx[j];
        var lfc_j  = data.logFC[ii];
        var pval_j = getPval(data, ii);
        var nm     = data.name[ii] || "";

        if (type === "volcano") {
          x.push(lfc_j);
          var nlogp = -Math.log10(Math.max(pval_j || 1, 1e-300));
          if (ycap !== null) nlogp = Math.min(nlogp, ycap);
          y.push(nlogp);
        } else {
          // MA plot: x = avgExpr, y = logFC
          x.push(data.avgExpr ? data.avgExpr[ii] : 0);
          y.push(lfc_j);
        }

        // Build hover text
        var hoverParts = [label + ": " + nm,
                          "log2FC: " + lfc_j.toFixed(3)];
        // Show both p-values in hover when available
        if (data.pval[ii] !== null) {
          hoverParts.push("P.Value: " + data.pval[ii].toExponential(3));
        }
        if (data.adjPval && data.adjPval[ii] !== null) {
          hoverParts.push("adj.P.Val: " + data.adjPval[ii].toExponential(3));
        }
        if (type === "ma" && data.avgExpr) {
          hoverParts.push((data.avgExprLabel || "AvgExpr") + ": " + (data.avgExpr[ii] || 0).toFixed(3));
        }
        text.push(hoverParts.join("<br>"));
      }

      var legendLabel = dir + " (" + idx.length + ")";
      traces.push({
        x: x, y: y, text: text,
        type: "scatter", mode: "markers",
        marker: { color: colors[dir], size: 5 },
        name: legendLabel,
        hoverinfo: "text",
        showlegend: true
      });
    });

    // Build threshold shapes
    var shapes = [];
    if (type === "volcano") {
      shapes.push(
        { type: "line", x0: -currentLfc, x1: -currentLfc, y0: 0, y1: 1, yref: "paper",
          line: { dash: "dash", color: "rgba(0,0,0,0.4)", width: 1 } },
        { type: "line", x0: currentLfc, x1: currentLfc, y0: 0, y1: 1, yref: "paper",
          line: { dash: "dash", color: "rgba(0,0,0,0.4)", width: 1 } },
        { type: "line", x0: 0, x1: 1, xref: "paper",
          y0: -Math.log10(Math.max(currentPval, 1e-300)),
          y1: -Math.log10(Math.max(currentPval, 1e-300)),
          line: { dash: "dash", color: "rgba(0,0,0,0.4)", width: 1 } }
      );
    } else {
      // MA: horizontal lines at +/- lfc, plus y=0
      shapes.push(
        { type: "line", x0: 0, x1: 1, xref: "paper", y0: -currentLfc, y1: -currentLfc,
          line: { dash: "dash", color: "rgba(0,0,0,0.3)", width: 1 } },
        { type: "line", x0: 0, x1: 1, xref: "paper", y0: currentLfc, y1: currentLfc,
          line: { dash: "dash", color: "rgba(0,0,0,0.3)", width: 1 } },
        { type: "line", x0: 0, x1: 1, xref: "paper", y0: 0, y1: 0,
          line: { color: "rgba(0,0,0,0.2)", width: 1 } }
      );
    }

    // Preserve existing annotations (from gene search/highlight)
    var existingAnnotations = [];
    try {
      if (el._fullLayout && el._fullLayout.annotations) {
        existingAnnotations = el._fullLayout.annotations.map(function(a) {
          return Object.assign({}, a);
        });
      }
    } catch(e) {}

    var layout = Object.assign({}, el.layout || {});
    layout.shapes = shapes;
    layout.annotations = existingAnnotations;
    // Update y-axis label for volcano
    if (type === "volcano") {
      layout.yaxis = Object.assign({}, layout.yaxis || {});
      layout.yaxis.title = "-log10(" + pLabel + ")";
    }

    Plotly.react(el, traces, layout);

    return { up: groups.Up.length, down: groups.Down.length };
  }

  // --- Update all registered plots + summary spans ---
  function updateAllPlots() {
    var totalUp = 0, totalDown = 0;
    var contrastCounts = {};

    for (var plotId in window.__cutoffPlots) {
      var reg = window.__cutoffPlots[plotId];
      var counts = rebuildPlot(plotId);

      var cname = reg.contrast || "";
      if (cname) {
        if (!contrastCounts[cname]) contrastCounts[cname] = { up: 0, down: 0 };
        // Only count volcano plots to avoid double-counting (MA has same data)
        if (reg.plotType === "volcano") {
          contrastCounts[cname].up   += counts.up;
          contrastCounts[cname].down += counts.down;
          totalUp   += counts.up;
          totalDown += counts.down;
        }
      }
    }

    // Update global summary line
    var summEl = document.getElementById("cp-global-summary");
    if (summEl) {
      var ptypeLabel = currentPtype === "padj" ? "adj. p" : "p";
      var pSign = P_STRICT ? " &lt; " : " &le; ";
      summEl.innerHTML =
        "<span class=\\"de-up\\">" + totalUp + " Up</span> &middot; " +
        "<span class=\\"de-down\\">" + totalDown + " Down</span> &middot; " +
        "<span class=\\"de-total\\">" + (totalUp + totalDown) + " Total</span>" +
        " <span style=\\"color:#8b949e;\\">(|log2FC| &ge; " + currentLfc.toFixed(2) +
        ", " + ptypeLabel + pSign + (currentPval < 0.01 ? currentPval.toExponential(2) : currentPval.toFixed(4)) + ")</span>";
    }

    // Update per-contrast DE summary spans
    var spans = document.querySelectorAll(".cutoff-de-count");
    for (var s = 0; s < spans.length; s++) {
      var span = spans[s];
      var contrast = span.getAttribute("data-contrast");
      if (contrast && contrastCounts[contrast]) {
        var cc = contrastCounts[contrast];
        var upEl = span.querySelector(".de-up-count");
        var dnEl = span.querySelector(".de-down-count");
        var ttEl = span.querySelector(".de-total-count");
        if (upEl) upEl.textContent = cc.up;
        if (dnEl) dnEl.textContent = cc.down;
        if (ttEl) ttEl.textContent = cc.up + cc.down;
      }
    }
  }

  // --- Reset ---
  window.__cutoffReset = function() {
    currentLfc   = DEFAULT_LFC;
    currentPval  = DEFAULT_PVAL;
    currentPtype = DEFAULT_PTYPE;
    if (lfcNum) {
      // Show the rounded defaults; setting .value fires no input event, so the
      // exact cutoffs above stay in force.
      lfcNum.value  = DEFAULT_LFC_SHOWN;
      pvalNum.value = DEFAULT_PVAL_SHOWN;
      syncLinearFromLog();
    }
    // Reset radio buttons
    var radios = document.querySelectorAll("input[name=\'cp-ptype\']");
    for (var r = 0; r < radios.length; r++) {
      radios[r].checked = (radios[r].value === DEFAULT_PTYPE);
    }
    updateAllPlots();
  };

  // --- Init on DOM ready ---
  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", initControls);
  } else {
    initControls();
  }
})();
</script>
')
}


#' Register a plot for interactive cutoff updates
#'
#' Emits a <script> tag that stores the plot's raw point data as JSON into
#' window.__cutoffPlots[plot_id], enabling the cutoff panel JS to rebuild
#' traces when thresholds change.
#'
#' @param plot_id       Character; the HTML element ID of the plotly div
#' @param point_data_df Data frame with columns: name, logFC, pval;
#'                      optionally: adjPval, avgExpr, avgExprLabel
#' @param plot_type     "volcano" or "ma"
#' @param entity_label  "Protein", "Gene", or "Metabolite"
#' @param contrast      Character; contrast name (for linking to summary spans)
#' @param ycap          Numeric or NULL; y-axis cap for volcano plots
#' @return Raw HTML string (use cat(...) in asis chunk)
cutoff_register_plot <- function(plot_id, point_data_df, plot_type = "volcano",
                                  entity_label = "Protein", contrast = "",
                                  ycap = NULL) {
  df <- point_data_df

  # Every value must parse back to the double the pipeline compared. jsonlite's
  # default (4 decimals) decides threshold comparisons by rounding: an adjusted
  # p of 0.05004524 serialised as 0.0500 satisfies "pval <= 0.05" in the
  # browser even though the pipeline correctly excluded it. Even digits = NA
  # writes only 15 significant digits, which does not always round-trip, so
  # the values go through cutoff_js_numbers(). Same hazard for logFC.
  to_json_exact <- function(x) {
    paste0("[", paste(cutoff_js_numbers(x), collapse = ","), "]")
  }

  js_name    <- jsonlite::toJSON(as.character(df$name), auto_unbox = FALSE)
  js_logFC   <- to_json_exact(df$logFC)
  js_pval    <- to_json_exact(df$pval)

  js_avgExpr <- "null"
  js_avgExprLabel <- "null"
  if ("avgExpr" %in% names(df)) {
    js_avgExpr <- jsonlite::toJSON(as.numeric(df$avgExpr), auto_unbox = FALSE, na = "null")
    js_avgExprLabel <- jsonlite::toJSON(
      if ("avgExprLabel" %in% names(df)) df$avgExprLabel[1] else "AvgExpr",
      auto_unbox = TRUE
    )
  }

  js_adjPval <- "null"
  if ("adjPval" %in% names(df)) {
    js_adjPval <- to_json_exact(df$adjPval)
  }

  # Optional imputation-consensus pass flag (proteomics: pass.imputs column).
  # When present, the cutoff panel ANDs this flag with the slider thresholds
  # at every setting. Send it only for a criterion the panel cannot recompute;
  # a flag that is only the configured cutoffs would freeze the plot.
  js_passFlag <- "null"
  if ("passFlag" %in% names(df)) {
    # Convert to 1/0/null for JS
    pf <- df$passFlag
    pf_num <- ifelse(is.na(pf), NA_real_, ifelse(pf == 1 | pf == TRUE, 1, 0))
    js_passFlag <- jsonlite::toJSON(as.numeric(pf_num), auto_unbox = FALSE, na = "null")
  }

  js_ycap <- if (is.null(ycap)) "null" else as.character(ycap)

  sprintf('
<script>
(function() {
  window.__cutoffPlots = window.__cutoffPlots || {};
  window.__cutoffPlots["%s"] = {
    plotType: "%s",
    entityLabel: "%s",
    contrast: "%s",
    ycap: %s,
    data: {
      name: %s,
      logFC: %s,
      pval: %s,
      avgExpr: %s,
      avgExprLabel: %s,
      adjPval: %s,
      passFlag: %s
    }
  };
})();
</script>',
    plot_id, plot_type, entity_label, contrast, js_ycap,
    js_name, js_logFC, js_pval, js_avgExpr, js_avgExprLabel, js_adjPval, js_passFlag)
}


#' Emit a DE summary count span that the cutoff panel JS can update
#'
#' @param contrast_name  Character; the contrast identifier
#' @param n_up           Integer; initial up-regulated count
#' @param n_down         Integer; initial down-regulated count
#' @param entity         Character; "proteins", "genes", or "metabolites"
#' @return Raw HTML string
cutoff_summary_span <- function(contrast_name, n_up, n_down, entity = "features") {
  total <- n_up + n_down
  sprintf(
    paste0('<span class="cutoff-de-count" data-contrast="%s">',
           '<span class="de-up-count" style="color:#c0392b;font-weight:600;">%d</span> up / ',
           '<span class="de-down-count" style="color:#2980b9;font-weight:600;">%d</span> down / ',
           '<span class="de-total-count" style="font-weight:600;">%d</span> total %s',
           '</span>'),
    htmltools::htmlEscape(contrast_name), n_up, n_down, total, entity
  )
}


#' Write numbers as JavaScript literals that parse back to the same doubles
#'
#' Each value gets the fewest significant digits (15 to 17) that round-trip,
#' so 0.05 stays "0.05" while log2(1.5) keeps every digit a comparison in the
#' browser needs. jsonlite's \code{digits = NA} writes 15 digits, which does not
#' always round-trip. Missing and non-finite values are written as
#' \code{null}.
#'
#' @param x Numeric vector.
#' @return Character vector the length of \code{x}.
#' @examples
#' cutoff_js_numbers(c(0.05, log2(1.5), NA))  # "0.05", every digit log2(1.5) needs, "null"
cutoff_js_numbers <- function(x) {
  x <- as.numeric(x)
  out <- rep("null", length(x))
  todo <- is.finite(x)
  for (digits in 15:17) {
    if (!any(todo)) break
    s <- sprintf(paste0("%.", digits, "g"), x[todo])
    exact <- as.numeric(s) == x[todo]
    if (digits == 17L) exact[] <- TRUE
    out[todo][exact] <- s[exact]
    todo[todo] <- !exact
  }
  out
}


#' Write one number as a JavaScript literal that parses back to the same double
#'
#' @param x A single finite number.
#' @return Character scalar (see \code{cutoff_js_numbers()}).
#' @examples
#' cutoff_js_number(0.05)       # "0.05"
#' cutoff_js_number(log2(1.5))  # all the digits of log2(1.5)
cutoff_js_number <- function(x) {
  x <- as.numeric(x)
  if (length(x) != 1L || !is.finite(x)) {
    stop("cutoff_js_number(): expected one finite number, got ",
         paste(format(x), collapse = ", "), ".", call. = FALSE)
  }
  cutoff_js_numbers(x)
}


#' Point data for a cutoff-panel registration, from one exact DE table
#'
#' The panel classifies points in the browser, so it must be given the
#' statistics the pipeline flagged features with. This reads them from a
#' per-contrast DE table as the DE engines return it (\code{feature_id},
#' \code{logFC}, \code{P.Value}, optionally \code{adj.P.Val} and
#' \code{AveExpr}) and never from a summary table, where the fold change is
#' kept only as a linear fold change rounded to 3 significant digits.
#'
#' @param de_table    Per-contrast DE table with at least \code{feature_id},
#'   \code{logFC} and \code{P.Value}.
#' @param labels      Character vector of point labels, one per row of
#'   \code{de_table} (e.g. resolved metabolite names). Defaults to the
#'   feature IDs.
#' @param include_avg Logical; TRUE adds \code{avgExpr} from \code{AveExpr}
#'   (NA when the table has none), for an MA-plot registration.
#' @return data.frame(name, logFC, pval[, adjPval][, avgExpr]) in the row order
#'   of \code{de_table}, ready for \code{cutoff_register_plot()}. \code{adjPval}
#'   is present only when the table has \code{adj.P.Val}. The panel never
#'   falls back to raw p-values for a missing adjusted one; with no adjusted
#'   p-value at all it disables that option, unless it is the configured rule.
#' @examples
#' tbl <- data.frame(feature_id = c("F1", "F2"), logFC = c(0.5849, -2),
#'                   P.Value = c(0.001, 0.02), adj.P.Val = c(0.01, 0.04))
#' cutoff_points_from_de_table(tbl, labels = c("Metabolite A", "Metabolite B"))
cutoff_points_from_de_table <- function(de_table, labels = NULL, include_avg = FALSE) {
  needed <- c("feature_id", "logFC", "P.Value")
  missing_cols <- setdiff(needed, colnames(de_table))
  if (length(missing_cols) > 0) {
    stop("cutoff_points_from_de_table(): the DE table has no column ",
         paste(missing_cols, collapse = ", "), ". Pass a per-contrast table from ",
         "de_res$de_tables, not the wide summary.", call. = FALSE)
  }
  if (is.null(labels)) labels <- de_table$feature_id
  if (length(labels) != nrow(de_table)) {
    stop("cutoff_points_from_de_table(): ", length(labels), " labels for ",
         nrow(de_table), " DE table rows.", call. = FALSE)
  }
  out <- data.frame(name  = as.character(labels),
                    logFC = as.numeric(de_table$logFC),
                    pval  = as.numeric(de_table$P.Value),
                    stringsAsFactors = FALSE)
  if ("adj.P.Val" %in% colnames(de_table)) out$adjPval <- as.numeric(de_table$adj.P.Val)
  if (isTRUE(include_avg)) {
    out$avgExpr <- if ("AveExpr" %in% colnames(de_table)) as.numeric(de_table$AveExpr) else NA_real_
  }
  out
}
