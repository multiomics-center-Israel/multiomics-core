#!/usr/bin/env Rscript
# ============================================================
# Former wizard configuration. The wizard has been removed; this file is kept
# so `Rscript configure_wizard.R` shows where to go instead.
# ============================================================

# The wizard is discontinued: say where to go instead and stop.
cat("\n  The configuration wizard is discontinued, so there is nothing to configure.\n\n",
    "  To set up a project, copy a template from config/templates/, edit it,\n",
    "  and run it with:  Rscript run.R --config /path/to/config.yaml\n\n", sep = "")
quit(save = "no", status = 1L)
