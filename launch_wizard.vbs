' ============================================================
' multiomics-core - former Config Wizard launcher
' The wizard has been removed. This launcher is kept so existing desktop
' shortcuts show where to go instead.
' ============================================================
Dim WshShell
Set WshShell = CreateObject("WScript.Shell")

' The wizard is discontinued: show where to go instead and stop.
WshShell.Popup "The configuration wizard is discontinued." & vbCrLf & vbCrLf & "Copy the template for your analysis from config\templates\ to your project folder, edit it, and run from this folder:" & vbCrLf & vbCrLf & "Rscript run.R --config C:\path\to\config.yaml" & vbCrLf & vbCrLf & "See README.md and docs\onboarding.md (section 3).", 0, "Multiomics Pipeline", 48
WScript.Quit 1
