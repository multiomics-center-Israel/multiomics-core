@echo off
:: ============================================================
:: multiomics-core - former Config Wizard launcher
:: The wizard has been removed. This launcher is kept so existing
:: shortcuts show where to go instead.
:: ============================================================
cd /d "%~dp0"
title Multiomics Pipeline

:: The wizard is discontinued: show where to go instead and stop.
echo.
echo   The configuration wizard is discontinued.
echo.
echo   To set up a project, copy the template for your analysis from
echo   config\templates\ to your project folder, edit it, and run from
echo   this folder:
echo.
echo       Rscript run.R --config C:\path\to\config.yaml
echo.
echo   See README.md and docs\onboarding.md (section 3).
echo.
pause
exit /b 1
