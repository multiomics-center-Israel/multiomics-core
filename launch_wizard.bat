@echo off
:: ============================================================
:: multiomics-core - Launch Config Wizard
:: Double-click this file to open the wizard in your browser.
:: Bypasses renv activation for fast startup (~3s vs ~15s).
:: ============================================================
cd /d "%~dp0"
title Multiomics Pipeline

:: The wizard is discontinued: show where to go instead and stop. The launch
:: code below is kept for now and is not reached.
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

:: If the bundled portable pandoc is present, point rmarkdown at it.
:: This avoids "error 127" when the install path contains spaces, since
:: RSTUDIO_PANDOC gets propagated verbatim and rmarkdown quotes it properly.
if exist "%~dp0tools\pandoc\pandoc.exe" (
    set "RSTUDIO_PANDOC=%~dp0tools\pandoc"
)

echo.
echo   Starting wizard - your browser will open shortly...
echo.
Rscript --vanilla run.R --wizard
if errorlevel 1 (
    echo.
    echo Something went wrong. Make sure R is installed and renv packages are restored.
    echo Run install.bat first if this is a fresh setup.
    pause
)
