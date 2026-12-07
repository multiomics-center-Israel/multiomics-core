@echo off
:: ============================================================
:: multiomics-core - Configure Wizard Defaults
::
:: Run this once during installation to customize the wizard
:: for a specific lab/center. Sets which modes are available,
:: default values, theme, etc.
:: ============================================================

cd /d "%~dp0"

:: The wizard is discontinued: show where to go instead and stop. The
:: configuration code below is kept for now and is not reached.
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

echo.
echo ===========================================================
echo   multiomics-core - Wizard Configuration
echo ===========================================================
echo.
echo This will customize the wizard defaults for this installation.
echo You can re-run this anytime to change settings.
echo.

Rscript --vanilla configure_wizard.R

if errorlevel 1 (
    echo.
    echo Configuration failed. Make sure R is installed.
    pause
    exit /b 1
)

echo.
pause
