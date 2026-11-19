@echo off
setlocal
cd /d "%~dp0"
echo Solar Flare - shortcut repair for your EXISTING installation
echo Your data, app.py, templates, and processing scripts will NOT be changed.
if not exist "app.py" (
  echo ERROR: app.py is missing from this folder.
  echo Extract all patch files into the folder with your existing app.py.
  pause
  exit /b 1
)
powershell.exe -NoProfile -ExecutionPolicy Bypass -File "%~dp0repair_shortcut.ps1"
if errorlevel 1 (
  echo.
  echo Shortcut repair failed. Please send a screenshot of the message above.
  pause
  exit /b 1
)
echo.
echo Done. Find "Solar Flare Processor" on your Desktop and open it.
pause
