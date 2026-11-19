@echo off
setlocal
cd /d "%~dp0"
echo Solar Flare — native desktop diagnostics (no browser)
if not exist "app.py" (
    echo ERROR: Place the patch into the EXISTING folder with app.py
    pause
    exit /b 1
)
where py >nul 2>nul
if not errorlevel 1 (
    py -3 "%~dp0launch_solar_flare.py"
) else (
    python "%~dp0launch_solar_flare.py"
)
echo.
echo See solar_flare_startup.log if the app did not open.
pause
