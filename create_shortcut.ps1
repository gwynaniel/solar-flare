# Run this script once to create a desktop shortcut.
# Usage: Right-click → Run with PowerShell

$AppDir   = Split-Path -Parent $MyInvocation.MyCommand.Path
$Launcher = Join-Path $AppDir "run_app.pyw"
$IconFile = Join-Path $AppDir "icon.ico"
$Desktop  = [Environment]::GetFolderPath("Desktop")
$ShortcutPath = Join-Path $Desktop "Solar Flare Processor.lnk"

# Find pythonw.exe (no console window)
$PythonW = (Get-Command pythonw.exe -ErrorAction SilentlyContinue)?.Source
if (-not $PythonW) {
    $PythonW = (Get-Command python.exe -ErrorAction SilentlyContinue)?.Source
}
if (-not $PythonW) {
    Write-Host "Python not found in PATH. Install Python and try again." -ForegroundColor Red
    Pause; exit 1
}

$WScript = New-Object -ComObject WScript.Shell
$Shortcut = $WScript.CreateShortcut($ShortcutPath)
$Shortcut.TargetPath       = $PythonW
$Shortcut.Arguments        = "`"$Launcher`""
$Shortcut.WorkingDirectory = $AppDir
$Shortcut.Description      = "Solar Flare DAT Processor"
if (Test-Path $IconFile) {
    $Shortcut.IconLocation = "$IconFile,0"
}
$Shortcut.Save()

Write-Host "Shortcut created: $ShortcutPath" -ForegroundColor Green
Pause
