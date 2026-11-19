# Repair only the Desktop shortcut for the EXISTING Solar Flare folder.
# Windows PowerShell 5.1-compatible; no administrator rights required.
$ErrorActionPreference = 'Stop'
$AppDir = Split-Path -Parent $MyInvocation.MyCommand.Path
$Launcher = Join-Path $AppDir 'run_app.pyw'
$IconFile = Join-Path $AppDir 'icon.ico'
if (-not (Test-Path -LiteralPath (Join-Path $AppDir 'app.py'))) {
    throw 'app.py not found. Extract this patch into the CURRENT Solar Flare program directory.'
}
if (-not (Test-Path -LiteralPath $Launcher)) { throw 'run_app.pyw is missing.' }
if (-not (Test-Path -LiteralPath $IconFile)) { throw 'icon.ico is missing.' }

# Prefer the python.exe installed by the Python Launcher, if available.
$PythonExe = $null
$PyLauncher = Get-Command 'py.exe' -ErrorAction SilentlyContinue
if ($PyLauncher) {
    try {
        $pathFromPy = (& $PyLauncher.Source -3 -c 'import sys; print(sys.executable)' 2>$null | Select-Object -First 1)
        if ($LASTEXITCODE -eq 0 -and $pathFromPy -and (Test-Path -LiteralPath $pathFromPy)) {
            $PythonExe = [string]$pathFromPy
        }
    } catch { }
}
if (-not $PythonExe) {
    $cmd = Get-Command 'python.exe' -ErrorAction SilentlyContinue
    if ($cmd -and (Test-Path -LiteralPath $cmd.Source)) { $PythonExe = $cmd.Source }
}
if (-not $PythonExe) {
    throw 'Python was not found. Your existing Python installation must be accessible before the shortcut can be repaired.'
}
$PythonW = Join-Path (Split-Path -Parent $PythonExe) 'pythonw.exe'
if (-not (Test-Path -LiteralPath $PythonW)) { $PythonW = $PythonExe }

$Desktop = [Environment]::GetFolderPath('DesktopDirectory')
if (-not $Desktop -or -not (Test-Path -LiteralPath $Desktop)) {
    throw 'Desktop folder was not found.'
}
$ShortcutFile = Join-Path $Desktop 'Solar Flare Processor.lnk'
$Shell = New-Object -ComObject WScript.Shell
$Link = $Shell.CreateShortcut($ShortcutFile)
$Link.TargetPath = $PythonW
$Link.Arguments = '"' + $Launcher + '"'
$Link.WorkingDirectory = $AppDir
$Link.Description = 'Solar Flare - spectral analysis'
$Link.IconLocation = $IconFile + ',0'
$Link.Save()
Write-Host ('Shortcut repaired: ' + $ShortcutFile)
Write-Host ('Python: ' + $PythonW)
Write-Host ('Icon: ' + $IconFile)
