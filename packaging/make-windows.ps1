# Make the Windows releases from Windows: a portable .zip and, when Inno
# Setup is installed, a setup.exe. Run from the app folder:
#
#     packaging\make-windows.ps1
$ErrorActionPreference = "Stop"
$here = Split-Path -Parent $PSScriptRoot
$ver = (Get-Content "$here\Cargo.toml" |
        Select-String -Pattern '^version = "(.*)"').Matches[0].Groups[1].Value
$bin = "$here\target\release\plasmid_studio.exe"
$dist = "$here\dist"
New-Item -ItemType Directory -Force -Path $dist | Out-Null

if (-not (Test-Path $bin)) { cargo build --release }

# the portable build: the program and its icon, nothing to install
$stage = Join-Path $env:TEMP "plasmid-studio-$ver"
Remove-Item -Recurse -Force $stage -ErrorAction SilentlyContinue
New-Item -ItemType Directory -Force -Path $stage | Out-Null
Copy-Item $bin, "$here\packaging\icons\plasmid-studio.ico", "$here\BUILD.md" $stage
Compress-Archive -Force -Path (Join-Path $stage "*") `
    -DestinationPath "$dist\plasmid-studio-$ver-windows-x64.zip"
Write-Output "built dist\plasmid-studio-$ver-windows-x64.zip"

# the installer, if Inno Setup is on this machine
$iscc = Get-Command iscc.exe -ErrorAction SilentlyContinue
if ($iscc) {
    $tmp = "$here\packaging\windows\setup-$ver.iss"
    (Get-Content "$here\packaging\windows\plasmid-studio.iss") -replace '@VERSION@', $ver |
        Set-Content $tmp
    & $iscc.Source $tmp
    Remove-Item -Force $tmp
    Write-Output "built dist\plasmid-studio-$ver-windows-setup.exe"
} else {
    Write-Warning "Inno Setup (iscc.exe) was not found, so only the .zip was made."
}
