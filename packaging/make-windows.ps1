# Build the release .exe and make the Windows releases from it: a portable
# .zip and, when Inno Setup is installed, a setup.exe. Run from the app folder:
#
#     packaging\make-windows.ps1
$ErrorActionPreference = "Stop"
$here = Split-Path -Parent $PSScriptRoot
$ver = (Get-Content "$here\Cargo.toml" |
        Select-String -Pattern '^version = "(.*)"').Matches[0].Groups[1].Value
$bin = "$here\target\release\plasmid_studio.exe"
$dist = "$here\dist"
New-Item -ItemType Directory -Force -Path $dist | Out-Null

# Keep the builder's folders out of the .exe, as clean-paths.sh does on Linux
# and macOS: Rust records source paths for panic messages, so without this the
# .exe contains the user folder (from .cargo) and the full path of this
# checkout. Each is rewritten to a neutral path. Cargo's encoded form, with
# character 0x1f between flags, copes with spaces in a path. Any RUSTFLAGS
# you set yourself are kept.
$cargoHome = if ($env:CARGO_HOME) { $env:CARGO_HOME } else { Join-Path $env:USERPROFILE ".cargo" }
$rustupHome = if ($env:RUSTUP_HOME) { $env:RUSTUP_HOME } else { Join-Path $env:USERPROFILE ".rustup" }
$flags = @(
    "--remap-path-prefix=$cargoHome=/cargo",
    "--remap-path-prefix=$rustupHome=/rustup",
    "--remap-path-prefix=$here=/build"
)
if ($env:RUSTFLAGS) {
    $flags += $env:RUSTFLAGS -split '\s+' | Where-Object { $_ }
}
# set only for this build, then put back what the PowerShell window had
$savedEncoded = $env:CARGO_ENCODED_RUSTFLAGS
$savedFlags = $env:RUSTFLAGS
$env:CARGO_ENCODED_RUSTFLAGS = $flags -join [char]0x1f
Remove-Item Env:RUSTFLAGS -ErrorAction SilentlyContinue

Push-Location $here
try {
    cargo build --release
    if ($LASTEXITCODE -ne 0) { throw "cargo build failed" }
} finally {
    Pop-Location
    $env:CARGO_ENCODED_RUSTFLAGS = $savedEncoded
    $env:RUSTFLAGS = $savedFlags
}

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
