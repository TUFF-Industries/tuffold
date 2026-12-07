# Build a Windows portable zip and Inno Setup installer from this checkout.
#
#     pwsh -File tools/package/windows.ps1
#       -> target/package/Tuffold-<version>-windows-x86_64.zip
#       -> target/package/Tuffold-<version>-windows-x86_64-setup.exe
#
# Both carry the desktop app (with embedded icon), the `tuffold` command,
# the `tuffold-mcp` server, and license/notice files. Builds are unsigned, so
# Windows Defender SmartScreen will warn on first launch; see docs/install.md.

$ErrorActionPreference = "Stop"
Set-StrictMode -Version Latest

function Find-Python {
    foreach ($candidate in @("python", "python3")) {
        $cmd = Get-Command $candidate -ErrorAction SilentlyContinue
        if ($cmd) {
            try {
                & $cmd.Source -c "import sys; raise SystemExit(0 if sys.version_info[0] >= 3 else 1)" 2>$null
                if ($LASTEXITCODE -eq 0) {
                    return @{ Exe = $cmd.Source; Args = @() }
                }
            } catch {
            }
        }
    }
    $py = Get-Command "py" -ErrorAction SilentlyContinue
    if ($py) {
        try {
            & $py.Source -3 -c "import sys" 2>$null
            if ($LASTEXITCODE -eq 0) {
                return @{ Exe = $py.Source; Args = @("-3") }
            }
        } catch {
        }
    }
    throw "Python 3 is required to generate THIRD-PARTY-LICENSES.txt"
}

function Find-Iscc {
    $cmd = Get-Command "iscc" -ErrorAction SilentlyContinue
    if ($cmd) {
        return $cmd.Source
    }
    $roots = @(
        ${env:ProgramFiles(x86)},
        $env:ProgramFiles,
        $(if ($env:LOCALAPPDATA) { Join-Path $env:LOCALAPPDATA "Programs" } else { $null })
    )
    foreach ($base in $roots) {
        if ($base) {
            $path = Join-Path $base "Inno Setup 6\ISCC.exe"
            if (Test-Path $path) {
                return $path
            }
        }
    }
    throw "Inno Setup 6 (ISCC.exe) is required to build the Windows installer"
}

$root = (Resolve-Path (Join-Path $PSScriptRoot "..\..")).Path
Push-Location $root
try {
    $cargoToml = Get-Content (Join-Path $root "Cargo.toml") -Raw
    if ($cargoToml -notmatch '(?m)^version = "([^"]+)"') {
        throw "Could not read workspace version from Cargo.toml"
    }
    $version = $Matches[1]
    $name = "Tuffold-$version-windows-x86_64"
    $out = Join-Path $root "target\package"
    $stage = Join-Path $out $name
    $zip = Join-Path $out "$name.zip"
    $setup = Join-Path $out "$name-setup.exe"
    $ico = Join-Path $out "Tuffold.ico"

    Write-Host "building Tuffold $version for windows-x86_64"

    foreach ($stale in @($stage, $zip, $setup, $ico)) {
        if (Test-Path $stale) {
            Remove-Item -Recurse -Force $stale
        }
    }
    New-Item -ItemType Directory -Force -Path $stage | Out-Null

    $env:TUFFOLD_ICO_OUT = $ico
    try {
        & cargo build --release --locked -p tuffold-app -p tuffold-cli -p tuffold-mcp
        if ($LASTEXITCODE -ne 0) {
            throw "cargo build failed with exit code $LASTEXITCODE"
        }
    } finally {
        Remove-Item Env:TUFFOLD_ICO_OUT -ErrorAction SilentlyContinue
    }

    foreach ($bin in @("tuffold-app.exe", "tuffold.exe", "tuffold-mcp.exe")) {
        $src = Join-Path $root "target\release\$bin"
        if (-not (Test-Path $src)) {
            throw "Missing built binary: $src"
        }
        Copy-Item $src (Join-Path $stage $bin)
    }
    if (-not (Test-Path $ico)) {
        throw "Missing rendered icon: $ico"
    }

    Copy-Item (Join-Path $root "LICENSE") (Join-Path $stage "LICENSE.txt")
    Copy-Item (Join-Path $root "NOTICE") (Join-Path $stage "NOTICE.txt")
    Copy-Item (Join-Path $root "app\assets\fonts\OFL.txt") (Join-Path $stage "IBM-Plex-OFL.txt")

    $py = Find-Python
    $pyArgs = @($py.Args) + @(
        "-X", "utf8",
        (Join-Path $root "tools\package\third_party.py"),
        "--check",
        (Join-Path $stage "THIRD-PARTY-LICENSES.txt")
    )
    $prevUtf8 = $env:PYTHONUTF8
    $env:PYTHONUTF8 = "1"
    try {
        & $py.Exe @pyArgs
        if ($LASTEXITCODE -ne 0) {
            throw "third_party.py failed with exit code $LASTEXITCODE"
        }
    } finally {
        if ($null -eq $prevUtf8) {
            Remove-Item Env:PYTHONUTF8 -ErrorAction SilentlyContinue
        } else {
            $env:PYTHONUTF8 = $prevUtf8
        }
    }

    Compress-Archive -Path $stage -DestinationPath $zip -CompressionLevel Optimal

    $iscc = Find-Iscc
    & $iscc `
        "/DMyAppVersion=$version" `
        "/DStageDir=$stage" `
        "/DIconFile=$ico" `
        "/DLicensePath=$(Join-Path $root 'LICENSE')" `
        "/O$out" `
        (Join-Path $root "tools\package\tuffold.iss")
    if ($LASTEXITCODE -ne 0) {
        throw "ISCC.exe failed with exit code $LASTEXITCODE"
    }

    Remove-Item -Recurse -Force $stage, $ico

    foreach ($artifact in @($zip, $setup)) {
        $mb = [math]::Round((Get-Item $artifact).Length / 1MB, 1)
        Write-Host "wrote $artifact ($mb MB)"
    }
} finally {
    Pop-Location
}
