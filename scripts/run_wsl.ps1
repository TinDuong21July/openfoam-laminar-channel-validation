<#
.SYNOPSIS
    Run or clean the OpenFOAM laminar channel validation cases using WSL2.

.EXAMPLE
    .\scripts\run_wsl.ps1
    .\scripts\run_wsl.ps1 -Action run -Distro Ubuntu-24.04
    .\scripts\run_wsl.ps1 -Action clean
#>
param(
    [ValidateSet("run", "clean")]
    [string]$Action = "run",

    [string]$Distro = "Ubuntu-24.04"
)

$ErrorActionPreference = "Stop"

$RepoRootWin = (Resolve-Path (Join-Path $PSScriptRoot "..")).Path
$RepoRootWsl = (wsl -d $Distro wslpath -a ($RepoRootWin -replace '\\', '/')).Trim()

if (-not $RepoRootWsl) {
    throw "Failed to resolve WSL path for '$RepoRootWin' in distro '$Distro'."
}

$ScriptRel = if ($Action -eq "run") { "scripts/run_all.sh" } else { "scripts/clean_all.sh" }

Write-Host "Running '$ScriptRel' in WSL ($Distro) at '$RepoRootWsl'..."
wsl -d $Distro bash -lc "cd '$RepoRootWsl' && bash '$ScriptRel'"

if ($LASTEXITCODE -ne 0) {
    throw "WSL script '$ScriptRel' failed with exit code $LASTEXITCODE."
}
