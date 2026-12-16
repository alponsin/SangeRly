<#
  Builds SangeRly.msix for the Microsoft Store from the folder made by build_exe.py (dist_qt\SangeRly).
  Needs the Windows SDK (makeappx.exe): Visual Studio Installer > "Windows 10/11 SDK", or https://developer.microsoft.com/windows/downloads/windows-sdk/

    .\build_msix.ps1                                   # package ..\dist_qt\SangeRly  ->  ..\Output\SangeRly_1.0.0.0.msix
    .\build_msix.ps1 -Version 1.0.1.0                  # the last number must stay 0 for the Store
    .\build_msix.ps1 -RegisterOnly                     # no package: install the staging folder for a quick test (Windows "Developer mode" on)

  The package is NOT signed: the Store signs it after certification. To test the .msix itself on your PC, use -RegisterOnly (above)
  or sign a copy with a self-signed certificate whose subject is the Publisher of the manifest.
#>
param(
  [string]$Source  = (Join-Path $PSScriptRoot "..\dist_qt\SangeRly"),
  [string]$Version = "1.0.1.0",
  [string]$OutDir  = (Join-Path $PSScriptRoot "..\Output"),
  [switch]$RegisterOnly
)
$ErrorActionPreference = "Stop"
$Source = (Resolve-Path $Source).Path
if (-not (Test-Path (Join-Path $Source "SangeRly.exe"))) { throw "SangeRly.exe not found in $Source. Run build_exe.py first." }
if ($Version -notmatch '^\d+\.\d+\.\d+\.0$') { Write-Warning "The Store wants a version like 1.0.0.0 (the 4th number 0)." }

$stage = Join-Path $env:TEMP "sangerly_msix_stage"
if (Test-Path $stage) { Remove-Item $stage -Recurse -Force }
New-Item -ItemType Directory $stage | Out-Null
Write-Host "Copying the program to the staging folder ..."
robocopy $Source $stage /E /NFL /NDL /NJH /NJS /NP | Out-Null           # robocopy exit codes 0-7 are fine
Copy-Item (Join-Path $PSScriptRoot "Assets") (Join-Path $stage "Assets") -Recurse -Force
(Get-Content (Join-Path $PSScriptRoot "AppxManifest.xml") -Raw).Replace("@VERSION@", $Version) |
  Set-Content (Join-Path $stage "AppxManifest.xml") -Encoding UTF8

if ($RegisterOnly) {
  Add-AppxPackage -Register (Join-Path $stage "AppxManifest.xml")
  Write-Host "Installed for a test: start SangeRly from the Start menu. Remove it later with:  Get-AppxPackage Alponsin.SangeRly | Remove-AppxPackage"
  return
}

$mk = Get-ChildItem "${env:ProgramFiles(x86)}\Windows Kits\10\bin" -Recurse -Filter makeappx.exe -ErrorAction SilentlyContinue |
      Where-Object { $_.FullName -match "\\x64\\" } | Sort-Object FullName -Descending | Select-Object -First 1
if (-not $mk) { throw "makeappx.exe not found. Install the Windows 10/11 SDK." }
New-Item -ItemType Directory -Force $OutDir | Out-Null
$out = Join-Path (Resolve-Path $OutDir).Path "SangeRly_$Version.msix"
& $mk.FullName pack /d $stage /p $out /o
if ($LASTEXITCODE) { throw "makeappx failed ($LASTEXITCODE)" }
Write-Host "`nDone: $out  ($([int]((Get-Item $out).Length/1MB)) MB)`nUpload it in Partner Center (Packages)."
