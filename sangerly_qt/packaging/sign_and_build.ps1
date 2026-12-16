<#
 Signs SangeRly.exe, builds the installer with Inno Setup and signs the installer (and its uninstaller).
 Run in PowerShell, from the sangerly_qt folder, AFTER packaging\build_exe.py has made dist_qt\SangeRly.

 Three ways to sign (pick the one that matches your certificate; see SIGNING.md):

   1. A certificate on a token / in the Windows certificate store (most commercial certificates today):
        .\packaging\sign_and_build.ps1 -Mode store -Thumbprint "AB12...CD"
   2. A .pfx file (older certificates, or one you exported where the issuer allows it):
        $env:SANGERLY_SIGN_PASSWORD = "..."          # never write the password in a file
        .\packaging\sign_and_build.ps1 -Mode pfx -Pfx "D:\keys\sangerly.pfx"
   3. Azure Artifact Signing (Trusted Signing) - only where Microsoft offers it to you:
        .\packaging\sign_and_build.ps1 -Mode azure -AzureDlib "C:\...\Azure.CodeSigning.Dlib.dll" -AzureMetadata "D:\keys\metadata.json"

 Without a mode the script only builds the unsigned installer.
 SignPath: the signing is done by their service from your CI, not by this script; see SIGNING.md.
#>
param(
  [ValidateSet("none", "store", "pfx", "azure")][string]$Mode = "none",
  [string]$Thumbprint = "",
  [string]$Pfx = "",
  [string]$AzureDlib = "",
  [string]$AzureMetadata = "",
  [string]$Timestamp = "http://timestamp.digicert.com",
  [string]$SignTool = "",
  [string]$Iscc = ""
)
$ErrorActionPreference = "Stop"
$root = Split-Path -Parent $PSScriptRoot            # the sangerly_qt folder
$appExe = Join-Path $root "dist_qt\SangeRly\SangeRly.exe"
$iss = Join-Path $root "packaging\installer_qt.iss"
$setup = Join-Path $root "Output\SangeRly_Setup.exe"
if (-not (Test-Path $appExe)) { throw "Not found: $appExe. Run packaging\build_exe.py first." }

function Find-Tool([string]$given, [string]$name, [string[]]$candidates) {
  if ($given -and (Test-Path $given)) { return $given }
  $c = Get-Command $name -ErrorAction SilentlyContinue
  if ($c) { return $c.Source }
  foreach ($pat in $candidates) {
    $hit = Get-ChildItem -Path $pat -ErrorAction SilentlyContinue | Sort-Object FullName -Descending | Select-Object -First 1
    if ($hit) { return $hit.FullName }
  }
  return ""
}
$iscc = Find-Tool $Iscc "ISCC.exe" @("${env:ProgramFiles(x86)}\Inno Setup 6\ISCC.exe", "$env:ProgramFiles\Inno Setup 6\ISCC.exe", "$env:LOCALAPPDATA\Programs\Inno Setup 6\ISCC.exe")
if (-not $iscc) { throw "ISCC.exe (Inno Setup 6.3 or newer) was not found. Install it or pass -Iscc." }

# arguments after 'sign' that depend on the way of signing; $f is replaced by Inno Setup / by this script with the file name
$common = @("/fd", "SHA256", "/tr", $Timestamp, "/td", "SHA256", "/d", "SangeRly")
$signArgs = $null
if ($Mode -ne "none") {
  $st = Find-Tool $SignTool "signtool.exe" @("${env:ProgramFiles(x86)}\Windows Kits\10\bin\*\x64\signtool.exe", "$env:ProgramFiles\Windows Kits\10\bin\*\x64\signtool.exe")
  if (-not $st) { throw "signtool.exe was not found. Install the Windows SDK (Signing Tools) or pass -SignTool." }
  switch ($Mode) {
    "store" {
      if (-not $Thumbprint) { throw "-Thumbprint is required with -Mode store (certmgr.msc > the certificate > Details > Thumbprint)." }
      $signArgs = @("/sha1", $Thumbprint) + $common
    }
    "pfx" {
      if (-not (Test-Path $Pfx)) { throw "-Pfx file not found: $Pfx" }
      if (-not $env:SANGERLY_SIGN_PASSWORD) { throw 'Set $env:SANGERLY_SIGN_PASSWORD first (the password of the .pfx).' }
      $signArgs = @("/f", $Pfx, "/p", $env:SANGERLY_SIGN_PASSWORD) + $common
    }
    "azure" {
      if (-not (Test-Path $AzureDlib) -or -not (Test-Path $AzureMetadata)) { throw "-AzureDlib and -AzureMetadata must point to existing files." }
      $signArgs = @("/dlib", $AzureDlib, "/dmdf", $AzureMetadata) + $common
    }
  }
}

function Sign-File([string]$file) {
  Write-Host "Signing $file"
  & $st sign @signArgs $file
  if ($LASTEXITCODE -ne 0) { throw "signtool failed for $file" }
}

# 1. the program itself (only our own exe; IQ-TREE, trimAl, minimap2 and R keep their own origin)
if ($signArgs) { Sign-File $appExe }

# 2. the installer; Inno Setup calls the 'sg' command for the installer and for the uninstaller
$isccArgs = @()
if ($signArgs) {
  # $q = a quote, $f = the file, both are Inno Setup placeholders
  # a literal $ in a value (a password) must be doubled for Inno Setup
  $cmd = '$q' + $st + '$q sign ' + (($signArgs | ForEach-Object { '$q' + ($_ -replace '\$', '$$$$') + '$q' }) -join ' ') + ' $f'
  $isccArgs += "/DSign"
  $isccArgs += ("/Ssg=" + $cmd)
}
$isccArgs += $iss
& $iscc @isccArgs
if ($LASTEXITCODE -ne 0) { throw "ISCC failed" }

# 3. check
if ($signArgs) {
  foreach ($f in @($appExe, $setup)) {
    & $st verify /pa /v $f
    if ($LASTEXITCODE -ne 0) { throw "The signature of $f did not verify" }
  }
  Write-Host "Signed and verified: $setup"
} else {
  Write-Host "Built (not signed): $setup"
}
