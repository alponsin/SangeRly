# Signing the Windows installer

An unsigned installer makes Windows SmartScreen show "Windows protected your PC / Unknown publisher". A signature names the publisher and lets Windows build a reputation for the file. Signing needs a **code-signing certificate**, which only a certificate authority (or a signing service) can issue to you after it checks who you are. It cannot be generated in the project: a certificate you make yourself ("self-signed") is not trusted on other computers and still shows the warning, so do not use one for a release.

What is already prepared in this folder:

| File | What it does |
|---|---|
| `installer_qt.iss` | Signs the installer and its uninstaller when compiled with `/DSign`; sets the publisher name. Without `/DSign` it builds an unsigned installer as before. |
| `sign_and_build.ps1` | Signs `SangeRly.exe`, compiles the installer, signs it and checks both signatures. |

## 1. Get a certificate (choose one)

| Route | Cost | Good to know |
|---|---|---|
| **SignPath Foundation** (free certificate for open-source projects) | free | The project must use an OSI-approved licence for everything it ships (SangeRly: GPL-3.0-or-later, with IQ-TREE GPL-2.0, trimAl GPL-3.0, minimap2 MIT, R GPL), be released, maintained and described on its download page, and the signing team must own the source repository, use multi-factor authentication, define authors / reviewers / approvers, and publish a code-signing policy with SignPath's attribution. The binaries are signed from a CI build of your repository, so the repository and a GitHub Actions workflow are needed. The publisher shown to users is "SignPath Foundation". Conditions: <https://signpath.org/terms>. |
| **A commercial certificate** (OV or EV, for example from Certum, SSL.com, Sectigo, DigiCert) | paid, yearly | Since 2023 the private key of a new certificate has to be on a hardware token or in the CA's cloud signing service, so you usually do **not** receive a `.pfx` file. Use `-Mode store` (token / certificate store) or the CA's own signing tool. Some CAs sell a cheaper certificate for open-source projects. An individual may be accepted; the CA checks a government ID. |
| **Azure Artifact Signing** (formerly Trusted Signing) | low monthly fee | Microsoft offers it to organisations in the US, Canada, the EU, the UK, Australia, New Zealand, Japan, South Korea, Singapore, Switzerland, Norway and Israel, and to individuals in the US and Canada only (checked November 2026: <https://learn.microsoft.com/azure/trusted-signing/quickstart>). Check whether your country is eligible before you plan on it. |

## 2. Sign and build (Windows, PowerShell, in the `sangerly_qt` folder)

Install the Windows SDK ("Signing Tools for Desktop Apps" is enough) and Inno Setup 6.3 or newer, build the program as usual (`python packaging/build_exe.py ...`), then:

```powershell
# certificate on a token or in the Windows certificate store
.\packaging\sign_and_build.ps1 -Mode store -Thumbprint "AB12...CD"

# .pfx file (older certificates)
$env:SANGERLY_SIGN_PASSWORD = "the password"      # never write it in a file
.\packaging\sign_and_build.ps1 -Mode pfx -Pfx "D:\keys\sangerly.pfx"

# Azure Artifact Signing
.\packaging\sign_and_build.ps1 -Mode azure -AzureDlib "C:\...\Azure.CodeSigning.Dlib.dll" -AzureMetadata "D:\keys\metadata.json"
```

The result is `Output\SangeRly_Setup.exe`. The script runs `signtool verify /pa` on `SangeRly.exe` and on the installer; you can also right-click the installer > Properties > Digital Signatures.

Keep the certificate, the token and the password out of the repository: add `*.pfx`, `*.p12` and any Azure `metadata.json` to your `.gitignore`.
Change `AppPublisher` in `installer_qt.iss` to the exact name on the certificate.

## 3. What to expect

- With a certificate from a commercial CA the "Unknown publisher" text becomes your name straight away. SmartScreen can still warn for a new file: its reputation grows as people download and run the signed installer, so the warning fades over the first weeks. A signature does not make the warning disappear by itself.
- Sign every release, and always add a timestamp (the script does): the signature stays valid after the certificate expires.
- Only SangeRly's own `SangeRly.exe` and the installer are signed. R, IQ-TREE, trimAl and minimap2 are third-party programs and keep their own files.

## Suggested wording for the README until the installer is signed

> **Unsigned installer.** Windows SmartScreen may warn because the installer is not code-signed yet: click *More info*, then *Run anyway*. The checksum of each release is given on the Releases page.
>
> **Platform.** The installer and the portable R are built for 64-bit Windows 10 and 11 only. macOS and Linux are not supported yet: running from source may work but has not been tested.

(To publish the checksum: `Get-FileHash .\Output\SangeRly_Setup.exe -Algorithm SHA256`.)
