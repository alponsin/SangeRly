# SangeRly for the Microsoft Store (MSIX)

Identity (from Partner Center, already in `AppxManifest.xml`):
Name `Alponsin.SangeRly`, Publisher `CN=5CEA8CEA-4EF5-4310-A55F-68B5456E384E`, PublisherDisplayName `Alponsin`.

## Steps
1. Build as usual: `build_portable.R`, then `packaging\build_all.bat` (gives `dist_qt\SangeRly`).
2. Copy the folder `msix\` of this package next to `installer_qt.iss` (so you have `sangerly_qt\packaging\msix\build_msix.ps1`).
3. Quick test, no package: Windows Settings > For developers > Developer Mode ON, then in PowerShell
   `cd sangerly_qt\packaging\msix ; .\build_msix.ps1 -RegisterOnly` and start SangeRly from the Start menu.
   Remove: `Get-AppxPackage Alponsin.SangeRly | Remove-AppxPackage`.
4. Build the package: `.\build_msix.ps1` gives `sangerly_qt\Output\SangeRly_1.0.1.0.msix` (needs the Windows SDK for makeappx).
5. Optional but recommended: run the *Windows App Certification Kit* (part of the SDK) on the .msix.
6. Partner Center > Apps and games > SangeRly > Start the submission: Pricing (Free), Properties (category, privacy policy URL
   `https://github.com/alponsin/sangerly/blob/main/PRIVACY.md`), Age ratings, Packages (upload the .msix), Store listing
   (description, 1366x768 screenshots, logo), then Submit. Certification takes a few days.

## Things to test in step 3 (the MSIX install folder is read-only)
- Start: the Qt window opens and the R tools become ready (log shows "tools ready").
- Assembly of the example .ab1 files, MSA, tree, a BLAST search (internet), primer design.
- Saving results to Documents / any folder, "Save project", export figures.
- Close and reopen: settings (QSettings) are kept.
If something fails with "access denied", send the text of the LOG panel: usually a program writes inside its own folder and has to write to the user folder instead.

## Notes
- Windows 10 1809 or later, 64-bit. The Store signs the package; the user sees no SmartScreen prompt.
- Updates: raise the version (1.0.1.0 ...) and submit again.
- The package contains GPL programs (IQ-TREE, trimAl): keep `THIRD_PARTY_NOTICES.md` and `licenses\` in the app folder and mention the source in the listing.
