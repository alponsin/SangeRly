# SangeRly (Qt) v1.0.1 – the Shiny tools in a native window

> SangeRly is also available as a **web version** (no installation): <https://ap-project.shinyapps.io/sangerly/>. Both run the same R code. See the main `README.md`.

The tools are **not rewritten**: every tab of your Shiny program (Assembly with find / quality / edit, BLAST, MSA, Phylogeny,
Visualisation, Population structure, Genetic distances, Primer, Open files, Project, GenBank, Tutorial, Help) runs inside this window,
with the same R code and the same options. Qt adds the window, the ribbon, the project panel, the log, the "New assembly" dialog, the
Save dialog for downloads, drag and drop, and a new look for the web part (`www/sangerly_embed.css`).

```
run.py                       start the program (python run.py)
sangerly/mainwindow.py       brand bar, ribbon (8 steps + More), project panel, Start page, Workspace tab
sangerly/webhost.py          ShinyHost (starts the app) and Workspace (QWebEngineView: go to a tab, send an assembly, downloads)
sangerly/dialogs.py          Dialogs: Align with ... (MSA), Trim the alignment, Build a tree
sangerly/assembly_dialog.py  "New assembly" dialog (drag and drop .ab1, settings, folder + files to save when the assembly is done)
engine/shiny_host.R          starts the Shiny app on a free local port (same folder dialog fix as launch.R)
engine/engine.R              small R worker: groups the .ab1 names into samples for the dialog
packaging/                   build_exe.py (PyInstaller) and installer_qt.iss (Inno Setup)
```
The R side is in `../sangerly_r` (the Shiny program, v23 of the web version; the changes of the window are in `CHANGES.md`).

## Run from source
```
pip install -r requirements.txt          (PySide6-Essentials + PySide6-Addons: the Addons package holds QtWebEngine)
set SANGERLY_ROOT=D:\path\to\sangerly_r   :: the folder with app.R
python run.py
```
The first start takes longer (R loads its packages and compiles the theme); later starts are faster. If the log says "Rscript was not
found", click the pill at the top right or SETTINGS and choose `Rscript.exe` and the SangeRly folder.

## How the pieces talk
* Document tabs: each tool / section opened gets a tab; they all show the same Shiny session. Dialogs (Align with ..., Trim, Build a tree) collect the choices and
  call `sgQt.msaRun` / `sgQt.msaTrimRun` / `sgQt.apply`; the result opens in a tab.
* Ribbon button -> `sgQt.go("<tab id>")` in the page (`www/sangerly_embed.js`) -> the app opens that tab. Green dot = the step has results.
* New assembly dialog -> `sgQt.assemble({...})` -> `input$qt_cmd` of the Assembly module -> `run_assembly()` (the code of the ASSEMBLE button)
  -> the files ticked in "Files to save" are written into the folder (`autosave()` in `R/assembly_module.R`).
* Downloads in the app (FASTA, CSV, figures, report) open a normal Save dialog; the last folder is remembered.
* Links to other sites open in the system browser.

## IQ-TREE, minimap2, trimAl
`build_exe.py --tools <folder>` copies them into the program (it looks for folders called `iqtree*`, `trimal*`, `minimap2*` and prints which
ones were found). Without `--tools` they are not included (size): put them in the `app` folder next to `SangeRly.exe`
(for example `app\IQTREE\...\iqtree3.exe`), or type the path in the tab.

## Make the exe
1. `build_portable.R` as before -> `dist\Sangerly` (portable R + packages, it must contain `R\bin\Rscript.exe`).
2. `py -3.12 -m pip install -r requirements.txt pyinstaller`
3. `py -3.12 packaging/build_exe.py --portable "D:/.../dist/Sangerly" --app "D:/.../sangerly_r" --tools "D:/.../folder with iqtree, trimal, minimap2"`
4. Test `dist_qt\SangeRly\SangeRly.exe`, then compile `packaging/installer_qt.iss` (Inno Setup) or make the Microsoft Store package
   (`packaging/msix/build_msix.ps1 -Version 1.0.1.0`, see `packaging/msix/MSIX.md` and `../BUILD_1.0.1.md`).

QtWebEngine (Chromium) adds roughly 150-200 MB to the folder, about 60-80 MB inside the installer. The program carries R and its
packages, so it is large; the web version is the light alternative.

## Microsoft Store (MSIX) note
A Store package lives in `C:\Program Files\WindowsApps`, where only `SangeRly.exe` may read: the `Rscript.exe` it starts is refused
("Access is denied"). Therefore `sangerly/rbridge.py` copies `R/`, `app/` and `engine/` once per package version to
`%LOCALAPPDATA%\SangeRly\runtime\<package>` and runs R from there (log lines `[stage] ...`). The portable library folder
(`R_LIBS`) is used only when the packaged R is the one that runs.
