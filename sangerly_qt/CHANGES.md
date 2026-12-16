# Changes in the R code (sangerly_r)

| File | Change |
|---|---|
| `R/assembly_module.R` | The body of `observeEvent(input$go)` became `run_assembly(mode, P, refs, auto_del, auto_q)` (the button calls it with the same values as before). New `observeEvent(input$qt_cmd)`: receives files, sample names, settings and the result folder from the Qt dialog, runs `run_assembly()`, then `autosave()` writes consensus FASTA per sample, one FASTA with all samples, alignment FASTA, per-position decisions and variants (CSV) into the folder and sends `sg_saved`. |
| `R/tree_module.R` | New tab **Interactive view** (rectangular / circular / radial, collapse, flip, search, colour by genus, SVG / PNG). New tab **Compare trees** (NJ vs IQ-TREE tanglegram, Robinson-Foulds distance, support summary). New checkbox "Support as coloured dots" for the static plots (`.plot_tree(..., dots)`; old calls still work). |
| `app.R` | Loads `sangerly_embed.css` and `sangerly_embed.js` in the header (two lines). |
| `www/sangerly_embed.css` | New look, active only with `?embed=1` (inside the Qt window), plus the CSS of the interactive tree. |
| `www/sangerly_embed.js` | `window.sgQt` (go, assemble, status, pickSample); does nothing in a normal browser. |
| `www/sangerly_treeview.js` | The interactive tree viewer (plain SVG). |

Nothing else was touched: the other modules, `*_core.R`, `launch.R` and the Shiny program still run as before.


# Update v9 (Assembly input, Alignment help, MSA in steps)

| File | Change |
|---|---|
| `www/sangerly_embed.js`, `www/sangerly_embed.css` | In the Qt window the Assembly page no longer shows: the second button of the Input card, "2. Trimming and thresholds", "ASSEMBLE / RECALCULATE" and "How files are grouped into samples" (with its help text). They are only hidden (the R code still reads those inputs); the "New assembly" window does this work. "3. Session" is now "2. Session". New `sgQt.msaMethod(code)` and `sgQt.msaTrim()`; `sgQt.go('msa', 'method:<code>')` and `go('msa', 'trim')` work too. |
| `R/assembly_module.R` | Alignment tab: the colour legend, the keyboard help and the "Column number" hint are removed. |
| `R/tutorial_module.R` | Assembly lesson: new block "Reading the Alignment tab" (legend, keyboard, jump box) in EN and ID. MSA lesson: steps follow the new order (method, sequences, trimming). |
| `R/msa_module.R` | MSA in three steps: **1. Choose the alignment method** (list: Align with DECIPHER / Clustal Omega / ClustalW / MUSCLE, Align to a reference, Already aligned) > **2. Add the sequences** (appears after a method is chosen, or when sequences arrive from BLAST / Assembly) > **3. Trimming** (appears when an alignment exists). The checkbox "already aligned" became the method "Already aligned". New inputs: `set_method`, `trim_hint`. Alignment and trimming code unchanged. |
| `www/i18n_id.json` | Indonesian texts of the new MSA strings. |
| `sangerly_qt/sangerly/modules.py`, `mainwindow.py` | Tools > 3 MSA and trimming (and the ribbon drop-down) > **Multiple sequence alignment > Align with ...** and **Trim the alignment...**, like UGENE. |


# Update v10 (document tabs, UGENE-style dialogs, no numbers)

**Important: copy the whole folder `sangerly_r` of this package over your SangeRly folder (the one with app.R) and overwrite.** v9 changes were
not visible in the screenshots because the R folder was older than the Qt window (the Assembly card text and the MSA page were the old ones).
The window now checks the version of `www/sangerly_embed.js` (v10) and tells you when the R folder is older.

| Where | Change |
|---|---|
| `sangerly/mainwindow.py` | **Document tabs**: every tool / section you open from the ribbon, the menus or the project panel gets its own closable tab (Start page, Assembly - Alignment, MSA and trimming - Editor, ...). An open tab is selected again instead of being opened twice. All tabs show the same session, so data are shared. The page follows tabs too (BLAST > Send to MSA opens the MSA tab). Window > Close all tabs; Window > Show the tabs inside the tools. The step numbers 1-8 are gone from the ribbon, the Tools menu and the Start page cards. |
| `sangerly/dialogs.py` (new) | `MsaDialog` (Tools > MSA and trimming > Multiple sequence alignment > Align with ...): **Input and output** (sequences already in the MSA list, e.g. from BLAST / earlier work; FASTA files or a folder; Assembly consensus; pasted FASTA; optional output FASTA), **Method** + method details, **Advanced options** (orientation, reference, insertions). If the sequences are already in the list nothing has to be chosen again. `TrimDialog` (Trim the alignment...). `TreeDialog` (Tools > Phylogeny > Build a tree...): tree building method + tabs Model / Bootstrapping and Consensus tree / Display Options, like UGENE's Build Phylogenetic Tree. |
| `sangerly/modules.py` | Primer menu without numbers; sections found by tab id (works with old and new R). `SUB_LABELS` gives the tab titles. |
| `sangerly/webhost.py` | `Workspace.call(fn, obj)`, signal `connected`, new message when the R folder is older. |
| `R/msa_module.R` | New inputs `qt_align` and `qt_trim` (what the dialogs send) and `P()` (values from a dialog win over the hidden page controls). `sg_msa_state` tells the window the names in the MSA list, whether an alignment exists and how many consensus sequences the Assembly has. Alignment and trimming code unchanged. |
| `R/primer_module.R`, `www/i18n_id.json` | Tab titles without numbers: Find sequences and primers / Design / Quality / BLAST. |
| `R/tutorial_module.R` | MSA and Phylogeny lessons describe the dialogs. |
| `www/sangerly_embed.js` / `.css` | v10: `sgQt.msaRun`, `msaTrimRun`, `apply` (sets the controls of a tool and presses its button), `showTabs`; `status()` adds `sub`, `msa`, `ver`. The strip of tabs inside a tool is hidden (the Qt tabs choose the section); the MSA page loses its left column (method / sequences / trimming) and uses the full width; in Phylogeny the cards 1-3 are replaced by the dialog (the IQ-TREE path box appears only when IQ-TREE is not found; "Display options" stays); the Assembly card titles have no numbers. |

## v10.1
* OPEN (ribbon, File > Open and view files, Ctrl+O) now opens the "Open and view files" tool of Shiny (view / edit / find in .ab1, FASTA, GenBank, trees, tables) instead of the assembly window. File > "Assemble .ab1 files..." and drag and drop still start an assembly.
* `sgQt.showTabs` is only called when it exists (no error with an older R folder).
* Build a tree: the dialog also offers 'An aligned FASTA file' (path chosen in Qt, read by tree-qt_fasta in tree_module.R).

## v10.2
* Population structure: Tools > Population structure > "Open data and run..." (PopDialog): aligned FASTA or the MSA tab, populations from a name rule or a CSV / Excel file (paths read in R by `qt_fasta` / `qt_popfile`, `popgen_module.R`), then runs Haplotypes / AMOVA or only opens the data.
* The window warns when `www/sangerly_embed.js` of the R folder is older than v10 (also when it is so old that it has no version).

## v10.3
* Population structure in steps: "Open the alignment..." (dialog: MSA tab or aligned FASTA) > own tab **Populations and groups** (the Shiny card with rule / CSV / by hand and the sequence and population tables, full width) > "Run analysis..." (dialog). Cards 1 and 4 are hidden in the result view; settings stay on the left.

## v10.4
* Population structure > "Open data..." is one dialog with tabs **Alignment | Populations and groups | Run**. Populations: name rule, CSV / Excel file (path chosen in the dialog) or **By hand**, which opens its own tab "Populations and groups" (long table) and leaves the run for later (Run analysis...). "Browse..." buttons are readable.

## v10.5
* Run tab / Run analysis: **Structure (K clusters)** added (method, model, K range, runs per K, seed).
* **Window > Classic panels (input and run on the page, as in Shiny)**: brings back the original Shiny input / run panels (MSA left column, Phylogeny cards 1-3, Population cards 1, 2, 4) for people who prefer them. The dialogs keep working.
* The steps after loading wait for the data: the table of populations is applied as soon as the alignment is processed (`pending_csv` in popgen_module.R) and the run button is pressed only when the sequence table is filled.


## v10.6 (app version set to 1.0.0; Population structure back to the Shiny panels)
* Population structure no longer uses the 3-tab dialog (Alignment | Populations and groups | Run). Input and run are the original Shiny panels on the page again: **1. Alignment**, **2. Populations and groups** (rule / CSV-Excel / **By hand**, with the sequence and population tables), **3. Settings**, **4. Run** on the left, results on the right. These panels are always shown for this tool (they do not depend on Window > Classic panels).
* Because the Shiny card shows the sequence table as soon as the alignment is loaded, "By hand" works: choose the sequences in the table, type the population / group, press Update.
* Removed: Tools > Population structure > "Open data..." / "Run analysis...", the "Populations and groups" section entry, and `sg-pops` / `decoratePop` in `sangerly_embed.js` / `.css`. `sangerly_embed.js` is now **v11** (the window warns if the R folder is older - copy the whole `sangerly_r` folder).
* The R code (`popgen_module.R`) is unchanged; the MSA, Phylogeny and Assembly dialogs are unchanged.


## v10.7
* **Build a tree** has a new tab **Save results** (Maximum Likelihood and ModelFinder): the folder for the files of IQ-TREE (default `Documents\SangeRly\trees`, remembered) and a name. Every run gets its own sub-folder (name + date + time) with ALL the IQ-TREE files. `tree_module.R`: new input `qt_outdir` (wins over the hidden box of the page).
* `packaging/build_exe.py`: the external programs (IQ-TREE, trimAl, minimap2) are copied into `app/` (from `<portable>/app` and the new `--tools <folder>`); the script prints which ones were found. Before, `--app` replaced `<portable>/app` and the programs were lost, so trimAl / IQ-TREE / minimap2 were "not found" and the built-in (slow) R fallbacks were used. The files `LICENSE`, `THIRD_PARTY_NOTICES.md`, `CITATION.cff` and the folder `licenses/` are copied from the repository folder when present.
* `www/sangerly_embed.js`: the page decorations run every second instead of every 0.6 s and no longer rewrite the card titles on every tick.


## v10.8
* **Visualisation: save and open a project.** New card **Project** at the top: *Save project (.json)* and *Open project...*. The file holds the tree (as Newick, so the NJ / IQ-TREE tab is not needed again), the table of groups, the chosen columns, colours and shapes per group, the edited names, the place of the tree and of the legends, the outgroup and all the settings (layout, root, sizes, symbols, blocks, support, legends, title). `R/visual_module.R`.
* **Folding cards.** In the Qt window every numbered card except card 1 ("2. Populations and groups", "3. Settings", "4. Run", ...) starts folded; the triangle at the right of its title opens and closes it, and the state is remembered. Folded cards are clipped, not hidden, so their outputs keep working. Not applied to the Phylogeny page (its cards are replaced by the dialog). `www/sangerly_embed.js` (now **v12**) and `.css`.
* `app.R`: removed `addResourcePath("img", ...)`. Shiny already serves `www/img` as `img/...`; the extra path caused the warning "Found subdirectories of your app's www/ directory that conflict with other resource URL prefixes: 'www/img'".


## v10.9
* **Assembly dialog, tab Advanced: the options of the Shiny page are back.** New group *Reference-guided assembly*: how the reads are placed (whole read / only the part that matches), minimum identity and minimum aligned bases of a read, "Show the whole reference region", and **"Keep insertions and read ends beyond the reference as extra columns"** (the reference numbering does not change; I decide what to delete). New group *Automatic deletion* (delete bases below a Phred threshold while assembling). The Base tab accepts an **NCBI accession** instead of a FASTA file. The default minimum identity of the Forward / Reverse overlap is 75 % again, as on the Shiny page (it was 85 %). `assembly_dialog.py`; `assembly_module.R` (`qt_cmd`: accession, auto-delete and the sidebar follow the dialog).
* **Names of other programs removed from the menus and labels** where they only said "like / as X" (trimming methods, "keep insertions", Structure and network labels, report names, tutorial sentences, code comments). Kept: the program that is really used (IQ-TREE, trimAl, minimap2, Clustal, MUSCLE, BLAST), the export formats (DnaSP, MEGA, PopART, Arlequin files), the Arlequin settings, loading a Q table of STRUCTURE / ADMIXTURE, and all the references.

## v10.10
- MSA and trimming: in the "Trimmed result" editor every edit (delete columns, remove all-gap columns, restore, undo, ...) is applied at once; deleted columns disappear (the "faded" display is off there by default) and "Trimmed alignment (FASTA)" / "Trimmed, gaps removed" download exactly what you see. No more "NOT APPLIED YET" there.
- Alignment editor: delete / restore columns and "Remove all-gap columns" are applied at once too (no need to press "Apply edits"; it is still needed for edits of bases).
- Dialogs: the Assembly window (and every other settings window) now fits the screen and scrolls, so the Run button can never be pushed off the bottom.
- Programs: trimAl, minimap2 and IQ-TREE are now also searched in the parent folder, SANGERLY_TOOLS and dist/Sangerly/app (any version-named folder), so they are found when running run.py from the source tree.
- Alignment viewer: the info line shows how many reads are shown.

## v10.13 - Genetic distances
- **Select taxa and groups** (button in card 1): a window with the table of taxa; select rows (or a whole group) and say "One species", "One genus", "One family", "Outgroup", "Ingroup" or "Ungroup". Groups can also come from the names, a table (now with a Family column) or a tree. Export the groups as CSV. The intra / congeneric / intergeneric categories follow what you set here.
- **Names are read like a taxonomist**: "aff." and "cf." names are separate groups (they used to be a species called "Etlingera_aff."), "sp." stays apart unless followed by a code, "var." / "subsp." are ignored. This had made the per-species table and the PCoA legend wrong.
- **Marker**: COI, cytochrome b, 16S (mitochondrial and bacterial), 12S, 18S, 28S, rbcL, matK, trnH-psbA, ITS (fungi, plants). Each shows what the marker is good for, sets the level of comparison, and the distribution plot can show indicative cut-offs (COI, 16S bacteria, ITS fungi).
- **Compare at the level of Species or Genus** (for conserved markers such as 16S of bacteria and rbcL; the middle category becomes "same family").
- **Distance settings**: gamma shape, complete or pairwise deletion, codon positions (coding markers), Tamura 3-parameter model.
- **Group distances** tab: mean distance within and between groups, net distance (dA) and bootstrap standard errors.
- **PCoA** leaves the outgroup out by default (it took most of the first axis); PERMANOVA / ANOSIM use the ingroup only unless the outgroup is included.
- The hints after Calculate now say when a marker cannot separate the species (for example "only 2 of 9 species have a gap: rbcL is usually too conserved for species, try the genus level").
- Fix (v10.14): opening 'Select taxa and groups' stopped the tools (a reactive value was read outside a reactive context, and a browser condition read an input that did not exist yet).

## v10.15 - simpler "Select taxa and groups"
- Select the sequences, then press **Target species**, **Congeneric**, **Other genus** or **Outgroup**; the table shows the status of every sequence in colour. Naming a species, genus or family yourself moved under "More".
- With a target species chosen, card 2 offers "Only the target species": the results (intra / congeneric / intergeneric distances, per-species table, identification) are about that species. Without a target, every species is compared as before.
- Select taxa and groups: the table can show 10, 50 or All sequences (All by default, scrolls inside the window); long sequence names are shortened (full name on hover) so the Status column stays visible.

## Update v11
| What | Where |
|---|---|
| Genetic distances like MEGA: 1. Taxa and groups, 2. Analysis (pairwise, overall mean, within / between / net group mean, barcode gap), 3. Analysis preferences table (Analysis, Estimate variance, Substitution model, Rates and patterns, Data subset) | R/barcode_module.R |
| "Select taxa and groups": the tabs "Groups from the names or a file" and "Outgroup" removed (outgroup button stays in the first tab) | R/barcode_module.R |
| Tools > Genetic distances > Distance > Compute ... | sangerly/mainwindow.py, modules.py |
| Navigation area (data folders of the session) under the Workflow tree of the Project panel | sangerly/mainwindow.py, R/app.R, www/sangerly_embed.js (version 13) |
| Visualisation fix (circular/radial/unrooted labels no longer cut off, fixed picture with scrolling settings, "Fit the picture to the window") | R/visual_module.R (from sangerly_visual_fix.zip) |

## Update v12
| What | Where |
|---|---|
| Distances: when the analysis is chosen from the Tools / ribbon menu, the list of analyses is hidden in the Qt window (the page goes straight to the preferences and the Compute button) | R/barcode_module.R |
| Distances: asking for a barcode result (Distribution, Box plot ...) from the menu switches to the barcode analysis; before, those tabs were hidden and nothing showed | www/sangerly_embed.js (version 14) |
| Navigation area is now a real folder tree: add folders, import files / folders, new folder, rename, delete (recycle bin), drag files in, open in Assembly / MSA / Genetic distances, search; "Current session" lists what the tools hold | sangerly/navarea.py (new), mainwindow.py |

## Update v13
| What | Where |
|---|---|
| Navigation area: double-click on a file opens it in "Open and view files" (ab1, FASTA, FASTQ, GenBank, Newick, csv/tsv, text); other files (Excel, pictures ...) open in the application of the computer. "Align in MSA", "Assemble", "Genetic distances" stay in the right-click menu | sangerly/mainwindow.py, navarea.py, R/open_module.R, www/sangerly_embed.js (version 15) |
| Navigation area: files other than .ab1 and FASTA show the icon the operating system uses for them | sangerly/navarea.py |

## Update v14
| What | Where |
|---|---|
| Distance matrix: very long sequence names (GenBank titles) no longer squeeze the matrix into a strip; labels are cut at 42 characters. The "do not look like Genus_species" note also cuts long names | R/barcode_module.R |
| Files opened from the Navigation area each get their own document tab (the ab1 stays when an MSA file is opened); clicking the tab shows that file again | sangerly/mainwindow.py, R/open_module.R |
| File menu: Close tab (Ctrl+W), Close all other tabs, Close all tabs (Ctrl+Shift+W); the same three in the right-click menu of a tab | sangerly/mainwindow.py |

## Paket lengkap (gabungan v14 + layers)
| What | Where |
|---|---|
| Layer annotation stage 1 + legend per layer, label names not cut off (from sangerly_layers_legend_v14, which includes stage 1) | R/visual_module.R |
| "Editing Tools" collapsible in the MSA editor; tutorial text for the layers | R/msa_module.R, R/tutorial_module.R (from sangerly_layers_stage1_v14) |
| Code signing support for the installer | sangerly_qt/packaging/installer_qt.iss, sign_and_build.ps1, SIGNING.md |
| build_exe.py leaves sangerly_qt, dist, dist_qt, Output and *.zip out of the app copy, so `--app` can be the folder with app.R even when those sit inside it | sangerly_qt/packaging/build_exe.py |
| Jalankan_SangeRly_Qt.bat, Jalankan_SangeRly_Shiny.bat, build_all.bat, CARA_JALANKAN.md | root of the package, packaging/ |

## v15.1
- Bilah status (bawah): logo SangeRly ditampilkan di samping nama/versi.
- Primer: strip "Save / Open" di atas tab: simpan proyek primer (.rds) dan buka lagi; CSV (pasangan primer), CSV (kualitas), Excel (lembar: pasangan, kualitas, tab Quality, Pairs, Binding, Settings), dan laporan HTML mandiri (semua pasangan, posisi, kualitas, gambar posisi, templat dengan primer ditandai).

## v15.2
- Open and view files: di jendela Qt halaman ini langsung menampilkan file (panel kiri "1. Open / 2. AB1 trimming / 3. Formats" dan kartu "Opened files" disembunyikan; pengaturan AB1 trimming pindah ke dalam tampilan .ab1).
- Menu File ala BioEdit/AliView: Open files… (Ctrl+O, dialog Windows), Open folder…, Import (sekuens dari file ke alignment yang terbuka, dari clipboard, ketik/tempel), Save (Ctrl+S), Save as… (Ctrl+Shift+S), Undo, Send to the MSA tab, Rename, Delete from disk.
- Ctrl+S menyimpan file yang sedang tampil di tab Open; di tab lain tetap membuka "Consensus and export".
- sangerly_embed.js versi 16 (openCmd, importSeqs); NEED_JS = 16.


# Update v11-store (Microsoft Store / MSIX: "Access is denied")

| File | Change |
|---|---|
| `sangerly/rbridge.py` | **Store install runs from the user folder.** A package in `C:\Program Files\WindowsApps` may be read by `SangeRly.exe` only; the `Rscript.exe` it starts got "Access is denied" (log: `LoadLibrary failure: Access is denied` on `...\R\library\jsonlite\libs\x64\jsonlite.dll`, `Error in setwd(root)`). New `ensure_staged()` copies `R/`, `app/`, `engine/` and the licence files once per package version to `%LOCALAPPDATA%\SangeRly\runtime\<package>` (log lines `[stage] ...`); `app_base()` then points there. Older copies are removed. Not a Store install: nothing changes. |
| `sangerly/rbridge.py` | Saved Settings that point into the package (`engine/rscript`, `engine/root`) are mapped to the staged copy (`to_runtime`). |
| `sangerly/rbridge.py`, `sangerly/webhost.py` | `_env(rscript)`: `R_LIBS` / `--vanilla` are used **only when the packaged R is the one that runs**. Before, a library folder inside the program was forced on any R, so an R chosen in Settings loaded the packaged `jsonlite.dll` (and it still had `setwd` into the package). |


# Version 1.0.1 (Store fix + the new tools of the web version)

| File | Change |
|---|---|
| `sangerly/__init__.py`, `packaging/installer_qt.iss`, `packaging/msix/build_msix.ps1`, `README.md` | Version 1.0.1 (Store package 1.0.1.0). |
| `sangerly/modules.py` | **More** menu (ribbon and Tools menu) now has the tools that the web version added: *New DNA or RNA file*, *Fusion gene annotation*, *In silico PCR*, *External programs*. Genetic distances > *Group distances*; Primer > *SNP genotyping (CAPS / dCAPS)* and *Multiplex / Pooler*. |
| `sangerly/mainwindow.py` | `_web_command` understands `open:<tool>`: a button inside the web page can open the document tab of a tool (used by Assembly > Send to Fusion annotation, so the Fusion tab is selected in the Qt tab bar too). |
| `sangerly_r/` (R code of the web version v23) | Fusion gene annotation with the chromatogram at the breakpoint (PNG / SVG), quality / double-peak / forward-reverse checks; **Send to Fusion annotation** in Assembly; all other changes of the web version up to v23. `www/sangerly_fusion.js`: in the Qt window it asks the window to open the Fusion tab (`SGQT:open:fusion`). The folder `rsconnect` was removed (it must not travel in the Store package). |
| (see the Store fix above) | `sangerly/rbridge.py`, `sangerly/webhost.py`: run R from `%LOCALAPPDATA%\SangeRly\runtime\<package>` for a Store install; `R_LIBS` only for the packaged R. |

| (R code, both web and Qt) `R/insilico_pcr_module.R` | **In silico PCR.** Conventional example: one band per species, four bands for the mixed sample, the negative sample shows only the internal control (hemA); tick *internal control in every sample* for the published pattern with the hemA band in every lane. Every band on the gel is named (assay and size) at the right of the gel. Changing to TaqMan / multiplex qPCR with no probes now says to load *Example: TaqMan multiplex* (the conventional example is for the gel); the probe error message says the same. Layout: Run PCR at the top, the settings are folding sections (Template, PCR type and targets, Conditions) in a narrow column that stays in view, the results use the rest of the width. |
| (R code) `R/fusion_module.R`, `www/sangerly_fusion.js` | **Fusion gene annotation.** The two input parts are one folding card (references left, sequencing results right) that folds by itself after Annotate; Results, Chromatogram, Fusion protein and Annotated read use the full width, the viewer is taller (78% of the window). No empty column beside the results. |
| (R code) `R/primer_module.R`, `www/sangerly_ui.js` | **Primer design.** The earlier design is removed when the data change (another sequence, region, mode, alignment): the design is tied to the template it was made from. New button **Clear all (new design)**: design, quality, binding and BLAST results, the typed template and the chosen files (the sequence list of step 1 stays). A project that is opened keeps its design. |
| (R code) `R/ui_helpers.R` | `sg_fold(..., id =)`: the fold can be given an id. |

| `sangerly/qt_i18n.py` (new), `sangerly/assets/qt_i18n_id.json` (new), `sangerly/mainwindow.py`, `sangerly_r/www/sangerly_embed.js` | **Language in the Qt window.** Settings > Language: English / Bahasa Indonesia (saved). It translates the menus, the ribbon, the Start page, the panels, the status and the dialogs of the window (a dictionary; a text without a translation, or with a number inside, stays English), and switches the tools in the web view to the same language (`sgQt.setLang`, embed script version 17). The window uses the dictionary of the web version too. |
| `sangerly/mainwindow.py` | The **Actions** menu is removed: it repeated Tools. |
| (R code) `R/primer_pooler_module.R`, `www/i18n_id.json` | **Multiplex / Pooler** is now written in English (it was Indonesian) and translated by the dictionary like the other tools. **Annealing temperature (Ta)**: suggested from the primer Tm (conventional: lowest Tm - 5 C; RT-qPCR: 60 C when the primers lie within 58-64 C) or typed; flags for oligos whose Tm does not fit Ta; optional dimer check at Ta instead of 37 C; Ta per pool; a cycling program; new tab *Annealing (Ta)*. |
| (R code) `R/tutorial_module.R` | Tutorial: new lessons *SNP genotyping (CAPS / dCAPS)*, *Multiplex / Pooler and the annealing temperature*, *In silico PCR*, *Fusion gene annotation*, *New DNA or RNA file*, *External programs* and *The desktop app*; new goal cards; new FAQ entries. |


## Fusion annotation: genomic mode (exons, introns, breakpoint)
- References can now be genomic GenBank records (NC_ / NG_ with mRNA features): exons come from the mRNA join(), introns are the gaps, numbered in transcript order; choose the transcript under the file name.
- The breakpoint is reported as "intron N" with +nt after the previous exon / -nt before the next exon, the record position and the chromosome position (from the REGION in the header).
- New "Genomic map" panel (PNG / SVG): both genes with exons, the intron with the breakpoint, and the exons kept in the fusion. Intron features are added to the annotated read; CSV has genomic position columns.


## Merge of the genomic version, summary of many reads, Open numbering (1.0.1)
| File | Change |
|---|---|
| `sangerly_r/R/fusion_module.R`, `www/sangerly_fusion.js` | The **genomic Fusion version** (genomic references, introns, Genomic map) is merged with the latest package. New fold **Summary of all reads**: one row per read grouped by fusion gene with the isoform (for example e13a2), size, exons and bases on both sides, shared / inserted bases, absent exons (with nt), primer cover (type F and R of a group: which exons the primers lie in), the number of sequences and the sizes of a group; a size that differs from the most common one is marked with the reason; CSV / copy to Excel; an **exon map** (every read to scale, PNG / SVG). The report CSV has the columns isoform, size, bases of each gene, absent exons and primer cover. |
| `sangerly_r/www/sangerly_seqio.js`, `www/sangerly_seqview.js` | **Open and view files:** a genomic GenBank record (NCBI NC_ / NG_ region with gene / mRNA / CDS but no exons) is numbered when it is opened: exons from the mRNA join(), introns from the gaps, both in transcript order, per gene; Display > *Exons and introns: choose the transcript...* numbers from another transcript. A file that has its own exon / intron features is not touched. Fusion ignores these automatic features and numbers from the transcript itself. |
| `sangerly_r/www/sangerly_embed.js` | The Qt window no longer opens a second tab called **More**: a tool inside the More menu is read from the dropdown item, not from the dropdown button. |
