"""Build the Windows version of the Qt front-end.

Run on Windows, in the folder that contains run.py:
    pip install -r requirements.txt
    python packaging/build_exe.py --portable "D:/alponsin/sangerly/dist/Sangerly" --app "D:/path/to/sangerly_r"

--portable : the folder made by build_portable.R (it holds R/ = portable R with packages, and app/ = the SangeRly R code).
Result:  dist_qt/SangeRly/   with SangeRly.exe, engine/, R/, app/      (then compile packaging/installer_qt.iss with Inno Setup)
"""
import argparse
import os
import shutil
import subprocess
import sys
from pathlib import Path

here = Path(__file__).resolve().parent.parent
ap = argparse.ArgumentParser()
ap.add_argument("--portable", required=True, help="dist/Sangerly made by build_portable.R")
ap.add_argument("--tools", default="", help="folder that holds the external programs (IQ-TREE, trimAl, minimap2 folders), for example the SangeRly project "
                                            "folder of the Shiny version. They are searched here AND in <portable>/app and copied into the program.")
ap.add_argument("--app", default="", help="folder with the R code of SangeRly (app.R, R/, www/, Data_example/) to ship instead of portable/app; "
                                          "use the sangerly_r folder of this package, it holds the changes the Qt window needs")
a = ap.parse_args()
portable = Path(a.portable)
for need in (portable / "R" / "bin" / "Rscript.exe",):
    if not need.exists():
        sys.exit(f"Not found: {need}\nRun build_portable.R first and point --portable to dist/Sangerly.")

out = here / "dist_qt"; shutil.rmtree(out, ignore_errors=True)
cmd = [sys.executable, "-m", "PyInstaller", "--noconfirm", "--clean", "--windowed", "--name", "SangeRly",
       "--icon", str(here / "packaging" / "Sangerly.ico"), "--distpath", str(out), "--workpath", str(here / "build_qt"),
       "--specpath", str(here / "build_qt"),
       "--add-data", f"{here / 'sangerly' / 'assets'}{os.pathsep}sangerly/assets",
       "--exclude-module", "PySide6.QtQuick3D", "--exclude-module", "PySide6.Qt3DCore", "--exclude-module", "PySide6.QtCharts",
       "--exclude-module", "PySide6.QtDataVisualization", "--exclude-module", "PySide6.QtMultimedia", "--exclude-module", "PySide6.QtPdf",
       str(here / "run.py")]
print(" ".join(cmd)); subprocess.check_call(cmd, cwd=here)

dst = out / "SangeRly"
shutil.copytree(here / "engine", dst / "engine")
print("copying portable R (large) ..."); shutil.copytree(portable / "R", dst / "R")
app_src = Path(a.app) if a.app else portable / "app"
if not (app_src / "app.R").exists() or not (app_src / "www" / "sangerly_embed.js").exists():
    sys.exit(f"{app_src} does not hold the Qt-ready R code (www/sangerly_embed.js is missing). Pass --app <sangerly_r folder of this package>.")
print("copying the R code of SangeRly from", app_src); shutil.copytree(app_src, dst / "app", ignore=shutil.ignore_patterns(
    "desktop", "*.pyc", "__pycache__", ".git", "sangerly_qt", "dist", "dist_qt", "build_qt", "Output", "*.zip"))
# (the ignore list lets you pass the folder that holds app.R even when sangerly_qt, dist and the programs sit inside it; the program folders
#  IQTREE / trimAL / minimap2 are copied by the section below)
shutil.copy2(here / "packaging" / "Sangerly.ico", dst / "Sangerly.ico")

# ---- external programs: IQ-TREE, trimAl, minimap2 ------------------------------------------------------------------------------
# --app replaces <portable>/app, so the program folders that build_portable.R had copied there would be lost: copy them back.
# The tools are found by the R code inside the app folder (IQTREE/, iqtree*/, trimAL/, minimap2/).
TOOL_DIRS = {"iqtree": ("iqtree",), "trimal": ("trimal",), "minimap2": ("minimap2",)}
sources = [portable / "app"] + ([Path(a.tools)] if a.tools else [])
found = {}
for src in sources:
    if not src.is_dir():
        continue
    for d in sorted(src.iterdir()):
        if not d.is_dir() or (dst / "app" / d.name).exists():
            continue
        low = d.name.lower().replace("-", "")
        for tool, keys in TOOL_DIRS.items():
            if any(low.startswith(k) for k in keys) and tool not in found:
                shutil.copytree(d, dst / "app" / d.name)
                found[tool] = d.name
                break
for tool in ("iqtree", "trimal", "minimap2"):
    if tool in found:
        print(f"  {tool:9s} copied from folder '{found[tool]}'")
    else:
        pats = {"iqtree": "iqtree*.exe", "trimal": "trimal*.exe", "minimap2": "minimap2*.exe"}
        have = list((dst / "app").rglob(pats[tool]))
        print(f"  {tool:9s} " + (f"already in the app: {have[0].relative_to(dst)}" if have else
                                  "NOT FOUND - the tool will be missing. Pass --tools <folder with its program folder>."))

# ---- licence files (GPL needs them to travel with the program) -------------------------------------------------------------------
repo = here.parent
for name in ("LICENSE", "THIRD_PARTY_NOTICES.md", "CITATION.cff"):
    if (repo / name).is_file():
        shutil.copy2(repo / name, dst / name)
if (repo / "licenses").is_dir():
    shutil.copytree(repo / "licenses", dst / "licenses", dirs_exist_ok=True)
print(f"\nDone: {dst}\nTest it: {dst / 'SangeRly.exe'}\nInstaller: compile packaging/installer_qt.iss (set SourceDir to {out}).")
