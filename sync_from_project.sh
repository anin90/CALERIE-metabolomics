#!/usr/bin/env bash
#
# Copy the manuscript's code and outputs from the working project into
# this repository.
#
# The working project lives in OneDrive and holds far more than the
# paper: lipidome and NMR analyses, exploratory xx_ scripts, and
# external profiles that did not enter the concordance analysis. The
# .gitignore here excludes those by pattern, so this script copies
# broadly and lets git filter - anything ignored simply never stages.
#
# Run it from the repository root, then review before committing.
#
#   ./sync_from_project.sh
#   git status
#   git diff --stat
#   git add -A && git commit -m "..." && git push
#
# It does not commit or push. That stays a decision, not a side effect.

set -euo pipefail

# The project path is not hard-coded here: this file is public, and a
# personal folder tree does not belong in it. Set CALERIE_PROJECT once,
# e.g. in ~/.zshrc:
#   export CALERIE_PROJECT="$HOME/.../Projects/CALERIE/Project1"
PROJECT="${CALERIE_PROJECT:-}"
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

if [ -z "$PROJECT" ] || [ ! -d "$PROJECT" ]; then
  echo "Project folder not set or not found." >&2
  echo "Set CALERIE_PROJECT to the CALERIE Project1 path and run again." >&2
  exit 1
fi

SUPP="$PROJECT/Output/Manuscript/03_supplementary"
FIGS="$PROJECT/Output/Manuscript/01_figs"

echo "project: $PROJECT"
echo "repo:    $REPO"
echo

# ---- code -------------------------------------------------------------
# --delete keeps removals and renames in step; without it a script
# renamed in the project would linger here under both names.
# The excludes mirror .gitignore. Relying on .gitignore alone would
# work for what gets pushed, but it would still drop unpublished code
# into this folder, one .gitignore edit away from being committed.
rsync -rlt --delete --chmod=F644,D755 \
      --exclude '.DS_Store' \
      --exclude '*_lipidome.R' \
      --exclude '*_nmr.R' \
      --exclude '*xx_*' \
      --exclude 'track-1.1.1*' \
      --exclude '01_prepare_AbouElhassan2025.R' \
      --exclude '04_prepare_Jankowski2025.R' \
      --exclude '10_prepare_Monti2026.R' \
      --exclude '13_prepare_Olsen2026.R' \
      --exclude '14_prepare_Cao2026.R' \
      --exclude '15_prepare_Cala2018.R' \
      --exclude '16_prepare_More2024.R' \
      "$PROJECT/Code/" "$REPO/Code/"
echo "synced Code/"

# 99_run_all.R is the one file that must differ from the project copy.
# The project version sources everything, including scripts this
# repository deliberately omits; left as-is, a clean clone would fail on
# the first missing file. Comment those lines out rather than hand-edit.
python3 - "$REPO/Code/99_run_all.R" <<'PYEOF_RUNALL'
import io, sys

EXCLUDE = ["_lipidome.R", "_nmr.R", "xx_",
           "01_prepare_AbouElhassan2025.R", "04_prepare_Jankowski2025.R",
           "10_prepare_Monti2026.R", "13_prepare_Olsen2026.R",
           "14_prepare_Cao2026.R", "15_prepare_Cala2018.R",
           "16_prepare_More2024.R"]

path = sys.argv[1]
out, n = [], 0
for line in io.open(path, encoding="utf-8").read().split("\n"):
    stripped = line.lstrip()
    if stripped.startswith("source(file.path") and any(e in line for e in EXCLUDE):
        out.append(line[:len(line) - len(stripped)] + "# " + stripped)
        n += 1
    else:
        out.append(line)
text = "\n".join(out)

# say in the file itself why it differs from the project copy, so the
# commented lines do not read as an oversight
NOTE = (
    "\n#"
    "\n# Scripts for platforms and analyses not reported in this manuscript"
    "\n# (lipidome, NMR, exploratory xx_ scripts, and external profiles that"
    "\n# did not enter the concordance analysis) are commented out here and"
    "\n# excluded from this repository by .gitignore."
)
marker = "# Run all CALERIE Project1 analyses"
if marker in text and "not reported in this manuscript" not in text:
    text = text.replace(marker, marker + NOTE, 1)

io.open(path, "w", encoding="utf-8").write(text)
print(f"  commented out {n} source() lines not included in this repository")
PYEOF_RUNALL

# The project's scripts resolve their Code directory from an absolute path
# on one machine. That path is personal and it stops a fresh clone of this
# repository from running at all, so it is rewritten here on every sync
# rather than hand-edited and lost at the next one.
python3 - "$REPO/Code" <<'PYEOF_PATHS'
import re, sys, pathlib

NEW_BLOCK = """# Resolve the Code directory from wherever this is run, so a fresh clone
# of this repository works with no editing. Set CALERIE_CODE to override.
possible_code_dirs <- c(
  Sys.getenv("CALERIE_CODE"),
  file.path(getwd(), "Code"),
  getwd(),
  dirname(getwd()),
  dirname(dirname(getwd()))
)
possible_code_dirs <- possible_code_dirs[nzchar(possible_code_dirs)]
code_dir <- possible_code_dirs[
  file.exists(file.path(possible_code_dirs, "00_setup", "00_paths.R"))][1]
if (is.na(code_dir)) {
  stop("Could not find the Code directory. Run from the repository root, ",
       "or set CALERIE_CODE to its path.")
}"""

HEAD = (r'possible_code_dirs <- c\(.*?\n\)\s*\n+'
        r'code_dir <- possible_code_dirs\[file\.exists\(possible_code_dirs\)\]\[1\]\s*\n')
PATTERNS = [re.compile(HEAD + r'if \(is\.na\(code_dir\)\) \{.*?\n\}', re.S),
            re.compile(HEAD + r'if \(is\.na\(code_dir\)\) stop\([^\n]*\)', re.S)]

root, n, stale = pathlib.Path(sys.argv[1]), 0, 0
for f in sorted(root.rglob("*.R")):
    t = f.read_text(encoding="utf-8"); orig = t
    for pat in PATTERNS:
        t, k = pat.subn(NEW_BLOCK, t); n += k
    lines = [l for l in t.split("\n")
             if not (l.lstrip().startswith("#") and "/Users/" in l)]
    stale += t.count("\n") + 1 - len(lines)
    t = "\n".join(lines)
    if t != orig:
        f.write_text(t, encoding="utf-8")

p = root / "00_setup" / "00_paths.R"
t = p.read_text(encoding="utf-8")
t2 = re.sub(r'^project_root <- ".*?"$',
            'project_root <- Sys.getenv("CALERIE_PROJECT",\n'
            '                           unset = "/path/to/CALERIE/Project1")',
            t, count=1, flags=re.M)
if t2 != t:
    p.write_text(t2, encoding="utf-8")
print(f"  made {n} path block(s) portable, dropped {stale} stale path comment(s)")
PYEOF_PATHS

# ---- manuscript outputs ----------------------------------------------
# Named explicitly rather than globbed: the project also writes review
# material (00_tbd/, uncited SF_xx_ figures) that does not belong here.
mkdir -p "$REPO/Figures" "$REPO/SourceData" "$REPO/Tables"

for f in Fig_1_consort_workflow Fig_2_MWAS Fig_3_MWAS_select22 Fig_4_MCA; do
  [ -f "$FIGS/$f.png" ] && cp "$FIGS/$f.png" "$REPO/Figures/"
done

for f in SF_1_analytical_workflow SF_2_PERMANOVA SF_3_pathway \
         SF_4_met_overlap SF_5_abs_tstat_diff SF_6_MCA_age_vs_other; do
  [ -f "$SUPP/$f.png" ] && cp "$SUPP/$f.png" "$REPO/Figures/"
done
echo "synced Figures/"

cp "$SUPP"/SourceData_*.csv "$REPO/SourceData/"
echo "synced SourceData/"

cp "$SUPP"/Supplementary_Table_ST*.xlsx "$REPO/Tables/"
echo "synced Tables/"

echo
echo "Done. Review with:  git status  and  git diff --stat"
echo "Note: .xlsx files carry an embedded creation time, so they show as"
echo "modified after any rerun even when the contents are unchanged."
