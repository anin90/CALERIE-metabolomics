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

PROJECT="${CALERIE_PROJECT:-$HOME/Library/CloudStorage/OneDrive2-ColumbiaUniversityIrvingMedicalCenter/GCC - Anirudh_Sridharan/Projects/CALERIE/Project1}"
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

if [ ! -d "$PROJECT" ]; then
  echo "Project folder not found:" >&2
  echo "  $PROJECT" >&2
  echo "Set CALERIE_PROJECT to its path and run again." >&2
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
python3 - "$REPO/Code/99_run_all.R" <<'PYEOF'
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
PYEOF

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
