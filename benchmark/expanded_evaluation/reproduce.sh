#!/usr/bin/env bash
# Run from a Linux or WSL checkout, using the Python environment for Scout.
set -euo pipefail
if [[ $# -ne 2 ]]; then
    echo "Usage: bash reproduce.sh /path/to/frozen /path/to/new-output" >&2
    exit 2
fi
src=$(realpath "$1")
dest=$(realpath -m "$2")
here=$(cd "$(dirname "$0")" && pwd)
cd "$here/../.."
py=${PYTHON:-python}
workers=${WORKERS:-4}
export PYTHONDONTWRITEBYTECODE=1
mkdir "$dest"
for cohort in additional archive; do
    "$py" "$here/freeze.py" "$src/$cohort" "$dest/$cohort" "$cohort"
    "$py" "$here/replay.py" "$src/$cohort" "$dest/$cohort" --workers "$workers"
done
"$py" "$here/score.py" "$src/archive" "$src/additional" "$dest"
"$py" "$here/context.py" archive "$src/archive" "$dest" --workers "$workers"
"$py" "$here/context.py" additional "$src/additional" "$dest" --workers "$workers"
for table in scores.tsv confusion.tsv identity_audit.tsv masked/scores.tsv linked_bulk/scores.tsv; do
    cmp "$here/current/$table" "$dest/$table"
done
echo "All published score tables reproduced."
