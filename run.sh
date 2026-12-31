#!/usr/bin/env bash
set -euo pipefail
export PYTHONOPTIMIZE=0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 TZ=UTC PYTHONDONTWRITEBYTECODE=1
root=$(cd "$(dirname "$0")" && pwd)
c="$root/pipeline"
test "$#" = 2 || { echo "Usage: bash run.sh INPUT_DIRECTORY NEW_OUTPUT_DIRECTORY" >&2; exit 2; }
src=$(cd "$1" && pwd)
py=${PYTHON:-python3}
r=${RSCRIPT:-Rscript}
mkdir "$2"
work=$(cd "$2" && pwd)
export MPLCONFIGDIR="$work/.matplotlib"
(cd "$src" && sha256sum -c "$src/inputs.sha256")
out="$work/shared/GSE303705_MEN_NEN_v1.5"
mkdir -p "$out"
"$py" "$c/spatial.py" "$src" "$out/04_Master_Datasets"
"$py" "$c/models/prepare.py" "$out" "$out/05_Analysis"
cp "$src/MEN/published.csv" "$out/05_Analysis/MEN/"
mkdir "$out/code"
cp "$c"/{core,sensitivity,omit}.R "$out/code/"
cp -r "$c/models" "$out/code/"
"$r" "$c/models/repeat.R" "$c" "$out/05_Analysis"
(cd "$out/05_Analysis/MEN" && "$r" ../../code/core.R > core.log)
(cd "$out/05_Analysis/NEN" && "$r" ../../code/sensitivity.R > sensitivity.log)
(cd "$out/05_Analysis" && "$r" ../code/omit.R > omit.log)
cd "$work"
prior=shared/MEN_NEN_workflow_v1/replay
mkdir -p shared/MEN_NEN_workflow_v1
"$py" "$c/models/prepare.py" "$out" "$prior" --pre-D5
"$r" "$c/models/repeat.R" "$c" "$prior"
"$py" "$c/results.py" "$out" "$src"
cp -r "$c"/{MEN_marker_time_v1,MEN_Dcn_negative_Gas6_positive_v1,MEN_NEN_50genes_v1} shared/
cp "$src/genes.txt" shared/MEN_NEN_50genes_v1/
"$py" shared/MEN_marker_time_v1/code/markers.py
"$py" shared/MEN_Dcn_negative_Gas6_positive_v1/code/analyze.py > subgroup.log
"$py" shared/MEN_Dcn_negative_Gas6_positive_v1/code/abundance.py >> subgroup.log
(cd shared/MEN_NEN_50genes_v1 && "$py" code/count.py && "$r" code/test.R > model.log && "$py" code/report.py > report.log)
analysis="$work/contrasts"
mkdir "$analysis"
cp -r "$out/05_Analysis" "$analysis/current"
"$r" "$c/paired.R" "$analysis" "$src/reference/dataset/05_Analysis" "$c"
"$py" "$c/compare.py" "$src/reference/dataset/05_Analysis" "$analysis"
"$py" "$c/workbook.py" "$analysis"
if test -f "$root/tools/expected.sha256"; then (cd "$work" && sha256sum -c "$root/tools/expected.sha256"); fi
