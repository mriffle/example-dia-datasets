#!/usr/bin/env bash
# Usage: tools/search.sh DATASET NEW_OUTPUT_DIRECTORY [FASTA]
set -euo pipefail
if (( $# < 2 || $# > 3 )); then
    echo "Usage: $0 DATASET NEW_OUTPUT_DIRECTORY [FASTA]" >&2
    exit 2
fi
dataset=$(realpath "$1")
fasta=$(realpath "${3:-$dataset/test.fasta}")
root=$(cd "$(dirname "$0")/.." && pwd)
diann_bin=$(realpath "${DIANN_BIN:-$root/diann/diann-2.7.0/diann-linux}")
runtime="${XDG_DATA_HOME:-$HOME/.local/share}/thermo-dia-fixtures"
if [[ -z "${DOTNET_ROOT:-}" && -x "$runtime/dotnet/dotnet" ]]; then
    export DOTNET_ROOT="$runtime/dotnet"
    export PATH="$DOTNET_ROOT:$PATH"
    export LD_LIBRARY_PATH="$runtime/icu${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
fi
# A new output directory prevents .quant files from an earlier library being reused.
mkdir -p "$(dirname "$2")"
mkdir "$2"
output=$(cd "$2" && pwd)
cd "$output"
mkdir raw
inputs=()
while IFS=$'\t' read -r filename rest; do
    if [[ "$filename" == filename ]]; then continue; fi
    ln -s "$dataset/raw/$filename" "raw/$filename"
    inputs+=(--f "$output/raw/$filename")
done < "$dataset/runs.tsv"
[[ ${#inputs[@]} == 10 ]]
"$diann_bin" --threads 4 --no-skyline --fasta "$fasta" \
    --out-lib "$output/library.speclib" --predictor --gen-spec-lib --fasta-search \
    --cut 'K*,R*,!*P' --unimod4 --missed-cleavages 1 --min-pep-len 8 \
    --max-pep-len 30 --min-pr-charge 2 --max-pr-charge 3 2>&1 | tee predict.log
"$diann_bin" --threads 4 --lib "$output/library.predicted.speclib" \
    --fasta "$fasta" --out "$output/report.parquet" \
    --gen-spec-lib --reanalyse --matrices --out-lib "$output/empirical.parquet" \
    --qvalue 0.01 "${inputs[@]}" 2>&1 | tee search.log
# DIA-NN can exit successfully after skipping unreadable runs.
python3 - "$dataset/runs.tsv" "$output/report.stats.tsv" <<'PYTHON'
import csv
import sys
from pathlib import Path

def load(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))

expected = {row["filename"] for row in load(sys.argv[1])}
found = {Path(row["File.Name"]).name for row in load(sys.argv[2])
         if int(row["Precursors.Identified"]) > 0}
if found != expected:
    raise SystemExit(f"Final pass is missing identifications for {sorted(expected - found)}")
PYTHON
