#!/bin/sh
# Demonstration A's reference runs, made directly with the niceops CLI and no MCP layer, so an
# agent's runs can be checked against them. Run from anywhere; writes mcp/evals/reference/out/.
set -eu
REPO=$(cd "$(dirname "$0")/../../.." && pwd)
OUT="$REPO/mcp/evals/reference/out"
mkdir -p "$OUT"
cd "$REPO"

# A1: the demo case (S-76D Coyle approach 197421, broadband database), which the golden pins.
./build/niceops --no-spectral --no-ground_effect -o "$OUT/a1_sel.csv" -m "$OUT/a1_summary.csv" -l "$OUT/a1.log"
./build/golden_compare golden/197421_LAE.csv "$OUT/a1_sel.csv"

# A2: the same flight with the spectral S-76D database at the Coyle microphones. 70 % relative
# humidity is a stated assumption, not the day's measurement. Note that arrays/coyle_approach.csv
# has no header line, and niceops discards an observer file's first line, so microphone 1 is
# not evaluated.
./build/niceops -t tracks/S-76D/197421AC.csv -d databases/S-76D_fixed_load_factor.nod \
    -v databases/S-76D.json --humidity 70 -b arrays/coyle_approach.csv \
    -o "$OUT/a2_sel.csv" -m "$OUT/a2_summary.csv" -l "$OUT/a2.log"
