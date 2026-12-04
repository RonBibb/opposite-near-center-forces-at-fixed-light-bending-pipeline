#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
out=${1:?Usage: bash replay.sh NEW_OUTPUT_DIRECTORY}
mkdir -- "$out"
stiffness_args=()
for d in 2.3 2.35 2.36 2.37 2.38 2.385 2.39 2.395 2.4 2.405 2.41 2.415 \
         2.42 2.425 2.43 2.435 2.44 2.445 2.45 2.455 2.46 2.465 2.47 2.48 \
         2.49 2.5 2.7; do
    stiffness_args+=(--stiffness "$d")
done
python3 src/convex_stiffness.py --y-cells 1024 \
    --subdivision 3 --workers 2 --refinement-rounds 0 \
    "${stiffness_args[@]}" --output "$out/stiffness.json"
for cells in 28 64; do
    python3 src/central.py "$cells" 2 > "$out/central_$cells.json"
done
python3 src/compare.py "$out"
