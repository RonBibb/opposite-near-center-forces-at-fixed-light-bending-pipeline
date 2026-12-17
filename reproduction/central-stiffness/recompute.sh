#!/bin/sh
set -eu
if [ "$#" != 1 ]; then
    echo "Usage: sh recompute.sh NEW_OUTPUT_JSON" >&2
    exit 2
fi
output=$1
base=$(dirname "$0")
set --
for d in 2.3 2.35 2.36 2.37 2.38 2.385 2.39 2.395 2.4 2.405 2.41 2.415 \
         2.42 2.425 2.43 2.435 2.44 2.445 2.45 2.455 2.46 2.465 2.47 2.48 \
         2.49 2.5 2.7; do
    set -- "$@" --stiffness "$d"
done
python3 -B "$base/src/convex_stiffness.py" --y-cells 1024 --subdivision 3 \
    --workers 2 --refinement-rounds 0 "$@" --output "$output"
python3 -B "$base/verify.py" --replay "$output"
