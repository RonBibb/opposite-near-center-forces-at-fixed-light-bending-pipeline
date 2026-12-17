# Opposite near-center forces at fixed light bending

Public reproducibility repository for Ronald Bibb’s study of a prescribed positive point source across a stabilized gravitational interval. Read the [first-edition preprint](manuscript/paper-g-preprint.pdf) or inspect its [two-wall stiffness map](manuscript/two-wall-curvature-map.pdf). The benchmark and stiffness computations test the static, first-order response.

For the revised edition, read the [supporting derivations (PDF)](reproduction/supporting-derivations.pdf) or use the [complete supplement and reproduction instructions](reproduction/README.md). The pipeline includes the finite-radius, coupling-threshold, second-warp and visible-wall calculations. Revised preprint and supplement DOI [10.5281/zenodo.25334032](https://doi.org/10.5281/zenodo.25334032).

Published first-edition preprint DOI [10.5281/zenodo.24831043](https://doi.org/10.5281/zenodo.24831043).

## Reproduce the numerical certificates

From the repository root on Linux, use Python 3.14 and a fresh output directory. The reference environment used Python 3.14.4, python-flint 0.9.0 (FLINT 3.6.0), and mpmath 1.3.0.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
sha256sum -c SHA256SUMS
bash replay.sh replay-output
```

The replay uses two worker processes. It recomputes the stiffness sweep and both independent central-response benchmarks, then compares every scientific field with the saved JSON, including every point, interval endpoint, and control. A mismatch produces a nonzero exit status. The certified equal-stiffness bracket is 2.405 < D* < 2.440. The fixed-receiving-wall corollary is analytic and has a separate proof in the article.

## Data and provenance

- `data/certified_linux.json` is the original stiffness receipt. It retains the hashes of the original implementation, benchmark files, historical manuscript snapshot, and proof note.
- The public stiffness program uses the same numerical calculation. It reads the public benchmark receipt at its new location and hashes that input and the public implementation. The original program hashed the manuscript and proof note for provenance only. Runtime metadata and the stiffness program’s provenance fields are excluded from numerical comparisons. SHA256SUMS authenticates the distributed file bytes against the manifest in this Git revision.
- `src/central.py` and both saved benchmark receipts are the original files. [Benchmark derivation](docs/benchmark.md) and [prior-art comparisons](docs/literature-comparison.md).

On 4 December 2026 a fresh Linux clone of code revision `79955b21d6cd6822d4c0534fa1292d4ac2f49d5e` passed the manifest check and all three replays. The 38 stiffness points, eight stiffness controls, and both central-response benchmark records matched the saved scientific values.
