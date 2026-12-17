# Tabulated and plotted separations in the Lee torsion-balance data

The gap plotted for 16 isolated candidate matches exceeds the tabulated gap by about 4.1 µm even when both coordinates are read from Lee's own dissertation. Its origin remains unresolved. The torque fits in the [parent directory](../README.md) continue to use their stated coordinates. The comparisons here use publicly accessible reduced measurements. [Lee dissertation, Appendix A and Fig. 11.1](https://hdl.handle.net/1773/45542) · [Lee et al., accepted Fig. 5(a)](https://link.aps.org/accepted/10.1103/PhysRevLett.124.101101) · [arXiv v1](https://arxiv.org/abs/2002.11761v1)

| Plotted minus tabulated gap | Count | Median (µm) | Range (µm) |
|---|---:|---:|---:|
| arXiv Fig. 5(a) minus A.1, isolated candidates | 16 | +4.086 | +4.027 to +4.162 |
| Thesis Fig. 11.1 minus A.1, same candidates | 16 | +4.111 | +4.065 to +4.164 |
| arXiv Fig. 5(a) minus mean A.1 gap in inferred bin | 41 | +4.072 | +4.024 to +4.162 |
| Thesis Fig. 11.1 minus mean A.1 gap in inferred bin | 41 | +4.122 | +4.065 to +4.172 |

**How runs are linked.** For each arXiv bin above 150 µm, an isolated candidate is the only A.1 run within 10 µm of its plotted gap. This selection uses no torque ordinates. For the full comparison, the algorithm partitions the 95 runs in gap order into 41 contiguous groups with tabulated gap spans of at most 2.01 µm. The thesis caption specifies nominal 2 µm bins. The matching score combines the plotted gap difference with residuals in the three inverse-variance-combined torques and errors. It permits the common separation shift and torque scale estimated from the isolated candidates. Four changes to the matching score or ordering preserve all memberships. Omitting absolute plotted gap from the score preserves 39 of the 41 with or without rescaling torques. In both cases run6679 moves from bin 6 to bin 7. Keeping gap order and the within-bin span still constrains this comparison. Bin identities are inferred. [Figure measurements](figure_bins.csv) · [Isolated matches](isolated_bin_links.csv) · [Assignments and residuals](bin_membership_diagnostic.csv)

The APS-hosted accepted Fig. 5(a) and the arXiv panel agree in gap to within 0.144 µm across the 41 points. The 120th-harmonic measurement near 2.55 mm appears in all three figures. Its Newtonian guide value is missing in the arXiv vector series, so the saved figure fit uses 122 rows while these tables cover all 123 measurements per panel. One inferred singleton, run6347, gives 120th- and 54th-harmonic differences of 1.24 and 1.31 in units of the rescaled combined A.1 torque error. A common vertical rescaling does not reproduce all ordinates. The 52 µm figure in the PRL abstract is a nominal experiment minimum. The lowest tabulated gap is 46.2 µm, and the lowest arXiv and thesis bin centers are 50.69 and 50.75 µm. [Summary and residuals](checks.json) · [APS article record](https://doi.org/10.1103/PhysRevLett.124.101101)

**What the sources establish.** Appendix A.1 gives 95 run identifiers and eight numeric fields per run (gap, three torques and their uncertainties). Appendix A.2 contains 46 centering observations, eight with identifiers in A.1. These provide raw lateral dial readings. Appendix A.3 contains 33 separate calibration observations, with no science-run identifier in common. None of the inspected sources gives a complete verified set of final gaps, centering, paired sweeps and individual corrections for a science run. Empty fields mark unavailable values. The method paper gives the five-prior likelihood structure. Global priors alone cannot supply the missing run inputs. The accepted manuscript refers to separate APS supplementary material, whose contents were unavailable for this comparison. [Run coverage](per_run_coverage.csv) · [A.1](science_runs_a1.csv) · [A.2](science_centering_a2.csv) · [A.3](external_calibration_a3.csv) · [Manually transcribed global calibration quantities and source locations](global_calibration_inputs.csv) · [Lee et al., method paper, §7](https://doi.org/10.1088/1361-6382/abebf2)

The reported transition from a measured 13.1 µm to a fitted 14.1 µm screen-and-film offset would change the separation by 1 µm. The two measured epoxy thicknesses sum to 3.9 µm, numerically close to the difference, but the dissertation's separation formula already includes them. A specific attribution would require the actual transformation from A.1 to the gap inputs used in the fit. As a coordinate-sensitivity check, adding 4 µm to each A.1 gap moves the first diagnostic interval-length crossings from 4.29 and 5.25 µm to 4.43 and 5.41 µm. The second pair comes from the original reduced fit with shifted coordinates. It supplies neither a physical correction nor a confidence interval. [Lee, §§4.1, 5.7 and Table 11.3](https://hdl.handle.net/1773/45542) · [Saved fit sensitivity](../sensitivity.json)

## Verify the supplied numbers

Run in this directory using Python 3.9 or later. The default check uses the seven tables, the two fitted input tables in the parent directory, and the Python standard library. It recalculates isolated matches, alternative partitions, direct run joins and summary values in a temporary directory. It compares the results to the supplied records. The missing-data flags describe the documentary search, and the global-prior table is a manual transcription with source locations. The verifier tests numerical and table consistency.

```sh
python3 -B verify.py
```

## Repeat extraction from the source documents

Download the three exact documents into a separate directory. The commands below use curl. The Python driver checks their SHA-256 values listed in [sources.json](sources.json). It then uses Poppler's pdftotext and pdftocairo plus tar to reconstruct the Appendix tables and digitize the vector panels before repeating the same comparisons. The vector parser was checked with Poppler 26.09.0 and uses explicit tick anchors, stroke colors and transforms. A different PDF revision or converter can change the SVG representation. The fully offline check above is independent of Poppler. The command reads the files in the indicated directory and writes its comparisons to temporary storage.

```sh
mkdir -p primary
curl -fL 'https://digital.lib.washington.edu/server/api/core/bitstreams/6013936a-da00-42b7-ba0a-4dff0cb05bf8/content' -o primary/lee_thesis.pdf
curl -fL 'https://link.aps.org/accepted/10.1103/PhysRevLett.124.101101' -o primary/prl_accepted.pdf
curl -fL 'https://arxiv.org/src/2002.11761v1' -o primary/prl_arxiv_v1_source.tar
python3 -B verify.py --primary-dir primary
```

A successful check reports shifts of +4.086 and +4.111 µm, membership agreement for 39 of 41 bins without absolute plotted gap, eight A.2 science-run joins and zero A.3 joins. The original source documents remain available from their authors, host university and publishers.
