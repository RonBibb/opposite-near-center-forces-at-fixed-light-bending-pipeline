# Torsion-balance comparison for the Paper G visible wall

The reduced fits show sensitivity to the shapes predicted by both benchmark stiffnesses. They assume the two dimensionless models are held fixed as physical lengths are rescaled by L. The first rise through a profile difference of 3.84 occurs near 4–4.5 µm for the soft example and 5–5.5 µm for the stiff example. These figures give the sensitivity of two reductions of the **same experiment** using a common wedge calculation. They do not have collaboration-validated confidence coverage. The unscreened, static linear law is assumed to apply to ordinary matter throughout both sets of test bodies.

## Inputs and observation

Lee et al. measured torques at 120, 18 and 54 times the rotation frequency. Appendix A.1 of Lee's dissertation gives the corrected three-harmonic torques, errors and tabulated gaps for 95 science runs. Figure 5(a) in arXiv v1 shows measurements binned from these same data, together with the Newtonian guide used in our binned reduction. The PRL abstract quotes a nominal gap range of 52 µm–3.0 mm. The 95 tabulated gaps begin at 46.2 µm and the lowest arXiv bin center is 50.69 µm. The nominal minimum is therefore unsuitable as a row-selection rule. We retain all 95 runs and separately report the effect of removing the nine tabulated gaps below 52 µm. [Lee et al., PRL](https://doi.org/10.1103/PhysRevLett.124.101101) · [arXiv v1](https://arxiv.org/abs/2002.11761v1) · [Lee dissertation, Chapters 2, 4, 5, 8, 11 and Appendix A](https://hdl.handle.net/1773/45542) · [Fourier–Bessel apparatus method](https://doi.org/10.1088/1361-6382/abebf2)

The susceptibility of the patterned laboratory bodies to a Yukawa force was calculated before comparing with data. Each annular wedge contributes a radial integral of r J_m(kr), an angular Fourier coefficient, and a finite-thickness factor. For q² = k² + 1/λ², the product of the two thickness factors enters the k-integral as (1−exp(−t₁q))(1−exp(−t₂q)) exp(−sq)/q³, with measure k dk. The source pattern has 120 or 18 repeats. The 54th harmonic is the third harmonic of the 18-fold pattern. The three torque predictions are linear in the signed angular moments and in the potential-mode weights. The calculation uses both annuli’s actual radial intervals on foils 2 and 4, pattern widths, thicknesses, removed masses and glue contrast. Table 4.2 of the dissertation specifies grams for the total removed masses. A point-force evaluated at the foil gap would miss this spatial averaging. [Wedge code](apparatus.py)

## Two reductions of the data

1. **Individual runs.** The main fit uses the 285 published torques, one free multiplicative amplitude per harmonic, and a common gap offset with a 1.4 µm Gaussian metrology penalty. The observed gap uncertainty enters via the model slope as in the published objective. All evaluations include the three torques from each run. Floating the amplitudes removes reliance on absolute torque normalization. The grid spans 1 µm–1 m in L with refined crossings. [Measurements](lee_A1_torques.csv) · [Primary profile](fit_fine.json) · [Full scan](fit_scan_fine.csv)
2. **arXiv v1 figure.** We read error-bar endpoints, measured centers and fitted Newtonian curves from the vector coordinates in the paper’s figure source. The displayed bins combine runs and use the authors’ baseline fit. The check uses 122 of 123 possible bin/harmonic combinations. One practically zero 120th-harmonic baseline ordinate was absent from the vector curve. The code multiplies the binned Newton value by the modified-to-Newton wedge ratio, and profiles the gap offset. Variants allow separate amplitudes, condition on the printed baseline, or include a common calibration uncertainty and the external-sphere response. These fits depend on baseline information already estimated from the same data. Combining their statistics with the individual-run likelihood would double count the measurements. [Plot-reading code](published_figure_check.py) · [Figure-derived numbers](lee_fig5_bins.csv) · [Results](fit_published_bins.json)

The separation offset also appears inside the dissertation. In 16 isolated candidate matches, Fig. 11.1 gives gaps a median 4.11 µm above the entries in Appendix A.1, compared with 4.09 µm for the arXiv figure. The source of this shift in the reduction remains unknown. The +4 µm row below tests how the assumed coordinate affects the fitted interval length. Reconstructing all 41 bins and comparing them with APS's accepted manuscript localizes the difference. The gap comparison retains the measured 120th harmonic at about 2.55 mm, giving 123 measurements per panel. The missing Newtonian guide ordinate leaves 122 usable in the earlier binned fit. [Gap comparison, source versions and reproduction](gap-records/README.md) · [Individual-run sensitivity](sensitivity.json)

| Fit using all three harmonics | Soft first crossing, µm | Stiff first crossing, µm |
|---|---:|---:|
| 95 dissertation runs, three floating amplitudes | 4.29 | 5.25 |
| Same runs, all gaps shifted by +4 µm | 4.43 | 5.41 |
| Same runs, omit gaps below 52 µm | 4.30 | 5.26 |
| arXiv v1 bins, three floating amplitudes | 4.39 | 5.36 |
| arXiv v1 bins, fixed published Newton baseline | 4.14 | 5.13 |
| arXiv v1 bins, modeled external-sphere calibration | 4.16 | 5.15 |

Each crossing is the first L for which χ²(L)−χ²(best) = 3.84 within the corresponding reduced fit. This threshold is a diagnostic, and no coverage calibration is presumed. The Newtonian limit produced χ² = 278.92 in the individual-run calculation. The experiment reports 274.99 with its five profiled metrology parameters. Best-fit small nonzero L improves the individual-run χ² by about 2.7 for either case. Within this fit, the measurements probe the intervening force shape. The improvement over the Newtonian limit does not establish a detection.

At L = 6 µm the individual-run increases from the best fit are 50.84 and 14.50 for the soft and stiff models. As a different statistic on the same observations, the [fixed-L contrast](sensitivity.py) projects the nominal Newton template orthogonally to the three freely normalized modified templates. It includes the common per-run gap error across harmonics and the common metrology offset as linearized covariances. Increasing the amplitude used to propagate gap error to 1.15 times nominal gives standardized contrasts of 6.98 and 3.84 toward Newton. These scores are conditional on Gaussian metrology and the reduced geometry. The 120th harmonic alone gives first profile crossings at 4.23 and 5.18 µm. Using only the 18th and 54th gives the weaker 6.90 and 8.48 µm. [Checks](sensitivity.json)

## Controls and precision

For a single attractive Yukawa at λ = 40 µm the collaboration found α = 0.394 ± 0.286. The individual-run fit gives 0.472 with local width 0.288, and the fixed-Newton figure check gives 0.402 with width 0.269. We also repeated their unsigned Gaussian criterion, integrating the fitted Gaussian in α from −1 to +1 and searching for 95% enclosed probability. The public-data reductions give 39.30 µm (individual), 40.23 µm (binned free), and 38.16 µm (binned fixed) against the published 38.6 µm. These checks assess the apparatus calculation in the range relevant to G. The published 38.6 µm applies to the range of a single Yukawa. At 100 µm the free-amplitude controls differ more from the published α fit. The approximate likelihood should not be used as a replica at every range. [Control calculations](controls.json) · [Published result](https://doi.org/10.1103/PhysRevLett.124.101101)

The treatment of experimental uncertainties changes the result more than numerical refinement does. The coarse and fine quadratures change the first crossings by less than 0.0001 µm. The grids use different Fourier spacings, wavenumber cutoffs, radial quadrature subdivisions and Yukawa-range tabulations. Inactive terms with λ below 1 µm are dropped in the laboratory templates at gaps of order 50 µm. The light tensor and scalar masses/weights were independently interval-enclosed. The profile χ², apparatus integrals and fitted crossings are floating-point estimates. [Fine calculation](fit_fine.json) · [Coarse calculation](fit_baseline.json) · [Force certificate](../certified_light_refined.json)

## Why there is a second allowed branch

When every force in the apparatus is multiplied by the same constant, a gravitational torque calibration absorbs it. With three freely floating amplitudes, the separation profile alone returns to its Newtonian shape for very large L. Its upper crossing near 9 mm reflects the loss of absolute calibration in that reduction. It is not a physical endpoint.

To test this, the [sphere calculation](calibration.py) forms the complex third Fourier harmonic of the torque between two sets of three finite spheres. It uses the 2020 placement-circle radii of 16.48 and 190.5 mm, the measured sphere masses, and the reported lateral and vertical offsets. For each massive mode, the two uniform-sphere form factors multiply the Yukawa interaction. The ratio used for the comparison is the science torque enhancement divided by the calibration torque enhancement. We adopt the predecessor instrument’s nominal sphere diameters of 0.25 and 2.5 inches as a finite-size assumption. The centered point-sphere, rotated-offset and varied-radius cases are recorded separately. The central calculation gives a Newtonian calibration torque of 2.104 fN m against the reported 2.112 ± 0.005 fN m. This residual, reuse of the plotted Newton fit and incomplete run-level metrology matter when interpreting the long-L side. [Lee, chapter 8](https://hdl.handle.net/1773/45542) · [Cook, section 6.4](https://hdl.handle.net/1773/24309)

With a common 0.5% scale uncertainty, the illustrative calibrated scan crosses back at about 0.73 m (soft) or 0.74 m (stiff). The point-sphere centered variant moves those values to about 0.74–0.75 m. These are calibration sensitivity diagnostics. No global upper limit on L follows from the ratio to the sphere calibration or from the free-amplitude fits. As L tends to infinity, science and calibration both approach the same factor 2.98596033. [Calibration results](calibrated_summary.json) · [Scan](calibrated_scan.csv)

The same apparatus also had a nominal mechanical torque scale. Lee used a geometrical optical angle calibration, the pendulum's moment of inertia and its measured free oscillation frequency. He estimated the inertia and angle-scale uncertainties at roughly 1% each and measured the frequency much more precisely. He then adopted the external gravitational calibration. An absolute-torque analysis using an independent mechanical scale and a Newton constant anchored at long distances would retain information discarded by the ratio. This supplement does not evaluate such a likelihood. [Lee, §§7.2 and 8.2–8.3, Eqs. (8.2)–(8.3)](https://hdl.handle.net/1773/45542)

## Reproduction and remaining step

The saved data tables suffice to rerun every calculation using Python, NumPy, SciPy and Matplotlib. Run in this directory, sequentially. The geometry stage builds the template tables.

```sh
python3 -B apparatus.py geometry baseline
python3 -B apparatus.py fit baseline
python3 -B apparatus.py geometry fine
python3 -B apparatus.py fit fine
python3 -B published_figure_check.py
python3 -B calibration.py
python3 -B sensitivity.py
python3 -B controls.py
python3 -B plot_fit.py
```

To repeat the extraction, apply pdftotext -layout to Lee’s dissertation and pass the resulting file to `python3 -B apparatus.py extract`. For the figure, extract `fig5a.pdf` from the arXiv source, convert with `pdftocairo -svg fig5a.pdf fig5a.svg`, and pass `fig5a.svg` to `published_figure_check.py`. SHA-256 identifiers of the dissertation PDF, arXiv source archive and figure PDF, respectively, are `00d13a466e4f8c14c3f6067d49d90fd0c49a89e72a8cf93f3a79c18d6aef924a`, `114bac164ab553858a310a569b5a165cc3a97b03285dc880288c5ecbf3284952`, and `bb4c2801edb0c81fa00dc27922ee32479bf541bd7721025bac0f841b7a2e29ca`.

A calibrated confidence interval would require a verified 95-run input table, the transformation from that table to the Appendix A.1 gaps and display bins, epoch-dependent center and stage reductions, and paired sweep and harmonic corrections. Controlling the likelihood would also require reproducing the Newtonian and signed single-Yukawa fits with their five measured nuisance parameters and validating coverage across both branches. The inspected records contain only partial run-level metrology. APS's separate supplement could not be inspected. [Coverage by run and unresolved records](gap-records/README.md)
