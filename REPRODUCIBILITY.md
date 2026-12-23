# Reproducing the numerical results

[Run the study](README.md#reproduce-the-study) · [Find a result](#find-a-result) · [Read the reported values](#reading-the-reported-values) · [Appendix E.2.4](#order-80-quadrature) · [Audit](#reading-the-audit)

The Fortran 2018 programs generate the synthetic inputs, run the calculations and simulations, draw the figures and check the results. Make and the shell organize builds, file handling and checksums. The grid test uses awk to insert calls to a Fortran routine in a temporary copy of the source.

## Execution and repeatability

Run the [three commands in the README](README.md#reproduce-the-study) from a fresh, writable checkout. GNU Fortran must support binary64, binary128 and `selected_int_kind(38)`. The two configurations in the [Makefile](Makefile) use `-ffp-contract=off`. The optimized build uses `-O2`. The checked build uses `-O0 -g -fcheck=all -finit-real=snan -ffpe-trap=invalid,zero,overflow -fbacktrace`. Both use `-ftrapv` for the integer enclosures.

Each calculation needs a new output directory. Reuse a build directory only with the same compiler and flags. The checkout path may contain spaces. Use a simple name without spaces for the build directory.

| Task | Command |
| --- | --- |
| Repeat the full optimized run and audit | `make -j4 audit OUT=repeat` |
| Use fresh build and output directories | `make -j4 run B=build2 OUT=trial` |
| Check the supplied results without rerunning the experiments | `make verify OUT=reference` |
| Check numerical relationships alone after an optimized run | `(cd results && ../build/validate)` |
| Check numerical relationships and file digests | `make verify OUT=results` |
| Do the same for the checked build | `make verify MODE=checked OUT=results-checked` |
| Repeat the regression and grid tests on existing results | `make test OUT=results` |

GNU Make's `-j4` controls build jobs. OpenMP uses four threads per team by default. With multiple threads, [the driver](tests/run.sh) overlaps two independent computations, `checks` and `gls_audit`, with the other programs. To run in sequence with one thread, or compile without OpenMP, use the first or second command respectively.

```sh
make OMP_NUM_THREADS=1 run OUT=one-thread
make OMP= OMP_NUM_THREADS=1 B=serial run OUT=serial-results
```

### Random samples

- **Figure 2 and Appendix E.1.** Programs 03–05 assign each replicate its position in the Park–Miller stream. A projection on M sites consumes 2M draws, so the next starting state is the current state times 16807^(2M) modulo 2147483647. The sum follows replicate order regardless of thread count. Program 04 scales the noise before projection. Programs 03 and 05 scale the projected variance.
- **Figure 2.** Program 03 starts at 20261212, divides the state by the modulus in binary32 and promotes each uniform to binary64. It uses the cosine branch of Box–Muller with a fresh pair per draw. The order from slowest to fastest is cell y, cell x, local x, local y. The [independent simulation](verification/checks.f90) uses MRG32k3a, all six initial components set to 20261214, and both outputs of each Box–Muller pair at consecutive global y positions. Each stream continues across four grids with 5,000 vectors per grid.
- **GaN, Appendix E.2.2.** Program 11 uses a serial Park–Miller stream starting at 20261212. Each of 5,000 replicates selects 60 of 1,200 sites without replacement by a partial Fisher–Yates shuffle with rejection. At each site it draws fresh binary64 pairs for iid, AR(1) and contaminated errors in that order, using the cosine branch. The scan runs over cell x, cell y, local x and local y, last index fastest. Each AR(1) scan starts in stationarity. The contamination variance includes the variance of the conditional mean over subsets.

## Find a result

[Tables and figures](README.md#find-a-table-or-figure) link directly to the [reference files](reference/). The same filenames appear in `results/` and `results-checked/`. Numbers 01–17 identify programs in [src/](src/). Section references below follow the paper, with Appendices A–E in the Supplementary Material.

| Paper | Computation | Files to inspect |
| --- | --- | --- |
| §§3.5.3–3.5.4, B.4, B.7–B.9 | 15 and [16](src/16_bias_constants.f90) evaluate bias examples. [Integer enclosures](cert/README.md) give directed bounds under exact kernel moments. | `15.txt`, `16.txt`, `bounds.txt`, `caps.dat` |
| §§4.1–4.3, E.1 | 01–05 compare two integration routes, grid refinements, simulated variances and fixed budgets. | `01.txt`–`05.txt`, `figure1.csv`, `figure2.csv` |
| §§4.4–4.5, E.1 | 06, 07 and [analysis](analysis/analysis.f90) separate within-cell and cross-cell terms. | `06.txt`, `07.txt`, `figure3.csv`, `figure4a.csv` |
| §§4.6–4.7, C.1 | 09 exports the weights. 14 calibrates the interval. 08 uses both files. | `09.txt` → `table2_inputs.dat` → `14.txt` → `kappa.dat` → `08.txt`, `table2.csv`, `table3.csv` |
| §4.8, B.8, C.2 | 16, [GLS calculations](verification/gls_precision.f90), analysis and [engineering](analysis/engineering.f90) compare limits, fixed weights and refitted weights. | `16.txt`, `gls_precision.txt`, `engineering.txt`, `figure4b.csv` |
| §5.1, Table 5 rows 1a–1b | 10 refits at seven lengths. Analysis compares OLS and Q on 1,024 sites using the bounds in `caps.dat`. | `10.txt`, `table4.csv`, `joint.csv`, `joint_refined.csv` |
| §5.2, E.2 | 11 and 17 compare GaN designs and noise models. Engineering restricts the designs to fixed sites. | `11.txt`, `17.txt`, `engineering.txt`, `experiments.txt` |
| §5.3, E.3 | 12 compares a bounding rectangle with three separate SiC patches. | `12.txt`, `checks.txt` |
| §5.4, D.4 | Experiments supplies matched amplitudes to 13 and 17. Analysis independently integrates the profiles and computes power and noise thresholds. | `pcb_amplitudes.dat`, `13.txt`, `17.txt`, `analysis.txt`, `pcb.csv`, `pcb_thresholds.csv` |
| Appendix D | [Independent checks](verification/) cover time integration, variance, GLS weights, SiC and a second simulation. | `checks.txt`, `gls_precision.txt`, `gls_audit.txt` |
| Figures 1–4, Tables 2–4 | [The plot program](plots/figures.f90) exports the data and draws each panel. | `figures.txt`, four SVGs and the linked CSVs |

[Experiments](experiments/experiments.f90) runs in both standard builds. Its [report](reference/experiments.txt) includes the continuous variance limits, signed biases, corrected-to-OLS variance ratios, projection bounds, slab and observation-window comparisons, matched PCB profiles and power ceilings. To run just this group after `make build-all`, use a fresh directory.

```sh
mkdir extra && (cd extra && ../build/experiments > experiments.txt)
```

## Reading the reported values

### Coverage and bias

- **Table 2.** Use the factor 1.27 in `kappa.dat`. The last row of [14.txt](reference/14.txt) uses the joint derivative maximum 2/√e instead of the separate terms in Eq. (C.2). Its 1.25 is a sensitivity result. Both interpolation calculations assume exact arithmetic.
- **Table 3.** The two OLS rows share the same point estimate and true variance. Only the variance used to form the interval changes. For the direct quadrature weight excess in §4.7, sum the first weight column `w(:,1)` in [09](src/09_Table3_benchmark.f90) on the 64 × 16 midpoint grid and subtract `J = int int K` from [16.txt](reference/16.txt). The difference is 2.164 × 10⁻⁵.
- **§4.8 and C.2.** The last two rows of [engineering.txt](reference/engineering.txt) retain the original GLS weights and add an independent component with fraction 0.001 at fixed marginal variance. The last column gives physical coverage of 80.58% and 77.43% with the 1.27 factor. To use the actual mixture standard deviation, take `s` as the square root of column 6 and `b` as the fifth value on line 2 of [table2_inputs.dat](reference/table2_inputs.dat). With Φ the standard normal CDF and `z = 1.95996398454`, physical coverage is `Φ(z − b/s) + Φ(z + b/s) − 1`, giving 90.89% and 91.59%. Fitted coverage is 95%. Figure 4(b) refits at each positive fraction and places the fractions at equally spaced tick marks.
- **Figure 2.** The line fits the four analytical log variances against log cell count. The circles show simulations. The simulated slope is reported separately in `03.txt`.

### Table 5

| Row | How to read the calculation |
| --- | --- |
| 1a | Select `length_ratio = 0.5` in [table4.csv](reference/table4.csv). The true-to-reported variance ratio is 3.44, the oracle factor is 1.85 and fitted coverage is 70.9%. |
| 1b | Read `calibrated_half_width` in [joint_refined.csv](reference/joint_refined.csv) for OLS and Q. Both bias bounds meet 0.0002. Two upper bounds alone do not rank the worst biases. |
| 2 | In [11.txt](reference/11.txt), select `(15,5,4)` in the first block for the variance and bias. In the AR(1) row, `(MC SD / Analytic SD)² = 1.04124` gives the variance ratio in E.2.2. [Engineering](reference/engineering.txt) lists the five designs out of 42 that retain the 60 × 20 site array. |
| 3 | In [12.txt](reference/12.txt), divide the single bounding variance by the retained multi-patch variance to get 2.47. At length 0.25, `cross / total` gives 8.57%. |
| 4 | In [pcb.csv](reference/pcb.csv), select OLS, `sigma = 0.4` and `calibrated_power` for 4,416 and 7,200 sites per map. The powers are 81.29% and 95.38%. At 0.408 both fall below their targets. [Noise thresholds](reference/pcb_thresholds.csv) use bisection on [0.36, 0.44] with higher-order comparisons in the last two columns. |

### Order-80 quadrature

Appendix E.2.4 compares projection residual quadrature orders on the fixed array. The [standalone program](verification/fixed_order80.f90) keeps order 20 for cell moments and uses order 80 per quadrant axis for the residual. It reads no input files and prints to the terminal, separately from the 46 files in each standard run.

```sh
gfortran -std=f2018 -ffree-line-length-none -O2 -ffp-contract=off -fcheck=all verification/fixed_order80.f90 -o fixed_order80
./fixed_order80
```

Columns are Nx, Ny, m, bias allowance, standard deviation and additive half-width. The first four half-widths match `engineering.txt` to seven decimal places. The coarsest changes from 0.0077939 to 0.0077953. The last line compares the unrestricted and restricted minima and gives the percentage increase.

## Reading the audit

A complete audit prints `Audit passed (release)` or `Audit passed (checked)` and exits with status zero. A message from `validate` alone covers only the numerical checks. If a test group fails, Make displays its log and stops. The logs in `build/` or `build-checked/` are replaced when that group runs again.

| Check | What to inspect |
| --- | --- |
| Source and data integrity | `shasum -a 256 -c SHA256SUMS` checks the distributed files before the build. |
| Numerical consistency | [The validator](validation/validate.f90) checks fields, labels, grids, identities, bounds and plotted geometry. It independently recomputes selected quantities. See `validate.txt`. |
| File identity | [Optimized](reference/release.sha256) and [checked](reference/checked.sha256) manifests cover 46 outputs each. `compiler.txt` records the platform, flags, thread count and executable digests separately. |
| Incorrect outputs | [Output tests](tests/reject.sh) write the diagnostic for each of 26 deliberately altered output sets to `reject.log`. |
| Incorrect calculations | [Program tests](tests/producers.sh) record 73 rebuilt variants in `producers.log`. Each must change the designated output and trigger the specified numerical or graphical diagnostic. |
| Correlation-length search | [Search tests](tests/grid_probe.sh) record the full grid check, analytic maxima and tests for skipped or repeated evaluations in `grid_probe.log`. |

Compiler options and maths libraries can change low-order digits. If the numerical checks pass but a digest differs, compare the affected values and `compiler.txt` with the reference configuration before drawing conclusions. The tests apply to the designs in the paper. A different geometry or noise model requires its own error analysis and calibration.

### Numerical comparisons and stored values

The standard runs start in an empty output directory. The checks below use constants embedded in the source. You can [regenerate these values](#regenerating-the-reference-values) separately.

| Quantity | Computation and comparison |
| --- | --- |
| Time factor in Eq. (8) | [checks.f90](verification/checks.f90) evaluates the closed form and positive integral at quadrature orders 22 and 28 in binary128. The stored values for radii 0.5, 1.0 and 1.7 come from a 60-digit decimal evaluation. |
| GLS weights and conditioning | [gls_precision.f90](verification/gls_precision.f90) compares binary128 coefficients with a bordered solve and stored coefficients from a 60-digit solve. Printed condition and solve diagnostics round to nearest. [gls_audit.f90](verification/gls_audit.f90) independently solves the 20 × 20 cell systems for 17 combinations of fitted and true lengths. Tolerances appear in `gls_audit.txt`. |
| Figure 3 | Program 07 recomputes the two variance series. The validator compares them with stored values from an independent grid calculation at lengths 0.25 and 1.00. Absolute tolerances are 10⁻¹⁸ for independent errors and 5 × 10⁻¹⁶ for correlated errors. |
| Cold-backed slab, D.1 | The validator integrates the impulse response with 120 Gauss–Legendre nodes per spatial axis and per segment in 1/√τ. It compares the result with stored 180-node values to within 2 × 10⁻¹³, then checks both image cutoffs. Absolute tolerances are 4 × 10⁻⁹ for the steady response and 4 × 10⁻¹² and 4 × 10⁻⁸ for deficits at pulse lengths 0.001 and 10, respectively. The extended-window calculation runs both orders 120 and 180. |

The [Figure 2 checks](validation/figcheck.inc) recompute the analytical and simulated slopes to within 10⁻¹¹ in `03.txt` and 6 × 10⁻¹¹ in `figures.txt`. The [Figure 3 checks](validation/lines.inc) compare line and legend endpoints to within 5.1 × 10⁻⁶ SVG units. The [axis checks](validation/plot_labels.inc) cover tick positions, signs, labels and symbols.

The numerical tolerances apply to the specified calculations. Only the [integer enclosures](cert/README.md) give directed bounds for the exact-moment estimators. See the [weight](validation/weights.inc), [bias](validation/bias_bounds.inc), [physical](validation/physical.inc), [budget](validation/sampling.inc) and [variance](validation/covariance.inc) checks for the individual comparisons. The [PCB witness](validation/witness.inc) applies to the stated quadratic contrast and the additive OLS rule. Appendix D.4 shows that two nonnegative maps with the prescribed common steady reading cannot realize this contrast.

### Regenerating the reference values

With a C compiler and the development files for [GNU MPFR](https://www.mpfr.org/) and GMP installed, run

```sh
make references
```

The [Fortran program](verification/references/references.f90) prints the 32 results before reading the comparison values. A short [awk script](verification/references/stored.awk) copies the literals from [checks.f90](verification/checks.f90), [gls_precision.f90](verification/gls_precision.f90) and [validate.f90](validation/validate.f90). A mismatch stops the run. The standard builds and audits run independently of this command.

- [Time factor and GLS weights](verification/references/high_precision.f90). The program evaluates the closed form of Eq. (8) and solves the six-equation bordered system with partial pivoting for seven ratios `h/ell`. It uses MPFR at 320 bits, including guard bits, and prints 60 significant digits. It rounds directly from the working precision to check the three time factors at 39 decimal places and the 14 outer weights at 32 significant digits. The [C interface](verification/references/mpfr_io.c) handles storage and decimal formatting.
- [Figure 3 and slab response](verification/references/quadrature.f90). In binary64, the program integrates the site weights with a 10 × 10 Gauss–Legendre rule per cell and contracts the two covariance matrices along the sample axes. It checks four independent and eight correlated variances. The slab integral uses 180 nodes per spatial axis and per time segment to obtain one steady response and two deficits. The absolute tolerances are those in the table above.

For libraries outside the compiler search paths, set `MPFR_PREFIX` to the directory containing `include/` and `lib/`. The Makefile detects the Homebrew prefix when available.

### Two-dimensional search

For the reference weights, [the grid test](tests/grid_probe.sh) inserts a [Fortran observer](tests/audit_grid.f90) at the inner product in a temporary copy of [program 14](src/14_AppC1_kappa.f90). It checks all 17,049,605 pairs on five grids, reconstructs each axis kernel in binary128 and reverses the order of contraction. Absolute tolerances are 4 × 10⁻¹⁵ for kernel entries and 2 × 10⁻¹² for contractions. The report and calibration file must match the ordinary run byte for byte.

[Nine analytic maxima](tests/grid_probe.f90) test the search away from the corner maximum of the reference design. At spacing `d = 0.1875`, the signed stencil `(1, 1, −b)` with `b = 1 / (1 + 4 exp(−3d²/(2t²)))` sets a unique peak at length `t` on each axis. Transposing the peaks tests both scan directions. The controls skip rows or triangles, repeat kernels at even or every fourth index, or substitute a neighbouring column at the inner product. Reusing every fourth kernel leaves the reported example unchanged but moves a test peak from index 3504 to 3505. The unrounded values distinguish changes hidden by rounding to two decimals.
