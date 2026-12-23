# Cross-cell covariance and curvature bias in three-dimensional thermal-deficit estimation from infrared measurements

This repository contains the Fortran 2018 programs and reference data accompanying the paper by Chunxiao Zheng. The programs estimate the time-integrated temperature lag inside a solid from noisy surface readings on a rectangular array. They compare local ordinary least squares (OLS), generalized least squares (GLS) and a correction using neighbouring readings (Q).

All inputs are synthetic. The Fortran programs generate the temperature profiles, observation grids, covariance models and random samples from the parameters and seeds in the source files. No image files, external datasets or online services are required to run the experiments.

## Inspect the results

- [Bias bounds](reference/bounds.txt) and [the 1,024-site comparison](reference/joint_refined.csv) give two different design decisions. With exact kernel moments and curvature limit 8, Q meets a bias tolerance of 3.5 × 10⁻⁶ on 28,800 sites while the absolute OLS bias exceeds it for a quadratic profile. Both meet 0.0002 on 1,024 sites. The two upper bounds on the smaller grid do not rank the actual worst biases.
- [Table 3](reference/table3.csv) holds the OLS estimate fixed. Omitting cross-cell covariance from the interval lowers coverage of the physical target from 95.0% to 45.8% in this example.
- [PCB power](reference/pcb.csv) and [noise thresholds](reference/pcb_thresholds.csv) compare two tests for the displaced profiles. These are numerical results for the stated alternatives and calibration assumptions.

## Reproduce the study

Use GNU Fortran with binary64, binary128, 128-bit integers and OpenMP, GNU Make, a POSIX shell, awk, mktemp, shasum and standard Unix utilities. The reference runs used GNU Fortran 15.2.0 and GNU Make 3.81 on arm64 macOS. A [serial build](REPRODUCIBILITY.md#execution-and-repeatability) is available without OpenMP.

Clone the repository or extract the source ZIP. Run these commands from the directory containing the Makefile.

```sh
shasum -a 256 -c SHA256SUMS
make -j4 run audit
make -j4 checked
```

The first build runs 26 programs and writes the results and four SVG figures to `results/`. The second repeats the calculations with runtime checks in `results-checked/`. Each audit checks the numerical relationships, compares 46 files with their reference digests, tests rejection of incorrect results and checks the two-dimensional correlation-length search.

**Success** means that all three commands exit with status zero and the two audits print `Audit passed (release)` and `Audit passed (checked)`. The [test logs and numerical diagnostics](REPRODUCIBILITY.md#reading-the-audit) help identify any discrepancy. Each audit can take several minutes.

For the calculations and figures alone, run `make -j4 run` in a fresh checkout. Use `make -j4 run OUT=repeat` to repeat them in a new directory. The [order-80 sensitivity calculation in Appendix E.2.4](REPRODUCIBILITY.md#order-80-quadrature) has a separate command.

To regenerate and check the 32 stored values for Eq. (8), GLS weights, Figure 3 and the cold-backed slab, run [`make references`](REPRODUCIBILITY.md#regenerating-the-reference-values). Only this optional calculation requires a C compiler and the MPFR and GMP development libraries.

## Find a table or figure

The [source-to-result index](REPRODUCIBILITY.md#find-a-result) maps the numbered programs to the article and Appendices A–E. The links below open reference files. The same paths relative to `results/` hold regenerated files.

| Article | Calculation | Reference output |
| --- | --- | --- |
| Figure 1 | OLS bias under refinement | [SVG](reference/figure1.svg) · [CSV](reference/figure1.csv) |
| Figure 2 | Variance and Monte Carlo estimates | [SVG](reference/figure2.svg) · [CSV](reference/figure2.csv) |
| Figure 3 | Independent and correlated errors | [SVG](reference/figure3.svg) · [CSV](reference/figure3.csv) |
| Figure 4 | Cross-cell share and GLS sensitivity | [SVG](reference/figure4.svg) · [Panel a](reference/figure4a.csv) · [Panel b](reference/figure4b.csv) |
| Table 1 | Design rules in §3.5.5 | Summary in the paper, with [bias bounds](reference/bounds.txt) and [sampling comparisons](reference/engineering.txt) |
| Table 2 | Interval coverage | [CSV](reference/table2.csv) · [Calibration](reference/14.txt) |
| Table 3 | Estimators and interval variances | [CSV](reference/table3.csv) · [Method comparison](reference/09.txt) |
| Table 4 | Correlation-length mismatch | [CSV](reference/table4.csv) · [Variance ratios](reference/10.txt) |
| Table 5, 1a–1b | Range and joint calibration | [1a, half the true length](reference/table4.csv) · [1b, refined intervals](reference/joint_refined.csv) |
| Table 5, 2 | GaN | [Variance and bias](reference/11.txt) · [Fixed sites](reference/engineering.txt) |
| Table 5, 3 | SiC | [Box and patch variances](reference/12.txt) |
| Table 5, 4 | PCB | [Power](reference/pcb.csv) · [Noise thresholds](reference/pcb_thresholds.csv) |

[Reading the reported values](REPRODUCIBILITY.md#reading-the-reported-values) explains which rows to use and how to recover quantities quoted in the text. The [plot program](plots/figures.f90) writes the SVGs and the CSVs for Tables 2–4.

To convert the four SVGs to PDF, use LibreOffice Draw with Arial installed for matching text layout.

```sh
mkdir -p figure-pdf
soffice --headless --convert-to pdf --outdir figure-pdf results/figure[1-4].svg
```

The [integer enclosures](cert/README.md) address exact-moment estimators. The [independent calculations](verification/), [numerical validator](validation/) and [regression tests](tests/) check the implementation and reported results. See [Reproduction details](REPRODUCIBILITY.md) for tolerances, scope and limitations.

[MIT License](LICENSE)
