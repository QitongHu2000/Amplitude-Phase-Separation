# Amplitude–Phase Separation

This repository contains the MATLAB programs, finite-dimensional data and vector figures for *Quantum Simulation of Non-Unitary Dynamics via Amplitude-Phase Separation*. Sections 5.1–5.3 correspond to Figures 2–4. Files for the remaining figures are in the matching numbered directories.

## Reproduce the figures

From the repository root, use MATLAB R2025b.

~~~matlab
addpath('code')
run_numerics                 % Figures 2–4 and their tables
verify_numerics(false)       % Check the Section 5 data only
~~~

For a complete rebuild run `run_all_figures`. The MATLAB-only alternative `run_all_figures(false)` retains the supplied Figure 5 PDFs. All new output is written under `code/figure_0X/`. To check the supplied CSV and MAT files without redrawing the figures, run `verify_numerics`. No cloud service, external data download, random seed or quantum device is required.

Figure 1 is a scalar illustration. Figure 5 is a diagram, built from the same standalone [TikZ source](code/figure_05/overview.tex) in both languages. Its optional rebuild uses pdfLaTeX for English and XeLaTeX for Chinese with the standalone, TikZ and xeCJK packages. The Chinese font choices are Songti SC, Noto Serif CJK SC or FandolSong. The drawing routines for the data figures use square axes and one legend per figure.

## Finite series in Sections 5.1 and 5.2

The reference is the exponential of the finite matrix applied to a unit vector. The trajectory panels use $M=5$. Each marker is evaluated at its own elapsed time. The adjacent panels plot the full endpoint vector error $\|\widetilde u-u\|_2$ against $N_tM$. The error orders are 1 through 5 in Figure 2 and 1 through 4 in Figure 3. The global shifted curve uses the shift $\|A_1\|_2$. All three series have the same maximum total insertion order at a plotted abscissa.

| Series | Actual segments | Maximum local order | Time cells per segment |
|---|---:|---:|---:|
| `global_shift` | 1 | $N_t M$ | $10^4$ |
| `unshifted` | $N_t$ | $M$ | $10^4$ |
| `amplitude` | $N_t$ | $M$ | $10^4$ |
| `global_same_grid` | 1 | $N_t M$ | $10^4N_t$ |
| `segment_shift` | $N_t$ | $M$ | $10^4$ |
| `amplitude_exact_gaps` | $N_t$ | $M$ | $10^4$ |

The last three rows give endpoint controls. Equal insertion order alone allows different time grids. The controls compare the same global series on a finer grid, the segmented shifted series and the finite amplitude series with exact dissipative gaps. The short-segment condition of Theorem 5 concerns a certified algorithm. These series comparisons include longer segments.

- [Figure 2](code/figure_02/figure_02.pdf) uses $x_j=2\pi j/8$, $j=0,\ldots,7$, periodic centered differences, diffusion coefficient $0.2$ and final time 2. Normalize $\exp(1.25\cos(x_j-\pi/3))(1+0.12\cos(2x_j+0.25))$. The advection speed and reaction rate are $(0.1,1)$ and $(2,0.75)$. The sampled component is at $x_2=\pi/2$. Both constant-coefficient examples commute. [Samples](code/figure_02/figure_02_samples.csv) and [endpoint controls](code/figure_02/figure_02_endpoints.csv) are supplied.
- [Figure 3](code/figure_03/figure_03.pdf) uses the normalized vector proportional to $(1,0.15,0.70)^\top$ at final time 4. The anisotropic case has $\Omega=(0.5,0.8,1.1)^\top$, $T_1=0.2$, $T_2=0.1$. The isotropic case has $\Omega=(0.6,0.8,1)^\top$ and $T_1=T_2=0.6$. Green triangles on the boundaries indicate out-of-range components of the unshifted series. The [unclipped samples](code/figure_03/figure_03_samples.csv) flag 26, 18, 14 and 0 such components in (a)–(d). The flag is $-1$ below and $+1$ above the visible range. See the [endpoint controls](code/figure_03/figure_03_endpoints.csv) for full-vector errors.
- In the MAT files `regime_results` includes matrix inputs, initial vectors, trajectories and all plotted order errors. The endpoint tables report `abs_error`, `unit_error` for Euclidean distance between the two normalized vectors with phase fixed, and `unit_up_to_phase` after minimizing over a global phase. Also included are both norms, actual mesh and segment counts, and the marker `used_in_plot`. There are 216 endpoint records and 180 sample records across the two figures.
- The [30 Gaussian controls](code/figure_03/figure_03_gaussian.csv) use the anisotropic Bloch matrix at $t=4$. They compare $N_t=1,5,9$, $M=1,\ldots,5$ and $(R,N_A)=(8,100),(12,256)$. The plots use the first Gaussian rule. `passes_short_segment` concerns only $A_{2,\max}t/N_t<\log 2$. The continuous truncated series is computed by an order-block matrix exponential. Its distinct-index grid version with exact gaps is computed by a block matrix power. `time_grid_change` and `gaussian_change` are norms of successive differences. They need not add up to the total error.

### Stable classical evaluation

The scalar shift factor $\exp(-\|A_1\|_2t)$ is restored after matrix powering. The amplitude series is evaluated by causal convolution, with the zero lag excluded after an insertion. Every gap is multiplied by the same exponential rate in its duration and the common factor is removed after composing all segments. This preserves each insertion history because its gap lengths sum to $t$.

The normalized midpoint sum uses the same finite nodes in every experiment. For small spacings the direct cosine sum suffers cancellation near $e^{-40}$. The code uses Poisson summation to evaluate that finite sum. With $h_a=2R/N_A$, $x=\sqrt{\lambda r}$, and even $N_A$, its unnormalized numerator is

$$
\sum_{\ell\in\mathbb Z}(-1)^\ell e^{-(x+2\pi\ell/h_a)^2}
-\frac{h_a}{\sqrt{\pi}}\sum_{j=N_A/2}^{\infty}
  e^{-((j+1/2)h_a)^2/4}\cos((j+1/2)h_a x).
$$

Divide by the value at $x=0$. For $h_a\le 1/4$ and $|x|\le 8$, the total magnitude of terms with $\ell\ne0$ is below $10^{-125}$. Stopping the second series at a cell boundary at or above 20 omits at most $\operatorname{erfc}(10)$, since the Gaussian is convex in that tail. The code falls back to the ordinary midpoint sum outside the implemented range. This numerical evaluation leaves the finite quadrature rule and resource estimates unchanged.

## Resource estimates in Section 5.3

[Figure 4](code/figure_04/figure_04.pdf) continues the anisotropic Bloch model with the same initial vector, $\Omega$ and $T_1$. Both methods receive controlled block encodings of $\sqrt{A_1}$ and $A_2$ and their adjoints. The ordinate is an upper bound on the expected number of matrix queries for a specified finite construction. These are classical calculations of propagators, polynomial degrees, query budgets and certificates. Gate synthesis and device noise lie outside the experiment.

| Panel | Scan | Fixed inputs |
|---|---|---|
| (a) | 31 times $10^{-4}$ to $0.1$ | $T_2=10^{-4}$, $\varepsilon=10^{-4}$ |
| (b) | 31 rates $T_2^{-1}=10$ to $10^4$ against $t/T_2$ | $t=0.1$, $\varepsilon=10^{-4}$ |
| (c) | 13 tolerances $10^{-2}$ to $10^{-8}$ | $t=T_2=0.1$ |

The [194 budgets](code/figure_04/figure_04_data.csv), [eight summary rows](code/figure_04/figure_04_summary.csv) and [finite-budget derivation](code/figure_04/METHODS.md) distinguish certified order `M` from the diagnostic `first_core_M`. Read `NA` as decimal text or an arbitrary-precision integer. For rows with positive `NA`, `NA_bits` equals its base-two logarithm. The actual norm ratio stays below 2.984 for the supplied bound 4. The uniform error certificate is below 0.53240 times the target at every point. The norm-ratio bound applies only to Figure 4.

The gray reference lines of slopes 1 and $1/2$ span both horizontal ranges. Log–log fits use the last 11 points in (a) and (b) where $100\le A_{1,\max}t\le1000$. The slopes are 0.999954 for phase-driven APS and 0.483059 for amplitude-driven APS at $M=5$. The adaptive amplitude order in (a) gives 0.706621. Panel (c) reports endpoint budget ratios. The finite constants and the order policy matter.

## Appendix data

- [Figure 6](code/figure_06/figure_06.pdf) and [75 points](code/figure_06/figure_06_data.csv) use $x=0.25$, $\lambda=1,2,4$ and $M=2,4,\ldots,50$. The first omitted order is $M+1$. The fit uses natural logarithms and every displayed point.
- [Figure 7](code/figure_07/figure_07.pdf) and [signed coefficients](code/figure_07/figure_07_data.csv) use the inverse-transform normalization $1/(2\pi)$. The file contains 5,005 samples, with a mask for $1<\eta<10$ and line breaks at sign changes or unresolved coefficients. Only magnitudes enter the vertical coordinate. The dashed lines are guides.
- [Figure 8](code/figure_08/figure_08.pdf) and [153 rows of pointwise errors](code/figure_08/figure_08_data.csv) use $t=0.25$, $\lambda=1,2,4$, $\beta=0.9$, $c=1$ and a Gaussian kernel target of $10^{-12}$. Each plotted cutoff $M$ corresponds to $|\eta|\le M/\lambda$. Errors below $10^{-11}$ are retained in the CSV and omitted from the drawing. The dashed lines in panel (c) use $M/(3\lambda)$ as a horizontal guide. The points follow the cutoff order and need not be monotone.
