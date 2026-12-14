# Amplitude–Phase Separation

MATLAB code and data for the numerical experiments in Section 5 of *Quantum Simulation of Non-Unitary Dynamics via Amplitude-Phase Separation*. Sections 5.1–5.3 and the captions of Figures 2–4 give the benchmark parameters. Section 5.3 reports the resource-scaling results.

## Run the experiments

From the repository root, run the following in MATLAB R2025b.

```matlab
addpath('code')
run_numerics
```

All 19 data panels have square plotting axes. Figures 2 and 3 use the original two-row layout, and the three resource panels share one horizontal row. In the paper, Figure 3 occupies the full text width and Figure 4 occupies three quarters of it. At these widths the two figures have the same plot-box size, tick font and legend font. The three computations write their PDFs and numerical data into their respective folders. To regenerate one figure, add its folder and the common code folder to the path, then call its identically named function. For example, `addpath('code','code/figure_04'); figure_04` regenerates the resource scan. The experiments use deterministic grids. The expected cost of randomized final amplification is bounded analytically.

| Section | Figure | Files | Quantity |
| --- | --- | --- | --- |
| 5.1 | 2 | [Advection–diffusion](code/figure_02/) | Spatial probe over time and unnormalized solution error at the endpoint |
| 5.2 | 3 | [Bloch relaxation](code/figure_03/) | Three magnetization components and unnormalized endpoint error |
| 5.3 | 4 | [Resource scaling](code/figure_04/) | Expected matrix-query upper budgets versus time, dissipative scale and normalized-state precision |

Figures 2 and 3 use 10,000 time-grid intervals per segment and a normalized, symmetric 100-node Gaussian on each nonnegative insertion gap. Their MAT files store both regimes, trajectories, tested orders, and the raw endpoint errors. Values below the plotting floor of 1e-16 remain available in the data. The segment counts 1 and 5 are empirical comparisons. In the anisotropic Bloch example at time 4 the theorem's short-segment condition requires at least 9 segments.

## Read the resource data

Figure 4 uses the initial magnetization, precession field $(0.50,0.80,1.10)^\top$ and longitudinal relaxation time $T_1=0.2$ of the multiscale case in Figure 3. At $t=0.1$, panel (b) connects the original transverse relaxation time $T_2=0.1$ in panel (c) to $T_2=10^{-4}$ in panel (a). Only the transverse relaxation rate changes in the generator.

| Panel | Quantity varied | Fixed values |
| --- | --- | --- |
| (a) | $t$ from $10^{-4}$ to $10^{-1}$ | $T_2=10^{-4}$, $\varepsilon=10^{-4}$ |
| (b) | $T_2^{-1}$ from $10$ to $10^4$, plotted against $A_{1,\max}t=t/T_2$ | $t=0.1$, $\varepsilon=10^{-4}$ |
| (c) | $\varepsilon$ from $10^{-2}$ to $10^{-8}$ | $t=0.1$, $T_2=0.1$ |

[The CSV](code/figure_04/figure_04_data.csv) contains one row per implementation and test point. [The finite-budget derivation](code/figure_04/METHODS.md) specifies the polynomial degrees, source-oracle counts, final amplification schedule, and error certificates.

- `T1`, `T2`, `Omega_x`, `Omega_y` and `Omega_z` give the Bloch parameters at each point.

- `sqrtA1_queries` and `A2_queries` include forward and adjoint queries. Their sum is `queries`.
- `M` is the certified segment order, or the common order on the corresponding dashed curve. `first_core_M` is a separate input-dependent truncation diagnostic.
- `core_error` is measured against the normalized dense exponential with exact internal matrix primitives. `clocked_core_error` additionally evaluates the amplitude clock polynomial on the small coarse clock. `state_error_bound` includes unresolved finite-primitive and clock errors. `uniform_state_error_bound` is the independent analytical bound. The source checks all required bounds against `epsilon`.
- `Nt` counts clock segments for each APS method and splitting steps for Lie–Trotter. `Nm` and `NA` describe coherent register sizes. The data include the actual initial-to-final norm ratio at every point.
- Panels (a) and (b) each contain 31 sample points. Panel (c) contains 13 target precisions. The gray lines of slopes $1$ and $1/2$ span the full horizontal range of (a) and (b). For each method in (a) and (b), apply `polyfit(log(x),log(queries),1)` to the last 11 points, where $10^2\le A_{1,\max}t\le 10^3$. The time interval in (a) is $10^{-2}\le t\le 10^{-1}$. The slopes are 1.00 for phase-driven APS and 0.48 for amplitude-driven APS at fixed order $M=5$. The adaptive order in (a) gives a slope of 0.71. In (c), divide the budget at $10^{-8}$ by the budget at $10^{-2}$ for each method.

The extra numbered MATLAB drawing routines outside Sections 5.1–5.3 are provided for reference. The overview comparison in Figure 5 is drawn in TikZ in the manuscript.
