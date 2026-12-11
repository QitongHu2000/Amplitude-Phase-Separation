# Amplitude–Phase Separation

MATLAB code and data for the numerical experiments in *Quantum Simulation of Non-Unitary Dynamics via Amplitude-Phase Separation*.

## Run the experiments

From the repository root, run the following in MATLAB R2025b.

```matlab
addpath('code')
run_numerics
```

All 19 data panels have square plotting axes. Figures 2 and 3 use the original two-row layout, and the three resource panels share one horizontal row. In the paper, Figure 3 occupies the full text width and Figure 4 occupies three quarters of it. At these widths the two figures have the same plot-box size, tick font and legend font. The three computations write their PDFs and numerical data into their respective folders. To regenerate one figure, add its folder and the common code folder to the path, then call its identically named function. For example, `addpath('code','code/figure_04'); figure_04` regenerates the resource scan. The experiments use deterministic grids. The expected cost of randomized final amplification is bounded analytically.

| Paper figure | Files | Quantity |
| --- | --- | --- |
| 2 | [Advection–diffusion](code/figure_02/) | Spatial probe over time and unnormalized solution error at the endpoint |
| 3 | [Bloch relaxation](code/figure_03/) | Three magnetization components and unnormalized endpoint error |
| 4 | [Resource scaling](code/figure_04/) | Expected matrix-query upper budgets versus time, dissipative scale and normalized-state precision |

Figures 2 and 3 use 10,000 time-grid intervals per segment and a normalized, symmetric 100-node Gaussian on each nonnegative insertion gap. Their MAT files store both regimes, trajectories, tested orders, and the raw endpoint errors. Values below the plotting floor of 1e-16 remain available in the data. The segment counts 1 and 5 are empirical comparisons. In the anisotropic Bloch example at time 4 the theorem's short-segment condition requires at least 9 segments.

## Read the resource data

[The CSV](code/figure_04/figure_04_data.csv) contains one row per implementation and test point. [The finite-budget derivation](code/figure_04/METHODS.md) specifies the polynomial degrees, source-oracle counts, final amplification schedule, and error certificates.

- `sqrtA1_queries` and `A2_queries` include forward and adjoint queries. Their sum is `queries`.
- `M` is the certified segment order, or the common order on the corresponding dashed curve. `first_core_M` is a separate input-dependent truncation diagnostic.
- `core_error` is measured against the normalized dense exponential with exact internal matrix primitives. `clocked_core_error` additionally evaluates the amplitude clock polynomial on the small coarse clock. `state_error_bound` includes unresolved finite-primitive and clock errors. `uniform_state_error_bound` is the independent analytical bound. The source checks all required bounds against `epsilon`.
- `Nt` counts clock segments for each APS method and splitting steps for Lie–Trotter. `Nm` and `NA` describe coherent register sizes. The data include the actual initial-to-final norm ratio at every point.
- Panels (a) and (b) each contain 31 sample points. Panel (c) contains 13 target precisions. Reported scale exponents use unweighted least squares on logarithms over the intervals specified in the paper. For example, select the time sweep with time at least 10, group by method, and fit `polyfit(log(x),log(queries),1)`.

The extra numbered MATLAB drawing routines outside Sections V.A–C are provided for reference. The overview comparison following the resource experiment is drawn in TikZ in the manuscript.
