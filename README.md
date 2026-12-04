# Counting to two: how phages decide between lysis and lysogeny 

A stochastic (Gillespie) simulation of the phage lysis-versus-lysogeny decision,
tracking mRNA and protein counts for two competing "species" — a lytic
pathway and a lysogenic pathway — that race to cross a critical protein
threshold. Includes matching analytical (mean-field / first-passage-time)
predictions for comparison against the simulated statistics.

This code accompanies Harju et al., *PRX Life* (2026),
[doi:10.1103/b6hw-cxdf](https://doi.org/10.1103/b6hw-cxdf).

## Requirements

- Julia 1.13 (`Manifest.toml` was resolved with it; with an older Julia, delete
  `Manifest.toml` before setup so that packages are re-resolved).
- All package dependencies are declared in `Project.toml`.

## Setup

From the repository root:

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

This downloads and precompiles `HDF5`, `Plots`, `StatsBase`, `SpecialFunctions`,
`LaTeXStrings`, `QuadGK`, `CSV`, and `DataFrames` into a project-local environment.

## Repository layout

- `src/model.jl` — the Gillespie simulation core (`system`, `init_simulation`,
  `run_sim!`).
- `src/io.jl` — HDF5 read/write helpers for per-trajectory and aggregated
  (mean/std/histogram) statistics.
- `src/theory.jl` — analytical mean-field and first-passage-time predictions
  used as overlays/comparisons in the plotting scripts.
- `src/plotting.jl` — shared Plots.jl theme, color palette, LaTeX axis
  labels, and small plotting helpers (e.g. NaN-ing out non-positive values
  for log-scale axes) used by all `scripts/plot_*.jl` scripts.
- `src/experimental_data.jl` — loaders for the CSV files in `experimental_data/`.
- `scripts/run_sims_*.jl` — run batches of simulations and write aggregated
  statistics to `results/`.
- `scripts/plot_*.jl` — read the HDF5 files under `results/` and produce PDF
  figures under `plots/`.
- `results/`, `plots/` — generated data (`.h5`) and figures (`.pdf`).
- `experimental_data/` — published data digitized for comparison with the
  model; sources and extraction methods are in `experimental_data/PROVENANCE.md`.

## Species convention

Throughout the codebase, each simulated system has exactly two species,
always in the same order:

1. **index 1 — lytic** pathway
2. **index 2 — lysogenic** pathway

This is why, e.g., `k_ps[1]` (the lytic proteolysis rate) is conventionally
`0.0` and only `k_ps[2]` varies, and why plotting/statistics code compares
`Ps[1, :]` against `Ps[2, :]` directly rather than iterating generically over
species.

## Running a sweep

Each `run_sims_*.jl` script writes to its own `results/<subdir>` and has a
matching `plot_*.jl` script that reads that same subdirectory. Run the sim
script first, then the plot script:

| Simulation script | Results dir | Plot script | Figures dir |
| --- | --- | --- | --- |
| `run_sims_lambda_like.jl` | `results/vary_MOI` | `plot_stats.jl` | `plots/vary_MOI` |
| `run_sims_vary_MOI_kp.jl` | `results/vary_MOI_kp` | `plot_vary_MOI_kp.jl` | `plots/vary_MOI_kp` |
| `run_sims_vary_T2.jl` | `results/vary_T2` | `plot_T2.jl` | `plots/vary_T2` |

`scripts/plot_individual_trajectories.jl` and `scripts/plots_fig_1.jl` are
self-contained: the former runs its own small batch of simulations directly
(no separate `run_sims_*` step), and the latter only plots analytical curves
from `src/theory.jl`-style formulas (no simulation or HDF5 I/O involved).

From the repository root:

```bash
julia --project=. scripts/run_sims_lambda_like.jl
julia --project=. scripts/plot_stats.jl
```

`run_sims_vary_MOI_kp.jl` parallelizes its parameter sweep with
`Threads.@threads`; run it with multiple threads to benefit, e.g.:

```bash
julia --project=. --threads=auto scripts/run_sims_vary_MOI_kp.jl
```

## Questions?

If you have any questions about the code, email jh2214[at]princeton.edu.
