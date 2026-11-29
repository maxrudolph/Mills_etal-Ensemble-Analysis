# Reproducing the paper's ensembles

These scripts rerun every inversion behind the figures in Mills, Rudolph and
Lekic, with one consistent set of model bounds, and then run the ensemble
analyses. The settings live in one place: `reproduceRuns.m`.

## Settings

All runs use log10(h_min) = 0.2 (minimum layer thickness in log10 depth, also
the depth-perturbation step), 4e8 MCMC steps, a 2e8-step burn-in, and every
800th step saved (250,000 samples per ensemble).

The layer limit follows Malinverno (2002, Appendix A1),
`maxLayers = log10(depthMax/depthMin) / (2*log10(h_min))`. `inversion.m`
refuses settings that exceed this, because the birth move then runs out of room
at large k and stops with `nbad exceeded max`.

| Run | Data | Parameterization | Prior on log10(rho) | Layers | Depth range (m) | Paper |
|---|---|---|---|---|---|---|
| `pc_0.02`, `pc_0.05`, `pc_0.1` | synthetic 3LayerA, noise 2/5/10% | piecewise constant | uniform | 10 | 0.1-1e3 | main text |
| `field_wauchope` | Constable (1984) Wauchope | piecewise constant | Normal(3, 1) | 15 | 0.1-1e5 | main text |
| `pl_0.02`, `pl_0.05`, `pl_0.1` | synthetic 3LayerA, noise 2/5/10% | piecewise linear | uniform | 15 | 0.1-1e5 | supplement S1-S5 |
| `prior_synthetic` | (prior sampling) | piecewise constant | uniform | 10 | 0.1-1e3 | supplement S6 A-E |
| `prior_field_uniform` | (prior sampling) | piecewise constant | uniform | 15 | 0.1-1e5 | supplement S6 F-J |
| `prior_field_normal` | (prior sampling) | piecewise constant | Normal(3, 1) | 15 | 0.1-1e5 | supplement S6 K-O |

## Running

From MATLAB, with `reproduce/` on the path and an output folder `out`:

```matlab
reproduceSetup(out)                 % once: creates out/ and compiles the MEX into out/mexbin
reproduceInversion('pc_0.02', out)  % one run: writes out/pc_0.02/Ensemble_pc_0.02.mat
reproduceAnalysis('pc_0.02', out)   % its analysis: writes out/pc_0.02/Analysis_pc_0.02.mat
```

Each inversion is independent, so the ten can run at the same time in
separate MATLAB sessions (one per run, started without a display). For a quick
check of the whole pipeline, pass shorter chains:

```matlab
reproduceInversion('pc_0.02', out, 'numSteps', 3e5, 'saveSkip', 100)
```

## Resources

Measured on hood (40 cores, 121 GB, R2024A) with all ten inversions running at once:

- Inversions: about 8 hours for the synthetic piecewise-constant and synthetic
  prior runs, 14-16 hours for the field prior runs, 20 hours for the field run,
  and 47-48 hours for the piecewise-linear runs (each step interpolates onto
  100 layers before the forward model).
- Inversion memory: the per-step diagnostics (`results.all*`, `results.maxLayers`)
  take 19 bytes per step, about 7.6 GB per chain, so ten chains need roughly
  90 GB.
- Analyses: 4-6 hours each with clustering (7.3 hours for the field run), under
  5 minutes without. Clustering runs serially, because `kmedoids` gives a
  different partition on a thread pool, a process pool or serially; `kmeans`
  gives the same one in all three. The appraisal `parfor` uses a 10-worker pool.
- Analysis memory: about 24 GB per analysis including its pool, so three can
  share a 121 GB machine. Don't start more pools than that: each worker is a
  full MATLAB process.
- Disk: 1.6-2.6 GB per ensemble file, 70-230 MB per analysis file.
