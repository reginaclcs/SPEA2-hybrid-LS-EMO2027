# Serial, Lamarckian, and Baldwinian Local Search in Many-Objective Evolutionary Optimization

Supplementary material for the paper:

> Sousa, R.C., Vargas, D., Wanner, E., Knowles, J.: Serial, Lamarckian, and Baldwinian Local Search in Many-Objective Evolutionary Optimization. In: Evolutionary Multi-Criterion Optimization (EMO 2027). LNCS, Springer (2027)

The paper reports only a representative subset of the results. This repository contains the complete set of figures for all benchmark instances and the MATLAB code used to produce the results.

## Algorithms

| Label | Description |
|---|---|
| SPEA2 | Baseline SPEA2 (PlatEMO implementation) |
| SPEA2-SLS | Serial hybrid: local search is applied once, when the stabilization criterion is met; SPEA2 then resumes until the budget is exhausted |
| SPEA2-LLS | Concurrent Lamarckian hybrid: local search every *K* = 10 generations; improved solutions replace the original ones |
| SPEA2-BLS | Concurrent Baldwinian hybrid: local search every *K* = 10 generations; only the objective values used for fitness assignment are replaced |

All hybrids use the same ASF-based local search, with directions generated internally on the unit simplex, solved with a stochastic fast BFGS. All algorithms receive the same total budget *T* of function evaluations per run, including every evaluation performed by the local search.

## Benchmarks and settings

- **MaF1–MaF15** and **ZCAT1–ZCAT20**, with *M* ∈ {3, 5, 10, 15} objectives.
- ZCAT in two configurations: **standard** (complicated Pareto set, bias and imbalance disabled) and **hard** (all three enabled).
- 21 independent runs per instance.
- Indicator: IGD+, computed against reference sets of 10,000 points sampled from the true Pareto fronts, with objectives normalized by the corresponding ideal and nadir points.

## Contents

```
code/                  MATLAB code (see "Code" below)
figures/
├── MaF/
│   ├── performance_profiles/
│   └── anytime_IGDplus/
├── ZCAT_standard/
│   ├── performance_profiles/
│   └── anytime_IGDplus/
└── ZCAT_hard/
    ├── performance_profiles/
    └── anytime_IGDplus/
```

Each figure is available as a vector PDF and as a PNG.

### Performance profiles (`performance_profiles/`)

Computed from the mean final IGD+ of the **final population** over the 21 runs.

| File | Content |
|---|---|
| `profile_<suite>_all` | Standard performance profile over all instances of the suite |
| `profile_<suite>_weighted` | Dimensionality-aware weighted profile, with weights 3/33, 5/33, 10/33 and 15/33 for *M* = 3, 5, 10 and 15 |
| `profile_<suite>_M<m>` | Standard performance profile restricted to instances with *M* = *m* |

The legend reports, for each algorithm: (normalized area under the profile; fraction of instances with the best mean IGD+; worst performance ratio).

### Anytime IGD+ curves (`anytime_IGDplus/`)

`anytime_<problem>_M<m>`: IGD+ as a function of the percentage of the total budget *T*. At each point, IGD+ is computed from all nondominated solutions evaluated up to that point, including those returned by the local search (unbounded archive). Each curve shows, at each budget fraction, the median IGD+ over the 21 runs. The IGD+ axis is logarithmic, except for the hard ZCAT instances.

## Code

### Requirements

- MATLAB (with the Statistics and Machine Learning Toolbox; the Parallel Computing Toolbox is optional and only speeds up the runs).
- [PlatEMO](https://github.com/BIMK/PlatEMO) 4.x, which provides SPEA2's operators, the MaF and ZCAT problems and the `ALGORITHM`/`PROBLEM` classes. PlatEMO is not included in this repository.

### Structure

```
code/
├── setup_paths.m          adds the code to the MATLAB path and checks PlatEMO
├── config_EMO2027.m       all settings and output folders
├── algorithms/
│   ├── SPEA2_Estab.m      SPEA2 run until the stabilization criterion is met
│   └── SPEA2_Hibrido.m    SPEA2, SPEA2-SLS, SPEA2-BLS and SPEA2-LLS
├── local_search/          ASF-based local search with simplex directions
│   ├── BuscaLocalSimplex.m          entry point
│   ├── configBuscaLocalSPEA2.m      settings (directions per M, BFGS options)
│   ├── bfgs_as_ls.m                 stochastic accelerated BFGS
│   └── ...                          directions, weights, ASF, nadir, niching
├── experiments/
│   ├── step1_stabilization.m        FEstab(r) and initial populations
│   ├── step2a_true_fronts_MaF.m     reference fronts (MaF)
│   ├── step2b_true_fronts_ZCAT.m    reference fronts (ZCAT)
│   ├── step3_run_algorithms.m       the four algorithms, with anytime IGD+
│   └── step4_final_indicators.m     final IGD+ of each run
└── analysis/
    ├── performance_profiles.m       standard, weighted and per-M profiles
    └── anytime_figures.m            anytime IGD+ curves
```

In `SPEA2_Hibrido`, the algorithms are selected by the parameter `modo`: `puro` (SPEA2), `H1` (SPEA2-SLS), `baldwin` (SPEA2-BLS) and `lamarck` (SPEA2-LLS). Some file, function and variable names are in Portuguese; see the glossary below.

### Glossary (Portuguese names)

**Algorithm modes** (parameter `modo` of `SPEA2_Hibrido`, also used in the names of the result files)

| Name | Meaning |
|---|---|
| `puro` | SPEA2 (no local search) |
| `H1` | SPEA2-SLS (serial hybrid) |
| `baldwin` | SPEA2-BLS (concurrent Baldwinian hybrid) |
| `lamarck` | SPEA2-LLS (concurrent Lamarckian hybrid) |

**Local search** (`local_search/`)

| File | Function |
|---|---|
| `BuscaLocalSimplex.m` | Local search entry point: directions, ideal/nadir points, representatives and BFGS runs within the given budget |
| `configBuscaLocalSPEA2.m` | Local search settings for a given number of objectives *M* |
| `presetVariante.m` | Parameters of the three BFGS variants: `comum` (standard), `acelerado` (accelerated) and `acelerado_estocastico` (stochastic accelerated, used here) |
| `bfgs_as_ls.m` | Stochastic accelerated BFGS applied to the ASF subproblem |
| `dasDennis.m` | Das–Dennis directions on the unit simplex |
| `dasDennisDuasCamadas.m` | Two-layer Das–Dennis directions (used for *M* ≥ 10) |
| `pesosDaDirecao.m` | ASF weights of each direction |
| `psiASF.m` | ASF value of a set of objective vectors |
| `estimarNadir.m` | Nadir point estimation (intercepts of the nondominated solutions) |
| `associarNicho.m` | Association of each solution to its closest direction (niche) |
| `escolherRepresentantesPorNicho.m` | Choice of one representative per occupied niche (smallest ASF value) |

**Local functions of the algorithms** (`algorithms/`)

| Name | Function |
|---|---|
| `CalFitnessRapido` | SPEA2 fitness assignment (same result as PlatEMO's `CalFitness`, vectorized) |
| `SelecaoAmbientalRapida`, `SelecaoIdx` | SPEA2 environmental selection (same result as PlatEMO's) |
| `TruncamentoRapido` | SPEA2 archive truncation (same result as PlatEMO's, faster) |
| `AtualizaArquivo` | Update of the accumulated archive used by the stabilization criterion |
| `IndicadorIM`, `IndicadorASF` | Stabilization indicators IM and IASF |
| `PvalorInclinacao` | *p*-value of the slope of a linear regression |
| `SalvaCheckpoint` | Checkpoint of a run in progress |
| `aplicaH1` | Single local-search invocation of SPEA2-SLS and reinsertion through environmental selection |
| `confere` | Check that SPEA2 and SPEA2-SLS reproduce the stabilization run up to FEestab |
| `atualizaDmin`, `novos`, `registra` | Update of the anytime IGD+ (unbounded archive) |
| `anotaLog` | Log of each local-search invocation |

**Main output fields** (structure `h` saved by step 3 and `hist` saved by step 1)

| Field | Meaning |
|---|---|
| `T`, `FE` | Total budget of the run and evaluations used |
| `FEestab` | Evaluations at stabilization, FEstab(*r*) |
| `BLS`, `FEls`, `FEevo` | Local-search budget, evaluations used by local search and by evolution |
| `nDisparos` | Number of local-search invocations |
| `geracoes` | Number of generations |
| `estabilizou` | Whether the stabilization criterion was met |
| `reproduziu` | Whether the run reproduced the stabilization run up to FEstab (SPEA2 and SPEA2-SLS) |
| `IGDp_pop`, `IGDp_arq` | Final IGD+ of the final population and of the unbounded archive |
| `anytime`, `curva` | Anytime IGD+ at budget checkpoints and at every record |
| `logBL` | Per-invocation local-search log (`asfAntes`/`asfDepois`: ASF before/after) |
| `Obj`, `Dec`, `ArqObj`, `ArqDec` | Objectives and decision variables of the population and of the archive |

In the tables of step 4: `Problema` = problem, `Algoritmo` = algorithm, `Semente` = run (seed).

### Reproducing the results

1. Add PlatEMO to the MATLAB path, e.g. `addpath(genpath('<path to PlatEMO>'))`.
2. In MATLAB, go to the `code` folder. Each script calls `setup_paths()`.
3. Run the scripts in the order below. In steps 1, 3 and 4 and in the analysis scripts, choose the benchmark in the first line: `suite = 'MaF'`, `'ZCAT_standard'` or `'ZCAT_hard'`.

| Step | Script | Output (under `results/`) |
|---|---|---|
| 1 | `experiments/step1_stabilization.m` | `<suite>/stabilization/`, `initial_populations/` |
| 2 | `experiments/step2a_true_fronts_MaF.m`, `step2b_true_fronts_ZCAT.m` | `true_fronts/` |
| 3 | `experiments/step3_run_algorithms.m` | `<suite>/runs/`, `<suite>/anytime/` |
| 4 | `experiments/step4_final_indicators.m` | `<suite>/indicators/` |
| 5 | `analysis/performance_profiles.m`, `analysis/anytime_figures.m` | `<suite>/figures/` |

All settings (population sizes, number of runs, budget, local-search budget, *K*, seeds) are in `config_EMO2027.m`. The runs are long; the scripts can be interrupted and restarted, and finished runs are skipped.

For each run *r*: P(0) is generated with `rng(r)` and shared by the four algorithms (and by the standard and hard ZCAT configurations); the evolution uses `rng(1000 + r)`; the budget is *T*(*r*) = FEstab(*r*) + 100*N*, and the local-search budget of the three hybrids is 80*N*.

## License

The figures are released under the [Creative Commons Attribution 4.0 International License (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/). The code is released under the MIT License (see `code/LICENSE`).

If you use this code, please cite the paper above and PlatEMO:

> Tian, Y., Cheng, R., Zhang, X., Jin, Y.: PlatEMO: A MATLAB platform for evolutionary multi-objective optimization. IEEE Computational Intelligence Magazine 12(4), 73–87 (2017)

## Contact

Regina Carla Sousa, Department of Mathematics, Federal University of Ouro Preto (UFOP), Brazil.
