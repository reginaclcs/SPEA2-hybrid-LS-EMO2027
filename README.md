# Serial, Lamarckian, and Baldwinian Local Search in Many-Objective Evolutionary Optimization

Supplementary material for the paper:

> Sousa, R.C., Vargas, D., Wanner, E., Knowles, J.: Serial, Lamarckian, and Baldwinian Local Search in Many-Objective Evolutionary Optimization. In: Evolutionary Multi-Criterion Optimization (EMO 2027). LNCS, Springer (2027)

The paper reports only a representative subset of the results. This repository contains the complete set of figures for all benchmark instances.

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

## License

The figures are released under the [Creative Commons Attribution 4.0 International License (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/).

## Contact

Regina Carla Sousa, Department of Mathematics, Universidade Federal de Ouro Preto (UFOP), Brazil.
