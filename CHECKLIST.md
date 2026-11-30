# Checklist

Panels, notebooks (N) and datasets (D) refer to each other by ID.

## Figures (`figures/`)

| OK | Panel | File | Notebook | Data |
|---|---|---|---|---|
| [ ] | 1a, 1b | schematic | – | – |
| [x] | 1c | `fig1/hss_biomass.pdf` | N1 | D2 |
| [x] | 1d | `fig1/outcomes.pdf` | N1 | D2 |
| [ ] | 2a, 2d | schematic | – | – |
| [x] | 2b | `fig2/outcomes_pd_v2.pdf` | N2 | D1 |
| [x] | 2c | `fig2/lstar_vs_p_alt.pdf` | N2 | analytic |
| [x] | 2e | `fig2/disprel_examples.pdf` | N3 | D4 |
| [x] | 2f | `fig2/d_dist_and_quality_.pdf` | N3 | D4 |
| [ ] | 3a | schematic | – | – |
| [x] | 3b | `fig3/coarsening.pdf` | N4 | D7 |
| [x] | 3c | `fig3/mm_numpeaks_vs_t.pdf`, `fig3/mm_p_legend.pdf` | N4 | D9 |
| [x] | 3d | `fig3/totbiom_vs_t.pdf` | N4 | D7 |
| [x] | 3e | `fig3/jsd_hist.pdf` | N4 | D8 |
| [x] | S1 | `si_extras/strain_abundances_ext_thr.pdf` | N6 | D6 |
| [x] | S2 | `sifig_pd_gamma/outcomes_pd.pdf` (paper: `outcomes_pd_with_gamma.pdf`) | N5 | D1 |
| [ ] | S3 | diagram, no code | – | – |
| [x] | S4 | `si_extras/outcomes_no_l_strain_dep.pdf` | N5 | D3 |
| [x] | S5 | `si_extras/early_time_length_scales.pdf` | N6 | D7, D9 |
| [x] | S6 | `si_extras/pde_fs_samples.pdf` | N6 | D7 |
| [x] | S7 | `si_extras/one_peak_totbiom_ratio_hist.pdf` | N6 | D8 |
| [x] | S8 | `si_extras/rel_abundance_change_m9.pdf` | N6 | D8 |

## Notebooks (`notebooks/`)

| OK | ID | Notebook | Data | Panels |
|---|---|---|---|---|
| [x] | N1 | `Single influx 1 (fig 1).ipynb` | D2 | 1c, 1d |
| [x] | N2 | `Single influx 2 (fig 2).ipynb` | D1 | 2b, 2c |
| [x] | N3 | `Fitting MM to SI disprels.ipynb` | D4 | 2e, 2f |
| [x] | N4 | `Single Influx PDEs 2.ipynb` | D7, D8, D9 | 3b–3e |
| [x] | N5 | `si_and_extras/SI extras.ipynb` | D1, D3 | S2, S4 |
| [x] | N6 | `si_and_extras/SI PDEs extras.ipynb` | D6–D9 | S1, S5–S8 |
| [x] | N7 | `si_and_extras/FittingMMs extras.ipynb` | D5 | none; also writes `fig2/disprel_examples.pdf` (2e's file) |

## Datasets (`cluster_env/runs/`)

| OK | ID | Data | Made by | Used by |
|---|---|---|---|---|
| [x] | D1 | `single_influx3/main1.jld2` | `base.jl` `main1()` | N2, N5 |
| [x] | D2 | `single_influx3/main2.jld2` | `base.jl` `main2()`, `job.slurm` | N1 |
| [x] | D3 | `single_influx_no_l_strain_dependence/main2.jld2` | `base.jl` `main2()`, `job.slurm` | N5 |
| [x] | D4 | `si_disprel2/main7_final/`, `main7_processed1.jld2` | `base.jl` `main7_final()` (`job7_final.slurm` not copied); processed in N3 | N3 |
| [x] | D5 | `si_disprel2/main5_pd_cov1/`, `main5_processed1.jld2` | `base.jl` `main5_pd_cov1()` (`job5_pd_cov1.slurm` not copied); processed in N7 | N7 |
| [x] | D6 | `si_pdes1/ode_solves.jld2` | `base.jl` `solve_more_si_odes()`, no job script | N6; input to D7, D8 |
| [x] | D7 | `si_pdes1/main8_totbiom/` | `Prep 8.ipynb` → `systems.jld2`; `base.jl` `main1()`, `job1.slurm` → `data/` | N4, N6 |
| [x] | D8 | `si_pdes1/main9_commcomp/` | `Prep.ipynb` → `systems2.jld2`; `base.jl` `main1()`, `job1.slurm` → `data/` | N4, N6 |
| [x] | D9 | `mm_pdes/main1/` | `make_setup()` → `setup.jld2`; `base.jl` `main()` → `main/` (no job script); `Early time FFT and peaks.ipynb` → `analyzed_df.jld2` | N4, N6 |
