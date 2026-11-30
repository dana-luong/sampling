# Flux sampling

CHRR sampling followed by cycle-free flux correction (COBRA Toolbox `cycleFreeFlux`) for the MESA monocyte models. Jobs run on the cluster with MATLAB R2024a and Gurobi 11.

Both drivers limit uptake to `ctx/data/mesa/media/tiered_fallback_media.csv`, require biomass of at least 80% of its maximum, and return 5,000 points (`nStepsPerPoint` 2000). Each model gives `<model>_samples.csv` and `cff_corrected_<model>_samples.csv`.

| Script | Purpose |
|---|---|
| `submitJob_sample_group.sh` → `sample_ctx_mesa_group.m` | Group models, one per array task (0–23). `MODEL_DIR` and `OUTPUT_DIR` default to `models_recon2608_atptmfix_group_v2`. Stage 2 of `dfa/run_group_dfa.sh` |
| `submitJob_sample_ind.sh` → `sample_ctx_mesa_ind.m` | Personalized models (`models_recon2608_atptmfix_ind`). Each task runs `find_missing_ids.py`, then samples the subject at its array index. Set `--array` to cover the missing subjects |
| `find_missing_ids.py` | Lists subjects with a model but no CFF samples in `ctx/data/mesa/ids/missing_sample_ids.txt` |
| `submitJob_sample_conv.sh` → `sampling_convergence.r` | Convergence diagnostics (ESS, Geweke, ACF and trace plots) per group; group names and `MODEL_VERSION` are set in the job script |
| `convergence.Rmd` | Notebook version of the convergence checks |

`dfa/` is a separate repo (dana-luong/dfa). `archive/` holds retired scripts, old job logs and virtualenvs; it stays local and is ignored by git.
