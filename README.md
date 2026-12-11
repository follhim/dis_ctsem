# dis_ctsem

## Research Questions
1. Is there a dynamic association between stressful situations and disorganized experiences?
2. Is there a dynamic association between stressful situations and negative affect?
3. Does trait-like Disorganized Schizotypy moderate the association between stressful situations and disorganized experiences?
4. Does trait-like Disorganized Schizotypy moderate the association between stressful situations and negative affect?

## Data

`data/kemp_2023.csv` (Kemp et al., 2023): 693 participants across 3 samples, ~44 completed surveys each, with signal date/time (no date in Sample 2); blank or `-99` = missing. (`kemp_2023.dat` is the earlier version without timestamps.)
Sample 1 is the sample formerly analysed from `tk_2020.sav` (now in `archive/unused_2026-12/data/`; old fits in `archive/tk_2020/`). `archive/` is not tracked by git.

## Key Variables

`esm24` = Stressful Situation (1-7)  
`esm_dis` = Disorganized Experiences (mean of `esm06`, `esm11`, `esm15`)  
`esm_na` = Negative Affect (mean of `esm02`, `esm04`, `esm07`)  
`zdis` = Disorganized Schizotypy (z)
## Models

Three standard 2-process continuous-time models (stress + one outcome, direct cross-effects,
person-varying drift effects). Spec: `R/models.R`. (An earlier cross-process time-scale version is kept in
`archive/timescale/`.)

| Model | Outcome | zdis effects | Fit |
|---|---|---|---|
| `ssit_dis_me` | Disorganized experiences | 4 drifts + 2 intercepts | `model_objects/ssit_dis_me_samp.rds` |
| `ssit_dis_me_notip` | Disorganized experiences | none (constrained) | `model_objects/ssit_dis_me_notip_samp.rds` |
| `ssit_na_me` | Negative affect | 4 drifts + 2 intercepts | `model_objects/ssit_na_me_samp.rds` |

All are sampled directly (`ctFit(optimize = FALSE)`), no optimise/reduce step.

## Running on the Illinois Campus Cluster

```bash
# On the Mac, from the project root: send code + data
bash cluster/sync.sh up

# On the cluster
ssh seungju7@cc-login.campuscluster.illinois.edu
cd /scratch/seungju7/dis_ctsem

# One time: R packages, ctsem (GitHub), Julia; ends with a smoke test
srun --account=seungju7-ic --partition=IllinoisComputes --cpus-per-task=8 --mem=16G --time=02:00:00 --pty bash
bash cluster/setup.sh
exit

# Fit all three models (job array, one model per task)
sbatch cluster/fit_models.sbatch
squeue -u seungju7                      # status
tail -f logs/dis_ctsem_<jobid>_1.out    # progress

# Back on the Mac: fetch fits + logs, then render analysis.qmd
bash cluster/sync.sh down
```

`cluster/fit_model.R` rebuilds the data with `R/prep_data.R` (mirrors the prep in `analysis.qmd`;
keep the two in step), fits the model, saves `<model>_samp.rds`, and computes PSIS-LOO (`<model>_loo.rds`)
for comparing `ssit_dis_me` vs `ssit_dis_me_notip`.

## Model objects and git

The fitted models (`model_objects/*_samp.rds`, 60–180 MB each) are **not in git**: GitHub refuses files over
100 MB. Only the small `*_loo.rds` files are tracked. The rendered report (`docs/analysis.html`) is tracked, so the
results are viewable on GitHub Pages without the fits. Back up the `.rds` files outside git (OSF, Box, or as
assets on a GitHub Release); to re-render, put them back in `model_objects/` or refit with the cluster scripts.
