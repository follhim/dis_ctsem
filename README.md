# dis_ctsem

## Research Questions
1. Is there a dynamic association between stressful situations and disorganized experiences?
2. Is there a dynamic association between stressful situations and negative affect?
3. Does trait-like Disorganized Schizotypy moderate the association between stressful situations and disorganized experiences?
4. Does trait-like Disorganized Schizotypy moderate the association between stressful situations and negative affect?

## Data

`data/kemp_2023.csv` (Kemp et al., 2023): 693 participants across 3 samples, ~44 completed surveys each, with signal date/time (no date in Sample 2); blank or `-99` = missing. (`kemp_2023.dat` is the earlier version without timestamps.)
Sample 1 is the sample formerly analysed from `data/tk_2020.sav` (old fits archived in `archive/tk_2020/`).

## Key Variables

`esm24` = Stressful Situation (1-7)  
`esm_dis` = Disorganized Experiences (mean of `esm06`, `esm11`, `esm15`)  
`esm_na` = Negative Affect (mean of `esm02`, `esm04`, `esm07`)  
`zdis` = Disorganized Schizotypy (z)