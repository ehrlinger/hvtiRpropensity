# SAS oracle for the fit tables

`generate-fit-fixtures.sas` is the independent oracle for the fit tables
`fit_logistic()` adds to `$tables`. Those are `fit_statistics`, `global_tests`,
`type3`, `association`, `hosmer_lemeshow` with its partition, the odds-ratio
limits, `proportional_odds`, and the pooled D1 tests. It reads the same
synthetic `../lm-sas/input.csv` as the model oracle, and holds no study data.

## Controlled run

1. Copy a folder holding `program/generate-fit-fixtures.sas`,
   `input/input.csv` (from `../lm-sas/`) and an empty `out/` to a path visible
   to SAS on lri.
2. In the program, set only `%let root=` to that folder's absolute server
   path, without a trailing slash.
3. Submit it. Return the complete `out/` directory. Do not open and resave any
   CSV.

The last log marker must be:

```text
NOTE: LM_FIT_ORACLE_COMPLETE expected_outputs=21.
```

Before accepting the run, confirm that the log has no `ERROR:`. It must also
have no `WARNING: Output '...' was not created`, which would mean an ODS table
name in the program is wrong for this SAS release.

## Status

The program had not been run as of 2026-12-02. The R tests that compare the
fit tables with its CSVs are written once the run comes back, against the
column names SAS actually returns, as the model oracle's were. Until then,
`test_lm_diagnostics.R` checks each table against an independent R
computation:

- `glm()`'s deviance and AIC;
- a brute-force count of concordant pairs;
- the `PROC RANK` grouping formula;
- a numerical gradient of the unconstrained cumulative-logit likelihood;
- `mice::D1()`'s F statistics.

Two settings matter when comparing:

- **`BINWIDTH=0`.** The program sets it so that SAS counts concordant pairs
  exactly, as R does. The default of 0.002 bins the probabilities first.
- **D1 degrees of freedom.** `PROC MIANALYZE` runs without `EDF=`, so its
  `MULT` test uses Li, Raghunathan and Rubin's (1991) denominator degrees of
  freedom, which is what `fit_logistic()` reports.
