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

The controlled run on 2026-12-02 (SAS 9.04.01M8P02222023, Linux) is complete
and clean; `sas-run-summary.txt` records it. Its 21 CSVs are committed here and
`test_lm_fit_sas_oracle.R` compares every table `PROC LOGISTIC` and
`PROC MIANALYZE` produce with them. The raw log stays outside Git, because its
SAS header carries institutional licensing metadata; the summary holds its
SHA-256.

**The `%deciles` table is not in this oracle.** It is the group's macro, not a
SAS procedure, and this program does not run it. `test_lm_diagnostics.R` checks
its grouping against the `PROC RANK GROUPS=10 TIES=MEAN` formula and its
`%CHISQGF` p-value against the macro's t-based formula, both computed in R, so
neither has yet been compared with SAS output.

The run found two defects in 0.2.5, both fixed since:

- the proportional-odds score test used the expected information, where
  `PROC LOGISTIC` uses the observed information (0.00570 against SAS's
  0.00512 here);
- the pooled D1 test's denominator degrees of freedom squared `(1 + r)` where
  Li, Raghunathan and Rubin square `(1 + 1/r)`, for `k(m - 1) <= 4`.

`test_lm_diagnostics.R` still checks each table against an independent R
computation as well.

Two settings matter when comparing:

- **`BINWIDTH=0`.** The program sets it so that SAS counts concordant pairs
  exactly, as R does. The default of 0.002 bins the probabilities first. SAS
  refuses 0 for a polytomous response, so the ordinal model uses `1e-6`, which
  on 90 rows separates every pair that an exact count would.
- **D1 degrees of freedom.** `PROC MIANALYZE` runs without `EDF=`, so its
  `MULT` test uses Li, Raghunathan and Rubin's (1991) denominator degrees of
  freedom, which is what `fit_logistic()` reports.
