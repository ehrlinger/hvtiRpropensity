* `ps_match()` now matches up to `ratio` controls to each treated patient;
  until now any `ratio` other than 1 was refused. Controls are taken in rounds,
  as the SAS greedy macros do: every treated patient, in the seeded random
  order, takes its nearest control inside the caliper before any takes a
  second. A treated patient that finds fewer than `ratio` controls keeps the
  ones it found, and `$meta$n_short` counts them. `pair_id` now names a match
  set, and a new `match_wt` column weights the matched sample, 1 for treated
  patients and 1/m for each of the m controls in a set. `smd_after` uses that
  weight, and `$tables$set_sizes` shows how many sets got each number of
  controls. `ratio = 1` output is unchanged.
* `ps_rmst()` weights the Kaplan-Meier curves of a 1:k match by `match_wt`.
  `sa_rosenbaum()` refuses one, because its bounds are for pairs.
* `match_wt` joins the fixed columns this package appends, so no function
  picks it as a default covariate.
* `ps_match()` refuses `match_col = "pair_id"`, which put the match-set id over
  the match flag and left no match indicator; at `ratio = 1` this was so before
  this release too. With `ratio > 1` it refuses `match_col = "match_wt"` for the
  same reason.
