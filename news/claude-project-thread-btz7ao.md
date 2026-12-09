* `ps_weight()` takes two more estimands. `"ATM"` gives the Li-Greene matching
  weight, the same value as the `mt_wt` column `ps_logistic()` and
  `ps_forest()` append, so a weighted analysis of the matched population can be
  built from any saved score. `"ATO"` gives overlap weights (Li, Morgan and
  Zaslavsky 2018). Both reweight both arms, so `trim` pools them, and
  `stabilise` does not apply. `$meta$method` reads `"MW-ATM"` and `"OW-ATO"`.
  A score of exactly 0 or 1 under the ATM, which would give 0/0, stops and
  names the patients.
