/*
 * Fit-table oracles for hvtiRpropensity's fit_logistic().
 *
 * This program reads the same committed, synthetic ../lm-sas/input.csv as
 * generate-fixtures.sas and exports PROC LOGISTIC's fit tables raw: Model Fit
 * Statistics, the global null tests, Type 3, Association, the Hosmer-Lemeshow
 * partition and test, Odds Ratio Estimates and the proportional-odds score
 * test, plus PROC MIANALYZE's multivariate (D1) test. No R implementation
 * decides the oracle's values or layout.
 */

/* EDIT: absolute server path to the staged lm-fit oracle folder. */
%let root=;
%let input_dir=&root./input;
%let output_dir=&root./out;

filename fitlog "&output_dir./generate-fit-fixtures.log";
proc printto log=fitlog new;
run;

%put NOTE: LM fit oracle root is &root.;
%put NOTE: SAS version is &sysvlong4.;
%put NOTE: Platform is &sysscpl.;

proc import datafile="&input_dir./input.csv"
    out=fixture dbms=csv replace;
  guessingrows=max;
  getnames=yes;
run;

/* band: a three-level CLASS effect cut from x2, so Type 3 has an effect on
 * more than one degree of freedom. R builds the same factor with
 * cut(x2, c(-Inf, 0, 1, Inf), labels = c("low", "mid", "high")). */
data fixture;
  set fixture;
  length ordinal_order 8 band $4;
  select (ordinal);
    when ('low')  ordinal_order=1;
    when ('mid')  ordinal_order=2;
    when ('high') ordinal_order=3;
    otherwise call missing(ordinal_order);
  end;
  if missing(x2) then call missing(band);
  else if x2 <= 0 then band='low';
  else if x2 <= 1 then band='mid';
  else band='high';
run;

data one;
  set fixture;
  where imputation=1;
run;

proc sort data=fixture;
  by imputation;
run;

ods exclude all;

/* BINWIDTH=0 counts concordant pairs exactly, as R does; the default bins
 * probabilities 0.002 wide first. SAS refuses 0 for a polytomous response, so
 * the ordinal model uses 1e-6, which on 90 rows splits every pair a 0 would.
 * GCONV=1e-12 as in generate-fixtures.sas. Type 3 tables are requested as
 * ModelANOVA, their name since SAS/STAT 14.1. */

/* Binary, continuous predictors: fit statistics, global tests, association,
 * Hosmer-Lemeshow and odds ratios. */
ods output FitStatistics=binary_fit GlobalTests=binary_global
           Association=binary_association LackFitPartition=binary_hl_partition
           LackFitChiSq=binary_hl OddsRatios=binary_odds_ratios;
proc logistic data=one order=internal;
  model binary(event='1') = x1_imp x2 / lackfit binwidth=0 gconv=1e-12;
run;

/* Binary with a CLASS effect: Type 3 on one and on two degrees of freedom. */
ods output ModelANOVA=binary_type3 GlobalTests=binary_band_global;
proc logistic data=one order=internal;
  class band(ref='low') / param=ref;
  model binary(event='1') = x1_imp band / gconv=1e-12;
run;

/* Proportional-odds cumulative logit: fit statistics, global tests,
 * association and the score test of the proportional-odds assumption. */
ods output FitStatistics=ordinal_fit GlobalTests=ordinal_global
           Association=ordinal_association CumulativeModelTest=ordinal_po;
proc logistic data=one order=internal;
  model ordinal_order = x1_imp x2 / binwidth=1e-6 gconv=1e-12;
run;

/* Nominal generalized logit with the CLASS effect: fit statistics, global
 * tests and Type 3 across both non-reference levels. */
ods output FitStatistics=nominal_fit GlobalTests=nominal_global ModelANOVA=nominal_type3;
proc logistic data=one order=internal;
  class band(ref='low') / param=ref;
  model nominal(ref='a') = x1_imp band / link=glogit gconv=1e-12;
run;

/* Multiply imputed binary: each imputation's fit tables, then the pooled
 * multivariate Wald test (D1) of both slopes and of each slope alone. A TEST
 * statement's MULT test is the TestMultStat table; MultStat is the PROC-level
 * MULT option's. */
ods output ParameterEstimates=mi_estimates CovB=mi_covariance
           FitStatistics=mi_fit GlobalTests=mi_global Association=mi_association
           LackFitChiSq=mi_hl;
proc logistic data=fixture order=internal;
  by imputation;
  model binary(event='1') = x1_imp x2 / covb lackfit binwidth=0 gconv=1e-12;
run;

data mi_estimates_mianalyze;
  set mi_estimates;
  rename imputation=_Imputation_;
run;

data mi_covariance_mianalyze;
  set mi_covariance;
  rename imputation=_Imputation_;
run;

ods output TestMultStat=pooled_mult;
proc mianalyze parms=mi_estimates_mianalyze
    covb(effectvar=stacking)=mi_covariance_mianalyze;
  modeleffects Intercept x1_imp x2;
  slopes: test x1_imp=0, x2=0 / mult;
  x1_imp: test x1_imp=0 / mult;
  x2: test x2=0 / mult;
run;

ods exclude none;

data sas_environment;
  length product_version platform $200 run_datetime $32;
  product_version="&sysvlong4";
  platform="&sysscpl";
  run_datetime=put(datetime(), e8601dt.);
run;

/* Strip display formats so every digit survives export, as generate-fixtures.sas does. */
%macro export_raw(data=, file=);
  data _export;
    set &data;
    format _numeric_ best32.;
  run;
  proc export data=_export
      outfile="&output_dir./&file..csv" dbms=csv replace;
  run;
%mend;

%export_raw(data=binary_fit, file=binary-fit);
%export_raw(data=binary_global, file=binary-global);
%export_raw(data=binary_association, file=binary-association);
%export_raw(data=binary_hl_partition, file=binary-hl-partition);
%export_raw(data=binary_hl, file=binary-hl);
%export_raw(data=binary_odds_ratios, file=binary-odds-ratios);
%export_raw(data=binary_type3, file=binary-type3);
%export_raw(data=binary_band_global, file=binary-band-global);
%export_raw(data=ordinal_fit, file=ordinal-fit);
%export_raw(data=ordinal_global, file=ordinal-global);
%export_raw(data=ordinal_association, file=ordinal-association);
%export_raw(data=ordinal_po, file=ordinal-po);
%export_raw(data=nominal_fit, file=nominal-fit);
%export_raw(data=nominal_global, file=nominal-global);
%export_raw(data=nominal_type3, file=nominal-type3);
%export_raw(data=mi_fit, file=mi-fit);
%export_raw(data=mi_global, file=mi-global);
%export_raw(data=mi_association, file=mi-association);
%export_raw(data=mi_hl, file=mi-hl);
%export_raw(data=pooled_mult, file=pooled-mult);
%export_raw(data=sas_environment, file=sas-environment);

%put NOTE: LM_FIT_ORACLE_COMPLETE expected_outputs=21.;

proc printto;
run;
