#!/bin/zsh
# The analyses of the revised manuscript (December 2026), in dependency order, as specified in
# analysis_plans/revision_plan_2026-12-12.md. Run from the repository root:
#
#   zsh code/run_pipeline.sh download cohort lca core        # once: public files, Model 4 covariates, submitted classes
#   zsh code/revision/run_revision.sh                        # every stage of the revision
#   zsh code/revision/run_revision.sh primary configuration  # named stages only
#
# Stages: cohort measurement impute primary configuration corrected simulation grid exploratory table1 excluded
#         decomposition tables figures
# From the pipeline of the submitted version the revision takes data/derived/lca_fits_cancer.rds (the published latent
# class fit, for the implementation check and the class matching), data/derived/nhanes_model4_covariates.csv and
# data/derived/analysis_frame.rds (comparison with the submitted classes, and the decomposition stage, a diagnostic for
# the response to reviewers). Outputs go to data/derived_v2/ and revision/output/; the tables and figures to tables/,
# supplementary/ and figures/.
# Requirements: R 4.6 with survey, survival, mice, mitools, mitml, nnet, poLCA and splines; Python 3 with pandas,
# numpy and matplotlib. NCORES sets the number of worker processes (default 15). With 15 processes on an 18-core
# machine the corrected estimates took 11 hours, the simulation 27 hours and the grid 13 hours; an interrupted
# simulation resumes where it stopped. The other stages take about ten minutes together.
set -e
cd "$(dirname "$0")/../.."
[[ -f code/revision/run_revision.sh ]] || { echo "run from the repository root" >&2; exit 1; }
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NCORES=${NCORES:-15} RSCRIPT=${RSCRIPT:-Rscript}
R=$RSCRIPT; PY=${PYTHON:-python3}; O=revision/output
for f in lca_fits_cancer.rds nhanes_model4_covariates.csv analysis_frame.rds; do
  [[ -f data/derived/$f ]] || { echo "data/derived/$f is missing; run first: zsh code/run_pipeline.sh download cohort lca core" >&2; exit 1; }
done
mkdir -p $O data/derived_v2 tables supplementary figures
say() { echo "== $* ($(date +%H:%M))"; }

cohort()        { say cohort; $PY code/revision/rev_00_cohort.py data/derived_v2 > $O/rev00_cohort.log; }
measurement()   { say "weighted latent class model"; $R code/revision/rev_01_measurement.R > $O/rev01.log 2>&1; }
impute()        { say "multiple imputation"; $R code/revision/rev_02_impute.R > $O/rev02.log 2>&1; }
primary()       { say "primary analysis, Models 1 to 4"; $R code/revision/rev_03_primary.R > $O/rev03.log 2>&1; }
configuration() { say "classes and the PHQ-9 score, discrimination"; $R code/revision/rev_04_configuration.R > $O/rev04.log 2>&1; }
corrected()     { for st in fit jk boot combine; do say "corrected estimates: $st"; $R code/revision/rev_05_corrected.R $st > $O/rev05_$st.log 2>&1; done; }
simulation()    { for st in run summarise; do say "simulation: $st"; $R code/revision/rev_06_simulation.R $st > $O/rev06_$st.log 2>&1; done; }
grid()          { for st in point var table; do say "sensitivity grid: $st"; $R code/revision/rev_07_grid.R $st > $O/rev07_$st.log 2>&1; done; }
exploratory()   { say "exploratory analyses"; $R code/revision/rev_08_exploratory.R > $O/rev08.log 2>&1; }
table1()        { say "Table 1 and survival curves"; $R code/revision/rev_09_table1.R > $O/rev09.log 2>&1; }
excluded()      { say "excluded and included survivors"; $R code/revision/rev_12_excluded.R > $O/rev12.log 2>&1; }
decomposition() { say "decomposition (response to reviewers)"; $R code/revision/rev_13_decomposition.R > $O/rev13.log 2>&1; }
tables()        { say tables; $PY code/revision/rev_11_tables.py; }
figures()       { say figures; $PY code/revision/rev_10_figures.py; }

ALL=(cohort measurement impute primary configuration corrected simulation grid exploratory table1 excluded decomposition tables figures)
for s in ${@:-$ALL}; do
  (( ${ALL[(Ie)$s]} )) || { echo "unknown stage $s (stages: $ALL)" >&2; exit 1; }
  $s
done
say done
