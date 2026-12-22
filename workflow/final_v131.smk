#
# Final Fig. 5d / granularity tables and figures for the revision (standalone
# workflow; NOT included by the main Snakefile). Reads the guidedPLS 1.3.1
# verification outputs (output/verify_v131/, produced by
# workflow/verify_v131.smk) read-only; writes only output/final_v131/ and
# plot/Figures/final_v131/. No refit of the main analysis / LORO, no DEG.
#
# Run (from the repository root, ~1 min):
#   snakemake -s workflow/final_v131.smk --use-singularity -j 2
#   snakemake -s workflow/final_v131.smk -n          # dry-run / job list
#
GHCR = 'docker://ghcr.io/rikenbit/guidedpls:e6c1678'
ORIG = 'docker://koki/guidedpls-experiments:20230502'
V = 'output/verify_v131'
O = 'output/final_v131'
F = 'plot/Figures/final_v131'
R = 'OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 Rscript --vanilla'
LIB = ['src/final_v131/final_lib.R']

rule final_all:
    input:
        O + '/tests/test_results.csv',
        O + '/tests/independent_check.csv'

# known small examples + mutants that must fail (guidedPLS 1.3.1)
rule final_tests:
    container: GHCR
    input: LIB, 'src/final_v131/10_tests.R'
    output: O + '/tests/test_results.csv'
    log: O + '/logs/tests.log'
    shell: R + ' src/final_v131/10_tests.R {output} >& {log}'

# ties at the top-200 boundary on the actual loadings (+ upstream comparison)
rule final_ties:
    container: GHCR
    input: LIB, 'src/final_v131/11_ties.R', O + '/tests/test_results.csv',
        V + '/shadow/grafting/revision/metadata/granularity_metrics.csv',
        V + '/shadow/parasitism1/revision/metadata/granularity_metrics.csv'
    output: O + '/ties/granularity_tie_by_row.csv', O + '/ties/imbalance_tie_profile.csv',
        O + '/ties/loro_boundary_ties.csv'
    log: O + '/logs/ties.log'
    shell: R + ' src/final_v131/11_ties.R ' + O + '/ties >& {log}'

rule final_tables:
    container: GHCR
    input: LIB, 'src/final_v131/12_tables.R', rules.final_ties.output,
        V + '/summary/summary_full_data.csv', V + '/summary/summary_loro.csv',
        V + '/summary/summary_granularity.csv'
    output: O + '/tables/fig5d_main.csv', O + '/tables/granularity_publication.csv'
    log: O + '/logs/tables.log'
    shell: R + ' src/final_v131/12_tables.R >& {log}'

rule final_plots:
    container: ORIG
    input: LIB, 'src/final_v131/13_plots.R', rules.final_tables.output
    output: F + '/finish', O + '/plotdata/plotdata_check.csv'
    log: O + '/logs/plots.log'
    shell: R + ' src/final_v131/13_plots.R >& {log}'

# independent recomputation from per-fold / per-scheme rows (base R only)
rule final_check:
    container: GHCR
    input: 'src/final_v131/15_independent_check.R', rules.final_plots.output
    output: O + '/tests/independent_check.csv'
    log: O + '/logs/independent_check.log'
    shell: R + ' src/final_v131/15_independent_check.R >& {log}'
