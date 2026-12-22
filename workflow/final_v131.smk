#
# Final Fig. 5d / granularity / category-weight tables and figures for the
# revision, plus the wt/wol label check and the shared-library audit
# (standalone workflow; NOT included by the main Snakefile). Reads the
# guidedPLS 1.3.1 verification outputs (output/verify_v131/, from
# workflow/verify_v131.smk) and the stored results read-only; writes only
# output/final_v131/, plot/Figures/final_v131/ and data/final_v131/
# (gitignored, local). No refit of the main analysis / LORO, no DEG.
#
# Every file a script reads is declared as an input (also files sourced by
# the scripts and collaborator files, which are not distributed: rules that
# need data/naist/* or data/*.RData only run where those exist).
#
# Run (from the repository root, ~2 min):
#   snakemake -s workflow/final_v131.smk --use-singularity -j 2
#   snakemake -s workflow/final_v131.smk -n          # dry-run / job list
# Figures only, from the distributed CSVs (no private data): see README.md
#   snakemake -s workflow/final_v131.smk --use-singularity -j 1 final_figures_from_csv
#
GHCR = 'docker://ghcr.io/rikenbit/guidedpls:e6c1678'
ORIG = 'docker://koki/guidedpls-experiments:20230502'
SAMPLES = ['parasitism1', 'grafting']
V = 'output/verify_v131'
O = 'output/final_v131'
T = O + '/tables'
F = 'plot/Figures/final_v131'
R = 'OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 Rscript --vanilla'
LIB = ['src/final_v131/final_lib.R']
# sourced by src/verify_v131/verify_lib.R (revision functions, old .guidedPLS)
VLIB = ['src/verify_v131/verify_lib.R', 'src/revision_functions.R', 'src/Functions.R']
DATA = expand('data/{sample}.RData', sample=SAMPLES)                       # local, not distributed
DEGSETS = expand(V + '/deg_sets/{sample}.rds', sample=SAMPLES)
SUMMARY = [V + '/summary/summary_full_data.csv', V + '/summary/summary_loro.csv',
    V + '/summary/summary_granularity.csv']
FIG_CSV = [T + '/fig5d_main.csv', T + '/granularity_publication.csv', T + '/category_contribution.csv']
NAIST_PARASITISM = ['data/naist/filtered_At_tpm.csv', 'data/naist/filtered_Pj_tpm.csv',
    'data/naist/counts_all.txt', 'data/naist/Tosend20211025/TAIR10_Pjv1_RBH2.txt',
    'data/naist/Tosend20211025/Wendrich2020/Procambium.csv',
    'data/naist/At_GO.list', 'data/naist/Pj_GO.list']
NAIST_GRAFTING_TPM = ['data/naist/Kurotani2020_Datta/At_TPM_Kurotani2020.txt',
    'data/naist/Kurotani2020_Datta/Pj-pep_TPM_Kurotani2020.txt']

rule final_all:
    input:
        O + '/tests/test_results.csv',
        O + '/tests/independent_check.csv',
        O + '/wol/wol_label_checks.csv',
        O + '/shared/shared_library_checks.csv'

# known small examples + mutants that must fail (guidedPLS 1.3.1)
rule final_tests:
    container: GHCR
    input: LIB, VLIB, 'src/final_v131/10_tests.R'
    output: O + '/tests/test_results.csv'
    log: O + '/logs/tests.log'
    shell: R + ' src/final_v131/10_tests.R {output} >& {log}'

# ties at the top-200 boundary on the actual loadings (+ upstream comparison)
rule final_ties:
    container: GHCR
    input: LIB, VLIB, DATA, DEGSETS, 'src/final_v131/11_ties.R', O + '/tests/test_results.csv',
        expand(V + '/shadow/{sample}/revision/metadata/granularity_metrics.csv', sample=SAMPLES),
        V + '/shadow/grafting/revision/metadata/imbalance_simulation.csv',
        V + '/loro_compare/loro_topsets_oldrerun_vs_v131.csv'
    output: O + '/ties/granularity_tie_by_row.csv', O + '/ties/granularity_tie_profile.csv',
        O + '/ties/granularity_recomputed_vs_stored.csv', O + '/ties/imbalance_tie_profile.csv',
        O + '/ties/imbalance_recomputed_vs_stored.csv', O + '/ties/loro_boundary_ties.csv',
        O + '/ties/sessionInfo.txt'
    log: O + '/logs/ties.log'
    shell: R + ' src/final_v131/11_ties.R ' + O + '/ties >& {log}'

rule final_tables:
    container: GHCR
    input: LIB, 'src/final_v131/12_tables.R', SUMMARY, 'data/grafting.RData', V + '/deg_sets/grafting.rds',
        O + '/ties/granularity_tie_by_row.csv', O + '/ties/imbalance_tie_profile.csv',
        O + '/ties/loro_boundary_ties.csv',
        expand(V + '/shadow/{sample}/revision/loro/loro_metrics.csv', sample=SAMPLES),
        V + '/shadow/grafting/revision/compare/enrichment.csv',
        expand('output/{sample}/revision/metadata/granularity_metrics.csv', sample=SAMPLES),
        expand(V + '/origenv/metadata/{sample}/v131/granularity_metrics.csv', sample=SAMPLES),
        expand(V + '/metadata/{sample}/{version}/granularity_metrics.csv', sample=SAMPLES, version=['oldrerun', 'v131']),
        'output/grafting/revision/metadata/imbalance_simulation.csv',
        expand(V + '/origenv/metadata/grafting/{version}/imbalance_simulation.csv', version=['oldrerun', 'v131']),
        expand(V + '/metadata/grafting/{version}/imbalance_simulation.csv', version=['oldrerun', 'v131']),
        V + '/loro_compare/loro_metrics_diff.csv'
    output: T + '/fig5d_main.csv', T + '/suppl_grafting_merged_duplicates.csv',
        T + '/full_data_all_methods.csv', T + '/grafting_0d_graft_duplicate_check.csv',
        T + '/grafting_rbh_pls_tie_by_dimension.csv', T + '/granularity_publication.csv',
        T + '/granularity_undefined_rows_by_environment.csv', T + '/granularity_best_by_scheme.csv',
        T + '/imbalance_partial_ties.csv', T + '/imbalance_guided_pls_mean_by_environment.csv',
        T + '/loro_partial_ties_v131.csv', T + '/loro_rows_differing_between_environments.csv'
    log: O + '/logs/tables.log'
    shell: R + ' src/final_v131/12_tables.R >& {log}'

# wt/wol label fix: corrected preprocessing vs stored data (original pipeline)
rule final_wol_preprocess:
    container: ORIG
    input: 'src/final_v131/16a_wol_preprocess_check.R', 'src/preprocess_parasitism1.R',
        'src/Functions.R', 'data/parasitism1.RData', NAIST_PARASITISM
    output: rdata='data/final_v131/parasitism1_labelfix.RData',
        csv=O + '/wol/preprocess_fixed_vs_stored.csv'
    log: O + '/logs/wol_preprocess.log'
    shell: R + ' src/final_v131/16a_wol_preprocess_check.R {output.rdata} {output.csv} >& {log}'

# wt/wol label fix: DEG groups, decomposition, FS / CFC, category contribution
rule final_wol_downstream:
    container: GHCR
    input: LIB, VLIB, 'src/final_v131/16b_wol_downstream_check.R', DATA,
        'data/final_v131/parasitism1_labelfix.RData', 'src/deg.R', 'src/revision_metadata.R',
        V + '/deg_sets/parasitism1.rds', V + '/shadow/parasitism1/revision/compare/metrics.csv',
        V + '/summary/summary_category_contribution.csv'
    output: T + '/category_contribution.csv', O + '/wol/wol_label_checks.csv',
        O + '/wol/deg_groups_old_vs_fixed.csv', O + '/wol/metrics_fixed_labels_vs_stored_v131.csv',
        O + '/wol/category_label_changes.csv'
    log: O + '/logs/wol_downstream.log'
    shell: R + ' src/final_v131/16b_wol_downstream_check.R data/final_v131/parasitism1_labelfix.RData ' + O + '/wol >& {log}'

# shared libraries and (non-)use of the sample correspondence
rule final_shared:
    container: GHCR
    input: LIB, VLIB, 'src/final_v131/17_shared_libraries.R', 'src/revision_loro.R', DATA, DEGSETS,
        expand('output/{sample}/revision/loro/loro_metrics.csv', sample=SAMPLES),
        NAIST_PARASITISM[:2], NAIST_GRAFTING_TPM
    output: T + '/shared_libraries.csv', T + '/shared_library_membership.csv',
        O + '/shared/shared_library_checks.csv', O + '/shared/sample_correspondence_invariance.csv'
    log: O + '/logs/shared.log'
    shell: R + ' src/final_v131/17_shared_libraries.R ' + O + '/shared >& {log}'

rule final_plots:
    container: ORIG
    input: LIB, 'src/final_v131/13_plots.R', FIG_CSV
    output: F + '/finish', O + '/plotdata/plotdata_check.csv'
    log: O + '/logs/plots.log'
    shell: R + ' src/final_v131/13_plots.R >& {log}'

# figures only, from the distributed CSVs (same script; no private input)
rule final_figures_from_csv:
    container: ORIG
    input: LIB, 'src/final_v131/13_plots.R', FIG_CSV
    shell: R + ' src/final_v131/13_plots.R'

# independent recomputation from per-fold / per-scheme rows (base R only)
rule final_check:
    container: GHCR
    input: 'src/final_v131/15_independent_check.R', T + '/fig5d_main.csv', T + '/granularity_publication.csv',
        O + '/plotdata/plotdata_check.csv',
        expand(V + '/shadow/{sample}/revision/{f}', sample=SAMPLES,
            f=['compare/metrics.csv', 'loro/loro_metrics.csv', 'metadata/granularity_metrics.csv'])
    output: O + '/tests/independent_check.csv'
    log: O + '/logs/independent_check.log'
    shell: R + ' src/final_v131/15_independent_check.R >& {log}'
