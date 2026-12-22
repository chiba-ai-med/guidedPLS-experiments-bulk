#
# Verification of guidedPLS 1.3.1 on the bulk analyses (standalone workflow;
# NOT included by the main Snakefile, so `snakemake all` / `revision` are
# unaffected). Only output/verify_v131/ is written. Stored outputs are read only.
#
# Run (from the repository root):
#   snakemake -s workflow/verify_v131.smk --use-singularity -j 8
#   snakemake -s workflow/verify_v131.smk -n          # dry-run / job list
#
# Containers
#   GHCR : guidedPLS 1.3.1 CI image of the v1.3.1 commit (old and new code run
#          here, same R / BLAS). No edgeR, no ggplot2.
#   ORIG : container of the original pipeline (edgeR 3.42, ggplot2), used only
#          to read the stored edgeR objects, for fold-wise DEG and for the
#          summary figures/tables.
#
GHCR = 'docker://ghcr.io/rikenbit/guidedpls:e6c1678'
ORIG = 'docker://koki/guidedpls-experiments:20230502'
SAMPLES = ['parasitism1', 'grafting']
VERSIONS = ['oldrerun', 'v131']
LORO_CHUNKS = 8
V = 'output/verify_v131'
# single BLAS thread everywhere (timings and reproducibility)
R = 'OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 Rscript --vanilla'

rule verify_all:
    input:
        V + '/small/small_first_failure.csv',
        expand(V + '/full/{sample}/numeric.csv', sample=SAMPLES),
        V + '/loro_compare/loro_summary.csv',
        V + '/tables_compare_overview.csv',
        V + '/timing/timing_summary.csv',
        V + '/env/baseline_sha256_check.txt'

rule deg_sets:
    container: ORIG
    output: V + '/deg_sets/{sample}.rds'
    log: V + '/logs/deg_sets_{sample}.log'
    shell: R + ' src/verify_v131/00_deg_sets.R {wildcards.sample} {output} >& {log}'

rule small:
    container: GHCR
    output: V + '/small/small_first_failure.csv'
    log: V + '/logs/small.log'
    shell: R + ' src/verify_v131/01_small.R ' + V + '/small >& {log}'

rule full:
    container: GHCR
    input: V + '/deg_sets/{sample}.rds'
    output:
        V + '/full/{sample}/numeric.csv',
        V + '/full/{sample}/compare_metrics_v131.csv',
        V + '/full/{sample}/compare_enrichment_diff.csv'
    log: V + '/logs/full_{sample}.log'
    shell: R + ' src/verify_v131/02_full.R {wildcards.sample} ' + V + '/full/{wildcards.sample} >& {log}'

rule loro_deg:
    container: ORIG
    output: V + '/loro_deg/{sample}/chunk_{chunk}.done'
    log: V + '/logs/loro_deg_{sample}_{chunk}.log'
    shell: R + ' src/verify_v131/03a_loro_deg.R {wildcards.sample} {wildcards.chunk} ' + str(LORO_CHUNKS) + ' ' + V + '/loro_deg/{wildcards.sample} >& {log}'

rule loro_fit:
    container: GHCR
    input: V + '/loro_deg/{sample}/chunk_{chunk}.done'
    output: V + '/loro_fit/{sample}/metrics_chunk_{chunk}.csv'
    log: V + '/logs/loro_fit_{sample}_{chunk}.log'
    shell: R + ' src/verify_v131/03b_loro_fit.R {wildcards.sample} {wildcards.chunk} ' + str(LORO_CHUNKS) + ' ' + V + '/loro_deg/{wildcards.sample} ' + V + '/loro_fit/{wildcards.sample} >& {log}'

rule loro_compare:
    container: GHCR
    input: expand(V + '/loro_fit/{sample}/metrics_chunk_{chunk}.csv', sample=SAMPLES, chunk=range(1, LORO_CHUNKS + 1))
    output:
        V + '/loro_compare/loro_summary.csv',
        expand(V + '/loro_compare/{sample}/loro_metrics.csv', sample=SAMPLES)
    log: V + '/logs/loro_compare.log'
    shell: R + ' src/verify_v131/05_loro_compare.R ' + V + '/loro_fit ' + V + '/loro_compare >& {log}'

rule metadata:
    container: GHCR
    input: V + '/deg_sets/{sample}.rds'
    output: V + '/metadata/{sample}/{version}/granularity_metrics.csv'
    log: V + '/logs/metadata_{sample}_{version}.log'
    shell: R + ' src/verify_v131/04_metadata.R {wildcards.sample} {wildcards.version} ' + V + '/metadata/{wildcards.sample}/{wildcards.version} >& {log}'

rule shadow:
    container: GHCR
    input:
        expand(V + '/full/{sample}/compare_metrics_v131.csv', sample=SAMPLES),
        expand(V + '/loro_compare/{sample}/loro_metrics.csv', sample=SAMPLES),
        expand(V + '/metadata/{sample}/{version}/granularity_metrics.csv', sample=SAMPLES, version=VERSIONS)
    output: V + '/shadow/provenance.csv'
    log: V + '/logs/shadow.log'
    shell: R + ' src/verify_v131/06a_build_shadow.R ' + V + ' >& {log}'

rule summary:
    container: ORIG
    input: V + '/shadow/provenance.csv'
    output: V + '/summary/summary_full_data.csv'
    log: V + '/logs/summary.log'
    shell: R + ' src/verify_v131/06b_summary.R ' + V + ' >& {log}'

rule compare_tables:
    container: GHCR
    input: V + '/summary/summary_full_data.csv'
    output: V + '/tables_compare_overview.csv'
    log: V + '/logs/compare_tables.log'
    shell: R + ' src/verify_v131/07_compare_tables.R ' + V + ' >& {log}'

# Runs alone (threads = all cores) after every other computation
rule timing:
    container: GHCR
    input:
        V + '/tables_compare_overview.csv',
        V + '/small/small_first_failure.csv'
    output: V + '/timing/timing_summary.csv'
    threads: 8
    log: V + '/logs/timing.log'
    shell: R + ' src/verify_v131/08_timing.R ' + V + '/timing 7 >& {log}'

# Stored results must be unchanged (sha256 before vs after)
rule baseline_check:
    input: V + '/timing/timing_summary.csv'
    output: V + '/env/baseline_sha256_check.txt'
    shell:
        'xargs sha256sum < ' + V + '/env/baseline_files.txt > ' + V + '/env/baseline_sha256_after.txt && '
        '( cmp -s ' + V + '/env/baseline_sha256_before.txt ' + V + '/env/baseline_sha256_after.txt '
        '&& echo "UNCHANGED: $(wc -l < ' + V + '/env/baseline_sha256_after.txt) files" '
        '|| (echo CHANGED; diff ' + V + '/env/baseline_sha256_before.txt ' + V + '/env/baseline_sha256_after.txt) ) > {output}'

####################################################################
# Environment attribution (2 x 2): {original container, GHCR} x {old code,
# v1.3.1}. v1.3.1 is installed from the release tarball into an isolated
# library used only by the ORIG-container jobs below (R_LIBS); the container
# and its own guidedPLS 0.99.0 are not modified.
#   tarball: output/verify_v131/src_pkg/guidedPLS_1.3.1.tar.gz
#   sha256 40bb025de407b39af614a25895fb952fdc26dc273bdb25263eaf588edb4059f1
####################################################################
TARBALL_SHA = '40bb025de407b39af614a25895fb952fdc26dc273bdb25263eaf588edb4059f1'
RO = 'R_LIBS=' + V + '/Rlib_orig ' + R

rule origenv_all:
    input:
        V + '/env_matrix/env_matrix_summary.csv'

rule install_v131_orig:
    container: ORIG
    input: V + '/src_pkg/guidedPLS_1.3.1.tar.gz'
    output: V + '/Rlib_orig/guidedPLS/DESCRIPTION'
    log: V + '/logs/install_v131_orig.log'
    shell:
        'echo "' + TARBALL_SHA + '  {input}" | sha256sum -c - > {log} 2>&1 && '
        'mkdir -p ' + V + '/Rlib_orig && R CMD INSTALL --library=' + V + '/Rlib_orig {input} >> {log} 2>&1'

rule full_origenv:
    container: ORIG
    input: V + '/Rlib_orig/guidedPLS/DESCRIPTION', V + '/deg_sets/{sample}.rds'
    output: V + '/origenv/full/{sample}/numeric.csv'
    log: V + '/logs/origenv_full_{sample}.log'
    shell: RO + ' src/verify_v131/02_full.R {wildcards.sample} ' + V + '/origenv/full/{wildcards.sample} >& {log}'

rule loro_fit_origenv:
    container: ORIG
    input: V + '/Rlib_orig/guidedPLS/DESCRIPTION', V + '/loro_deg/{sample}/chunk_{chunk}.done'
    output: V + '/origenv/loro_fit/{sample}/metrics_chunk_{chunk}.csv'
    log: V + '/logs/origenv_loro_fit_{sample}_{chunk}.log'
    shell: RO + ' src/verify_v131/03b_loro_fit.R {wildcards.sample} {wildcards.chunk} ' + str(LORO_CHUNKS) + ' ' + V + '/loro_deg/{wildcards.sample} ' + V + '/origenv/loro_fit/{wildcards.sample} >& {log}'

rule metadata_origenv:
    container: ORIG
    input: V + '/Rlib_orig/guidedPLS/DESCRIPTION', V + '/deg_sets/{sample}.rds'
    output: V + '/origenv/metadata/{sample}/{version}/granularity_metrics.csv'
    log: V + '/logs/origenv_metadata_{sample}_{version}.log'
    shell: RO + ' src/verify_v131/04_metadata.R {wildcards.sample} {wildcards.version} ' + V + '/origenv/metadata/{wildcards.sample}/{wildcards.version} >& {log}'

# unmodified src/revision_metadata.R in the original container (stored-value reproduction)
rule metadata_unmodified_orig:
    container: ORIG
    output: V + '/metadata_origcontainer/{sample}/thr_1/granularity_metrics.csv'
    log: V + '/logs/metadata_unmodified_orig_{sample}.log'
    shell: R + ' src/revision_metadata.R {wildcards.sample} ' + V + '/metadata_origcontainer/{wildcards.sample}/thr_1 >& {log}'

rule env_matrix:
    container: GHCR
    input:
        expand(V + '/origenv/full/{sample}/numeric.csv', sample=SAMPLES),
        expand(V + '/origenv/loro_fit/{sample}/metrics_chunk_{chunk}.csv', sample=SAMPLES, chunk=range(1, LORO_CHUNKS + 1)),
        expand(V + '/origenv/metadata/{sample}/{version}/granularity_metrics.csv', sample=SAMPLES, version=VERSIONS),
        expand(V + '/metadata_origcontainer/{sample}/thr_1/granularity_metrics.csv', sample=SAMPLES),
        V + '/loro_compare/loro_summary.csv',
        V + '/tables_compare_overview.csv'
    output: V + '/env_matrix/env_matrix_summary.csv'
    log: V + '/logs/env_matrix.log'
    shell: R + ' src/verify_v131/09_env_matrix.R ' + V + ' >& {log}'
