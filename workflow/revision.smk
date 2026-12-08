#
# Revision analyses (Bioinformatics BIOINF-2026-2613, bulk RNA-seq part)
# Outputs are written only under output/{sample}/revision/ and plot/revision/.
# Existing pipeline outputs are wrapped in ancient(): this module never
# triggers re-runs of (or overwrites) the original jobs.
# Run:  snakemake revision --use-singularity -j 8 --rerun-triggers mtime
#
LORO_CHUNKS = 8

rule revision:
    input:
        expand('output/{sample}/revision/validation.csv', sample=SAMPLES),
        expand('output/{sample}/revision/compare/metrics.csv', sample=SAMPLES),
        expand('output/{sample}/revision/metadata/granularity_metrics.csv', sample=SAMPLES),
        expand('output/{sample}/revision/loro/loro_metrics.csv', sample=SAMPLES),
        'output/revision/summary_full_data.csv',
        'plot/revision/finish'

rule revision_validate:
    input:
        ancient('data/{sample}.RData'),
        [ancient(f) for f in expand('output/{{sample}}/{m}.RData', m=METHODS)],
        ancient('output/{sample}/evaluation/factor_specificity.csv')
    output:
        'output/{sample}/revision/validation.csv'
    benchmark:
        'benchmarks/{sample}_revision_validate.txt'
    log:
        'logs/{sample}_revision_validate.log'
    shell:
        'Rscript src/revision_validate.R {wildcards.sample} {output} >& {log}'

rule revision_compare:
    input:
        ancient('data/{sample}.RData'),
        'output/{sample}/revision/validation.csv',
        lambda wc: [ancient(f) for f in expand('output/{sample}/deg/{s}_{d}.RData',
            sample=wc.sample, s=SPECIES, d=DEGS_MAP[wc.sample])]
    output:
        'output/{sample}/revision/compare/metrics.csv',
        'output/{sample}/revision/compare/enrichment.csv',
        'output/{sample}/revision/compare/method_conditions.csv',
        'output/{sample}/revision/compare/deg_sizes.csv'
    benchmark:
        'benchmarks/{sample}_revision_compare.txt'
    log:
        'logs/{sample}_revision_compare.log'
    shell:
        'Rscript src/revision_compare.R {wildcards.sample} output/{wildcards.sample}/revision/compare >& {log}'

rule revision_metadata:
    input:
        ancient('data/{sample}.RData'),
        'output/{sample}/revision/validation.csv',
        lambda wc: [ancient(f) for f in expand('output/{sample}/deg/{s}_{d}.RData',
            sample=wc.sample, s=SPECIES, d=DEGS_MAP[wc.sample])]
    output:
        'output/{sample}/revision/metadata/granularity_metrics.csv',
        'output/{sample}/revision/metadata/category_contribution.csv'
    benchmark:
        'benchmarks/{sample}_revision_metadata.txt'
    log:
        'logs/{sample}_revision_metadata.log'
    shell:
        'Rscript src/revision_metadata.R {wildcards.sample} output/{wildcards.sample}/revision/metadata >& {log}'

rule revision_loro_chunk:
    input:
        ancient('data/{sample}.RData'),
        'output/{sample}/revision/validation.csv'
    output:
        'output/{sample}/revision/loro/chunk_{chunk}.csv'
    resources:
        mem_gb=2
    benchmark:
        'benchmarks/{sample}_revision_loro_{chunk}.txt'
    log:
        'logs/{sample}_revision_loro_{chunk}.log'
    shell:
        'Rscript src/revision_loro.R {wildcards.sample} {wildcards.chunk} ' + str(LORO_CHUNKS) + ' {output} >& {log}'

rule revision_loro_merge:
    input:
        expand('output/{{sample}}/revision/loro/chunk_{chunk}.csv', chunk=range(1, LORO_CHUNKS + 1))
    output:
        'output/{sample}/revision/loro/loro_metrics.csv'
    shell:
        'Rscript -e \'f <- commandArgs(TRUE); o <- f[length(f)]; f <- f[-length(f)]; '
        'write.csv(do.call(rbind, lapply(f, read.csv)), o, row.names=FALSE)\' {input} {output}'

rule revision_summary:
    input:
        expand('output/{sample}/revision/compare/metrics.csv', sample=SAMPLES),
        expand('output/{sample}/revision/compare/enrichment.csv', sample=SAMPLES),
        expand('output/{sample}/revision/loro/loro_metrics.csv', sample=SAMPLES),
        expand('output/{sample}/revision/metadata/granularity_metrics.csv', sample=SAMPLES),
        expand('output/{sample}/revision/metadata/category_contribution.csv', sample=SAMPLES)
    output:
        'output/revision/summary_full_data.csv',
        'plot/revision/finish'
    benchmark:
        'benchmarks/revision_summary.txt'
    log:
        'logs/revision_summary.log'
    shell:
        'Rscript src/revision_summary.R >& {log}'
