process PARSE_GENBANK {
    input:
    tuple val(meta), path(genbank), path(alias_file), path(exclude_file)

    output:
    tuple val(meta), path('parsed.tsv'), path('summary.tsv')

    script:
    def flags = []
    if (params.use_aa) {
        flags << '--translate'
    }
    if (params.no_trna) {
        flags << '--no_tRNA'
    }
    if (params.no_rrna) {
        flags << '--no_rRNA'
    }
    if (params.include_orf) {
        flags << '--include_ORF'
    }
    """
    gbparse.py ${genbank} parsed.tsv summary.tsv \\
        --genetic_code ${meta.code} \\
        --gene_alias ${alias_file} \\
        --gene_exclude ${exclude_file} \\
        ${flags.join(' ')}
    """
}
