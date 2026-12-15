process REMOVE_OUTLIERS {
    input:
    tuple val(meta), path(fna)

    output:
    tuple val(meta), path('filtered.fna')

    script:
    def protein_flag = meta.protein ? '--protein' : ''
    """
    seqclean.py ${fna} filtered.fna \\
        --rm_iqr_outlier \\
        --max_seq ${params.max_seq} \\
        --min_seq ${params.min_seq} \\
        ${protein_flag}
    """
}
