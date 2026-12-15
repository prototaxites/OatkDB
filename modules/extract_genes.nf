process EXTRACT_GENES {
    input:
    tuple val(meta), path(parsed), path(summary)

    output:
    tuple val(meta), path('genes')

    script:
    """
    extract_genes.py \\
        --parsed ${parsed} \\
        --summary ${summary} \\
        --min_seq ${params.min_seq} \\
        --outdir genes
    """
}
