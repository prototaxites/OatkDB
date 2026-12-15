process SELECT_REFERENCES {
    label 'ncbi'

    input:
    tuple val(meta), path(accessions)

    output:
    tuple val(meta), path('selected.txt')

    script:
    """
    select_references.py \\
        --accessions ${accessions} \\
        --max_ref ${params.max_ref} \\
        --out selected.txt \\
        --jobs ${params.ncbi_jobs} \\
        --delay ${params.ncbi_delay}
    """
}
