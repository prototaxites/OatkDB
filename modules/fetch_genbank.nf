process FETCH_GENBANK {
    label 'ncbi'

    input:
    tuple val(meta), path(accessions)

    output:
    tuple val(meta), path('records.gb')

    script:
    """
    fetch_records.py \\
        --ids ${accessions} \\
        --format gb \\
        --out records.gb \\
        --jobs ${params.ncbi_jobs} \\
        --delay ${params.ncbi_delay}
    """
}
