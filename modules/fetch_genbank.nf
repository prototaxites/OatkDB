nextflow.enable.types = true

process FETCH_GENBANK {
    label 'ncbi'
    secret secrets.NCBI_API_KEY ? ["NCBI_API_KEY"] : []
    tag id

    input:
    record(
        id: String,
        organelle: String,
        code: String,
        accessions: Path
    )

    output:
    record(
        id: id,
        organelle: organelle,
        code: code,
        genbank: file('records.gb')
    )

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
