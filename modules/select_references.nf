nextflow.enable.types = true

process SELECT_REFERENCES {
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
        accessions: file('selected.txt')
    )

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
