nextflow.enable.types = true

process EXTRACT_GENES {
    tag id

    input:
    record(
        id: String,
        code: String,
        parsed: Path,
        summary: Path
    )

    output:
    record(
        id: id,
        code: code,
        genes: files('genes/*.fna', optional: true)
    )

    script:
    """
    extract_genes.py \\
        --parsed ${parsed} \\
        --summary ${summary} \\
        --min_seq ${params.min_seq} \\
        --outdir genes
    """
}
