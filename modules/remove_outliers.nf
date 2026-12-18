nextflow.enable.types = true

process REMOVE_OUTLIERS {
    tag "${id}-${gene}"

    input:
    record(
        id: String,
        code: String,
        type: String,
        gene: String,
        protein: Boolean,
        fna: Path
    )

    output:
    record(
        id: id,
        code: code,
        type: type,
        gene: gene,
        protein: protein,
        fna: file('filtered.fna')
    )

    script:
    def protein_flag = protein ? '--protein' : ''
    """
    seqclean.py ${fna} filtered.fna \\
        --rm_iqr_outlier \\
        --max_seq ${params.max_seq} \\
        --min_seq ${params.min_seq} \\
        ${protein_flag}
    """
}
