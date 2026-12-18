nextflow.enable.types = true

process ALIGN_SEQUENCES {
    tag "${id}.${gene}"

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
        maf: file('aligned.maf')
    )

    script:
    """
    mafft --auto --quiet --thread ${task.cpus} ${fna} > aligned.maf
    """
}
