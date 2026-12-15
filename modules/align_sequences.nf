process ALIGN_SEQUENCES {
    input:
    tuple val(meta), path(fna)

    output:
    tuple val(meta), path('aligned.maf')

    script:
    """
    mafft --auto --quiet --thread ${task.cpus} ${fna} > aligned.maf
    """
}
