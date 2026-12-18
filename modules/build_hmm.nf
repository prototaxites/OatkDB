nextflow.enable.types = true

process BUILD_HMM {
    tag "${id}.${gene}"

    input:
    record(
        id: String,
        type: String,
        gene: String,
        maf: Path
    )

    output:
    record(
        id: id,
        hmm: file("${type}.${gene}.hmm")
    )

    script:
    """
    hmmbuild \\
        --dna \\
        -n ${gene} \\
        ${type}.${gene}.hmm \\
        ${maf} > /dev/null
    """
}
