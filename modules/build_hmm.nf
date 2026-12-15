process BUILD_HMM {
    input:
    tuple val(meta), path(maf)

    output:
    tuple val(meta), path("${meta.type}.${meta.gene}.hmm")

    script:
    """
    hmmbuild --dna -n ${meta.gene} ${meta.type}.${meta.gene}.hmm ${maf} > /dev/null
    """
}
