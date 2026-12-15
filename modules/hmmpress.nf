process HMMPRESS {
    input:
    tuple val(db), path(fam)

    output:
    path "${db}.fam", emit: fam
    path "${db}.fam.h3*", emit: index

    script:
    """
    hmmpress ${fam} > /dev/null
    """
}
