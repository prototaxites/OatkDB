nextflow.enable.types = true

process HMMPRESS {
    tag id

    input:
    record(
        id: String,
        fam: Path
    )

    output:
    record(
        id: id,
        index: files("${id}.fam.h3*")
    )

    script:
    """
    hmmpress ${fam} > /dev/null
    """
}
