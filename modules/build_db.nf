nextflow.enable.types = true

process BUILD_DB {
    tag id

    input:
    record(
        id: String,
        hmms: Bag<Path>
    )

    output:
    record(
        id: id,
        fam: file("${id}.fam"),
        summary: file("${id}.summary")
    )

    script:
    """
    build_db.py \\
        --fam ${id}.fam \\
        --summary ${id}.summary \\
        --min_seq ${params.min_seq} \\
        ${hmms.join(' ')}
    """
}
