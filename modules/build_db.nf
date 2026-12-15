process BUILD_DB {
    input:
    tuple val(db), path(hmms)

    output:
    tuple val(db), path("${db}.fam"), emit: fam
    path "${db}.summary", emit: summary

    script:
    """
    build_db.py --fam ${db}.fam --summary ${db}.summary --min_seq ${params.min_seq} ${hmms}
    """
}
