nextflow.enable.types = true

process SEARCH_ACCESSIONS {
    label 'ncbi'
    secret secrets.NCBI_API_KEY ? ["NCBI_API_KEY"] : []
    tag id

    input:
    record(
        id: String,
        taxid: String,
        organelle: String,
        code: String
    )

    output:
    record(
        id: id,
        organelle: organelle,
        code: code,
        accessions: file("accessions.txt")
    )

    script:
    """
    esearch \\
        -db nuccore \\
        -query "txid${taxid} [Organism] AND ${organelle} [Filter]" |\\
    efetch \\
        -format acc \\
        -chunk 10000 \\
        > accessions.txt
    """
}
