process SEARCH_ACCESSIONS {
    label 'ncbi'
    secret secrets.NCBI_API_KEY ? "NCBI_API_KEY" : ""

    input:
    val meta

    output:
    tuple val(meta), path('accessions.txt')

    script:
    """
    set -o pipefail
    esearch -db nuccore -query "txid${meta.taxid} [Organism] AND ${meta.organelle} [Filter]" \\
        | efetch -format acc -chunk 10000 > accessions.txt
    """
}
