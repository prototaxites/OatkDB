nextflow.enable.types = true

process CLEAN_SEQUENCES {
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
        fna: file('clean.fna')
    )

    script:
    def protein_flag = protein ? '--protein' : ''
    """
    clean_seqs.py ${fna} clean.fna ${protein_flag} --min_seq ${params.min_seq}
    """
}
