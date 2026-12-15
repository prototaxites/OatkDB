process CLEAN_SEQUENCES {
    input:
    tuple val(meta), path(fna)

    output:
    tuple val(meta), path('clean.fna')

    script:
    def protein_flag = meta.protein ? '--protein' : ''
    """
    clean_seqs.py ${fna} clean.fna ${protein_flag} --min_seq ${params.min_seq}
    """
}
