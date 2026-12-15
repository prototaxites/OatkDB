process AA_TO_NUCL {
    input:
    tuple val(meta), path(maf)

    output:
    tuple val(meta), path('nucl.maf')

    script:
    """
    aa2nucl.py --codon_table_id ${meta.code} ${maf} nucl.maf
    """
}
