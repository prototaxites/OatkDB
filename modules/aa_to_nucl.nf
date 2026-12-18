nextflow.enable.types = true

process AA_TO_NUCL {
    tag "${id}.${gene}"

    input:
    record(
        id: String,
        code: String,
        type: String,
        gene: String,
        maf: Path
    )

    output:
    record(
        id: id,
        type: type,
        gene: gene,
        maf: file('nucl.maf')
    )

    script:
    """
    aa2nucl.py --codon_table_id ${code} ${maf} nucl.maf
    """
}
