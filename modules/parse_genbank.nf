nextflow.enable.types = true

process PARSE_GENBANK {
    tag id

    input:
    record(
        id: String,
        code: String,
        genbank: Path,
        alias_file: Path,
        exclude_file: Path
    )

    output:
    record(
        id: id,
        code: code,
        parsed: file('parsed.tsv'),
        summary: file('summary.tsv')
    )

    script:
    def flags = [
        params.protein ? '--translate' : null,
        params.no_trna ? '--no_tRNA' : null,
        params.no_rrna ? '--no_rRNA' : null,
        params.include_orf ? '--include_ORF' : null,
    ].findAll { flag -> flag }
    """
    gbparse.py ${genbank} parsed.tsv summary.tsv \\
        --genetic_code ${code} \\
        --gene_alias ${alias_file} \\
        --gene_exclude ${exclude_file} \\
        ${flags.join(' ')}
    """
}
