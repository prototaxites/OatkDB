#!/usr/bin/env nextflow

nextflow.enable.types = true

include { samplesheetToList  } from 'plugin/nf-schema'
include { validateParameters } from 'plugin/nf-schema'
include { OATKDB             } from './workflows/oatkdb.nf'

params {
    // Input file
    input: Path                 = "${projectDir}/assets/taxa.json"

    // Database options
    max_ref: Integer            = 1000000
    min_seq: Integer            = 5
    max_seq: Integer            = 10000
    no_trna: Boolean            = false
    no_rrna: Boolean            = false
    include_orf: Boolean        = false
    protein: Boolean             = false
    alias_mitochondrion: Path   = "${projectDir}/assets/alias_mitochondrion.txt"
    alias_plastid: Path         = "${projectDir}/assets/alias_plastid.txt"
    exclude_mitochondrion: Path = "${projectDir}/assets/exclude_mitochondrion.txt"
    exclude_plastid: Path       = "${projectDir}/assets/exclude_plastid.txt"

    // NCBI API options
    ncbi_jobs: Integer          = 5
    ncbi_delay: Integer         = 1
}

workflow {
    main:
    // Validate parameters against the input schema
    validateParameters()

    def ch_input = channel.fromList(samplesheetToList(params.input, "assets/schema_input.json"))
        .flatMap { row -> row }
        .map { rec ->
            def short_names = [mitochondrion: 'mito', plastid: 'pltd', chloroplast: 'pltd']
            record(
                id: "${rec.taxname}.${short_names[rec.organelle]}",
                taxid: rec.taxid.toString(),
                organelle: rec.organelle,
                code: rec.code.toString(),
            )
        }

    def alias_files = record(
        mitochondrion: params.alias_mitochondrion,
        plastid: params.alias_plastid,
        chloroplast: params.alias_plastid,
    )
    def exclude_files = record(
        mitochondrion: params.exclude_mitochondrion,
        plastid: params.exclude_plastid,
        chloroplast: params.exclude_plastid,
    )

    oatkdb = OATKDB(
        ch_input,
        alias_files,
        exclude_files,
    )

    publish:
    database = oatkdb
}

output {
    database {
        path '.'
    }
}
