#!/usr/bin/env nextflow

include { samplesheetToList } from 'plugin/nf-schema'
include { OATKDB            } from './workflows/oatkdb.nf'

workflow {

    main:
    if (!params.input) {
        error("Missing required parameter: --input <taxa.json>")
    }

    def short_names = [mitochondrion: 'mito', plastid: 'pltd', chloroplast: 'pltd']
    def dbNames = [] as Set

    def jobs = channel.of(samplesheetToList(params.input, "assets/schema_input.json"))
        .flatten()
        .map { rec ->
            def db = "${rec.taxname}_${short_names[rec.organelle]}"
            if (!dbNames.add(db)) {
                error("Duplicate database name '${db}' in ${params.input}")
            }
            [
                db: db,
                taxid: rec.taxid.toString(),
                organelle: rec.organelle,
                code: rec.code,
            ]
        }

    OATKDB(jobs)

    publish:
    summary = OATKDB.out.summary
    fam     = OATKDB.out.fam
    index   = OATKDB.out.index
}

output {
    summary {
        path '.'
    }
    fam {
        path '.'
    }
    index {
        path '.'
    }
}
