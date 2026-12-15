nextflow.enable.dsl = 2

include { SEARCH_ACCESSIONS } from '../modules/search_accessions.nf'
include { SELECT_REFERENCES } from '../modules/select_references.nf'
include { FETCH_GENBANK     } from '../modules/fetch_genbank.nf'
include { PARSE_GENBANK     } from '../modules/parse_genbank.nf'
include { EXTRACT_GENES     } from '../modules/extract_genes.nf'
include { CLEAN_SEQUENCES   } from '../modules/clean_sequences.nf'
include { REMOVE_OUTLIERS   } from '../modules/remove_outliers.nf'
include { ALIGN_SEQUENCES   } from '../modules/align_sequences.nf'
include { AA_TO_NUCL        } from '../modules/aa_to_nucl.nf'
include { BUILD_HMM         } from '../modules/build_hmm.nf'
include { BUILD_DB          } from '../modules/build_db.nf'
include { HMMPRESS          } from '../modules/hmmpress.nf'

workflow OATKDB {
    take:
    jobs

    main:
    alias_files = [
        mitochondrion: file(params.alias_mitochondrion, checkIfExists: true),
        plastid: file(params.alias_plastid, checkIfExists: true),
        chloroplast: file(params.alias_plastid, checkIfExists: true),
    ]
    exclude_files = [
        mitochondrion: file(params.exclude_mitochondrion, checkIfExists: true),
        plastid: file(params.exclude_plastid, checkIfExists: true),
        chloroplast: file(params.exclude_plastid, checkIfExists: true),
    ]

    SEARCH_ACCESSIONS(jobs)
    SELECT_REFERENCES(SEARCH_ACCESSIONS.out)
    FETCH_GENBANK(SELECT_REFERENCES.out)
    PARSE_GENBANK(
        FETCH_GENBANK.out.map { meta, genbank ->
            def organelle = meta.organelle
            [
                meta,
                genbank,
                alias_files[organelle] ?: error("No alias file for organelle '${organelle}'"),
                exclude_files[organelle] ?: error("No exclude file for organelle '${organelle}'"),
            ]
        }
    )
    EXTRACT_GENES(PARSE_GENBANK.out)

    ch_genes = EXTRACT_GENES.out.flatMap { meta, dir ->
        asList(file("${dir}/*.fna")).collect { fna ->
            def (gene_type, gene) = fna.name.replaceFirst(/\.fna$/, '').split(/\./, 2)
            def gene_meta = meta + [
                type: gene_type,
                gene: gene,
                protein: params.use_aa && gene_type == 'CDS',
            ]
            [gene_meta, fna]
        }
    }

    CLEAN_SEQUENCES(ch_genes)
    REMOVE_OUTLIERS(CLEAN_SEQUENCES.out.filter { _meta, fna -> fna.size() > 0 })
    ALIGN_SEQUENCES(REMOVE_OUTLIERS.out.filter { _meta, fna -> fna.size() > 0 })

    ch_by_alphabet = ALIGN_SEQUENCES.out.branch { meta, _maf ->
        protein: meta.protein
        nucleotide: true
    }
    AA_TO_NUCL(ch_by_alphabet.protein)
    ch_nucl = AA_TO_NUCL.out.mix(ch_by_alphabet.nucleotide)

    BUILD_HMM(ch_nucl)
    ch_db = BUILD_HMM.out
        .map { meta, hmm -> [meta.db, hmm] }
        .groupTuple()

    BUILD_DB(ch_db)
    HMMPRESS(BUILD_DB.out.fam)

    emit:
    summary = BUILD_DB.out.summary
    fam     = HMMPRESS.out.fam
    index   = HMMPRESS.out.index
}

def asList(x) {
    x == null ? [] : (x instanceof List ? x : [x])
}
