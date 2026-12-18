nextflow.enable.types = true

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

record DBRequest {
    id: String
    taxid: String
    organelle: String
    code: String
}

record MetadataFiles {
    mitochondrion: Path
    plastid: Path
    chloroplast: Path
}

record OatkDatabase {
    fam: Path
    index: Set<Path>
    summary: Path
}

workflow OATKDB {
    take:
    ch_db_requests: Channel<DBRequest>
    val_alias_files: MetadataFiles
    val_exclude_files: MetadataFiles

    main:
    // Search for accessions matching the taxid and organelle of each request,
    // filter them by the code, and fetch the GenBank records.
    ch_accessions = SEARCH_ACCESSIONS(ch_db_requests)
    ch_references = SELECT_REFERENCES(ch_accessions)
    ch_genbank = FETCH_GENBANK(ch_references)

    // Parse the GenBank records and extract the genes
    ch_parsed = PARSE_GENBANK(
        ch_genbank.map { rec ->
            record(
                id: rec.id,
                code: rec.code,
                genbank: rec.genbank,
                alias_file: select_metadata(val_alias_files, rec.organelle),
                exclude_file: select_metadata(val_exclude_files, rec.organelle),
            )
        }
    )
    ch_extracted = EXTRACT_GENES(ch_parsed)

    // Process the extracted genes: clean the sequences, remove outliers, and create an MSA
    ch_genes = ch_extracted.flatMap { rec ->
        rec.genes.collect { fna ->
            def base = fna.baseName
            def dot = base.indexOf('.')
            def gene_type = base.substring(0, dot)
            def gene = base.substring(dot + 1)
            record(
                id: rec.id,
                code: rec.code,
                type: gene_type,
                gene: gene,
                protein: params.protein && gene_type == 'CDS',
                fna: fna,
            )
        }
    }

    ch_clean = CLEAN_SEQUENCES(ch_genes)
    ch_filtered = REMOVE_OUTLIERS(ch_clean.filter { rec -> rec.fna.size() > 0 })
    ch_aligned = ALIGN_SEQUENCES(ch_filtered.filter { rec -> rec.fna.size() > 0 })

    // If the sequences are protein sequences, convert them to nucleotide sequences.
    ch_protein = ch_aligned.filter { rec -> rec.protein }
    ch_nucleotide = ch_aligned.filter { rec -> !rec.protein }
    ch_all = AA_TO_NUCL(ch_protein).mix(
        ch_nucleotide.map { rec -> record(id: rec.id, type: rec.type, gene: rec.gene, maf: rec.maf) }
    )

    // Build HMMs for each gene, then collect them into a database
    ch_gene_counts = ch_extracted.map { rec -> record(id: rec.id, n_genes: rec.genes.size()) }
    ch_hmm = BUILD_HMM(ch_all)
    ch_db_input = ch_hmm
        .join(ch_gene_counts, by: "id")
        .map { rec -> tuple(rec.id, rec.n_genes, rec.hmm) }
        .groupBy()
        .map { id, hmms -> record(id: id, hmms: hmms) }

    ch_db = BUILD_DB(ch_db_input)
    ch_fam = HMMPRESS(ch_db)

    ch_output = ch_db.join(ch_fam, by: "id")

    emit:
    database: Channel<OatkDatabase> = ch_output.map { rec -> record(fam: rec.fam, index: rec.index, summary: rec.summary) }
}

def select_metadata(files, organelle) {
    def paths = [
        mitochondrion: files.mitochondrion,
        plastid: files.plastid,
        chloroplast: files.chloroplast,
    ]
    paths[organelle] ?: error("No metadata file for organelle '${organelle}'")
}
