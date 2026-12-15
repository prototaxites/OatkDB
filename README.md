# OatkDB Nextflow pipeline

A Nextflow DSL2 port of the `oatkdb` script. It builds HMMER profile databases of organelle genes (mitochondrion and plastid) from NCBI GenBank records.

## Input

A JSON array with one object per database to build:

```json
[
  {
    "taxname": "angiosperm",
    "taxid": 3398,
    "organelle": "mitochondrion",
    "code": 1
  },
  {
    "taxname": "angiosperm",
    "taxid": 3398,
    "organelle": "plastid",
    "code": 1
  },
  {
    "taxname": "hymenoptera",
    "taxid": 7399,
    "organelle": "mitochondrion",
    "code": 5
  }
]
```

- `taxname` must match `^[A-Za-z0-9._-]+$`.
- `taxid` is an NCBI taxonomy ID (integer).
- `organelle` is `mitochondrion`, `plastid`, or `chloroplast`.
- `code` is the NCBI genetic code (translation table) used for that database.

## Usage

```bash
nextflow run nf/main.nf -profile docker --input nf/examples/taxa.json --outdir results
```

Choose one packaging profile:

- `-profile conda`: builds the environment from `assets/environment.yaml`
- `-profile docker`: runs the Wave container `community.wave.seqera.io/library/python_biopython_entrez-direct_mafft_hmmer:828670622195a7c2`
- `-profile singularity`: runs `oras://community.wave.seqera.io/library/python_biopython_entrez-direct_mafft_hmmer:a1ece8d5ef049661`

Resume an interrupted run with `-resume`.

## Parameters

| Parameter                 | Default                            | Description                                                       |
| ------------------------- | ---------------------------------- | ----------------------------------------------------------------- |
| `--input`                 | (required)                         | JSON file described above                                         |
| `--outdir`                | `results`                          | Output directory                                                  |
| `--max_ref`               | `1000000`                          | Maximum reference accessions per database                         |
| `--min_seq`               | `5`                                | Minimum sequences per gene (cleaning and HMM inclusion)           |
| `--max_seq`               | `10000`                            | Maximum sequences per gene after outlier removal                  |
| `--no_trna`               | `false`                            | Exclude tRNA genes                                                |
| `--no_rrna`               | `false`                            | Exclude rRNA genes                                                |
| `--include_orf`           | `false`                            | Include ORFs                                                      |
| `--use_aa`                | `false`                            | Align CDS at the protein level, then back-translate               |
| `--ncbi_delay`            | `1`                                | Minimum seconds between NCBI request starts                       |
| `--alias_mitochondrion`   | `assets/alias_mitochondrion.txt`   | Gene name alias table for mitochondrion records                   |
| `--alias_plastid`         | `assets/alias_plastid.txt`         | Gene name alias table for plastid and chloroplast records         |
| `--exclude_mitochondrion` | `assets/exclude_mitochondrion.txt` | Canonical gene names dropped from mitochondrion records           |
| `--exclude_plastid`       | `assets/exclude_plastid.txt`       | Canonical gene names dropped from plastid and chloroplast records |

NCBI processes carry the `ncbi` label and run at most 2 at a time, with 2 retries on failure.

## Outputs

Published to `--outdir`:

- `{db}.fam`: HMMER profile database for each organelle build
- `{db}.fam.h3f`, `.h3i`, `.h3m`, `.h3p`: hmmpress index files
- `{db}.summary`: per-gene summary with columns `#Type Gene Name NSEQ`

With `--use_aa true`, CDS `NSEQ` counts back-translated sequences. Each protein expands to the LCM of its codon degeneracies (12 for the standard code), so counts are multiples of 12 for CDS.

A database with no genes that pass the thresholds produces no output.

## Pipeline steps

| Module                 | Step                                                                                           |
| ---------------------- | ---------------------------------------------------------------------------------------------- |
| `search_accessions.nf` | esearch for organelle records of the taxon                                                     |
| `select_references.nf` | Keep up to `--max_ref` accessions, preferring records with more genes (`select_references.py`) |
| `fetch_genbank.nf`     | Download GenBank records in chunks (`fetch_records.py`)                                        |
| `parse_genbank.nf`     | Extract genes to a table and count them (`gbparse.py`)                                         |
| `extract_genes.nf`     | Pick genes by count and write one FASTA per gene (`extract_genes.py`)                          |
| `clean_sequences.nf`   | Drop odd lengths and duplicates, remove N/X (`clean_seqs.py`)                                  |
| `remove_outliers.nf`   | IQR outlier removal and k-mer filtering (`seqclean.py`)                                        |
| `align_sequences.nf`   | MAFFT alignment                                                                                |
| `aa_to_nucl.nf`        | Back-translate protein alignments (`aa2nucl.py`), CDS only, when `--use_aa`                    |
| `build_hmm.nf`         | `hmmbuild --dna` for each gene                                                                 |
| `build_db.nf`          | Combine profiles into a database and write the summary (`build_db.py`)                         |
| `hmmpress.nf`          | `hmmpress` on the database                                                                     |

## Dependencies

The pipeline needs these tools on `PATH`. The `conda`, `docker`, and `singularity` profiles provide them (see Usage):

- Nextflow 26.04.0 or later.
- entrez-direct (`esearch`, `efetch`)
- Python 3 with Biopython
- MAFFT
- HMMER 3 (`hmmbuild`, `hmmpress`)

## Differences from the shell tool

- Protein-level cleaning applies only to CDS. The shell tool applied it to all gene types.
- `--max_ref` applies in both branches. The shell tool ignored it in one branch.
- Duplicate removal is global on (accession, sequence). The shell tool removed only adjacent duplicates.
- Removed options: `--test`, `--clean`, `--resume`, `--log`, `-j`, `-t`. Use `-resume` for resumption and Nextflow executor settings for concurrency.
- Version sorting of the final summary uses Python sorting on (type, name) instead of `sort -V`.
- Not converted: `mancdb` and `seqdb`.
