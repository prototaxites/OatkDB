# OatkDB - a Nextflow pipeline for building organelle gene HMMER databases

This is a Nextflow port of the [oatkdb](https://github.com/c-zhou/oatkdb) tool. It builds HMMER profile databases of organelle genes (mitochondrion and plastid) from NCBI GenBank records.

Compared to the original OatkDB tool, it is designed to build HMM databases scalably for multiple taxonomic groups in parallel, bundling its dependencies and allowing sharding of work over an HPC rather than using GNU Parallel.

## Usage

To run the pipeline, you merely need to run:

```bash
nextflow run prototaxites/oatkdb -profile <conda/singularity/docker>
```

Choose one profile:

- `-profile conda`: Download and run the dependencies using Conda.
- `-profile docker`: run using the provided Docker container.
- `-profile singularity`: run using the provided Singularity container.

## Input

An input JSON file is provided with a wide range of taxa and organelles to build databases for. However, a custom input JSON file can be provided by specifying `--input`. The format for the JSON file is:

```json
[
    {
        "taxname": "angiosperm", // Taxonomic name of the group - used to name the output files
        "taxid": 3398, // NCBI taxonomy ID for the group
        "organelle": "mitochondrion", // Organelle to build the database for
        "code": 1 // NCBI genetic code (translation table) for the taxonomic group and organelle
    },
    ...
]
```

## Parameters

A number of paramters can be selected to tune the output databases:

| Parameter                 | Default                            | Description                                                            |
| ------------------------- | ---------------------------------- | ---------------------------------------------------------------------- |
| `--input`                 | (required)                         | JSON file described above                                              |
| `--max_ref`               | `1000000`                          | Maximum number of NCBI reference sequences to download (default INF).  |
| `--min_seq`               | `5`                                | Minimum number of sequences to keep a gene (default 5).                |
| `--max_seq`               | `10000`                            | Maximum number of sequences to use for HMM (default 10000).            |
| `--no_trna`               | `false`                            | Do not build HMM profiles for tRNA genes.                              |
| `--no_rrna`               | `false`                            | Do not build HMM profiles for rRNA genes.                              |
| `--include_orf`           | `false`                            | Include open reading frames.                                           |
| `--protein`               | `false`                            | Use protein instead of nucleotide sequence alignment for coding genes. |
| `--ncbi_delay`            | `1`                                | Minimum seconds between NCBI request starts                            |
| `--alias_mitochondrion`   | `assets/alias_mitochondrion.txt`   | Gene name alias table for mitochondrion records                        |
| `--alias_plastid`         | `assets/alias_plastid.txt`         | Gene name alias table for plastid and chloroplast records              |
| `--exclude_mitochondrion` | `assets/exclude_mitochondrion.txt` | Canonical gene names dropped from mitochondrion records                |
| `--exclude_plastid`       | `assets/exclude_plastid.txt`       | Canonical gene names dropped from plastid and chloroplast records      |

## Outputs

Published to `-outputDir` (by default, `./OatkDB`):

- `{db}.fam`: HMMER profile database for each organelle build
- `{db}.fam.h3f`, `.h3i`, `.h3m`, `.h3p`: hmmpress index files
- `{db}.summary`: per-gene summary with columns `#Type Gene Name NSEQ`

A database with no genes that pass the thresholds produces no output.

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
