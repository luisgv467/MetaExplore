# MetaExplore

![Snakemake](https://img.shields.io/badge/Snakemake-7.3.7-brightgreen)
![CAT_pack](https://img.shields.io/badge/CAT__pack-6.0.1-blue)

## Overview

MetaExplore is a Snakemake workflow designed to explore the fraction of paired-end metagenomic reads that remains unmapped against a user-defined reference genome catalogue. It recovers read pairs for which both mates are unmapped, assembles them using metaSPAdes, and taxonomically classifies the resulting contigs against the Genome Taxonomy Database (GTDB) using CAT (Contig Annotation Tool).

The workflow can be used to investigate microbial sequences that are not represented in, or are insufficiently captured by, an existing reference catalogue. Unmapped reads and assembled contigs are not necessarily evidence of novel microbial species.

## Workflow

1. Map paired-end metagenomic reads against a reference genome catalogue using minimap2.
2. Recover read pairs for which both mates are unmapped using SAMtools.
3. Assemble the recovered paired-end reads using metaSPAdes.
4. Retain assembled contigs of at least 1,000 bp using SeqKit.
5. Perform taxonomic classification of the retained contigs against a CAT-compatible GTDB database.

## Requirements and installation

MetaExplore was developed for Snakemake **v7.3.7** and requires Conda and a Linux computing environment with sufficient memory, CPU resources and storage. The remaining workflow dependencies are specified in `envs/metamap_prop.yml` and installed by Snakemake when using `--use-conda`.

```bash
git clone https://github.com/luisgv467/MetaExplore.git
cd MetaExplore

conda create -n metaexplore -c conda-forge -c bioconda snakemake=7.3.7
conda activate metaexplore
```

Reference databases and sequencing data are not distributed with the repository.

## How to run

Run the following commands from the MetaExplore root directory, unless otherwise specified.

### 1. Prepare the input file

Create a tab-separated text file (e.g. `samples.tsv`) without a header, containing two columns with the paths to the forward and reverse reads of each metagenome. Forward and reverse reads must end in `_1.fastq.gz` and `_2.fastq.gz`, respectively. Use matching, unique sample identifiers.

```text
/path/to/sample01_1.fastq.gz	/path/to/sample01_2.fastq.gz
/path/to/sample02_1.fastq.gz	/path/to/sample02_2.fastq.gz
```

### 2. Prepare the reference genome catalogue

The reference catalogue must consist of a single multi-FASTA file containing the reference genome sequences, indexed using minimap2. Install SeqKit and minimap2 in an available environment before running the database preparation commands:

```bash
conda create -n metaexplore-db -c conda-forge -c bioconda minimap2 seqkit=2.9.0
conda activate metaexplore-db
```

#### 2.1. Standardise genome identifiers

When the reference catalogue contains draft genomes or metagenome-assembled genomes (MAGs), ensure that every contig has a globally unique identifier that includes its corresponding genome identifier. If necessary, rename the FASTA headers before concatenating the genomes.

The following example assumes that `genomes/` contains one uncompressed `.fa` file per genome:

```bash
mkdir -p fixed_genomes

for file in genomes/*.fa; do
    genome=$(basename "$file" .fa)
    seqkit replace -p '.+' -r "${genome}_{nr}" "$file" \
        > "fixed_genomes/${genome}.fa"
done
```

For example, contigs from `Genome001.fa` will be renamed `Genome001_1`, `Genome001_2`, etc. Adjust the file extension if necessary. If your original identifiers are already suitable and unique, skip the renaming step.

#### 2.2. Concatenate the reference genomes

```bash
cat fixed_genomes/*.fa > reference_genomes.fa
```

If renaming was unnecessary, concatenate the original genome FASTA files instead.

#### 2.3. Index the reference catalogue

Create the minimap2 index using the original indexing settings:

```bash
minimap2 -t 24 -d reference_genomes.mmi -I 100G reference_genomes.fa
```

Adjust the number of threads and indexing batch size to your computational resources. The `-I` parameter specifies the maximum number of reference bases per indexing batch, not a RAM limit. For new analyses, an index built with the short-read preset (`minimap2 -x sr -t 24 -d reference_genomes.mmi -I 100G reference_genomes.fa`) may also be used; keep the original indexing parameters when reproducing existing analyses. The generated `.mmi` file is the mapping reference used by MetaExplore.

Return to the workflow environment before execution:

```bash
conda activate metaexplore
```

### 3. Prepare the CAT-GTDB database

MetaExplore uses CAT_pack **v6.0.1**. The original implementation used the preconstructed `20231120_CAT_gtdb` database (GTDB R214). Compatible alternative GTDB releases may be used, provided the database format and CAT_pack command-line interface are compatible with the workflow.

Preconstructed databases and preparation instructions are available from the CAT_pack developers:

- [CAT_pack repository and documentation](https://github.com/MGXlab/CAT_pack)
- [Preconstructed CAT databases](https://tbb.bio.uu.nl/tina/CAT_pack_prepare/)
- [GTDB releases](https://gtdb.ecogenomic.org/downloads)

Download and extract a compatible archive following the developers' instructions. Retain the matching database (`db/`) and taxonomy (`tax/`) directories from the same release. Allow sufficient disk space for downloading and extracting the archive. The availability of the original archive and compatibility of newer releases with CAT_pack 6.0.1 have not been independently verified for this portable release.

### 4. Configure the workflow

Edit `config/config.yml` to specify the input sample list, output directory and reference databases:

```yaml
input: "/path/to/samples.tsv"
output: "/path/to/MetaExplore_results"

database:
  bwa_db: "/path/to/reference_genomes.mmi"
  type: "contigs"
  cat:
    db: "/path/to/CAT_GTDB/db"
    tax: "/path/to/CAT_GTDB/tax"
```

| Parameter | Description |
| --- | --- |
| `input` | Path to the two-column sample list. |
| `output` | Directory in which results will be stored. |
| `database.bwa_db` | Path to the minimap2 `.mmi` index. The historical parameter name is retained for compatibility; BWA is not used. |
| `database.type` | Historical reference representation option: `contigs` for draft genomes/MAGs or `complete` when each sequence represents a separate reference unit (e.g. a viral sequence catalogue). Both currently use the same read extraction procedure. |
| `database.cat.db` | Path to the CAT-compatible GTDB database directory. |
| `database.cat.tax` | Path to the matching CAT taxonomy directory. |

The configuration above is intended for the portable Snakefile with configurable CAT database paths.

### 5. Execute the workflow

#### Local execution

```bash
snakemake --use-conda --conda-frontend conda -k -j 10 \
    --rerun-incomplete --latency-wait 60
```

Adjust `-j` according to the available CPU cores. Large reference catalogues and metagenomic assemblies may require substantial memory.

#### Computing cluster execution

The workflow was originally developed on a Lustre-backed HPC system. Users can configure their own Snakemake profile according to their computing infrastructure and job scheduler (e.g. LSF or Slurm).

```bash
snakemake --use-conda --conda-frontend conda -k -j 200 \
    --profile /path/to/cluster_profile \
    --rerun-incomplete --latency-wait 120 --scheduler greedy
```

Adjust the profile path, job limit and resource requests to the cluster. See the [Snakemake v7.3.7 profile documentation](https://snakemake.readthedocs.io/en/v7.3.7/executing/cli.html#profiles) for further guidance. Append `-n` to either execution command to perform a dry run.

## Output

Results are stored in the directory specified by `output` in `config/config.yml`, organised by sample.

| Directory | Description |
| --- | --- |
| `mapping/` | Recovered unmapped paired-end reads, with additional singleton/unpaired FASTQ files and mapping information. |
| `assembly/` | Metagenomic assemblies generated from the recovered paired-end reads, filtered to retain contigs of at least 1,000 bp. |
| `cat/cat_gtdb/` | Taxonomic classification of assembled contigs against GTDB (main output). |

The principal output files are organised as follows:

```text
<output>/
├── mapping/<sample>/
│   ├── <sample>_<reference>_R1.fastq.gz
│   └── <sample>_<reference>_R2.fastq.gz
├── assembly/<sample>/
│   └── contigs_1kb.fasta
└── cat/cat_gtdb/<sample>/
    ├── <sample>.contig2classification.txt
    └── <sample>_cat_gtdb_done.txt
```

The `contig2classification.txt` file contains the taxonomic classification of the retained contigs. Additional files may be generated by CAT. Temporary BAM files and the full temporary metaSPAdes assembly directory are removed during processing.

## Reproducibility

The workflow retains read pairs for which both mates are unmapped (`samtools view -f 12 -F 256`). No explicit sequence identity or alignment coverage threshold is applied by the active mapping helper. Singleton and unpaired reads are not included in the assembly.

Record the reference catalogue, index parameters, software versions, GTDB release and workflow configuration when reporting results. The portable version has not undergone independent end-to-end validation. Its name-sorted BAM conversion may affect paired-read recovery relative to the original implementation.

## Author

Luis Antonio González Villaseca

## Citation

If you use MetaExplore in your research, please cite this repository (https://github.com/luisgv467/MetaExplore) and specify the version or commit used in your analysis.

## Licence

See the [LICENSE](LICENSE) file for the terms of use.

## Contact

For questions, suggestions or bug reports, please open an issue in the [GitHub repository](https://github.com/luisgv467/MetaExplore/issues).
