# noro-typing-nf

![Logo](./images/logo.png)

A Nextflow pipeline that assigns a dual genotype and P-type (for example GII.4[P16]) to norovirus samples sequenced on Illumina, and builds a consensus genome for each sample.

## Overview

Norovirus has a linear, positive-sense RNA genome of about 7.5 kb with three open reading frames. Two genes are used for typing: the polymerase (RdRp) in ORF1 and the capsid (VP1) in ORF2. Norovirus recombines readily near the ORF1/ORF2 junction, so the field uses a dual typing scheme that reports the capsid type (genotype) and polymerase type (P-type) together as genotype[P-type].

The pipeline types the two genes independently. Contigs are assembled from each sample and searched against a VP1 database and an RdRp database. The best capsid reference and the best polymerase reference are joined into one composite reference, reads are mapped competitively to both, and the two are aligned and merged into one reference that follows whichever has more reads at each position. The consensus is built on that merged reference. Because the two genes are typed separately, recombinants that are not in the databases as whole genomes are still called correctly.

![Norovirus Genome](./images/noro_genome.png)

```mermaid
graph TD
    A[FASTQ pairs] --> B(fastp)
    B --> C(cutadapt primer trimming)
    B --> D(FastQC)
    C --> E(Kraken2, optional)
    C --> F(Host depletion: BWA vs human + typing references)
    F --> G(rnaviralSPAdes)
    G --> H(QUAST)
    G --> I(BLASTn vs VP1 database)
    G --> J(BLASTn vs RdRp database)
    I --> K(Composite reference)
    J --> K
    K --> L(BWA competitive mapping)
    L --> M(Align and merge to one reference by depth, map again)
    M --> N(FreeBayes + bcftools mpileup)
    N --> O(Shared variants)
    O --> P(bcftools consensus, low coverage masked)
    P --> Q(Coverage QC and typing report)
    G --> R(BLASTn vs global database, optional)
    R --> S(Single-reference mapping, variant calling, consensus)
    B --> T(MultiQC)
    C --> T
    D --> T
```

## Quick start

```bash
nextflow run BCCDC-PHL/noro-typing-nf -r v0.5.0 \
    -profile conda \
    --cache ~/.conda/envs \
    --fastq_input /path/to/run_fastqs \
    --human_reference_fasta /path/to/GRCh38.fasta \
    --blastn_gtype_database /path/to/gtype_db.fasta \
    --blastn_ptype_database /path/to/ptype_db.fasta \
    --pipeline_cache /path/to/noro-typing-nf-cache \
    --outdir results
```

`-profile conda` builds the environments in `environments/` on first use. Without it, every tool listed in `environments/environment.yml` must already be on `PATH`.

The first run builds BLAST databases, gene extracts and a BWA index of the human genome combined with the typing references. These are stored under `--pipeline_cache` and reused by later runs; indexing the human genome takes about an hour. Point every run at the same `--pipeline_cache` to avoid rebuilding it.

The pipeline is tested with Nextflow 24.10.

## Inputs

### Reads

Paired-end Illumina FASTQ files, given one of two ways:

- `--fastq_input`: a directory. Files named `*_R1_001`, `*_R1` or `*_1` (and their R2 mates) with a `.fastq.gz`, `.fq.gz`, `.fastq` or `.fq` extension are paired up. The sample ID is the part of the file name before the first underscore. The directory name becomes the run name that prefixes run-level outputs.
- `--samplesheet_input`: a CSV with columns `ID`, `R1` and `R2`, where `R1` and `R2` are paths to the read files. Set `--run_name` to name the run.

### Typing databases

`--blastn_gtype_database` and `--blastn_ptype_database` are FASTA files of norovirus sequences annotated with their capsid type and polymerase type. Headers are split on `|`; the first field is the accession and the second is the type:

```
>M87661|GI.1|Norwalk_Virus
>KF039733|GI.1|CHA9A004
```

Change `--header_delim`, `--header_pos_accno` and `--header_pos_type` if your headers differ. The sequences need to cover the gene being typed. The pipeline aligns each one to the annotated GI.1 Norwalk reference in `assets/` and cuts out VP1 (G-type database) or RdRp (P-type database) before building the BLAST database.

`scripts/entrez_fetch.py` builds a database from a CSV of accessions and types (columns such as `accno,genotype,strain`). It downloads each sequence from NCBI and writes a FASTA whose headers join the CSV fields with `|`. `scripts/efetch_types.py` takes a FASTA of accessions, reads the genotype and P-type annotations from each GenBank record, and writes a FASTA with headers of the form `accession|genotype_ptype|global`, suitable for `--blastn_global_database`. Both scripts read your NCBI contact address from the `NCBI_EMAIL` environment variable and use `NCBI_API_KEY` if it is set.

### Human reference

`--human_reference_fasta` is a human genome FASTA used for host depletion. Reads are mapped to the human genome and every typing reference at once. Reads whose primary alignment is to the human genome are removed; reads that map to a typing reference, or to nothing, are kept.

## Workflows

**Composite** (always runs). VP1 and RdRp are typed separately against their own databases. The best reference for each gene is combined into a two-sequence reference, and reads are mapped competitively. The two references are then aligned to each other and merged into one that takes each aligned position from whichever has more reads there. Where one reference has an insertion, the whole insertion is kept or dropped depending on which reference is deeper around it. Positions without reads take the G-type base. The reads are mapped again to the merged reference. Variants called by both FreeBayes and bcftools are applied to that reference, and positions with depth below `--consensus_min_depth` are masked with N.

**Global** (runs when `--blastn_global_database` is given). Contigs are searched against one database of full-length genomes, and the single best hit is used for mapping, variant calling and consensus in the same way. Results go in a `global/` directory next to the composite results.

## Parameters

| Parameter | Default | Description |
|---|---|---|
| `--fastq_input` | | Directory of paired FASTQ files |
| `--samplesheet_input` | | CSV with `ID`, `R1`, `R2` columns, instead of `--fastq_input` |
| `--human_reference_fasta` | required | Human genome FASTA for host depletion |
| `--blastn_gtype_database` | required | Capsid-typed norovirus FASTA |
| `--blastn_ptype_database` | required | Polymerase-typed norovirus FASTA |
| `--blastn_global_database` | | Full-length typed FASTA; turns on the global workflow |
| `--kraken2_database` | | Kraken2 database directory; turns on read classification |
| `--outdir` | `results` | Output directory |
| `--run_name` | input directory name | Prefix for run-level outputs |
| `--pipeline_cache` | `./noro-typing-nf-cache` | Where built databases and indexes are stored and reused |
| `--cache` | | Conda environment cache directory |
| `--primers` | `assets/primers.fa` | Amplification primers. Cutadapt trims every copy from both reads in both orientations and drops pairs with a read under 50 nt |
| `--blast_metrics_composite` | `bitscore,pident,prop_covered` | Metrics combined to rank BLAST hits; may include `bsr` |
| `--blast_metrics_global` | `bitscore,pident,prop_covered` | Same, for the global search; `bsr` is not allowed |
| `--blast_top_hits` | `3` | Best hits kept per gene per sample, one per contig; above 1 also writes `typing_report_top<N>.tsv` |
| `--assemble` | `false` | Map to the sample's own best contig instead of the best database sequence |
| `--consensus_min_depth` | `10` | Positions below this depth are N in the consensus |

FreeBayes and bcftools settings are in `conf/vcf.config`.

### Ranking BLAST hits

Each contig is searched against the database and every hit is scored on the chosen metrics: bitscore, percent identity (`pident`), the proportion of the reference covered (`prop_covered`) and, optionally, the blast score ratio (`bsr`, the hit's raw score divided by the reference's score against itself). Each metric is min-max scaled across the sample's hits and the scaled values are summed. The highest sum wins, so a long alignment to a divergent reference and a short alignment to an identical one both lose to a hit that does well on every metric.

## Outputs

```
results/
├── <run_name>_multiqc_report.html
├── typing_report.tsv                  one row per sample: G-type, P-type, scores, consensus QC
├── typing_report_top<N>.tsv           up to N calls per sample, pipe-delimited, best first; only when --blast_top_hits > 1
├── composite_gtypes_collect.tsv       up to N best VP1 hits for every sample, one per contig
├── composite_ptypes_collect.tsv       up to N best RdRp hits for every sample, one per contig
├── global_types_collect.tsv           global workflow only
├── qc/
│   ├── composite_qc_all.csv           consensus QC for every sample
│   ├── quast_report.tsv, quast_report.pdf
│   └── fastqc_html/
├── <run_name>_noro-typing-nf_nextflow_{report,timeline}.html, ..._trace.txt
└── <sample>/
    ├── <sample>_contigs.fa
    ├── <sample>_fastp.csv, <sample>.fastp.html
    ├── <sample>_dehost_metrics.txt
    ├── <sample>_kraken.report         when --kraken2_database is given
    ├── <sample>_<timestamp>_provenance.yml
    ├── composite/
    │   ├── <sample>_composite_consensus.fasta
    │   ├── <sample>_composite_merged_ref.fasta, <sample>_merged.bam
    │   ├── <sample>_composite_gtype_blastn_filter.tsv, ..._ptype_blastn_filter.tsv
    │   ├── <sample>.qc.csv
    │   ├── <sample>_composite_low_coverage.bed
    │   ├── <sample>_composite_coverage.pdf, <sample>_composite_qmap.pdf
    │   ├── <sample>_composite.common.vcf.gz
    │   ├── vcf/                       FreeBayes and bcftools calls
    │   └── pileups/                   per-position base counts and ambiguous positions
    └── global/                        global workflow only; same files apart from the merged reference
```

A consensus passes QC (`qc_pass` in the QC table) when fewer than 50% of its bases are N and more than 80% of reference positions have depth of at least `--consensus_min_depth`. A BAM with no mapped reads gets a QC row with zero depth and coverage, and no Qualimap report.

### Provenance

Each sample's `_provenance.yml` records the pipeline name, version and Nextflow session, the SHA-256 of each input FASTQ, and the name and version of every tool that processed the sample, with the parameters that matter for the result.

## Tests

The tests cover hit ranking, the depth-based reference merge, gene extraction, the typing report merge, the pileup table, and variant calling on a reference that differs from the sample:

```bash
python -m pytest tests/
```

They need pandas, biopython, pysam and pyyaml, all in `environments/environment.yml`. The variant calling test also needs Nextflow on `PATH` and is skipped without it. `python -m unittest discover -s tests` also works.

## Citation

Manuscript in preparation. Until then, cite this repository.

## License

MIT. See [LICENSE](LICENSE).
