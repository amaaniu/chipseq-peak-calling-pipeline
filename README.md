# ChIP-seq peak-calling pipeline

A reproducible Snakemake pipeline for ChIP-seq peak calling: raw paired-end
reads in, QC'd and annotated peaks out, with a replicate reproducibility
check and a one-page summary figure.

Built as a general-purpose ChIP-seq pipeline (not tied to one factor or
species) and demonstrated end-to-end on a small public yeast dataset so
the whole thing runs in minutes and every result in this README is real,
not illustrative. The "swap in a different dataset" section below shows
how to point it at a human histone ChIP-seq dataset instead.

## Why this project

Built to fill a specific gap: my [MSc dissertation](https://github.com/amaaniu/BIO702P-Research-Project)
covered long-read scRNA-seq, and an earlier project covered NGS variant
calling with Snakemake/GATK — but neither touched ChIP-seq or peak calling,
which show up constantly in bioinformatics job specs for roles working on
epigenomics and multi-omic data integration. This project is the missing
piece: same pipeline-engineering approach (Snakemake, conda, reproducible
config), applied to a different data type.

## Pipeline overview

```
FASTQ (paired-end)
    │
    ├─▶ FastQC                              (raw read QC)
    │
    ▼
Bowtie2 alignment ──▶ sort/index
    │
    ▼
Filter (properly paired, MAPQ ≥ 20) ──▶ mark/remove duplicates
    │
    ├─▶ samtools flagstat                   (alignment + retention QC)
    │
    ▼
MACS3 callpeak  (IP vs matched Input, per replicate)
    │
    ├─▶ bedtools closest ──▶ nearest-gene annotation
    ├─▶ replicate overlap ──▶ reproducibility check
    │
    ▼
Summary table + figure  ──▶  MultiQC report
```

Every step is a Snakemake rule in [`workflow/Snakefile`](workflow/Snakefile);
`snakemake --dag | dot -Tpng > dag.png` renders the exact dependency graph.

## Results (demo dataset)

Public *S. cerevisiae* Spt5 ChIP-seq data (SRR5204807–SRR5204810, IP and
matched Input, 2 biological replicates each, subsampled to 100k read pairs
for a fast demo run), from [`nf-core/test-datasets`](https://github.com/nf-core/test-datasets/tree/chipseq).

| Sample | Reads | Mapping rate | Retained after filter+dedup | Peaks (q<0.05) | Median peak width |
|---|---|---|---|---|---|
| Spt5_IP_rep1 | 200,000 | 96.8% | 88.2% | 620 | 345 bp |
| Spt5_IP_rep2 | 200,000 | 97.8% | 90.1% | 637 | 391 bp |
| Input_rep1 | 200,000 | 94.2% | 82.3% | — | — |
| Input_rep2 | 200,000 | 96.4% | 85.3% | — | — |

**Reproducibility:** 431 of 620 rep1 peaks (69.5%) are recovered in rep2 —
reasonable agreement for a 100k-read subsample; see
[`notebooks/peak_exploration.ipynb`](notebooks/peak_exploration.ipynb) for
the full breakdown and a note on why IDR is the proper tool for this at
full sequencing depth.

**Peak-to-gene proximity:** 96.3% of rep1 peaks fall within 500 bp of a
gene — consistent with Spt5's known role as a transcription elongation
factor that travels with RNA Pol II through gene bodies, and a useful
sanity check that the peak calls are landing somewhere biologically
sensible rather than being noise.

![Peak summary](results/summary/peak_summary.png)

Full detail, including the width-distribution and distance-to-gene plots,
is in the notebook. The complete MultiQC report (FastQC + alignment +
peak-calling stats in one page) is generated at
`results/qc/multiqc_report.html` — open it locally after running the
pipeline (GitHub doesn't render HTML files inline).

## Repository structure

```
├── config/
│   ├── config.yaml          # all paths, thresholds, MACS3 params
│   └── samples.tsv          # sample sheet: name, condition, replicate, matched control
├── data/
│   ├── raw/                 # input FASTQs (not committed — see below)
│   └── reference/           # genome FASTA + GTF/BED
├── workflow/
│   ├── Snakefile            # all pipeline rules
│   ├── envs/environment.yml # conda environment
│   └── scripts/             # Python analysis scripts called by the pipeline
├── notebooks/
│   └── peak_exploration.ipynb
├── results/                 # pipeline output (see below)
└── logs/                    # per-rule logs
```

Raw FASTQs are not committed (they're public and easy to re-fetch — see
below); `results/align/*.bam` are also excluded via `.gitignore` since
they're regenerable and this keeps the repo small. Peak calls, the
summary table/figure, and the MultiQC report are small enough to commit
and are included so the results are visible without re-running anything.

## Running it

```bash
git clone https://github.com/amaaniu/chipseq-peak-calling-pipeline.git
cd chipseq-peak-calling-pipeline

conda env create -f workflow/envs/environment.yml
conda activate chipseq-pipeline

# fetch the demo FASTQs (see "Getting the data" below), then:
snakemake -s workflow/Snakefile -n -p        # dry run — check the DAG
snakemake -s workflow/Snakefile --cores 4 -p # full run, ~2–3 minutes
```

Outputs land in `results/`; open `results/qc/multiqc_report.html` for the
combined QC report.

### Getting the data

```bash
git clone --depth 1 --branch chipseq https://github.com/nf-core/test-datasets.git tmp-testdata
mkdir -p data/raw data/reference
mv tmp-testdata/testdata/*.fastq.gz data/raw/
mv tmp-testdata/reference/genome.fa tmp-testdata/reference/genes.gtf tmp-testdata/reference/genes.bed data/reference/
rm -rf tmp-testdata
# then rename files to match config/samples.tsv, e.g.:
#   SRR5204807_..._R1.fastq.gz -> Spt5_IP_rep1_R1.fastq.gz
```

## Swapping in a different dataset

Nothing in `workflow/Snakefile` is hard-coded to yeast or to Spt5 — every
sample name, path, and parameter is read from `config/config.yaml` and
`config/samples.tsv`. To run this on a real histone ChIP-seq dataset
instead (this is the version relevant to tissue/epigenomics work):

1. Download IP + Input FASTQs for your mark of interest, e.g. H3K27me3 in
   human ESCs vs NPCs from ENCODE (search [encodeproject.org](https://www.encodeproject.org)
   for the assay and cell type; each experiment page lists FASTQ download
   links and matched control accessions).
2. Get a human reference: `GRCh38` FASTA + GENCODE GTF.
3. Update `config/samples.tsv` with the new sample names/conditions/controls.
4. In `config/config.yaml`, point `reference.fasta`/`reference.gtf` at the
   human files, and set `effective_genome_size: "hs"` (MACS3's built-in
   human genome size shorthand).
5. `snakemake --cores 8 -p` — same pipeline, same rules, different data.

The one deliberate simplification worth knowing about before doing this:
`bowtie2` is fine for a 12 Mb yeast genome but `bwa-mem` is the more usual
choice for a 3 Gb human genome; swapping the `align` rule's aligner is the
main change I'd make first.

## Known limitations

- **Read depth.** 100k read pairs per sample is enough to demonstrate a
  working pipeline in minutes, well below the 20–40M typically used for
  a real ChIP-seq experiment — peak numbers here should be read as
  illustrative.
- **Reproducibility metric.** A simple peak-overlap fraction is used
  rather than IDR (Irreproducible Discovery Rate), which is the standard
  in the field for ranking peaks by consistency across replicates rather
  than just counting overlaps. Noted as a next step in the notebook.
- **No signal tracks.** The pipeline produces peak calls but not
  normalised bigWig coverage tracks for visual inspection in IGV;
  `deeptools bamCoverage` would be the natural addition.

## Tools

Snakemake · Bowtie2 · samtools · MACS3 · bedtools · FastQC · MultiQC ·
pandas · matplotlib/seaborn

## License

MIT — see [LICENSE](LICENSE).
