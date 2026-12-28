# Standalone PSAS analysis

Run `psas.nf` once phased VCFs are available. It reads existing final BAMs, the
VCFs and mark-specific BEDs. It writes its own results and leaves SNAPIE's
`QualityMetrics.csv` unchanged. Routine runs of `main.nf` do not load PSAS.

## Samplesheet

Use a CSV with one row per library. Paths may be absolute or relative to the
CSV directory. The same phased VCF can serve multiple libraries from the same
specimen.

```csv
sampleId,enrichment_mark,bam,vcf
BC001K4,H3K4me3,/data/BC001K4.bam,/vcfs/BC001.vcf.gz
BC001K9,H3K9me3,/data/BC001K9.bam,/vcfs/BC001.vcf.gz
```

- Give each library a unique `sampleId` starting with a letter, digit or
  underscore.
- Use the final processed BAM, typically under `<outputFolder>/align/<sampleId>/`.
  PSAS pairs each BAM with the VCF on the same row. Verify pairings when preparing the CSV.
- Supply a position-sorted, phased, diploid single-sample VCF (.vcf or .vcf.gz)
  with GT first in FORMAT. No BAM or VCF index is required.
  If multiple phased heterozygous SNPs at the same position exist,
  PSAS calculation stops and reports the chromosome and position. Resolve those records
  before rerunning.
- VCF genotype
  and imputation quality filters apply when available.
- The mark must match a directory under `ref_files/enrichment_states/` exactly.
  PSAS reads `<mark>/on.target.filt.bed`. To use another reference root, pass
  `--enrichment_states_ref /path/to/root` with the same directory structure.
  The BAM, BED and VCF must use the same genome assembly.

## Run

Use a separate launch directory to keep Nextflow history, work files and
`-resume` independent of routine SNAPIE runs. For example, from the repository
root with Docker enabled locally, place the CSV in the launch directory and run

```bash
snapie="$PWD"
mkdir -p psas_run
cd psas_run
nextflow run "$snapie/psas.nf" -profile docker_light_macos \
    --psas_samplesheet psas_samplesheet.csv \
    --psas_outdir psas_results
```

For Slurm with Singularity, use `-profile singularity_GPU_BOX` or the
appropriate SNAPIE profile for your cluster. The default image is
`davidjin9294/psas:2.0`. Use `--psas_container` to specify a compatible
tag or a local SIF with Singularity. The image supplies the C++ executable
`count_psas_windows` for scoring and Python 3 for merging. Local runs without
a container need both commands on PATH.

The scorer reads plain, gzip and BGZF VCFs directly with HTSlib. Scoring is single-threaded
per library. The `process_low` label on `singularity_GPU_BOX` requests 2 CPUs,
8 GB of memory and 4 hours per library.

## Results

- `psas_results/individual/<sampleId>.psas.tsv` contains one library's score,
  status and QC fields.
- `psas_results/PSAS_results.tsv` contains one row per library in filename
  order with `sampleId`, `enrichment_mark`, `psas_attenuation`,
  `eligible_comparisons` and `psas_status`.
- `psas_results/PSAS_QC.tsv` contains the same library IDs and marks with
  phase handling, quality rules and SNP counts.

The samplesheet supplies the library ID and mark. When running
`count_psas_windows` directly, use the named arguments `--bam`, `--vcf`,
`--bed`, `--sample-id` and `--mark` to produce the individual score TSV.

Keep blank scores distinct from zero. Check `psas_status` for insufficient
eligible comparisons, nonpositive background or no passing phased SNPs.
The workflow preserves the supplied continuous score and applies no classification.

## Synthetic tests

The tests use Python 3.10+ and pysam for fixtures and reference scores.
The Nextflow integration test uses Singularity or Docker when available,
falling back to a local `count_psas_windows`. Run from the repository root

```bash
PYTHONPATH="$PWD/auxiliar_programs" python3 -B -m unittest discover -s tests/psas -v
```
