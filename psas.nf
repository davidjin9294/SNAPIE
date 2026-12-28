#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

// This entry point is independent of the routine SNAPIE analysis.
params.psas_samplesheet = null
params.psas_outdir = 'psas_results'
params.psas_container = 'davidjin9294/psas:2.0'

process psas_calculate {
    tag "${sampleId} (${mark})"
    label 'process_low'
    container params.psas_container
    publishDir "${params.psas_outdir}/individual", mode: 'copy'

    input:
    tuple val(sampleId), val(mark), path('reads.bam'), path('variants.vcf'), path('targets.bed')

    output:
    path "${sampleId}.psas.tsv"

    script:
    def quotedMark = mark.replace("'", "'\"'\"'")
    """
    count_psas_windows --bam reads.bam --vcf variants.vcf --bed targets.bed \
        --mark='${quotedMark}' --sample-id '${sampleId}' \
        > '${sampleId}.psas.tsv'
    """
}

process psas_merge {
    label 'low_cpu_low_mem'
    container params.psas_container
    publishDir params.psas_outdir, mode: 'copy'

    input:
    path results

    output:
    path 'PSAS_results.tsv'
    path 'PSAS_QC.tsv'

    script:
    """
    python3 - <<'PY'
    import csv
    from pathlib import Path

    identifiers = ["sampleId", "enrichment_mark"]
    metrics = ["psas_attenuation", "eligible_comparisons", "psas_status"]
    with open("PSAS_results.tsv", "w", newline="") as summary, open("PSAS_QC.tsv", "w", newline="") as qc:
        results = csv.DictWriter(summary, identifiers + metrics, dialect="excel-tab", extrasaction="ignore")
        results.writeheader()
        for i, path in enumerate(sorted(Path(".").glob("*.psas.tsv"))):
            with path.open(newline="") as source:
                rows = csv.DictReader(source, dialect="excel-tab")
                if i == 0:
                    fields = [name for name in rows.fieldnames if name not in metrics]
                    diagnostics = csv.DictWriter(qc, fields, dialect="excel-tab", extrasaction="ignore")
                    diagnostics.writeheader()
                for row in rows:
                    results.writerow(row)
                    diagnostics.writerow(row)
    PY
    """
}

workflow {
    if (!params.psas_samplesheet) {
        error 'Provide --psas_samplesheet with sampleId,enrichment_mark,bam,vcf columns'
    }

    sheet = file(params.psas_samplesheet, checkIfExists: true, glob: false)
    libraries = Channel.of(sheet)
        .splitCsv(header: true, strip: true)
        .toList()
        .flatMap { rows ->
            if (!rows) {
                error 'The PSAS samplesheet has no libraries'
            }
            def seen = [] as Set
            rows.collect { row ->
                def id = row.sampleId
                def mark = row.enrichment_mark
                if (!id || !mark || !row.bam || !row.vcf) {
                    error 'Each PSAS row requires sampleId,enrichment_mark,bam,vcf'
                }
                if (!(id ==~ /[A-Za-z0-9_][A-Za-z0-9_.+-]*/) || mark in ['.', '..'] || mark.contains('/')) {
                    error "Invalid PSAS sampleId or enrichment_mark: ${id}, ${mark}"
                }
                if (!seen.add(id)) {
                    error "Duplicate PSAS sampleId: ${id}. Use a unique ID per library."
                }
                def bam = sheet.parent.resolve(row.bam)
                def vcf = sheet.parent.resolve(row.vcf)
                def bed = file("${params.enrichment_states_ref}/${mark}/on.target.filt.bed", glob: false)
                [bam, vcf, bed].each { inputFile ->
                    if (!inputFile.isFile() || !inputFile.size()) {
                        error "Missing or empty input for ${id} (${mark}): ${inputFile}"
                    }
                }
                tuple(id, mark, bam, vcf, bed)
            }
        }

    scores = psas_calculate(libraries)
    psas_merge(scores.collect())
}
