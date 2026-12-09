process igv_reports {
    label 'high_cpu_high_mem'
    container params.containers.igv_reports
    tag "All Samples"

    publishDir { "$path_sample_multiqc" }, mode : 'copy'

    input:
    path (bedgraphs)
    path (house_keeping_genes)
    path (genomeFile)
    path (genomeIndexFiles)
    tuple val(_unused1), val(_unused2),val(path_analysis),val(_unused3), val(_unused4)

    output:
    path ("igv_housekeeping_genes_report.html")

    script:
    path_sample_multiqc =  path_analysis + "/reports/multiqc/"
    htmlFile = "igv_housekeeping_genes_report.html"

    """
    create_report $house_keeping_genes --fasta $genomeFile --tracks $bedgraphs --output $htmlFile --flanking 100
    """
}

process igv_filter_bedgraph {
    label 'low_cpu_low_mem'
    container params.containers.bedtools
    tag { "Sample - $sampleId" }

    input:
    tuple val(sampleId), val(enrichment_mark), val(control), val(read_method), path(bedgraph), val(versions)
    each path (house_keeping_genes)
    each path (chrom_sizes)

    output:
    tuple val(sampleId), val(enrichment_mark), val(control), val(read_method), path("filtered/*.bedgraph"), val(versions)

    script:
    """
    # create_report 1.12.0 defaults to 1000 total flanking bases (500 per side).
    bedtools slop -i "$house_keeping_genes" -g "$chrom_sizes" -b 500 > report_windows.bed
    mkdir -p filtered
    # Keep complete records once, preserving coverage and the original track basename.
    bedtools intersect -a "$bedgraph" -b report_windows.bed -u > "filtered/${bedgraph.name}"
    """
}

process igv_sample_reports {
    label 'process_low'
    container params.containers.igv_reports
    tag { "Sample - $sampleId" }

    publishDir "${workflow.projectDir}/${params.outputFolder}/reports/multiqc/", mode : 'copy'

    input:
    tuple val(sampleId), val(enrichment_mark), val(control), val(read_method), path(bedgraph), val(_unused5)
    each path (house_keeping_genes)
    each path (genomeFile)
    each path (genomeIndexFiles)

    output:
    path ("*.html")

    script:
    htmlFile = sampleId + "_igv_housekeeping_genes_report.html"

    """
    create_report $house_keeping_genes --fasta $genomeFile --tracks $bedgraph --output $htmlFile 
    """
}

process igv_consolidate_report {
    label 'process_low'
    container params.containers.ubuntu
    tag "All Samples"

    //publishDir "${workflow.projectDir}/${params.outputFolder}/reports/multiqc/BAM_SIGNAL_PROCESSING/", mode : 'copy'

    input:
    path (samples_report)
    path (house_keeping_header)

    output:
    path ("*.html")

    script:
    htmlFile = "igv_housekeeping_genes_mqc.html"

    """
    # Define the output HTML file
    cat $house_keeping_header > $htmlFile

    # Append HTML links for matching files to the consolidated HTML file
    for file in *_igv_housekeeping_genes_report.html; do
        # Extract the string before '_igv_housekeeping_genes_report.html'
        link_text=\$(basename "\$file" "_igv_housekeeping_genes_report.html")
        echo "<a href='\${file}' target='_blank' class='btn btn-primary'>\${link_text}</a>" >> $htmlFile
    done
    """
}

process igv_session {
    label 'med_cpu_med_mem'
    container params.containers.python
    tag "All Samples"

    publishDir "${workflow.projectDir}/${params.outputFolder}/reports/igv_session/", mode : 'copy'

    input:
    path (bw)
    path (chIGVFilestoSessions)
    path (chEnrichmentColors)
    tuple val(genome), val(_unused6), val(_unused7), val(_unused8), val(_unused9),val(_unused10)
    path (house_keeping_genes)

    output:
    tuple path ("*.xml"),path (bw)

    script:
    fileOut = "IGV_Session.xml"

    """
    python $chIGVFilestoSessions $fileOut $house_keeping_genes $genome
    """

}
