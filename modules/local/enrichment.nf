process enrichment {
  label 'process_medium'

  container params.containers.samtools

  tag { "Sample - $sampleId" }

  publishDir { "${workflow.projectDir}/${params.outputFolder}/peaks/${sampleId}" }, mode : 'copy'

  input:
  tuple val(sampleId),val(enrichment_mark),val(control),val(read_method),path(sampleBam),val(_unused1)
  each path (chEnrichmentFilesFolder)
  each path (chEnrichmentScript)


  output:
  path("*.csv")

  script:
  strCSV = sampleId + '_enrichment_states.csv'

  """
  sh $chEnrichmentScript $sampleBam $params.enrichment_states_ref $sampleId >> $strCSV
  """
}
