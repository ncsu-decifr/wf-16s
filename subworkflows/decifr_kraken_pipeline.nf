// DeCIFR adapter of the workflow in pinned wf-metagenomics v2.14.0.
// Only the final assignments channel is added to the upstream orchestration.
include { createAbundanceTables; publish } from '../wf-metagenomics/modules/local/common'
include { run_kraken2; run_bracken; output_kraken2_read_assignments } from '../wf-metagenomics/subworkflows/kraken_pipeline'

workflow decifr_kraken_pipeline {
    take:
        samples
        taxonomy
        database
        bracken_length
        taxonomic_rank

    main:
        // Run Kraken2
        // Find out size of the db. Cannot be done within the process
        database_main_file_size = database.resolve('hash.k2d').size()
        kraken2_reports = run_kraken2(samples, database, database_main_file_size)
        // Run bracken
        bracken_reports = run_bracken(kraken2_reports.kraken2_reports, database, taxonomy, bracken_length, taxonomic_rank)
        lineages = bracken_reports.bracken_json
        // Update meta with unclassified
        samples_classification = lineages.map { meta, lineages_json, n_unclassified->
            [meta + [n_unclassified: n_unclassified as Integer], lineages_json]
        }

        // Abundance table
        abundance_tables = createAbundanceTables(
            lineages.flatMap { meta, lineages_json, n_unclassified -> lineages_json }.collect(),
            taxonomic_rank)

        // output kraken read assignments + taxonomy info
        if (params.include_read_assignments) {
            kraken2_assignments = output_kraken2_read_assignments(
                kraken2_reports.kraken2_reports.map{
                    id, report, assignments -> tuple(id, assignments)
                }.groupTuple(), taxonomy)
        }


    emit:
        classified_assignments = kraken2_reports.kraken2_reports.map { meta, report, assignments -> tuple(meta, assignments) }
        abundance_table = abundance_tables.abundance_tsv
        lineages = lineages.flatMap { meta, lineages_json, n_unclassified -> lineages_json }.collect()
        metadata_after_taxonomy = samples_classification.map {meta, _lineages -> [meta.alias, meta]}
}
