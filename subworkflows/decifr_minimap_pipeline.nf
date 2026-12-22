// DeCIFR adapter of the workflow in pinned wf-metagenomics v2.14.0.
// Reuses the upstream processes without changing the submodule. The only
// functional addition to the orchestration is the final assignments channel.
include { configure_igv } from '../wf-metagenomics/lib/common'
include { filter_references } from '../wf-metagenomics/modules/local/igv_related'
include { createAbundanceTables; publish; publishReads } from '../wf-metagenomics/modules/local/common'
include { minimap; minimapTaxonomy; extractMinimap2Reads; getAlignmentStats } from '../wf-metagenomics/subworkflows/minimap_pipeline'

workflow decifr_minimap_pipeline {
    take:
        samples
        reference
        ref2taxid
        taxonomy
        taxonomic_rank
        common_minimap2_opts
        output_igv
    main:

        // Run Minimap2
        mm2 = minimap(
                samples,
                reference,
                ref2taxid,
                common_minimap2_opts
        )
        // Add taxonomy
        mm2_taxonomy = minimapTaxonomy(mm2.assignments, taxonomy, taxonomic_rank)
        // add unclassified to meta to use it to filter samples with all unclassified in igv
        samples_classification = mm2.bam.map { meta, bam, bai, stats, unmapped->
            [meta + [n_unclassified: unmapped as Integer], bam, bai, stats]
        }

        // Output unclassified
        if (params.output_unclassified) {
            unclassified_to_extract = samples.join(
                    mm2_taxonomy.unclassified_ids
                ).map { meta, seqs, stats, unclassified_ids ->
                        [meta, seqs, unclassified_ids]
                }
            publishReads(unclassified_to_extract, "unclassified")
        }

        // take samples with classified sequences
        bam_classified = samples_classification.filter { meta, bam, bai, stats ->
            // a sample is unclassified if all reads are unclassified
            (!params.exclude_host && (meta.n_seqs > meta.n_unclassified)) || (params.exclude_host && (meta.n_seqs_passed_host_depletion > meta.n_unclassified))
        }

        lineages = mm2_taxonomy.lineage_json
        // Add some statistics related to the mapping
        if (params.minimap2_by_reference) {
            alignment_reports = getAlignmentStats(bam_classified, ref2taxid, taxonomy) | collect
        } else {
            alignment_reports = Channel.empty()
        }
        abundance_tables = createAbundanceTables(
            lineages.flatMap { meta, lineages_json -> lineages_json }.collect(),
            taxonomic_rank)

        if (output_igv) {
            // filter references
            bamstats_flagstat = bam_classified
            | map { meta, bam, bai, stats -> file(stats.resolve("*.bamstats.flagstat.tsv")) }
            | collect

            filtered_refs = filter_references(
                reference,
                bamstats_flagstat
            )
            // create IGV config file: use absolute paths in the igv.JSON
            // write files in file-names.txt

            igv_files = filtered_refs
                | map { list -> list.collect { "igv_reference/${it.Name}" }}
                | concat (
                    bam_classified
                    | flatMap {
                        meta, bam, bai, stats -> [
                            "bams/${meta.alias}.reference.bam",
                            "bams/${meta.alias}.reference.bam.bai",
                        ]
                    }
                    | collect
                )
                | flatten
                | collectFile(name: "file-names.txt", newLine: true, sort: false)
            boolean keep_track_order = false
            igv_conf = configure_igv(
                igv_files,
                Channel.of(null), // igv locus
                [displayMode: "SQUISHED", colorBy: "strand"], // bam extra opts
                Channel.of(null), // vcf extra opts
                keep_track_order
                )
        }

        // Extract (or exclude) reads belonging (or not) to the chosen taxids.
        if (params.minimap2filter) {
            mm2_filt = extractMinimap2Reads(
                mm2.bam,
                ref2taxid,
                taxonomy
            )
        }

    emit:
        classified_assignments = mm2.assignments
        abundance_table = abundance_tables.abundance_tsv
        lineages = lineages.flatMap { meta, lineages_json -> lineages_json }.collect()
        alignment_reports = alignment_reports
        metadata_after_taxonomy = samples_classification.map {meta, _bam, _bai, _stats -> [meta.alias, meta]}
}
