// DeCIFR classified FASTQ export, using final classifier assignments.
process exportClassifiedReads {
    label "wfmetagenomics"
    tag "$sample_id"
    cpus 1
    memory 4.GB

    publishDir "${params.out_dir}/classified", mode: 'copy',
        pattern: "*.classified.fq.gz"
    publishDir "${params.out_dir}/classified_reports", mode: 'copy',
        pattern: "*.classified.summary.tsv"

    input:
        tuple val(sample_id), path("reads.fq.gz"), path("assignments.tsv")
        path "export_classified.py"

    output:
        path "*.classified.fq.gz", emit: fastq
        path "*.classified.summary.tsv", emit: summary

    script:
        // Keep aliases safe in generated filenames and shell arguments.
        if (!(sample_id ==~ /[A-Za-z0-9_.-]+/) || (sample_id in ['.','..'])) {
            throw new IllegalArgumentException("Unsafe sample alias for classified export: ${sample_id}")
        }
    """
    python export_classified.py --reads reads.fq.gz \
        --assignments assignments.tsv \
        --sample "${sample_id}" \
        --output "${sample_id}.classified.fq.gz" \
        --summary "${sample_id}.classified.summary.tsv"
    """
}

process summarizeClassifiedReads {
    label "wfmetagenomics"
    cpus 1
    memory 1.GB

    publishDir "${params.out_dir}/classified_reports", mode: 'copy'

    input:
        path "reports/*"

    output:
        path "classified_summary.tsv"

    """
    printf 'sample\tscreened_reads\tclassified_reads\tunclassified_reads\tc_flag_zero_taxid\texported_reads\tmissing_ids\n' > classified_summary.tsv
    for report in reports/*.classified.summary.tsv; do
        tail -n +2 "\$report"
    done | LC_ALL=C sort >> classified_summary.tsv
    """
}
