process FILTERING_AND_ALIGNMENT {

    tag "${comparison_name}"

    publishDir "${params.outdir}/${params.run_id}/alignment_result",
        mode: 'copy'

    input:
    tuple path(assembly_files),
          path(paf_files),
          val(selected_samples),
          val(reference_name),
          val(comparison_name)

    output:
    path "multisample_sequences.fasta", emit: sequences
    path "alignment.aln", emit: alignment
    path "contig_filter_report.tsv", emit: filter_report
    path "sample_assembly_report.tsv", emit: assembly_report
    path "ssc_detection_report.tsv", emit: ssc_report

    script:

    def assemblyArgs = assembly_files.collect {
        "\"${it}\""
    }.join(' ')

    def pafArgs = paf_files.collect {
        "\"${it}\""
    }.join(' ')

    def sampleArgs = selected_samples.collect {
        "\"${it}\""
    }.join(' ')

    """
    set -euo pipefail

    module load bioinformatics/minimap2
    module load bioinformatics/blast/2.15.0+
    module load bioinformatics/mafft/7.525

    python3 "${projectDir}/scripts/filtering_alignment.py" \\
        "${params.min_align_length}" \\
        "${params.min_query_coverage}" \\
        "${params.max_divergence}" \\
        "${params.min_mapq}" \\
        "${params.min_ir_length}" \\
        "${params.min_ir_identity}" \\
        "${reference_name}" \\
        ${sampleArgs} \\
        -- \\
        ${assemblyArgs} \\
        ${pafArgs}

    echo "Menjalankan MAFFT..."

    mafft \
        --auto \
        --thread ${task.cpus} \
        --clustalout \
        multisample_sequences.fasta \
        > alignment.aln

    echo "FILTERING_AND_ALIGNMENT selesai."
    """
}

