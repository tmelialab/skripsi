process MAPPING {

    tag "${query_sample}_vs_${reference_sample}"

    publishDir "${params.outdir}/${params.run_id}/mapping", mode: 'copy'

    input:
    tuple val(query_sample),
          val(reference_sample),
          path(reference_file),
          path(query_file),
          val(comparison_name)

    output:
    tuple val(query_sample),
          path("${query_sample}.paf"),
          emit: mapping

    script:
    """
    set -euo pipefail

    module load bioinformatics/minimap2

    minimap2 \
        -x asm5 \
        -c \
        --cs=long \
        -t ${task.cpus} \
        "${reference_file}" \
        "${query_file}" \
        > "${query_sample}.paf"
    """
}

