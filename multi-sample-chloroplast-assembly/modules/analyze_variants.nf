process ANALYZE_VARIANTS {

    tag "${reference}"

    publishDir "${params.outdir}/${params.run_id}/hasil_variasi",
        mode: 'copy'

    input:
    tuple path(alignment),
          val(reference),
          path(python_script)

    output:
    path "hasil_variasi/detail_variasi.tsv", emit: detail_tsv
    path "hasil_variasi/ringkasan_variasi.tsv", emit: summary_tsv
    path "hasil_variasi/detail_variasi.csv", emit: detail_csv
    path "hasil_variasi/ringkasan_variasi.csv", emit: summary_csv
    path "hasil_variasi/alignment.txt", emit: marked_alignment
    path "hasil_variasi/info_alignment.txt", emit: alignment_info

    script:
    """
    set -euo pipefail

    python3 "${python_script}" \
        --alignment "${alignment}" \
        --reference "${reference}" \
        --outdir "hasil_variasi"
    """
}

