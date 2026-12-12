process RECONSTRUCT_SAMPLE {
    tag "${sample}"

    input:
    tuple val(sample), path(r1_trimmed), path(r2_trimmed), val(run_id), val(run_dir)

    output:
    tuple val(sample), path("${sample}_plastome.fasta"), emit: assembly_fasta
    path "output_marker.txt", emit: done

    script:
    """
    set -euo pipefail

    SAMPLE_DIR="${run_dir}/${sample}"
    mkdir -p "\${SAMPLE_DIR}/assembly" "\${SAMPLE_DIR}/quast" "\${SAMPLE_DIR}/logs"
    LOG="\${SAMPLE_DIR}/logs/reconstruct.log"
    exec > >(tee -a "\${LOG}") 2>&1
    START_TIME=\$(date +%s)

    echo "========================================"
    echo "REKONSTRUKSI SAMPLE: ${sample}"
    echo "Run ID       : ${run_id}"
    echo "R1 trimmed   : ${r1_trimmed.getName()}"
    echo "R2 trimmed   : ${r2_trimmed.getName()}"
    echo "SLURM Job ID : \${SLURM_JOB_ID:-N/A}"
    echo "Node         : \$(hostname)"
    echo "CPU          : \${SLURM_CPUS_PER_TASK:-8}"
    echo "Memory Req   : 24 GB"
    echo "Mulai        : \$(date)"
    echo "========================================"


    echo "[2/3] GETORGANELLE"
    source /mgpfs/apps/earth/apps/miniconda3/25.9.1-3/etc/profile.d/conda.sh
    conda activate getorganelle
    module load bioinformatics/blast/2.15.0+
    export PATH="/usr/bin:/bin:\$PATH"
    GO_DIR="getorganelle_output"
    rm -rf "\${GO_DIR}"

    get_organelle_from_reads.py \\
        -1 "${r1_trimmed.getName()}" \\
        -2 "${r2_trimmed.getName()}" \\
        -o "\${GO_DIR}" \\
        -F embplant_pt \\
        -R 15 \\
        -k 21,45,65,85,105 \\
        -t "\${SLURM_CPUS_PER_TASK:-8}"

    PATH1=\$(find "\${GO_DIR}" -type f -name '*.path_sequence.fasta' | grep 'graph1.1' | head -n 1 || true)
    PATH2=\$(find "\${GO_DIR}" -type f -name '*.path_sequence.fasta' | grep 'graph1.2' | head -n 1 || true)
    if [ -z "\${PATH1}" ]; then
        echo "ERROR: Hasil assembly GetOrganelle tidak ditemukan untuk ${sample}"
        find "\${GO_DIR}" -maxdepth 3 -type f -print || true
        exit 1
    fi

    cp "\${PATH1}" "\${SAMPLE_DIR}/assembly/${sample}_plastome.fasta"
    if [ -n "\${PATH2}" ]; then
        cp "\${PATH2}" "\${SAMPLE_DIR}/assembly/${sample}_plastome_path2.fasta"
    fi
    cp -r "\${GO_DIR}" "\${SAMPLE_DIR}/assembly/"

    echo "[3/3] QUAST"
    module load bioinformatics/quast/5.2.0
    export PATH="/usr/bin:/bin:\$PATH"
    quast.py "\${SAMPLE_DIR}/assembly/${sample}_plastome.fasta" -o "\${SAMPLE_DIR}/quast"
    cp "\${SAMPLE_DIR}/assembly/${sample}_plastome.fasta" "${sample}_plastome.fasta"

    END_TIME=\$(date +%s)
    ELAPSED=\$((END_TIME - START_TIME))
    HOURS=\$((ELAPSED / 3600))
    MINUTES=\$(((ELAPSED % 3600) / 60))
    SECONDS=\$((ELAPSED % 60))
    {
        echo "Sample       : ${sample}"
        echo "Run ID       : ${run_id}"
        echo "SLURM Job ID : \${SLURM_JOB_ID:-N/A}"
        echo "Node         : \$(hostname)"
        echo "CPU Request  : \${SLURM_CPUS_PER_TASK:-8}"
        echo "Memory Req   : 24 GB"
        echo "Duration     : \${HOURS}h \${MINUTES}m \${SECONDS}s"
        echo "Finished     : \$(date)"
        echo "SLURM RESOURCE USAGE:"
        sacct -j "\${SLURM_JOB_ID:-}" --format=JobID,State,Elapsed,AllocCPUS,MaxRSS,ReqMem,ExitCode --units=M || true
    } > "\${SAMPLE_DIR}/logs/resource_usage.txt"
    echo "SUCCESS" > "\${SAMPLE_DIR}/logs/status.txt"
    echo "SAMPLE ${sample} BERHASIL"
    touch output_marker.txt
    """
}

