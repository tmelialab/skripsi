process PREPROCESSING {
    tag "${sample}"

    input:
    tuple val(sample), path(r1), path(r2), val(run_id), val(run_dir)

    output:
    tuple val(sample), path("${sample}_R1_trimmed.fastq.gz"), path("${sample}_R2_trimmed.fastq.gz"), val(run_id), val(run_dir), emit: trimmed_reads

    script:
    """
    set -euo pipefail

    SAMPLE_DIR="${run_dir}/${sample}"
    mkdir -p "\${SAMPLE_DIR}/qc_before" "\${SAMPLE_DIR}/trimming" "\${SAMPLE_DIR}/qc_after" "\${SAMPLE_DIR}/logs"

    LOG="\${SAMPLE_DIR}/logs/preprocessing.log"
    exec > >(tee -a "\${LOG}") 2>&1

    echo "========================================"
    echo "PREPROCESSING SAMPLE: ${sample}"
    echo "Run ID       : ${run_id}"
    echo "R1           : ${r1.getName()}"
    echo "R2           : ${r2.getName()}"
    echo "SLURM Job ID : \${SLURM_JOB_ID:-N/A}"
    echo "Node         : \$(hostname)"
    echo "Mulai        : \$(date)"
    echo "========================================"

    echo "[1/3] QC BEFORE TRIMMING"
    module load jdk/21.0.3
    export PATH="/usr/bin:/bin:/mgpfs/apps/bioinformatics/apps/fastqc/0.12.1:\$PATH"

    fastqc \
        "${r1.getName()}" \
        "${r2.getName()}" \
        --threads "\${SLURM_CPUS_PER_TASK:-8}" \
        --outdir "\${SAMPLE_DIR}/qc_before"

    echo "[2/3] TRIMMING"
    module load bioinformatics/fastp/0.23.4
    export PATH="/usr/bin:/bin:\$PATH"

    fastp \
        --in1 "${r1.getName()}" \
        --in2 "${r2.getName()}" \
        --out1 "${sample}_R1_trimmed.fastq.gz" \
        --out2 "${sample}_R2_trimmed.fastq.gz" \
        --detect_adapter_for_pe \
        --thread "\${SLURM_CPUS_PER_TASK:-8}" \
        --html "\${SAMPLE_DIR}/trimming/${sample}_fastp.html" \
        --json "\${SAMPLE_DIR}/trimming/${sample}_fastp.json"

    cp "${sample}_R1_trimmed.fastq.gz" "\${SAMPLE_DIR}/trimming/"
    cp "${sample}_R2_trimmed.fastq.gz" "\${SAMPLE_DIR}/trimming/"

    echo "[3/3] QC AFTER TRIMMING"
    module load jdk/21.0.3
    export PATH="/usr/bin:/bin:/mgpfs/apps/bioinformatics/apps/fastqc/0.12.1:\$PATH"

    fastqc \
        "${sample}_R1_trimmed.fastq.gz" \
        "${sample}_R2_trimmed.fastq.gz" \
        --threads "\${SLURM_CPUS_PER_TASK:-8}" \
        --outdir "\${SAMPLE_DIR}/qc_after"

    echo "PREPROCESSING SAMPLE ${sample} BERHASIL"
    echo "Selesai      : \$(date)"
    """
}
