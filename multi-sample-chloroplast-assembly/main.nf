nextflow.enable.dsl=2

include { PREPROCESSING } from './modules/preprocessing'
include { RECONSTRUCT_SAMPLE } from './modules/reconstruct_sample'
include { MAPPING } from './modules/mapping'
include { FILTERING_AND_ALIGNMENT } from './modules/filtering_alignment'
include { ANALYZE_VARIANTS } from './modules/analyze_variants'

params.data = "${projectDir}/data"
params.samples = ""
params.reference = ""
params.outdir = "${projectDir}/results"
params.run_id = ""

workflow {
    if (!params.data) error "Parameter --data wajib diisi."
    if (!params.samples?.trim()) error "Parameter --samples wajib diisi."
    if (!params.reference?.trim()) error "Parameter --reference wajib diisi."
    if (!params.run_id?.trim()) error "Parameter --run_id wajib diisi."

    def selected_samples = params.samples.split(",").collect { it.trim() }.findAll { it }
    if (selected_samples.isEmpty()) error "Daftar sampel kosong."
    if (selected_samples.size() != selected_samples.toSet().size()) error "Daftar sampel mengandung ID duplikat."

    def reference_name = params.reference.trim()
    if (!(reference_name in selected_samples)) error "Sampel referensi harus termasuk dalam daftar sampel."

    def data_dir = file(params.data)
    def run_dir = file(params.outdir).toAbsolutePath().resolve(params.run_id.trim()).toString()

    def reads_ch = Channel.fromList(selected_samples).map { sample ->
        def r1 = file("${data_dir}/${sample}_1.fastq.gz")
        def r2 = file("${data_dir}/${sample}_2.fastq.gz")
        if (!r1.exists()) error "FASTQ R1 tidak ditemukan: ${r1}"
        if (!r2.exists()) error "FASTQ R2 tidak ditemukan: ${r2}"
        tuple(sample, r1, r2, params.run_id.trim(), run_dir)
    }

    PREPROCESSING(reads_ch)
    RECONSTRUCT_SAMPLE(PREPROCESSING.out.trimmed_reads)

    def assembly_list = RECONSTRUCT_SAMPLE.out.assembly_fasta
        .map { sample, fasta -> tuple(sample.toString(), fasta) }
        .collect(flat: false)

    def reference_query = assembly_list.flatMap { assemblies ->
        def reference_entry = assemblies.find { item -> item[0].toString() == reference_name }
        if (reference_entry == null) error "FASTA referensi '${reference_name}' tidak ditemukan. Sampel tersedia: ${assemblies.collect { it[0] }}"
        def reference_file = reference_entry[1]
        def query_entries = assemblies.findAll { item -> item[0].toString() != reference_name }
        if (query_entries.size() != selected_samples.size() - 1) error "Jumlah assembly tidak sesuai dengan jumlah sampel."
        query_entries.collect { item ->
            def sample = item[0].toString()
            tuple(sample, reference_name, reference_file, item[1], "${sample}_vs_${reference_name}")
        }
    }

    MAPPING(reference_query)
    def mapping_list = MAPPING.out.mapping.map { sample, paf -> tuple("PAF", sample.toString(), paf) }
    def assembly_tagged = RECONSTRUCT_SAMPLE.out.assembly_fasta.map { sample, fasta -> tuple("ASSEMBLY", sample.toString(), fasta) }

    def filter_input = assembly_tagged.mix(mapping_list).collect(flat: false).map { items ->
        def assembly_by_sample = [:]
        def paf_by_sample = [:]
        items.each { item ->
            if (item[0] == "ASSEMBLY") assembly_by_sample[item[1]] = item[2]
            else if (item[0] == "PAF") paf_by_sample[item[1]] = item[2]
        }
        def missing_assemblies = selected_samples.findAll { sample -> !assembly_by_sample.containsKey(sample) }
        if (missing_assemblies) error "Assembly tidak ditemukan: ${missing_assemblies.join(', ')}"
        def query_samples = selected_samples.findAll { sample -> sample != reference_name }
        def missing_pafs = query_samples.findAll { sample -> !paf_by_sample.containsKey(sample) }
        if (missing_pafs) error "PAF tidak ditemukan: ${missing_pafs.join(', ')}"
        def ordered_assemblies = selected_samples.collect { sample -> assembly_by_sample[sample] }
        def ordered_pafs = query_samples.collect { sample -> paf_by_sample[sample] }
        tuple(ordered_assemblies, ordered_pafs, selected_samples, reference_name, params.run_id.trim())
    }

    FILTERING_AND_ALIGNMENT(filter_input)

    def variant_script = file("${projectDir}/scripts/visualisasi.py")
    if (!variant_script.exists()) error "Skrip analisis variasi tidak ditemukan: ${variant_script}"
    def variant_input = FILTERING_AND_ALIGNMENT.out.alignment.map { alignment -> tuple(alignment, reference_name, variant_script) }
    ANALYZE_VARIANTS(variant_input)
}
