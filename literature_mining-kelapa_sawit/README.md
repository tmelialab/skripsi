# *Literature Mining* Berbasis *Natural Language Processing* untuk Ekstraksi Pengetahuan pada Riset Kelapa Sawit

Repositori ini memuat kode komputasi dan alur kerja (*pipeline*) penelitian skripsi mengenai *literature mining* berbasis *Natural Language Processing* (NLP) untuk mengekstraksi gen, spesies, dan fungsi biologis kelapa sawit (*Elaeis guineensis*) dari artikel ilmiah PubMed, serta mengidentifikasi hubungan antara gen dan fungsi biologisnya.

## Informasi Skripsi

- **Judul Skripsi:** *Literature Mining* Berbasis *Natural Language Processing* untuk Ekstraksi Pengetahuan pada Riset Kelapa Sawit
- **Peneliti / Penulis:** Raudhatul Jannah
- **NIM:** 2303135269
- **Dosen Pembimbing:** Tisha Melia, B.Sc., M.Sc., Ph.D.
- **Program Studi / Jurusan / Fakultas:** S1 Sistem Informasi, Jurusan Ilmu Komputer, Fakultas Matematika dan Ilmu Pengetahuan Alam
- **Perguruan Tinggi:** Universitas Riau

## Ringkasan Penelitian

Informasi tentang gen dan fungsi biologis kelapa sawit tersebar di banyak artikel ilmiah, sehingga penelusuran manual memakan waktu. Proyek ini membangun *pipeline* otomatis untuk mengekstraksi entitas gen, spesies, dan fungsi biologis dari abstrak artikel, lalu menghubungkan gen dengan fungsi biologisnya.

**Karakteristik Utama Pipeline:**

- **Pengumpulan Data:** artikel dari PubMed (judul dan abstrak) menggunakan Biopython (modul Entrez) dengan kata kunci kelapa sawit (*Elaeis guineensis*) dan kerabat dekatnya dalam famili Arecaceae (*Elaeis oleifera*, *Cocos nucifera*, *Phoenix dactylifera*).
- **Preprocessing:** pemeriksaan *missing value* dan penyaringan berdasarkan kata kunci domain gen menggunakan *regular expression*.
- **Ekstraksi Gen dan Spesies (3 pendekatan dibandingkan):**
  - BioBERT (*fine-tuning* pada dataset BC2GM)
  - PubMedBERT (*fine-tuning* pada dataset BC2GM)
  - PubTator3 (melalui API)
  - Entitas spesies untuk BioBERT dan PubMedBERT diekstraksi dengan OpenMed-NER-SpeciesDetect-BioClinical-108M.
- **Ekstraksi Fungsi Biologis (2 pendekatan dibandingkan):** *pattern matching* manual (*regular expression*) dan LLM Qwen2.5-7B-Instruct.
- **Identifikasi Relasi Gen–Fungsi:**
  - Representasi semantik dengan BioBERT (*mean pooling*, vektor 768 dimensi)
  - Kemiripan semantik dengan *cosine similarity* (ambang batas 0,4)
  - Pembobotan spesies (kelapa sawit 1,5; spesies lain 1,0)
  - Validasi relasi dengan Qwen2.5-7B-Instruct (faktor validasi 1,0 untuk YES dan 0,2 untuk NO)
- **Normalisasi dan Pemetaan Gen:** penyebutan gen dipetakan ke *Gene ID* dan simbol resmi menggunakan PubTator3 dan NCBI Gene (E-utilities), lalu disusun menjadi tabel *master gene*.
- **Evaluasi:** keputusan LLM dibandingkan dengan penilaian manual pada 100 sampel (*Accuracy*, *Precision*, *Recall*, *F1-Score*).

## Alur Kerja Notebook (`notebooks/`)

Seluruh kode eksperimen disusun berurutan di dalam direktori `notebooks/`:

| No. | File Notebook | Deskripsi Tahapan |
|---|---|---|
| 01 | `pengumpulanData_prepocessing.ipynb` | Pengambilan artikel dari PubMed (Biopython Entrez), penyaringan abstrak kosong, entri buku, dan duplikat, pemeriksaan *missing value*, serta *filtering* kata kunci domain gen. |
| 02 | `ner_biobert.ipynb` | *Fine-tuning* BioBERT pada BC2GM, ekstraksi gen dan spesies (OpenMed), dan *post-processing* entitas. |
| 03 | `ner_pubmedbert.ipynb` | *Fine-tuning* PubMedBERT pada BC2GM dengan konfigurasi yang sama, serta ekstraksi gen dan spesies. |
| 04 | `ner_pubtator.ipynb` | Penarikan anotasi gen dan spesies dari API PubTator3 (*batch* 50 PMID). |
| 05 | `ekstraksi_function_qwen.ipynb` | Ekstraksi fungsi biologis dengan Qwen2.5-7B-Instruct (dijalankan di HPC Mahameru BRIN via SLURM). |
| 06 | `representasi_semantik+cosine+relation_extraction.ipynb` | Representasi vektor BioBERT, perhitungan *cosine similarity*, pembobotan spesies, ekstraksi relasi dengan Qwen2.5-7B-Instruct, dan deduplikasi. |
| 07 | `normalisasi.ipynb` | Normalisasi gen ke *Gene ID* dan simbol resmi (PubTator3 dan NCBI E-utilities), serta penyusunan *master gene*. |
| 08 | `bab4_dan_evaluasi.ipynb` | Perbandingan model NER (diagram Venn), perbandingan metode ekstraksi fungsi, grafik, dan evaluasi akhir (*confusion matrix* dan metrik). |

## Sumber Data dan Model

- **PubMed (NCBI)**: artikel diambil lewat Biopython (modul Entrez) menggunakan E-utilities. https://pubmed.ncbi.nlm.nih.gov/
- **BC2GM (BioCreative II Gene Mention)**: dataset untuk *fine-tuning* pengenalan entitas gen.
- **PubTator3**: anotasi entitas gen dan spesies melalui API, dan pengambilan ulang anotasi untuk normalisasi. https://www.ncbi.nlm.nih.gov/research/pubtator3/
- **NCBI Gene (E-utilities)**: simbol resmi dan deskripsi gen berdasarkan *Gene ID*.
- **Model Hugging Face:**
  - `dmis-lab/biobert-base-cased-v1.1` (*fine-tuning* NER)
  - `dmis-lab/biobert-v1.1` (representasi semantik)
  - `microsoft/BiomedNLP-PubMedBERT-base-uncased-abstract-fulltext`
  - OpenMed-NER-SpeciesDetect-BioClinical-108M
  - `Qwen/Qwen2.5-7B-Instruct`


## Struktur Repositori

```
literature_mining-kelapa_sawit/
├── notebooks/
│   ├── pengumpulanData_preprocessing.ipynb
│   ├── ner_biobert.ipynb
│   ├── ner_pubmedbert.ipynb
│   ├── ner_pubtator.ipynb
│   ├── ekstraksi_function_qwen.ipynb
│   ├── representasi_semantik+cosine+relation_extraction.ipynb
│   ├── normalisasi.ipynb
│   └── bab4_dan_evaluasi.ipynb
├── output/
│   ├── output_RE.xlsx
│   └── output_normalisasi.xlsx
├── README.md
```

## Petunjuk Penggunaan

### 1. Kebutuhan Sistem

- Python 3.9. Versi ini dipakai pada *environment* Conda di HPC; tahap di Google Colab memakai Python bawaan Colab.
- GPU sangat disarankan untuk *fine-tuning* BioBERT dan PubMedBERT (penelitian ini memakai Google Colab dengan GPU NVIDIA Tesla T4).
- Qwen2.5-7B-Instruct dijalankan di HPC Mahameru BRIN menggunakan SLURM pada partisi `short` yang tidak memiliki GPU, sehingga berjalan di CPU (memori node 256 GB). Tahap ini akan lebih cepat jika GPU tersedia.
- Koneksi internet untuk mengakses PubMed, PubTator3 API, NCBI E-utilities, dan Hugging Face.

### 2. Instalasi Lingkungan

Penelitian ini menggunakan Python 3.9.

```bash
# Salin repositori
git clone https://github.com/tmelialab/skripsi.git
cd skripsi/literature_mining-kelapa_sawit
```

**Opsi A: Conda (disarankan, sama seperti pada HPC)**

```bash
conda env create -f environment.yml
conda activate env_skripsi
```

**Opsi B: virtual environment (`venv`)**

Pastikan `python --version` menunjukkan Python 3.9.

```bash
python -m venv .venv
# Pada Windows:
.venv\Scripts\activate
# Pada Linux / macOS:
source .venv/bin/activate

pip install -r requirements.txt
```

### 3. Menjalankan Kode

Buka antarmuka Jupyter:

```bash
jupyter lab
```

Jalankan notebook secara berurutan mulai dari 01 hingga 08.

> Isi email dan kunci akses NCBI sendiri pada notebook 01 sebelum mengambil data dari PubMed. Jangan mengunggah kunci tersebut ke GitHub.

Untuk notebook 05 dan 06 di HPC dengan SLURM, ajukan tugas melalui skrip `sbatch`. Environment `env_skripsi` diaktifkan di dalam skrip tersebut.

```bash
sbatch submit_job.sh   # ekstraksi fungsi biologis dengan LLM (ekstraksi_function_qwen.py). ubah format file dari ipynb menjadi py
sbatch submit_re.sh    # representasi semantik hingga ekstraksi relasi.  ubah format file dari ipynb menjadi py
```

Partisi `short` pada HPC tidak memiliki GPU, sehingga tahap ini berjalan di CPU.

## Lisensi

Proyek kode ini dilisensikan di bawah ketentuan MIT License. *(Ganti jika memakai lisensi lain.)*
