# SNV Classification Using Random Forest

Undergraduate thesis repository for classifying Single Nucleotide Variant (SNV) pathogenicity using Random Forest and screening novel variants from Whole Genome Sequencing (WGS) data.

## Thesis Details

- **Title:** Pengembangan Model Klasifikasi Single Nucleotide Variant Menggunakan Algoritma Random Forest
- **Author:** M. Thariq Adzikra (`2303113029`)
- **Supervisor:** Tisha Melia, B.Sc., M.Sc., Ph.D.
- **Department:** Computer Science, Faculty of Mathematics and Natural Sciences, Universitas Riau

---

## What This Project Does

The notebooks in this repository cover four main steps:

1. **Data Preparation:** Downloads ClinVar variants (GRCh38), filters for SNVs, and annotates them with 7 functional and frequency scores from **dbNSFP v5.3a** (`CADD`, `SIFT`, `PolyPhen`, `REVEL`, `MetaSVM`, `PhyloP`, and `MAF`).
2. **Model Training & Evaluation:** Trains Random Forest classifiers across four setups:
   - **2-class:** `Pathogenic` vs. `Benign` (with and without SMOTE)
   - **4-class:** `Pathogenic`, `Likely pathogenic`, `Benign`, `Likely benign` (with and without SMOTE)
3. **Novel Variant Screening:** Applies the trained 2-class model to non-ClinVar SNVs extracted from 227 Indonesian WGS samples (West Java cohort) and ranks them by predicted risk score.
4. **PCA Projection:** Projects the predicted WGS variants onto the ClinVar PCA coordinate space to compare their spatial distribution.

---

## Notebooks

Run the notebooks inside `notebooks/` in order:

| Step | Notebook | Purpose |
| :--- | :--- | :--- |
| 01 | [`01_download_genomic_data.ipynb`](notebooks/01_download_genomic_data.ipynb) | Download ClinVar, dbNSFP v5.3a, and West Java WGS VCF files |
| 02 | [`02_pre_processing_clinvar.ipynb`](notebooks/02_pre_processing_clinvar.ipynb) | Filter ClinVar records to GRCh38 SNVs |
| 03 | [`03_annotate_dbnsfp.ipynb`](notebooks/03_annotate_dbnsfp.ipynb) | Match variants and extract predictor scores from dbNSFP |
| 04 | [`04_machine_learning_2class_nosmote.ipynb`](notebooks/04_machine_learning_2class_nosmote.ipynb)<br>[`04c_machine_learning_2class_smote.ipynb`](notebooks/04c_machine_learning_2class_smote.ipynb)<br>[`04_machine_learning_4class_nosmote.ipynb`](notebooks/04_machine_learning_4class_nosmote.ipynb)<br>[`04_machine_learning_4class_smote.ipynb`](notebooks/04_machine_learning_4class_smote.ipynb) | Train, tune, and evaluate Random Forest models |
| 05 | [`05_inference_2class_nosmote.ipynb`](notebooks/05_inference_2class_nosmote.ipynb) | Extract novel SNVs from WGS VCF and run pathogenicity inference |
| 06 | [`06_pca_analysis.ipynb`](notebooks/06_pca_analysis.ipynb) | Project WGS variants onto ClinVar 2D PCA space |

---

## Data Sources

All datasets are publicly available:

- **NCBI ClinVar** (`variant_summary.txt.gz`, GRCh38):
  `https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz`
- **dbNSFP v5.3a** (GRCh38):
  `https://dist.genos.us/academic/b2fd38/`
- **West Java WGS Cohort** (227 samples, ENA accession `ERZ25039609`):
  `https://ftp.sra.ebi.ac.uk/vol1/analysis/ERZ250/ERZ25039609/WGS_WestJava_227.vcf.gz`

Raw genomic files and large intermediate tables are excluded via `.gitignore`. Notebook `01` handles downloading them automatically.

---

## Setup & Usage

Requires **Python 3.9+** and at least **50 GB** of free disk space if storing ClinVar and dbNSFP locally (Google Colab is recommended for heavy annotation steps).

```bash
git clone https://github.com/tmelialab/skripsi.git
cd skripsi/snv-classification-rf

python -m venv .venv
# Windows:
.venv\Scripts\activate
# Linux/macOS:
source .venv/bin/activate

pip install -r requirements.txt
jupyter lab
```

Open and run the notebooks sequentially from `01` to `06`. Each notebook includes checkpointing so long-running steps can resume if interrupted.
