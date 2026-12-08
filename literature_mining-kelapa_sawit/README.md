# Literature Mining Based on Natural Language Processing for Knowledge Extraction in Oil Palm Research

This repository contains the code and workflow (pipeline) of an undergraduate thesis on literature mining based on Natural Language Processing (NLP). The pipeline extracts genes, species, and biological functions of oil palm (*Elaeis guineensis*) from PubMed scientific articles and identifies the relationships between genes and their biological functions.

## Thesis Information

- **Thesis Title:** Literature Mining Based on Natural Language Processing for Knowledge Extraction in Oil Palm Research
- **Researcher / Author:** Raudhatul Jannah
- **Student ID (NIM):** 2303135269
- **Supervisor:** Tisha Melia, B.Sc., M.Sc., Ph.D.
- **Study Program / Department / Faculty:** Bachelor's Program in Information Systems, Department of Computer Science, Faculty of Mathematics and Natural Sciences
- **University:** Universitas Riau

## Research Summary

Information about oil palm genes and their biological functions is scattered across many scientific articles, which makes manual searching time-consuming. This project builds an automated pipeline that extracts gene, species, and biological function entities from article abstracts and then links each gene to its biological function.

**Key Pipeline Characteristics:**

- **Data Collection:** PubMed articles (titles and abstracts) retrieved with Biopython (Entrez module) using keywords for oil palm (*Elaeis guineensis*) and its close relatives in the Arecaceae family (*Elaeis oleifera*, *Cocos nucifera*, *Phoenix dactylifera*).
- **Preprocessing:** missing value checking and filtering by gene-domain keywords using regular expressions.
- **Gene and Species Extraction (3 approaches compared):**
  - BioBERT (fine-tuned on the BC2GM dataset)
  - PubMedBERT (fine-tuned on the BC2GM dataset)
  - PubTator3 (via API)
  - Species entities for BioBERT and PubMedBERT are extracted with OpenMed-NER-SpeciesDetect-BioClinical-108M.
- **Biological Function Extraction (2 approaches compared):** manual pattern matching (regular expressions) and the LLM Qwen2.5-7B-Instruct.
- **Gene–Function Relation Identification:**
  - Semantic representation with BioBERT (mean pooling, 768-dimensional vectors)
  - Semantic similarity with cosine similarity (threshold 0.4)
  - Species weighting (oil palm 1.5; other species 1.0)
  - Relation validation with Qwen2.5-7B-Instruct (validation factor 1.0 for YES and 0.2 for NO)
- **Gene Normalization and Mapping:** gene mentions are mapped to Gene IDs and official symbols using PubTator3 and NCBI Gene (E-utilities), then compiled into a master gene table.
- **Evaluation:** LLM decisions are compared with manual assessment on 100 samples (Accuracy, Precision, Recall, F1-Score).

## Notebook Workflow (`notebooks/`)

All experiment code is arranged sequentially in the `notebooks/` directory:

| No. | Notebook File | Stage Description |
|---|---|---|
| 01 | `pengumpulanData_prepocessing.ipynb` | Retrieving articles from PubMed (Biopython Entrez), removing empty abstracts, book entries, and duplicates, checking missing values, and filtering by gene-domain keywords. |
| 02 | `ner_biobert.ipynb` | Fine-tuning BioBERT on BC2GM, gene and species extraction (OpenMed), and entity post-processing. |
| 03 | `ner_pubmedbert.ipynb` | Fine-tuning PubMedBERT on BC2GM with the same configuration, followed by gene and species extraction. |
| 04 | `ner_pubtator.ipynb` | Retrieving gene and species annotations from the PubTator3 API (batches of 50 PMIDs). |
| 05 | `ekstraksi_function_qwen.ipynb` | Biological function extraction with Qwen2.5-7B-Instruct (run on the BRIN Mahameru HPC via SLURM). |
| 06 | `representasi_semantik+cosine+relation_extraction.ipynb` | BioBERT vector representation, cosine similarity calculation, species weighting, relation extraction with Qwen2.5-7B-Instruct, and deduplication. |
| 07 | `normalisasi.ipynb` | Gene normalization to Gene IDs and official symbols (PubTator3 and NCBI E-utilities), and construction of the master gene table. |
| 08 | `bab4_dan_evaluasi.ipynb` | Comparison of NER models (Venn diagram), comparison of function extraction methods, charts, and final evaluation (confusion matrix and metrics). |

## Data and Model Sources

- **PubMed (NCBI)**: articles retrieved with Biopython (Entrez module) using E-utilities. https://pubmed.ncbi.nlm.nih.gov/
- **BC2GM (BioCreative II Gene Mention)**: dataset for fine-tuning gene entity recognition.
- **PubTator3**: gene and species entity annotations via API, and re-retrieval of annotations for normalization. https://www.ncbi.nlm.nih.gov/research/pubtator3/
- **NCBI Gene (E-utilities)**: official symbols and gene descriptions based on Gene IDs.
- **Hugging Face Models:**
  - `dmis-lab/biobert-base-cased-v1.1` (NER fine-tuning)
  - `dmis-lab/biobert-v1.1` (semantic representation)
  - `microsoft/BiomedNLP-PubMedBERT-base-uncased-abstract-fulltext`
  - OpenMed-NER-SpeciesDetect-BioClinical-108M
  - `Qwen/Qwen2.5-7B-Instruct`

## Repository Structure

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
├── environment.yml
├── requirements.txt
└── README.md
```

## Usage

### 1. System Requirements

- Python 3.9. This version was used in the Conda environment on the HPC; the stages run on Google Colab use Colab's default Python.
- A GPU is strongly recommended for fine-tuning BioBERT and PubMedBERT (this research used Google Colab with an NVIDIA Tesla T4 GPU).
- Qwen2.5-7B-Instruct was run on the BRIN Mahameru HPC using SLURM on the `short` partition, which has no GPU, so it runs on CPU (256 GB node memory). This stage is faster if a GPU is available.
- An internet connection to access PubMed, the PubTator3 API, NCBI E-utilities, and Hugging Face.

### 2. Environment Setup

This research uses Python 3.9.

```bash
# Clone the repository
git clone https://github.com/tmelialab/skripsi.git
cd skripsi/literature_mining-kelapa_sawit
```

**Option A: Conda (recommended, same as on the HPC)**

```bash
conda env create -f environment.yml
conda activate env_skripsi
```

**Option B: virtual environment (`venv`)**

Make sure `python --version` shows Python 3.9.

```bash
python -m venv .venv
# On Windows:
.venv\Scripts\activate
# On Linux / macOS:
source .venv/bin/activate

pip install -r requirements.txt
```

### 3. Running the Code

Open the Jupyter interface:

```bash
jupyter lab
```

Run the notebooks in order, from 01 to 08.

> Enter your own email and NCBI API key in notebook 01 before retrieving data from PubMed. Do not upload the key to GitHub.

For notebooks 05 and 06 on the HPC with SLURM, submit the jobs with `sbatch` scripts. The `env_skripsi` environment is activated inside these scripts.

```bash
sbatch submit_job.sh   # biological function extraction with the LLM (ekstraksi_function_qwen.py); convert the notebook from .ipynb to .py first
sbatch submit_re.sh    # semantic representation through relation extraction; convert the notebook from .ipynb to .py first
```

The `short` partition on the HPC has no GPU, so this stage runs on CPU.

## License

This code project is licensed under the terms of the MIT License. *(Change this if you use a different license.)*
