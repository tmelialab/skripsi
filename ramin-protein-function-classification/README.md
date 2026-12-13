# Development of a Classification Model for Protein Function Prediction in Ramin Trees Using Embeddings and a Multilayer Perceptron

This repository contains the code and workflow (*pipeline*) of an undergraduate thesis on multi-label classification of protein function in Ramin (*Gonystylus bancanus*), using protein language model embeddings (ESM-2) and a Multilayer Perceptron (MLP), followed by inference on proteins that have no functional annotation.

---

## Thesis Information

- **Thesis Title:** Pengembangan Model Klasifikasi untuk Prediksi Fungsi Protein pada Pohon Ramin Menggunakan Embedding dan Multilayer Perceptron (*Development of a Classification Model for Protein Function Prediction in Ramin Trees Using Embeddings and a Multilayer Perceptron*)
- **Researcher / Author:** Citra Wahyuni
- **Student ID (NIM):** 2303112765
- **Supervisor:** Tisha Melia, B.Sc., M.Sc., Ph.D.
- **Study Program / Faculty:** Department of Computer Science, Faculty of Mathematics and Natural Sciences
- **University:** Universitas Riau

---

## Research Summary

Ramin (*Gonystylus bancanus*) is a commercially valuable tree that is threatened with extinction (CITES Appendix II, IUCN Red List). Most of its proteins have no functional annotation, which makes their roles hard to understand. This project builds a multi-label classification model that assigns *Gene Ontology* (GO) terms to Ramin proteins from their sequences, and then uses the trained model to predict the function of unannotated proteins.

### Key Characteristics of the Pipeline

1. **Feature Extraction:** Each protein sequence is converted into a 1,280-dimensional vector with the pre-trained protein language model **ESM-2** (`esm2_t33_650M_UR50D`). The model weights are frozen and the residue-level outputs are averaged (*mean pooling*).
2. **Classification Model:** A three-layer MLP (1280 → 512 → 256 → 1210) with 1,098,170 parameters, ReLU activations, and dropout after the first hidden layer. It predicts 1,210 GO classes at once (multi-label).
3. **Training Setup:**
   - Loss: `BCEWithLogitsLoss`; optimizer: Adam; random seed: 42.
   - Hyperparameter search: Grid Search over 27 combinations (learning rate 0.001, batch size 64, dropout 0.2 selected).
   - Up to 100 epochs with early stopping (patience 10).
4. **Data Splitting:** Iterative stratified sampling with locking of rare classes: 12,899 training and 3,248 test proteins; 15% of the training data (1,935 proteins) is used for validation.
5. **Decision Threshold:** A static threshold of 0.4 compared against per-class adaptive thresholds (candidates 0.1 to 0.9).
6. **Inference:** The trained model predicts GO terms for 22,588 proteins without annotation.

### Results (3,248 Test Proteins, 1,210 GO Classes)

| Metric | Adaptive Threshold | Static Threshold 0.4 |
| :--- | :---: | :---: |
| Subset Accuracy | 75.86% | 77.74% |
| Jaccard Similarity | 83.91% | 84.37% |
| Hamming Loss | 0.00038 | 0.00034 |
| Macro F1-Score | 45.30% | 45.41% |
| Micro F1-Score | 89.05% | 90.00% |

- The model performs much better on frequent GO terms than on rare ones (the Micro and Macro F1-Score differ by about 44 points).
- The adaptive threshold does not outperform the static threshold overall.
- At inference, the model predicted GO terms for 13,115 of the 22,588 unannotated proteins (58.06%).

---

## Notebook Workflow (`notebooks`)

Run the notebooks in the following order:

| No. | Notebook | Description | Colab |
| :---: | :--- | :--- | :---: |
| **01** | [`prepros.ipynb`](notebooks/prepros.ipynb) | Reads the FASTA and GO annotation files, cleans the data, binarizes the labels, and extracts ESM-2 embeddings. | [Open](https://colab.research.google.com/github/tmelialab/skripsi/blob/main/ramin-protein-function-classification/notebooks/prepros.ipynb) |
| **02** | [`freeze_train_test.ipynb`](notebooks/freeze_train_test.ipynb) | Splits the data into training and test sets with iterative stratified sampling and rare-class locking. | [Open](https://colab.research.google.com/github/tmelialab/skripsi/blob/main/ramin-protein-function-classification/notebooks/freeze_train_test.ipynb) |
| **03** | [`seeing.ipynb`](notebooks/seeing.ipynb) | Inspects the data and translates GO IDs into function names. | [Open](https://colab.research.google.com/github/tmelialab/skripsi/blob/main/ramin-protein-function-classification/notebooks/seeing.ipynb) |
| **04** | [`model_MLP.ipynb`](notebooks/model_MLP.ipynb) | Grid Search, model training, threshold calibration, evaluation, PCA visualization, and inference on unannotated proteins. | [Open](https://colab.research.google.com/github/tmelialab/skripsi/blob/main/ramin-protein-function-classification/notebooks/model_MLP.ipynb) |

---

## Data Sources

1. **Ramin (*Gonystylus bancanus*) nuclear genome and gene annotation**
   - Protein sequences and gene annotation come from the genome study by Melia et al. (2026).
   - Repository: https://github.com/tmelialab/GBancanus_nuclear_genome
   - BioProject: PRJNA1525632 (https://www.ncbi.nlm.nih.gov/bioproject/?term=PRJNA1525632)
2. **GO term labels**
   - Labels are computational annotations from InterPro domain searches on gene predictions made with AUGUSTUS, not laboratory experiments.
3. **ESM-2 (`esm2_t33_650M_UR50D`)**
   - Pre-trained protein language model, available on Hugging Face as `facebook/esm2_t33_650M_UR50D`.

*Note: the raw data files are not stored in this repository. Place them on Google Drive as described below. The train/test sets are hosted externally (see [Data and Outputs](#data-and-outputs)).*

---

## Data and Outputs

Large files are hosted externally because they exceed GitHub's file size limit.

| Content | Description | Link |
| :--- | :--- | :---: |
| `x_train` | Training features (ESM-2 embeddings), iterative stratified split (12,899 train proteins) | [Download](https://drive.google.com/file/d/1-yaWHgyaU1Whnba7rz7rSluwcbRfHz-Y/view?usp=sharing) |
| `y_train` | Training labels (GO terms, 1,210 classes) | [Download](https://drive.google.com/file/d/15lPnzJiCx1TaumGqr-7kSJ62QqoC9y9M/view?usp=sharing) |
| `y_test` | Test labels (GO terms, 1,210 classes; 3,248 test proteins) | [Download](https://drive.google.com/file/d/1or92N2eKWAPUlczbZDEGgagTERfHZJcS/view?usp=sharing) |

---

## Repository Structure

```text
ramin-protein-function-classification/
├── notebooks/
│   ├── prepros.ipynb
│   ├── freeze_train_test.ipynb
│   ├── seeing.ipynb
│   └── model_MLP.ipynb
└── README.md
```

---

## Usage Guide

### 1. System Requirements
- Google Colab with a GPU (developed on an NVIDIA T4).
- A Google Drive account to store the data and the outputs.
- Python 3 with the libraries below (installed in the first cell of each notebook with `!pip install ...`): PyTorch, Transformers, scikit-learn, scikit-multilearn, goatools, Biopython, pandas, NumPy, matplotlib, and seaborn.

### 2. Preparing the Data
Create the following folder structure on Google Drive, matching the paths used in the notebooks:

```text
MyDrive/SKRIPSI_CITRA/
├── data/            # FASTA and annotation (TSV) files
├── preprocessing/
├── train_test/
├── seeing/
└── model_MLP/
```

### 3. Running the Code
Open each notebook in Google Colab (use the links in the table above), connect a GPU runtime, and run the notebooks in order from `01` to `04`.

---

## License

This project is licensed under the MIT License.
