# Robust Molecular Learning

Shared repository for our 5-member IDP project on robust molecular property prediction using ChEMBL / BindingDB data.

## Project Structure

```text
robust-molecular-learning/
├── data/
│   ├── raw/          # Downloaded CSV files from ChEMBL / BindingDB
│   └── processed/    # Cleaned data + train/val/test split files
├── src/
│   ├── data_prep.py  # Cleans data & creates Random + Scaffold splits
│   ├── features.py   # Converts molecules into numbers (descriptors, tokens, graphs)
│   ├── baselines.py  # Simple ML models (Random Forest / XGBoost)
│   ├── model.py      # Main neural network (hybrid + context + uncertainty)
│   └── evaluate.py   # Scores every model (ROC-AUC, PR-AUC, RMSE, ECE)
├── notebooks/        # Quick charts for Review 2 PPT
├── requirements.txt  # Python dependencies
└── README.md         # Setup and run instructions
```

## Setup

1. Create and activate a virtual environment:
   ```bash
   python -m venv .venv
   # Windows PowerShell:
   .venv\Scripts\Activate.ps1
   # macOS / Linux:
   source .venv/bin/activate
   ```
2. Install dependencies:
   ```bash
   pip install -r requirements.txt
   ```

## How to Run (Planned Pipeline)

1. Place raw ChEMBL / BindingDB CSV files in `data/raw/` (ignored by Git to avoid huge commits).
2. Clean data and create Random + Scaffold splits:
   ```bash
   python src/data_prep.py
   ```
3. Extract features:
   ```bash
   python src/features.py
   ```
4. Train baseline models (Random Forest / XGBoost):
   ```bash
   python src/baselines.py
   ```
5. Train the main PyTorch neural network:
   ```bash
   python src/model.py
   ```
6. Evaluate all models (ROC-AUC, PR-AUC, RMSE, ECE):
   ```bash
   python src/evaluate.py
   ```

## Team Git Workflow

To keep a clean, progressive commit history across all 5 members:
- Pull the latest `main` before starting work:
  ```bash
  git pull origin main
  ```
- Create a short-lived branch per task:
  ```bash
  git checkout -b feat/data-cleaning
  ```
- Make small, frequent commits with clear messages:
  ```bash
  git add <files>
  git commit -m "Add SMILES cleaning step in data_prep.py"
  git push -u origin feat/data-cleaning
  ```
- Open a Pull Request on GitHub to merge into `main`.
