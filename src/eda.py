"""Exploratory Data Analysis (EDA) for the cleaned ChEMBL dataset.

Saves labeled figures to notebooks/figures/:
- pic50_distribution.png
- pic50_vs_atoms.png
- target_assay_counts.png
- sample_molecules.png
"""

import os
import pandas as pd
import matplotlib
matplotlib.use("Agg")  # Non-interactive backend so plots save cleanly
import matplotlib.pyplot as plt
import seaborn as sns
from rdkit import Chem
from rdkit.Chem import Draw

CLEANED_PATH = "data/processed/cleaned_data.csv"
FIGURES_DIR = "notebooks/figures"


def count_heavy_atoms(smiles: str):
    """Return the number of heavy (non-hydrogen) atoms for a SMILES string."""
    mol = Chem.MolFromSmiles(smiles)
    return mol.GetNumHeavyAtoms() if mol is not None else None


def plot_pic50_distribution(df: pd.DataFrame, out_path: str) -> None:
    plt.figure(figsize=(8, 5))
    sns.histplot(df["pchembl_value"], bins=40, kde=True, color="#2b6cb0", edgecolor="white", alpha=0.8)
    plt.axvline(6.0, color="#c53030", linestyle="--", linewidth=2, label="Active threshold (pIC50 = 6.0)")
    plt.title("Distribution of pIC50 (pchembl_value)", fontsize=13, fontweight="bold")
    plt.xlabel("pIC50 (pchembl_value)", fontsize=11)
    plt.ylabel("Count", fontsize=11)
    plt.legend()
    plt.tight_layout()
    plt.savefig(out_path, dpi=150)
    plt.close()


def plot_pic50_vs_atoms(df: pd.DataFrame, out_path: str) -> None:
    plot_df = df.copy()
    plot_df["heavy_atoms"] = plot_df["canonical_smiles"].apply(count_heavy_atoms)
    plot_df = plot_df.dropna(subset=["heavy_atoms"])

    plt.figure(figsize=(8, 5))
    sns.scatterplot(
        data=plot_df,
        x="heavy_atoms",
        y="pchembl_value",
        hue="target_name",
        alpha=0.5,
        s=25,
    )
    plt.axhline(6.0, color="#c53030", linestyle="--", linewidth=1.2, label="Active threshold (6.0)")
    plt.title("pIC50 vs. Number of Heavy Atoms", fontsize=13, fontweight="bold")
    plt.xlabel("Number of Heavy Atoms", fontsize=11)
    plt.ylabel("pIC50 (pchembl_value)", fontsize=11)
    plt.legend(title="Target", bbox_to_anchor=(1.02, 1), loc="upper left")
    plt.tight_layout()
    plt.savefig(out_path, dpi=150)
    plt.close()


def plot_target_assay_counts(df: pd.DataFrame, out_path: str) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))

    target_counts = df["target_name"].value_counts()
    sns.barplot(x=target_counts.index, y=target_counts.values, ax=axes[0], hue=target_counts.index, legend=False, palette="viridis")
    axes[0].set_title("Record Counts per Target", fontsize=12, fontweight="bold")
    axes[0].set_xlabel("Target Protein", fontsize=10)
    axes[0].set_ylabel("Number of Records", fontsize=10)
    for container in axes[0].containers:
        axes[0].bar_label(container, fmt="%d", padding=3)

    assay_counts = df["assay_type"].value_counts()
    sns.barplot(x=assay_counts.index, y=assay_counts.values, ax=axes[1], hue=assay_counts.index, legend=False, palette="magma")
    axes[1].set_title("Record Counts per Assay Type", fontsize=12, fontweight="bold")
    axes[1].set_xlabel("Assay Type (B=Binding, F=Functional, etc.)", fontsize=10)
    axes[1].set_ylabel("Number of Records", fontsize=10)
    for container in axes[1].containers:
        axes[1].bar_label(container, fmt="%d", padding=3)

    plt.tight_layout()
    plt.savefig(out_path, dpi=150)
    plt.close()


def plot_sample_molecules(df: pd.DataFrame, out_path: str, n_samples: int = 10) -> None:
    unique_mols = df.drop_duplicates(subset=["canonical_smiles"])
    sample_df = unique_mols.sample(n=min(n_samples, len(unique_mols)), random_state=42)

    mols = []
    legends = []
    for _, row in sample_df.iterrows():
        mol = Chem.MolFromSmiles(row["canonical_smiles"])
        if mol is not None:
            mols.append(mol)
            legends.append(f"{row['target_name']} | pIC50={row['pchembl_value']:.2f}")

    img = Draw.MolsToGridImage(mols, molsPerRow=5, subImgSize=(280, 240), legends=legends)
    img.save(out_path)


def main() -> None:
    os.makedirs(FIGURES_DIR, exist_ok=True)
    sns.set_theme(style="whitegrid")

    df = pd.read_csv(CLEANED_PATH)
    print(f"Loaded {len(df):,} cleaned rows from {CLEANED_PATH}")

    outputs = [
        ("pic50_distribution.png", plot_pic50_distribution),
        ("pic50_vs_atoms.png", plot_pic50_vs_atoms),
        ("target_assay_counts.png", plot_target_assay_counts),
        ("sample_molecules.png", plot_sample_molecules),
    ]

    for filename, fn in outputs:
        out_path = os.path.join(FIGURES_DIR, filename)
        fn(df, out_path)
        print(f"Saved {out_path}")

    print("\nEDA complete.")


if __name__ == "__main__":
    main()

