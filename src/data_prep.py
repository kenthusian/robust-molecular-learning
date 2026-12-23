"""Clean ChEMBL raw data and build Random + Bemis-Murcko Scaffold splits.

Outputs saved to data/processed/:
- cleaned_data.csv
- random_train.csv, random_val.csv, random_test.csv
- scaffold_train.csv, scaffold_val.csv, scaffold_test.csv
"""

import os
from collections import defaultdict
import pandas as pd
from sklearn.model_selection import train_test_split
from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold

RAW_PATH = "data/raw/chembl_raw.csv"
PROCESSED_DIR = "data/processed"


def get_scaffold(smiles: str):
    """Return the Bemis-Murcko scaffold SMILES, or None if invalid."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    return MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False)


def scaffold_split(df: pd.DataFrame, train_frac: float = 0.8, val_frac: float = 0.1):
    """Split DataFrame by Bemis-Murcko scaffold (largest groups first)."""
    scaffold_to_indices = defaultdict(list)
    for idx, scaf in enumerate(df["scaffold"]):
        scaffold_to_indices[scaf].append(idx)

    # Sort scaffold groups largest-first (standard benchmark convention)
    scaffold_sets = sorted(scaffold_to_indices.values(), key=len, reverse=True)

    train_idx, val_idx, test_idx = [], [], []
    n_total = len(df)
    n_train = int(train_frac * n_total)
    n_val = int(val_frac * n_total)

    for group in scaffold_sets:
        if len(train_idx) + len(group) <= n_train:
            train_idx.extend(group)
        elif len(val_idx) + len(group) <= n_val:
            val_idx.extend(group)
        else:
            test_idx.extend(group)

    return df.iloc[train_idx].copy(), df.iloc[val_idx].copy(), df.iloc[test_idx].copy()


def verify_no_scaffold_overlap(train_df: pd.DataFrame, val_df: pd.DataFrame, test_df: pd.DataFrame) -> None:
    """Assert zero Bemis-Murcko scaffold overlap across train, val, and test."""
    s_train = set(train_df["scaffold"])
    s_val = set(val_df["scaffold"])
    s_test = set(test_df["scaffold"])

    overlap_tv = s_train & s_val
    overlap_tt = s_train & s_test
    overlap_vt = s_val & s_test

    print("\nScaffold Overlap Verification:")
    print(f"  Train ∩ Val : {len(overlap_tv)} shared scaffolds")
    print(f"  Train ∩ Test: {len(overlap_tt)} shared scaffolds")
    print(f"  Val   ∩ Test: {len(overlap_vt)} shared scaffolds")

    assert len(overlap_tv) == 0, f"Leakage detected: {len(overlap_tv)} scaffolds shared between train and val"
    assert len(overlap_tt) == 0, f"Leakage detected: {len(overlap_tt)} scaffolds shared between train and test"
    assert len(overlap_vt) == 0, f"Leakage detected: {len(overlap_vt)} scaffolds shared between val and test"
    print("  OK — Zero scaffold overlap across all splits.")


def main() -> None:
    os.makedirs(PROCESSED_DIR, exist_ok=True)
    df = pd.read_csv(RAW_PATH)
    raw_count = len(df)

    # 1. Drop rows missing essential fields
    df = df.dropna(subset=["canonical_smiles", "pchembl_value", "assay_chembl_id", "assay_type"]).copy()
    df["pchembl_value"] = pd.to_numeric(df["pchembl_value"], errors="coerce")
    df = df.dropna(subset=["pchembl_value"])

    # 2. Compute Bemis-Murcko scaffolds and drop unparseable molecules
    df["scaffold"] = df["canonical_smiles"].apply(get_scaffold)
    df = df.dropna(subset=["scaffold"]).copy()

    # 3. Binary label: pIC50 >= 6.0 (1 uM or stronger) is active
    df["active"] = (df["pchembl_value"] >= 6.0).astype(int)

    # 4. Deduplicate exact (molecule, target, assay, scaffold) groups
    df = (
        df.groupby(
            ["canonical_smiles", "target_chembl_id", "target_name", "assay_chembl_id", "assay_type", "scaffold"],
            as_index=False,
        )
        .agg({"pchembl_value": "median", "active": "max"})
    )

    cleaned_path = os.path.join(PROCESSED_DIR, "cleaned_data.csv")
    df.to_csv(cleaned_path, index=False)

    # 5. Random split (80/10/10, stratified on active)
    train_r, temp_r = train_test_split(df, test_size=0.2, random_state=42, stratify=df["active"])
    val_r, test_r = train_test_split(temp_r, test_size=0.5, random_state=42, stratify=temp_r["active"])
    train_r.to_csv(os.path.join(PROCESSED_DIR, "random_train.csv"), index=False)
    val_r.to_csv(os.path.join(PROCESSED_DIR, "random_val.csv"), index=False)
    test_r.to_csv(os.path.join(PROCESSED_DIR, "random_test.csv"), index=False)

    # 6. Bemis-Murcko Scaffold split (80/10/10)
    train_s, val_s, test_s = scaffold_split(df, train_frac=0.8, val_frac=0.1)
    train_s.to_csv(os.path.join(PROCESSED_DIR, "scaffold_train.csv"), index=False)
    val_s.to_csv(os.path.join(PROCESSED_DIR, "scaffold_val.csv"), index=False)
    test_s.to_csv(os.path.join(PROCESSED_DIR, "scaffold_test.csv"), index=False)

    # 7. Print summary table
    print("=" * 52)
    print("DATASET CLEANING & SPLIT SUMMARY")
    print("=" * 52)
    print(f"{'Metric':<30} {'Value':>20}")
    print("-" * 52)
    print(f"{'Raw rows loaded':<30} {raw_count:>20,}")
    print(f"{'Cleaned rows':<30} {len(df):>20,}")
    print(f"{'Unique molecules':<30} {df['canonical_smiles'].nunique():>20,}")
    print(f"{'Unique targets':<30} {df['target_chembl_id'].nunique():>20,}")
    print(f"{'Unique assays':<30} {df['assay_chembl_id'].nunique():>20,}")
    print(f"{'Unique scaffolds':<30} {df['scaffold'].nunique():>20,}")
    print(f"{'Active ratio (pIC50 >= 6.0)':<30} {df['active'].mean():>19.2%}")
    print("-" * 52)
    print(f"{'Random train':<30} {len(train_r):>20,}")
    print(f"{'Random val':<30} {len(val_r):>20,}")
    print(f"{'Random test':<30} {len(test_r):>20,}")
    print("-" * 52)
    print(f"{'Scaffold train':<30} {len(train_s):>20,}")
    print(f"{'Scaffold val':<30} {len(val_s):>20,}")
    print(f"{'Scaffold test':<30} {len(test_s):>20,}")
    print("=" * 52)

    verify_no_scaffold_overlap(train_s, val_s, test_s)
    print(f"\nSaved cleaned dataset and all split files to {PROCESSED_DIR}/")


if __name__ == "__main__":
    main()
