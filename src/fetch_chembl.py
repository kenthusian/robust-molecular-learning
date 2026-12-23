"""Fetch IC50 bioactivity records from ChEMBL for EGFR, CDK2, and HER2.

Saves combined raw records to data/raw/chembl_raw.csv.
"""

import argparse
import os
import pandas as pd
from chembl_webresource_client.new_client import new_client
from chembl_webresource_client.settings import Settings

# Fetch 1000 records per HTTP page instead of the default 20 for speed
Settings.Instance().MAX_LIMIT = 1000

# 3 common cancer targets (ChEMBL IDs)
TARGETS = {
    "EGFR": "CHEMBL203",
    "CDK2": "CHEMBL301",
    "HER2": "CHEMBL1824",
}

DEFAULT_LIMIT = 2500

OUTPUT_COLUMNS = [
    "molecule_chembl_id",
    "canonical_smiles",
    "target_chembl_id",
    "target_name",
    "assay_chembl_id",
    "assay_type",
    "assay_description",
    "standard_value",
    "standard_units",
    "pchembl_value",
]


def fetch_target_data(target_name: str, chembl_id: str, limit: int = DEFAULT_LIMIT) -> pd.DataFrame:
    """Query ChEMBL for IC50 ('=') records for a single protein target."""
    print(f"Fetching {target_name} ({chembl_id}), up to {limit} records...", flush=True)
    activity = new_client.activity
    res = activity.filter(
        target_chembl_id=chembl_id,
        standard_type="IC50",
        standard_relation="=",
    ).only([
        "molecule_chembl_id",
        "canonical_smiles",
        "target_chembl_id",
        "assay_chembl_id",
        "assay_type",
        "assay_description",
        "standard_value",
        "standard_units",
        "pchembl_value",
    ])

    rows = []
    for i, record in enumerate(res):
        if i >= limit:
            break
        rows.append(record)
        if (i + 1) % 1000 == 0:
            print(f"  -> {target_name}: fetched {i + 1}/{limit}", flush=True)

    df = pd.DataFrame(rows)
    df["target_name"] = target_name

    # Keep only the exact requested columns in a consistent order
    for col in OUTPUT_COLUMNS:
        if col not in df.columns:
            df[col] = None
    df = df[OUTPUT_COLUMNS]
    print(f"  -> Retrieved {len(df)} rows for {target_name}", flush=True)
    return df


def main() -> None:
    parser = argparse.ArgumentParser(description="Fetch ChEMBL IC50 data for EGFR, CDK2, and HER2.")
    parser.add_argument(
        "--limit",
        type=int,
        default=DEFAULT_LIMIT,
        help=f"Maximum number of records to fetch per target (default: {DEFAULT_LIMIT}).",
    )
    parser.add_argument(
        "--output",
        type=str,
        default="data/raw/chembl_raw.csv",
        help="Path to save the combined raw CSV file.",
    )
    args = parser.parse_args()

    out_dir = os.path.dirname(args.output)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)

    all_dfs = []
    for name, cid in TARGETS.items():
        all_dfs.append(fetch_target_data(name, cid, limit=args.limit))

    raw_df = pd.concat(all_dfs, ignore_index=True)
    raw_df.to_csv(args.output, index=False)
    print(f"\nSaved {len(raw_df)} total raw rows to {args.output}")


if __name__ == "__main__":
    main()
