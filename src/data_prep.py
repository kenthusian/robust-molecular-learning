"""Data preparation script: cleans ChEMBL / BindingDB data and creates splits.

Planned responsibilities:
- Load raw CSV files from `data/raw/`.
- Clean and standardize SMILES strings (remove salts/duplicates/invalid entries).
- Generate Random and Bemis-Murcko Scaffold train/val/test splits.
- Save processed files to `data/processed/`.
"""


def main() -> None:
    raise NotImplementedError("TODO: Implement data cleaning and split generation.")


if __name__ == "__main__":
    main()
