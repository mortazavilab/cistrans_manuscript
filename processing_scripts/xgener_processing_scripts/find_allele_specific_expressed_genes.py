#!/usr/bin/env python3

import argparse
from pathlib import Path

import pandas as pd
import scanpy as sc
import anndata as ad


ALT_STRAINS = [
    "129S1_SvImJ",
    "A_J",
    "CAST_EiJ",
    "NOD_ShiLtJ",
    "NZO_HlLtJ",
    "PWK_PhJ",
    "WSB_EiJ",
]


def build_adata(counts_df: pd.DataFrame, metadata_df: pd.DataFrame) -> ad.AnnData:
    counts = counts_df.set_index("Unnamed: 0")
    meta = metadata_df.set_index("Unnamed: 0")
    meta = meta.loc[counts.index]
    return ad.AnnData(X=counts.values, obs=meta, var=pd.DataFrame(index=counts.columns))


def compute_expressed_genes(
    df: pd.DataFrame, pbulk_mean: ad.AnnData, n: float
) -> tuple[pd.DataFrame, pd.DataFrame]:
    results = []
    rows_for_boolean_table = {}

    for subtype in pbulk_mean.obs["subtype"].unique():
        if subtype == "pbulk":
            dft = df.copy()
        else:
            mask = df["Unnamed: 0"].str.contains(subtype, na=False)
            dft = df[mask]

        if dft.empty:
            results.append((subtype, 0))
            rows_for_boolean_table[subtype] = pd.Series(False, index=df.columns.drop("Unnamed: 0"))
            continue

        numeric_df = dft.set_index("Unnamed: 0").select_dtypes(include="number")
        expressed_mask = numeric_df.mean(axis=0) > n

        results.append((subtype, expressed_mask.sum()))
        rows_for_boolean_table[subtype] = expressed_mask

    summary_df = pd.DataFrame(results, columns=["subtype", f"n_genes_mean_gt{n}"])
    expressed_table = pd.DataFrame(rows_for_boolean_table).T

    return summary_df, expressed_table


def process_tissue(tissue: str, inputs_root: Path, output_dir: Path, n: float):
    inputs_path = Path(inputs_root) / tissue
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    print(f"Processing tissue: {tissue}")
    print(f"Input dir:  {inputs_path}")
    print(f"Output dir: {output_dir}")
    print(f"Expression threshold (n): {n}")

    for strain in ALT_STRAINS:
        print(f"  Strain: {strain}")

        df_path   = inputs_path / f"{strain}_xgener_input_dataframe.csv"
        meta_path = inputs_path / f"{strain}_xgener_input_metadata.csv"

        df       = pd.read_csv(df_path)
        metadata = pd.read_csv(meta_path)

        adata      = build_adata(df, metadata)
        pbulk_mean = sc.get.aggregate(adata, by=["subtype", "Genotype", "Allele"], func="mean")

        summary_df, expressed_table = compute_expressed_genes(df, pbulk_mean, n)

        summary_df.to_csv(output_dir / f"{strain}_summary_genes_gt{n}.csv", index=False)
        expressed_table.to_csv(output_dir / f"{strain}_boolean_expressed_matrix.csv")

        print(f"    Saved: {strain}")


def parse_args():
    p = argparse.ArgumentParser(description="Compute gene expression filters for xgeneR pseudobulk input.")
    p.add_argument("-t", "--tissue",       required=True, help="Tissue name, e.g. Heart")
    p.add_argument("-i", "--inputs-root",  required=True, help="Directory containing tissue subfolders")
    p.add_argument("-o", "--output-dir",   required=True, help="Where to write output tables")
    p.add_argument(
        "-n", "--threshold",
        type=float,
        default=10.0,
        help="Mean expression threshold for calling a gene expressed (default: 10.0)",
    )
    return p.parse_args()


if __name__ == "__main__":
    args = parse_args()
    process_tissue(
        tissue=args.tissue,
        inputs_root=args.inputs_root,
        output_dir=args.output_dir,
        n=args.threshold,
    )
