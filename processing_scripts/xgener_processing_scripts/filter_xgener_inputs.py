#!/usr/bin/env python3
import argparse
import os

import numpy as np
import pandas as pd


ALT_STRAINS = [
    "129S1_SvImJ",
    "A_J",
    "CAST_EiJ",
    "NOD_ShiLtJ",
    "NZO_HlLtJ",
    "PWK_PhJ",
    "WSB_EiJ",
]

strain_short_dict = {
    "A_J":        "AJ",
    "NOD_ShiLtJ": "NODJ",
    "NZO_HlLtJ":  "NZOJ",
    "WSB_EiJ":    "WSBJ",
    "129S1_SvImJ":"129S1J",
    "CAST_EiJ":   "CASTJ",
    "PWK_PhJ":    "PWKJ",
}


def filter_strain(
    tissue: str,
    base_path: str,
    total_expression_filter_path: str,
    ase_filter_path: str,
    strain: str,
    lvl: str,
) -> None:
    strain_short = strain_short_dict[strain]
    lvl_lower = lvl.lower()
    print(f"\n=== Processing {strain} ({strain_short}) ===")

    # ---- Load inputs ----
    ase_filter_df = pd.read_csv(f"{ase_filter_path}/{tissue}/{strain}_boolean_expressed_matrix.csv")
    total_filter_df = pd.read_csv(f"{total_expression_filter_path}/{tissue}_subtype_expressed_genes_results.csv")
    total_filter_df[lvl] = total_filter_df[lvl].str.replace(" ", "_")

    df   = pd.read_csv(f"{base_path}/{tissue}/{strain}_xgener_input_dataframe.csv").set_index("Unnamed: 0")
    meta = pd.read_csv(f"{base_path}/{tissue}/{strain}_xgener_input_metadata.csv").set_index("Unnamed: 0")

    filter_catch = []

    for celltype in ase_filter_df["Unnamed: 0"].unique():
        print(f"  → {lvl}: {celltype}")

        subtype_total = (
            total_filter_df
            .loc[(total_filter_df["Genotype"] == strain_short) &
                 (total_filter_df[lvl] == celltype)]
            .drop(columns=["Genotype", lvl])
        )

        subtype_ase = (
            ase_filter_df
            .loc[ase_filter_df["Unnamed: 0"] == celltype]
            .drop(columns=["Unnamed: 0"])
        )

        if subtype_total.empty or subtype_ase.empty:
            print("    [SKIP] No cells or no expressed genes")
            continue

        mask_total = subtype_total.iloc[0]
        mask_ase   = subtype_ase.iloc[0]

        shared_genes = mask_ase[mask_ase].index.intersection(mask_total[mask_total].index).tolist()
        print(f"    {len(shared_genes)} shared expressed genes")

        valid_indices = meta.index[meta[lvl_lower] == celltype]
        df_ct = df.loc[df.index.intersection(valid_indices)].copy()

        df_ct.loc[:, ~df_ct.columns.isin(shared_genes)] = np.nan
        filter_catch.append(df_ct)

    if not filter_catch:
        print(f"  [ERROR] No subtypes retained for strain {strain}")
        return

    # ---- Merge and write outputs ----
    df_filtered = pd.concat(filter_catch)
    df_filtered.dropna(axis=1, how="all", inplace=True)
    meta_filtered = meta.loc[df_filtered.index]

    print(f"  Filter complete: {df_filtered.shape[0]} rows, {df_filtered.shape[1]} genes")

    outdir = f"{base_path}/filtered/{tissue}"
    os.makedirs(outdir, exist_ok=True)

    df_outfile   = f"{outdir}/{strain}_xgener_input_dataframe_FILTERED.csv"
    meta_outfile = f"{outdir}/{strain}_xgener_input_metadata_FILTERED.csv"

    df_filtered.to_csv(df_outfile)
    meta_filtered.to_csv(meta_outfile)

    print(f"  Saved dataframe → {df_outfile}")
    print(f"  Saved metadata  → {meta_outfile}")


def main():
    parser = argparse.ArgumentParser(description="Filter xgeneR inputs for all ALT strains.")
    parser.add_argument("-t", "--tissue",       required=True, help="Tissue name")
    parser.add_argument("-b", "--base_path",    required=True, help="Base path to input subtype xgeneR directory")
    parser.add_argument("-e", "--total_expression_filtered_path", required=True,
                        help="Path to total gene expression filter results directory")
    parser.add_argument("-a", "--ase_filtered_path", required=True,
                        help="Path to ASE boolean filtered directory")
    parser.add_argument("--lvl", default="Subtype",
                        help="Cell-type level column name in filter files (default: Subtype)")
    args = parser.parse_args()

    for strain in ALT_STRAINS:
        filter_strain(
            tissue=args.tissue,
            base_path=args.base_path,
            total_expression_filter_path=args.total_expression_filtered_path,
            ase_filter_path=args.ase_filtered_path,
            strain=strain,
            lvl=args.lvl,
        )


if __name__ == "__main__":
    main()
