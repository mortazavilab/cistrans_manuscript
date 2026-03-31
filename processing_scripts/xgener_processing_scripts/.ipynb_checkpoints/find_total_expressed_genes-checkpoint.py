#!/usr/bin/env python3

import argparse
from pathlib import Path

import anndata as ad
import decoupler as dc
import numpy as np
import pandas as pd
import scanpy as sc

# ----------------------------- CONFIG -----------------------------

find_f1 = {
    "AJ": "B6AF1J", "NODJ": "B6NODF1J", "NZOJ": "B6NZOF1J", "WSBJ": "B6WSBF1J",
    "129S1J": "B6129S1F1J", "CASTJ": "B6CASTF1J", "PWKJ": "B6PWKF1J",
    "B6AF1J": "B6AF1J", "B6NODF1J": "B6NODF1J", "B6NZOF1J": "B6NZOF1J",
    "B6WSBF1J": "B6WSBF1J", "B6129S1F1J": "B6129S1F1J",
    "B6CASTF1J": "B6CASTF1J", "B6PWKF1J": "B6PWKF1J",
}

# ------------------------ HELPER FUNCTIONS ------------------------


def find_expressed_genes(
    genotype: str,
    pbulk: ad.AnnData,
    tpm_cutoff: float = 5.0,
) -> list[str]:
    """
    Determine expressed genes for a genotype using TPM from its F1 partner.

    Parameters
    ----------
    genotype : str
        Genotype for which expressed genes are being identified (founder or F1).
    pbulk : AnnData
        Pseudobulk subset for the current group (cell type or whole-sample).
    tpm_cutoff : float
        TPM threshold for calling a gene expressed.

    Returns
    -------
    expressed_genes : list of str
        Gene names considered expressed.
    """
    if genotype not in find_f1:
        return []

    f1 = find_f1[genotype]

    f1_pbulk = pbulk[pbulk.obs["Genotype"] == f1].copy()
    if f1_pbulk.n_obs == 0:
        return []

    if "psbulk_cells" in f1_pbulk.obs.columns:
        f1_pbulk = f1_pbulk[f1_pbulk.obs["psbulk_cells"] > 0].copy()
    if f1_pbulk.n_obs == 0:
        return []

    sc.pp.normalize_total(f1_pbulk, target_sum=1e6, inplace=True)

    f1_means = dc.pp.pseudobulk(
        f1_pbulk, sample_col="Genotype", groups_col=None, mode="mean"
    )
    means_df = f1_means.to_df()

    expressed_mask = (means_df > tpm_cutoff).any(axis=0)
    return expressed_mask[expressed_mask].index.tolist()


# --------------------------- MAIN FUNCTION ------------------------


def find_expressed_genes_analysis(
    tissue: str,
    resolution: str,
    base_pbulk_dir: Path,
    out_dir: Path,
    tpm_cutoff: float = 5.0,
) -> None:
    """
    Identify expressed genes from founder/F1 pseudobulks at specified resolution.

    For cell-type resolutions (subtype, celltype, general_celltype):
        expressed genes are determined per cell group and genotype.
    For resolution == "Mouse_Tissue_ID":
        all cell types are collapsed; expressed genes are at whole-sample level.
    """
    valid_resolutions = ["subtype", "celltype", "general_celltype", "Mouse_Tissue_ID"]
    if resolution not in valid_resolutions:
        raise ValueError(f"Resolution must be one of {valid_resolutions}, got '{resolution}'")

    # ---- Load pseudobulk AnnData ----
    if resolution == "Mouse_Tissue_ID":
        founder_pbulk_path = base_pbulk_dir / f"{tissue}_Founder_pseudobulk_by-Mouse_Tissue_ID.h5ad"
        f1_pbulk_path      = base_pbulk_dir / f"{tissue}_F1_pseudobulk_by-Mouse_Tissue_ID.h5ad"
    else:
        founder_pbulk_path = base_pbulk_dir / f"{tissue}_Founder_pseudobulk.h5ad"
        f1_pbulk_path      = base_pbulk_dir / f"{tissue}_F1_pseudobulk.h5ad"

    if not founder_pbulk_path.exists() or not f1_pbulk_path.exists():
        raise FileNotFoundError(
            f"Missing files:\n  {founder_pbulk_path}\n  {f1_pbulk_path}"
        )

    founder_pbulk = sc.read(founder_pbulk_path)
    f1_pbulk      = sc.read(f1_pbulk_path)

    # Merge pseudobulks
    pbulk_all = ad.concat([founder_pbulk, f1_pbulk], join="inner")

    if resolution != "Mouse_Tissue_ID" and resolution not in pbulk_all.obs.columns:
        raise ValueError(
            f"Column '{resolution}' not found in .obs. "
            f"Available columns: {list(pbulk_all.obs.columns)}"
        )

    # Drop low-quality cell groups
    if resolution != "Mouse_Tissue_ID":
        pbulk_all = pbulk_all[pbulk_all.obs[resolution] != "low quality"].copy()

    # ---- psbulk_counts threshold ----
    if "psbulk_counts" not in pbulk_all.obs.columns:
        raise KeyError("'psbulk_counts' column not found in pseudobulk .obs.")

    if resolution == "Mouse_Tissue_ID":
        counts_per_group = (
            pbulk_all.obs.groupby("Genotype")["psbulk_counts"].sum().reset_index()
        )
    else:
        counts_per_group = (
            pbulk_all.obs.groupby([resolution, "Genotype"])["psbulk_counts"]
            .sum()
            .reset_index()
        )

    profiles_to_keep = counts_per_group[counts_per_group["psbulk_counts"] >= 500_000]

    # ---- Determine groups to iterate over ----
    if resolution == "Mouse_Tissue_ID":
        shared_groups = ["ALL_SAMPLES"]
    else:
        founder_types = set(founder_pbulk.obs[resolution].unique())
        f1_types      = set(f1_pbulk.obs[resolution].unique())
        shared_groups = sorted(
            ct for ct in (founder_types & f1_types) if ct != "low quality"
        )

    print("Groups to process:", shared_groups)

    all_genotypes    = sorted(pbulk_all.obs["Genotype"].unique().tolist())
    genotypes_no_b6j = [g for g in all_genotypes if g != "B6J"]

    gene_list  = list(pbulk_all.var_names)
    rows_data  = []
    row_index  = []

    # ---- Main loops ----
    for group in shared_groups:
        print(f"\n===== {resolution}: {group} =====")

        if resolution == "Mouse_Tissue_ID":
            pbulk_group = pbulk_all.copy()
        else:
            pbulk_group = pbulk_all[pbulk_all.obs[resolution] == group].copy()
            if pbulk_group.n_obs == 0:
                print("  No samples — skipping.")
                continue

        for genotype in genotypes_no_b6j:
            expressed_genes = find_expressed_genes(
                genotype=genotype,
                pbulk=pbulk_group,
                tpm_cutoff=tpm_cutoff,
            )

            row = np.isin(pbulk_all.var_names, expressed_genes)
            rows_data.append(row)
            row_index.append((genotype, group))

            n = int(row.sum())
            print(f"  {genotype}: {n} expressed genes")

    # ---- Save output ----
    out_dir.mkdir(parents=True, exist_ok=True)

    if not rows_data:
        print("\n[NOTE] No expressed-gene rows collected; nothing written.")
        return

    expr_wide = pd.DataFrame(np.vstack(rows_data), columns=gene_list)

    if resolution == "Mouse_Tissue_ID":
        expr_wide.index = pd.MultiIndex.from_tuples(
            row_index, names=["Genotype", "Group"]
        )
        kept_genotypes = set(profiles_to_keep["Genotype"])
        mask = [g in kept_genotypes for (g, _) in expr_wide.index]
    else:
        expr_wide.index = pd.MultiIndex.from_tuples(
            row_index, names=["Genotype", resolution.capitalize()]
        )
        pairs_to_keep = set(zip(profiles_to_keep["Genotype"], profiles_to_keep[resolution]))
        mask = expr_wide.index.isin(pairs_to_keep)

    expr_subset = expr_wide[mask]

    out_path = out_dir / f"{tissue}_{resolution}_expressed_genes_results.csv"
    expr_subset.to_csv(out_path)
    print(f"\nSaved expressed genes → {out_path}")


# --------------------------- CLI PARSING --------------------------


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description=(
            "Identify expressed genes from founder/F1 pseudobulks at a given resolution, "
            "using TPM-normalized F1 data as the expression reference. "
            "When resolution='Mouse_Tissue_ID', all cell types are pooled."
        )
    )
    p.add_argument("-t", "--tissue",     required=True, help="Tissue type to analyze")
    p.add_argument(
        "-r", "--resolution",
        required=True,
        choices=["subtype", "celltype", "general_celltype", "Mouse_Tissue_ID"],
        help="Resolution level for analysis.",
    )
    p.add_argument(
        "--tpm_cutoff",
        type=float,
        default=5.0,
        help="TPM threshold for calling a gene expressed (default: 5.0).",
    )
    p.add_argument(
        "--pbulk_path",
        default=(
            "/dfs9/seyedam-lab/weberrl/crsp_transfer/ryantransfer/"
            "F1_IGVF/standard_processing/anndatas/subtype_pseudobulks"
        ),
        help="Directory containing pseudobulk .h5ad files.",
    )
    p.add_argument(
        "--out_dir",
        default=(
            "/dfs9/seyedam-lab/weberrl/crsp_transfer/ryantransfer/"
            "F1_IGVF/Analysis/Differential_gene_analysis/DEG_results"
        ),
        help="Output directory for results.",
    )
    return p.parse_args()


# ------------------------------ MAIN ------------------------------


if __name__ == "__main__":
    args = parse_args()
    find_expressed_genes_analysis(
        tissue=args.tissue,
        resolution=args.resolution,
        base_pbulk_dir=Path(args.pbulk_path),
        out_dir=Path(args.out_dir),
        tpm_cutoff=args.tpm_cutoff,
    )