#!/usr/bin/env python3
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import scanpy as sc
import decoupler as dc
import anndata as ad
import traceback


strain_short_dict = {
    "A_J": "AJ",
    "NOD_ShiLtJ": "NODJ",
    "NZO_HlLtJ": "NZOJ",
    "WSB_EiJ": "WSBJ",
    "129S1_SvImJ": "129S1J",
    "CAST_EiJ": "CASTJ",
    "PWK_PhJ": "PWKJ",
}


def build_paths(base_dir: Path, tissue: str, strain: str):
    tissue_path = base_dir / tissue
    f1_path     = tissue_path / f"{strain}_{tissue}_F1_ASE.h5ad"
    founder_path= tissue_path / f"{strain}_{tissue}_Founder_ASE.h5ad"
    return f1_path, founder_path


def _normalize_group_cols(df: pd.DataFrame, cols):
    """Coerce given columns to clean strings with underscores; ignore if missing."""
    for c in cols:
        if c in df.columns:
            df[c] = (
                df[c]
                .astype(str)
                .str.strip()
                .str.replace(" ", "_", regex=False)
            )
    return df


def process_one_strain(tissue: str, strain: str, ct_level: str, base_dir: Path, outdir: Path, b6j_source: str) -> bool:
    """
    Returns True if outputs were written, False if skipped.
    """
    strain_short = strain_short_dict[strain]

    f1_path, founder_path = build_paths(base_dir, tissue, strain)
    if not f1_path.exists() or not founder_path.exists():
        print(f"[SKIP] Missing file(s) for strain={strain}. "
              f"F1 exists? {f1_path.exists()} | Founder exists? {founder_path.exists()}")
        return False

    # ===================== F1 =====================
    adata = sc.read(f1_path)
    dup = adata.obs.columns[adata.obs.columns.duplicated()].tolist()
    if dup:
        print(f"[ERROR] Duplicate obs columns in F1 {strain} {tissue}: {dup}")

    if ct_level not in adata.obs.columns:
        print(f"[ERROR] ct-level column '{ct_level}' not found in .obs for {strain} {tissue}. Available columns: {list(adata.obs.columns)}")
        return False

    adata = adata[:, adata.var['chromosome'] != 'chrX'].copy()

    # Save pure B6J cells (used depending on --b6j_source mode)
    f1_b6j_adata = adata[adata.obs['Genotype'] == 'B6J'].copy()
    # Mark F1 B6J cells with dataset source
    f1_b6j_adata.obs['dataset_source'] = 'F1'

    # Drop B6J from heterozygote F1 pseudobulk
    adata = adata[adata.obs['Genotype'] != 'B6J'].copy()

    # map Allele to H1/H2 in F1
    adata.var['Allele'] = np.where(adata.var['allele'] == 'B6J', 'H1', 'H2')

    # preprocess obs
    adata_t = adata.copy()
    # keep_cols = ["Mouse_Tissue_ID", ct_level]
    keep_cols = ["Mouse_Tissue_ID"]
    if ct_level != "Mouse_Tissue_ID":
        keep_cols.append(ct_level)

    if "subtype" in adata.obs.columns and "subtype" not in keep_cols:
        keep_cols.append("subtype")
    adata_t.obs = adata.obs[keep_cols].copy()

    if ct_level in adata_t.obs.columns:
        adata_t.obs[ct_level] = (
            adata_t.obs[ct_level].astype(str).str.strip().str.replace(" ", "_", regex=False)
        )
    if "subtype" in adata_t.obs.columns:
        adata_t.obs["subtype"] = (
            adata_t.obs["subtype"].astype(str).str.strip().str.replace(" ", "_", regex=False)
        )

    adata_t = adata_t[adata_t.obs[ct_level].notna()].copy()

    # counts before pseudobulk
    f1_h1_count = (adata_t[:, adata_t.var['allele'] == 'B6J'].X.sum(axis=0) > 0).A1.sum()
    f1_h2_count = (adata_t[:, adata_t.var['allele'] != 'B6J'].X.sum(axis=0) > 0).A1.sum()

    # pseudobulk F1
    pbulk = dc.pp.pseudobulk(adata_t, sample_col="Mouse_Tissue_ID", groups_col=ct_level, empty=True)

    meta_by_mouse = (
        adata.obs[["Mouse_Tissue_ID", "Sex", "Genotype"]]
        .drop_duplicates("Mouse_Tissue_ID")
        .set_index("Mouse_Tissue_ID")
    )
    pbulk.obs = pbulk.obs.join(meta_by_mouse, on="Mouse_Tissue_ID")

    obs_full = adata.obs[["Mouse_Tissue_ID", "Sex", "Genotype", "subtype", "celltype", "general_celltype"]].copy()
    obs_full = _normalize_group_cols(obs_full, ["subtype", "celltype", "general_celltype"])
    lookup_cols = [c for c in ["subtype", "celltype", "general_celltype"] if c in obs_full.columns and c != ct_level]
    lookup_df = obs_full.drop_duplicates([ct_level])[[ct_level] + lookup_cols].set_index(ct_level)
    pbulk.obs = pbulk.obs.join(lookup_df, on=ct_level)

    shared_genes = (
        pbulk.var.groupby('gene_name_unmodified').size()
              .rename('n').reset_index().query('n > 1')['gene_name_unmodified'].tolist()
    )

    pbulk_filt = pbulk[:, pbulk.var['gene_name_unmodified'].isin(shared_genes)].copy()

    # split H1 vs H2
    pbulk_B6J = pbulk_filt[:, pbulk_filt.var['Allele'] == 'H1'].copy()
    pbulk_B6J.var.index = pbulk_B6J.var['gene_name_unmodified']
    pbulk_B6J.obs['Allele'] = 'H1'

    pbulk_ALT = pbulk_filt[:, pbulk_filt.var['Allele'] == 'H2'].copy()
    pbulk_ALT.var.index = pbulk_ALT.var['gene_name_unmodified']
    pbulk_ALT.obs['Allele'] = 'H2'

    assert set(pbulk_B6J.obs_names) == set(pbulk_ALT.obs_names)
    assert set(pbulk_B6J.var_names) == set(pbulk_ALT.var_names)

    pbulk_ALT = pbulk_ALT[pbulk_B6J.obs_names, pbulk_B6J.var_names].copy()

    pbulk_B6J.obs.index = pbulk_B6J.obs.index + '_' + pbulk_B6J.obs['Allele']
    pbulk_ALT.obs.index = pbulk_ALT.obs.index + '_' + pbulk_ALT.obs['Allele']

    f1_df_concat  = pd.concat([pbulk_B6J.to_df(), pbulk_ALT.to_df()], axis=0)
    f1_obs_concat = pd.concat([pbulk_B6J.obs,     pbulk_ALT.obs],     axis=0)
    
    # Add dataset column for F1 data
    f1_obs_concat['dataset'] = 'F1'

    # ===================== Founder =====================
    P_adata = sc.read(founder_path)
    if ct_level not in P_adata.obs.columns:
        print(f"[ERROR] ct-level column '{ct_level}' not found in Founder .obs for {strain} {tissue}. Available columns: {list(P_adata.obs.columns)}")
        return False

    P_adata = P_adata[:, P_adata.var['chromosome'] != 'chrX'].copy()
    
    # Mark Founder cells with dataset source
    P_adata.obs['dataset_source'] = 'Founder'

    # ===================== B6J handling (founder / f1 / both) =====================
    if b6j_source == "founder":
        pass  # keep founder B6J cells

    elif b6j_source == "f1":
        P_adata = P_adata[P_adata.obs['Genotype'] != 'B6J'].copy()
        P_adata = ad.concat([P_adata, f1_b6j_adata], axis=0, join = 'outer', merge = 'unique')

    elif b6j_source == "both":
        P_adata = ad.concat([P_adata, f1_b6j_adata], axis=0, join = 'outer', merge = 'unique')
        
    else:
        raise ValueError(f"Unknown b6j_source option: {b6j_source}")

    # map P1/P2 in founders
    P_adata.var['Allele'] = np.where(P_adata.var['allele'] == 'B6J', 'P1', 'P2')

    P_adata_t = P_adata.copy()
    # P_keep_cols = ["Mouse_Tissue_ID", ct_level]
    P_keep_cols = ["Mouse_Tissue_ID"]
    if ct_level != "Mouse_Tissue_ID":
        P_keep_cols.append(ct_level)

    if "subtype" in P_adata.obs.columns and "subtype" not in P_keep_cols:
        P_keep_cols.append("subtype")
    if "dataset_source" in P_adata.obs.columns and "dataset_source" not in P_keep_cols:
        P_keep_cols.append("dataset_source")
    P_adata_t.obs = P_adata.obs[P_keep_cols].copy()

    if ct_level in P_adata_t.obs.columns:
        P_adata_t.obs[ct_level] = (
            P_adata_t.obs[ct_level].astype(str).str.strip().str.replace(" ", "_", regex=False)
        )

    P_adata_t = P_adata_t[P_adata_t.obs[ct_level].notna()].copy()

    founder_p1_count = (P_adata[:, P_adata.var['allele'] == 'B6J'].X.sum(axis=0) > 0).A1.sum()
    founder_p2_count = (P_adata[:, P_adata.var['allele'] != 'B6J'].X.sum(axis=0) > 0).A1.sum()

    P_pbulk = dc.pp.pseudobulk(P_adata_t, sample_col="Mouse_Tissue_ID", groups_col=ct_level, empty=True)

    P_meta_by_mouse = (
        P_adata.obs[["Mouse_Tissue_ID", "Sex", "Genotype"]]
        .drop_duplicates("Mouse_Tissue_ID")
        .set_index("Mouse_Tissue_ID")
    )
    P_pbulk.obs = P_pbulk.obs.join(P_meta_by_mouse, on="Mouse_Tissue_ID")

    P_obs_full = P_adata.obs[["Mouse_Tissue_ID", "Sex", "Genotype", "subtype", "celltype", "general_celltype", "dataset_source"]].copy()
    P_obs_full = _normalize_group_cols(P_obs_full, ["subtype", "celltype", "general_celltype"])
    lookup_cols = [c for c in ["subtype", "celltype", "general_celltype"] if c in P_obs_full.columns and c != ct_level]
    lookup_df = P_obs_full.drop_duplicates([ct_level])[[ct_level] + lookup_cols].set_index(ct_level)
    P_pbulk.obs = P_pbulk.obs.join(lookup_df, on=ct_level)

    P_shared_genes = (
        P_pbulk.var.groupby('gene_name_unmodified').size()
               .rename('n').reset_index()
               .query('n > 1')['gene_name_unmodified'].tolist()
    )

    keep_genes_all_alleles = list(set(P_shared_genes) & set(shared_genes))
    P_pbulk_filt = P_pbulk[:, P_pbulk.var['gene_name_unmodified'].isin(keep_genes_all_alleles)].copy()

    # Split into P1/P2
    P1_adata = P_pbulk_filt[P_pbulk_filt.obs['Genotype'] == 'B6J'].copy()
    P1_adata_allele = P1_adata[:, P1_adata.var['allele'] == 'B6J'].copy()
    P1_adata_allele.var.index = P1_adata_allele.var['gene_name_unmodified']
    P1_adata_allele.obs['Allele'] = 'P1'
    
    # Determine dataset for P1 (B6J) based on dataset_source if available
    if 'dataset_source' in P1_adata_allele.obs.columns:
        # Use the dataset_source from the cells (handles F1 vs Founder origin)
        # For pseudobulk samples with mixed sources, take the first non-null value
        P1_adata_allele.obs['dataset'] = P1_adata_allele.obs['dataset_source']
    else:
        P1_adata_allele.obs['dataset'] = 'Founder'
    
    P1_adata_allele.obs.index = P1_adata_allele.obs.index.astype(str) + '_' + P1_adata_allele.obs['Allele'].astype(str)

    P2_adata = P_pbulk_filt[P_pbulk_filt.obs['Genotype'] == strain_short].copy()
    P2_adata_allele = P2_adata[:, P2_adata.var['allele'] == strain].copy()
    P2_adata_allele.var.index = P2_adata_allele.var['gene_name_unmodified']
    P2_adata_allele.obs['Allele'] = 'P2'
    
    # P2 is always from Founder (non-B6J strain)
    P2_adata_allele.obs['dataset'] = 'Founder'
    
    P2_adata_allele.obs.index = P2_adata_allele.obs.index.astype(str) + '_' + P2_adata_allele.obs['Allele'].astype(str)

    P1_df  = P1_adata_allele.to_df()
    P2_df  = P2_adata_allele.to_df()
    P1_obs = P1_adata_allele.obs.copy()
    P2_obs = P2_adata_allele.obs.copy()

    common_cols = [c for c in f1_df_concat.columns if c in P1_df.columns and c in P2_df.columns]
    if not common_cols:
        print(f"[SKIP] No shared columns across P1, P2, F1 for strain={strain}")

    P1_part = P1_df[common_cols]
    P2_part = P2_df[common_cols]
    F1_part = f1_df_concat[common_cols]

    all_df   = pd.concat([P1_part, P2_part, F1_part], axis=0, ignore_index=False)
    all_meta = pd.concat([P1_obs,  P2_obs,  f1_obs_concat], axis=0)

    all_df   = all_df.dropna(axis=1, how='all')
    all_meta = all_meta.dropna(axis=1, how='all')

    outdir_full = outdir / tissue
    outdir_full.mkdir(parents=True, exist_ok=True)

    df_path   = outdir_full / f"{strain}_xgener_input_dataframe.csv"
    meta_path = outdir_full / f"{strain}_xgener_input_metadata.csv"

    all_df.to_csv(df_path)
    all_meta.to_csv(meta_path)

    print(f"[OK] Wrote: {df_path.name} and {meta_path.name}")

    counts_df = pd.DataFrame([{
        "tissue": tissue,
        "strain": strain,
        "p1": founder_p1_count,
        "p2": founder_p2_count,
        "h1": f1_h1_count,
        "h2": f1_h2_count
    }])
    counts_df.index = ["expressed_genes"]

    counts_path = outdir_full / f"{strain}_n_expressed_genes.csv"
    counts_df.to_csv(counts_path)

    return True


def main():
    parser = argparse.ArgumentParser(description="Build xgener input CSVs for all strains in strain_short_dict.")
    parser.add_argument("-t", "--tissue", required=True, help="Tissue name (e.g., Heart)")
    parser.add_argument("--ct-level", default="subtype", help="Column to group for pseudobulk (default: subtype)")

    parser.add_argument(
        "--b6j_source",
        choices=["founder", "f1", "both"],   # <-- UPDATED
        default="founder",
        help="Which dataset provides B6J reference for parental panel: "
             "'founder' (default), 'f1' (use only F1 B6J), 'both' (include both)."
    )

    parser.add_argument(
        "--base-dir",
        default="/share/crsp/lab/seyedam/weberrl/F1_IGVF/allele_specific_processing/tissue_ASE_adatas_processed",
        help="Base directory containing per-tissue .h5ad files"
    )
    parser.add_argument(
        "--outdir",
        default="/share/crsp/lab/seyedam/weberrl/F1_IGVF/allele_specific_processing/xgeneR_inputs",
        help="Directory to write outputs"
    )
    args = parser.parse_args()

    tissue   = args.tissue
    ct_level = args.ct_level
    base_dir = Path(args.base_dir)
    outdir   = Path(args.outdir)
    b6j_source = args.b6j_source

    print(f"Tissue={tissue} | ct_level={ct_level} | B6J_source={b6j_source}")
    print(f"Input base: {base_dir}")
    print(f"Output dir: {outdir}")

    wrote_any = False
    for strain in strain_short_dict.keys():
        try:
            ok = process_one_strain(tissue=tissue,
                                    strain=strain,
                                    ct_level=ct_level,
                                    base_dir=base_dir,
                                    outdir=outdir,
                                    b6j_source=b6j_source)
            wrote_any = wrote_any or ok
        except Exception as e:
            import sys, traceback
            print(f"[ERROR] {strain}: {e}")
            print(traceback.format_exc())
            sys.stdout.flush()
            sys.stderr.flush()

        # except Exception as e:
        #     print(f"[ERROR] Strain={strain}: {e}")

    if not wrote_any:
        print("[NOTE] No outputs were written (all strains skipped or errored).")


if __name__ == "__main__":
    main()
