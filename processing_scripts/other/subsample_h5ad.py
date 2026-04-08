#!/usr/bin/env python3

import argparse
from pathlib import Path
import numpy as np
import scanpy as sc


def downsample_h5ad(in_path: Path, out_dir: Path, n_cells: int, seed: int) -> Path:
    out_dir.mkdir(parents=True, exist_ok=True)

    adata = sc.read_h5ad(in_path)
    n_obs = adata.n_obs

    rng = np.random.default_rng(seed)

    if n_obs > n_cells:
        keep = rng.choice(n_obs, size=n_cells, replace=False)
        keep.sort()
        adata = adata[keep].copy()

    out_path = out_dir / in_path.name
    adata.write_h5ad(out_path, compression="gzip")
    return out_path


def main():
    ap = argparse.ArgumentParser(description="Downsample a single h5ad to N cells.")
    ap.add_argument("--input", required=True, type=Path, help="Input .h5ad file")
    ap.add_argument("--outdir", required=True, type=Path, help="Output directory")
    ap.add_argument("--n", default=100_000, type=int, help="Target number of cells")
    ap.add_argument("--seed", default=0, type=int, help="Random seed")
    args = ap.parse_args()

    if not args.input.exists():
        raise FileNotFoundError(f"Input file not found: {args.input}")
    if args.input.suffix != ".h5ad":
        raise ValueError(f"Input must be .h5ad: {args.input}")

    out_path = downsample_h5ad(args.input, args.outdir, args.n, args.seed)
    print(f"Saved: {out_path}")


if __name__ == "__main__":
    main()

