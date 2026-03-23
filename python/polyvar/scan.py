"""
Genome-wide PolyVAR scan using pgenlib (PLINK2 .pgen) and REGENIE LOCO predictions.
"""

import gzip
import numpy as np
import pandas as pd
from pathlib import Path
from typing import Optional, Literal
from .core import PolyVAR, rint_transform, excess_kurtosis, compute_bin_boundaries

__all__ = ["polyvar_scan"]

def polyvar_scan(
    pheno_file:   str,
    pheno_name:   str,
    loco_file:    str,
    pgen_prefix:  str,
    out_prefix:   str,
    method:       Literal["Omni", "KW", "F"] = "Omni",
    batch_size:   int   = 2000,
    K:            int   = 50,
    min_group:    int   = 100,
    kurt_thresh:  float = 3.0,
    maf_min:      float = 0.001,
    alpha_out:    float = 1.0,
    chroms:       Optional[list] = None,
) -> str:
    """Genome-wide PolyVAR vQTL scan.

    Reads REGENIE Step 1 LOCO predictions and PLINK2 pgen genotype files,
    runs the PolyVAR batch scan chromosome by chromosome.

    Parameters
    ----------
    pheno_file   : TSV with columns FID, IID, <pheno_name>, ...
    pheno_name   : Name of phenotype column
    loco_file    : REGENIE LOCO prediction TSV (cols: FID, IID, chr1_pred, ...)
    pgen_prefix  : Prefix of PLINK2 .pgen/.pvar/.psam files
    out_prefix   : Output prefix; writes <out_prefix>.tsv.gz
    method       : "Omni" (default), "KW", or "F"
    batch_size   : Variants per batch (default 2000)
    K            : Quantile bins for KW approximation (default 50)
    min_group    : Adaptive collapse threshold (default 100)
    kurt_thresh  : Kurtosis threshold for Omni (default 3.0)
    maf_min      : Minimum MAF filter (default 0.001)
    alpha_out    : Output p-value threshold (default 1.0 = all)
    chroms       : Chromosomes to scan (default 1-22)

    Returns
    -------
    str : Path to output file

    Notes
    -----
    **Post-vQTL analysis**: do not use method='Omni' for conditional tests.
    Use method='KW' or method='F' directly for post-hoc analyses.

    Requires pgenlib: pip install pgenlib
    """
    try:
        import pgenlib
    except ImportError:
        raise ImportError(
            "pgenlib is required for genome-wide scans. "
            "Install with: pip install pgenlib"
        )

    if chroms is None:
        chroms = list(range(1, 23))

    print(f"[polyvar] Method: PolyVAR-{method}")

    # ── Load phenotype ────────────────────────────────────────────────────────
    print(f"[polyvar] Loading phenotype: {pheno_name}")
    pheno = pd.read_csv(pheno_file, sep="\t")
    y_raw = pheno[pheno_name].values.astype(float)
    iids  = pheno["IID"].values
    mask  = np.isfinite(y_raw)
    y_raw = y_raw[mask]; iids = iids[mask]
    n     = len(y_raw)
    print(f"  n = {n:,} individuals")

    y_rint = rint_transform(y_raw)
    kurt   = excess_kurtosis(y_raw)
    print(f"  Excess kurtosis: {kurt:.3f}")
    if method == "Omni":
        sel = "KW" if kurt > kurt_thresh else "F"
        print(f"  Omni selects: {sel}")

    # ── Load LOCO predictions ─────────────────────────────────────────────────
    print(f"[polyvar] Loading LOCO predictions")
    loco = pd.read_csv(loco_file, sep="\t")
    loco = loco.set_index("IID").loc[iids]

    # Bin boundaries from chr1 baseline residual
    col1 = "chr1_pred"
    r1   = y_rint - loco[col1].values
    boundaries = compute_bin_boundaries(np.abs(r1), K)

    # ── Open output ───────────────────────────────────────────────────────────
    out_file = f"{out_prefix}.tsv.gz"
    pv_model = PolyVAR(method=method, min_group=min_group,
                       K=K, kurt_thresh=kurt_thresh)

    with gzip.open(out_file, "wt") as fout:
        fout.write("CHR\tSNP\tPOS\tA1\tA2\tMAF\t"
                   "BETA\tDELTA\tP_VAR\tP_MEAN\tMETHOD\n")

        total_snps = 0

        for chrom in chroms:
            print(f"[polyvar] Chromosome {chrom}")
            loco_col = f"chr{chrom}_pred"
            if loco_col not in loco.columns:
                print(f"  skipping (no LOCO column {loco_col})")
                continue

            loco_r = y_rint - loco[loco_col].values

            # Open pgen
            pgen_path = f"{pgen_prefix}{chrom}"
            try:
                pvar = pgenlib.PvarReader(f"{pgen_path}.pvar")
                pgen = pgenlib.PgenReader(
                    f"{pgen_path}.pgen",
                    pvar=pvar,
                    sample_ct=n
                )
            except Exception as e:
                print(f"  Error opening {pgen_path}: {e}")
                continue

            n_vars = pgen.get_variant_ct()
            print(f"  {n_vars:,} variants")

            for start in range(0, n_vars, batch_size):
                end = min(start + batch_size, n_vars)
                B   = end - start

                # Read dosages
                G_dos = np.zeros((n, B), dtype=np.float32)
                for bi in range(B):
                    pgen.read_hardcalls(G_dos[:, bi], start + bi)

                # MAF filter
                maf_vec = np.minimum(G_dos.mean(0) / 2, 1 - G_dos.mean(0) / 2)
                keep    = maf_vec >= maf_min
                if not keep.any():
                    continue

                G_dos   = G_dos[:, keep]
                maf_k   = maf_vec[keep]
                B2      = G_dos.shape[1]

                # Standardise
                p2    = 2 * maf_k
                denom = np.sqrt(2 * maf_k * (1 - maf_k))
                Gstar = (G_dos - p2) / denom
                G2c   = Gstar**2 - 1
                G_int = np.round(G_dos).astype(int)

                # Batch test
                res = pv_model.batch(
                    loco_r, y_raw, Gstar, G2c, G_int, boundaries
                )

                # Write output
                keep_idx = np.where(res["p_var"] <= alpha_out)[0]
                for bi in keep_idx:
                    var_info = pvar.get_variant(start + np.where(keep)[0][bi])
                    fout.write(
                        f"{chrom}\t{var_info['id']}\t{var_info['pos']}\t"
                        f"{var_info['alt']}\t{var_info['ref']}\t"
                        f"{maf_k[bi]:.5f}\t"
                        f"{res['beta_hat'][bi]:.6f}\t"
                        f"{res['delta_hat'][bi]:.6f}\t"
                        f"{res['p_var'][bi]:.5e}\t"
                        f"{res['p_mean'][bi]:.5e}\t"
                        f"{res['method_used']}\n"
                    )
                total_snps += B2

            pgen.close()

    print(f"[polyvar] Done. Total SNPs tested: {total_snps:,}")
    print(f"[polyvar] Output: {out_file}")
    return out_file
