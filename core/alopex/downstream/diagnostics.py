"""Chromosome counts and TSS profiles that preserve cell membership and missing values."""
from __future__ import annotations

import sys
_LOADED_MODULE_CODE = sys._getframe().f_code

import numpy as np
import pandas as pd
from scipy import sparse
from . import matrix

CHROMOSOME_INFO = "Chromosome_QC_Information.csv"


def tss_intervals(path, reference, host_contigs):
    """Validate the original gene and bin memberships before indexing intervals on the primary nuclear reference."""
    columns = {0: "chrom", 1: "start", 2: "end", 6: "gene", 8: "offset"}
    try:
        frame = pd.concat(matrix.bed_blocks(path, columns, {"start": np.int64, "end": np.int64,
                                                            "offset": np.int32}), ignore_index=True)
    except pd.errors.ParserError as exc:
        raise ValueError(f"TSS BED must have at least 9 columns: {path}") from exc
    if frame.empty:
        raise ValueError(f"TSS BED contains no intervals: {path}")
    if (frame.start < 0).any() or (frame.end <= frame.start).any():
        raise ValueError(f"TSS BED must contain nonempty nonnegative intervals: {path}")
    if frame.gene.str.strip().eq("").any():
        raise ValueError(f"TSS BED contains an empty gene_id: {path}")
    lengths = pd.Series(reference.reference_bp_length.to_numpy(), index=reference.reference_seq_name,
                        dtype="Int64")
    limits = frame.chrom.map(lengths)
    clipped = (frame.start < limits) & (frame.end > limits)
    frame.loc[clipped, "end"] = limits[clipped].to_numpy(dtype=np.int64)
    if frame.duplicated(["chrom", "start", "end", "gene"]).any():
        raise ValueError(f"TSS BED contains duplicate gene/bin membership: {path}")
    if frame.duplicated(["gene", "offset"]).any():
        raise ValueError(f"TSS BED assigns multiple intervals to the same gene/offset: {path}")
    keys = ["chrom", "start", "end"]
    frame = frame.loc[frame.chrom.isin(host_contigs) & (frame.start < limits), [*keys, "offset"]]
    # Assign interval row IDs by first appearance. Each gene and bin membership contributes separately.
    bins = frame.groupby(keys, sort=False).ngroup().to_numpy(dtype=np.int64)
    regions = frame.loc[~pd.Index(bins).duplicated(), keys].reset_index(drop=True)
    codes, offsets = pd.factorize(frame.offset, sort=True)
    membership = sparse.csr_matrix((np.ones(len(frame), dtype=np.int64), (bins, codes)),
                                   shape=(len(regions), len(offsets)))
    index = {
        chrom: matrix.interval_lookup(rows.start.to_numpy(), rows.end.to_numpy(), rows.index.to_numpy())
        for chrom, rows in regions.groupby("chrom", sort=False)
    }
    return index, membership, np.asarray(offsets, dtype=np.int64)


def tss_profile_row(reader, row, sid, clone, tss_index):
    index, membership, offsets = tss_index
    cols, frac, methyl = matrix.aggregate_row(reader, row, index)
    if not len(cols):
        return None
    weights = membership[cols]
    count = np.asarray(weights.sum(axis=0)).ravel()
    present = count > 0
    means = np.asarray(frac @ weights).ravel()[present] / count[present]
    # Several genes can share one site. Use arbitrary precision per offset when the upper bound could overflow.
    if int(methyl.max()) * int(count.max()) <= np.iinfo(np.int64).max:
        methyl_sum = np.asarray(methyl @ weights).ravel()[present]
    else:
        entries = weights.tocoo()
        exact = np.zeros(len(offsets), dtype=object)
        np.add.at(exact, entries.col, methyl[entries.row].astype(object) * entries.data)
        if max(exact) > np.iinfo(np.int64).max:
            raise ValueError(f"{sid}: TSS methyl count exceeds int64")
        methyl_sum = exact[present].astype(np.int64)
    return pd.DataFrame({"Sample_ID": sid, "position_coarse": offsets[present], "meth_frac": means,
                         "count": methyl_sum, "CloneID": clone})


def tss_profile_frame(parts):
    columns = ["Sample_ID", "position_coarse", "meth_frac", "count", "CloneID"]
    return pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(columns=columns)


def chromosome_row(reference, offsets, row, sid, classes):
    """Count observations by reference contig. Use NaN rates for uncovered primary chromosomes and controls."""
    boundaries = np.searchsorted(row.indices, offsets)
    for j, (chrom, group) in enumerate(zip(reference.reference_seq_name, classes, strict=True)):
        lo, hi = boundaries[j], boundaries[j + 1]
        if lo == hi and group == "auxiliary":
            continue
        methyl, coverage = row.methyl[lo:hi], row.coverage[lo:hi]
        methyl_total, depth = int(methyl.sum()), int(coverage.sum())
        yield {"Sample_ID": sid, "chrom": str(chrom),
               "chromosome_class": group,
               "observed_sites": hi - lo, "methyl": methyl_total, "unmethyl": depth - methyl_total,
               "coverage": depth, "meth_frac": float(np.mean(methyl / coverage)) if lo < hi else np.nan}
