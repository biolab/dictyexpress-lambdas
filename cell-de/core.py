"""Differential expression of a user-selected group of cells vs a reference.

A strain's single-cell counts are stored on disk/S3 as a cell-wise `.npz`
artifact (built by build_cellwise.py from the app's gene-wise zarr):

    counts       uint16 (nnz,)        raw UMI counts, CSR data
    gene_index   uint16 (nnz,)        CSR column (gene) indices
    indptr       int64  (n_cells+1,)  CSR row (cell) pointers
    size_factors float32 (n_cells,)   TARGET_SUM / total counts of the cell
    genes        str    (n_genes,)    gene IDs (DDB_G...)
    symbols      str    (n_genes,)    gene symbols
    gene_sum     float64 (n_genes,)   sum of log-normalized values over all cells
    gene_sumsq   float64 (n_genes,)   sum of squared log-normalized values
    gene_nnz     int64  (n_genes,)    number of cells expressing the gene
    replicate_names  str   (n_replicates,)          biological replicates (optional)
    replicate_codes  int8  (n_cells,)               index into replicate_names, -1 if none
    replicate_counts float64 (n_replicates, n_genes) raw counts summed per replicate

Time point totals live in a separate `<strain>.times.npz` (optional), so they can be
rebuilt without re-uploading the counts:

    time_names            str     (n_times,)                    time points
    time_codes            int8    (n_cells,)                    index into time_names
    time_gene_sum, time_gene_sumsq, time_gene_nnz  (n_times, n_genes)  gene_* per time point
    time_replicate_counts float64 (n_times, n_replicates, n_genes)    replicate_counts per time point

Values are normalized the scanpy way (scale each cell to TARGET_SUM counts, then
log1p) and compared with scanpy's `t-test_overestim_var`: Welch's t-test with
the reference group's variance scaled by the selected group's size instead of
its own. Plain Welch calls a rare gene absent from every selected cell (zero
variance) highly significant; on AX4 it gave ~1,200 genes at FDR < 0.05 for 200
random cells, this variant none.

Genes are meant to be ranked by `cohens_d`, an effect size that doesn't grow with
the number of cells. The p-values treat every cell as an independent replicate and
the cells were picked from the same data, so they come out absurdly small (often
below 1e-1000) and are returned for reference only. For one comparison, ranking by
d and by the t statistic agree exactly: t is d scaled by a constant.

The reference defaults to all other cells of the strain. Then only the smaller
of the two groups is summed and the other is the precomputed totals minus it. A
reference that, with the selection, covers whole time points is likewise the time
point totals minus the selection.

block="time" compares cells within each time point, weighted as scran's scoreMarkers.
"""

from __future__ import annotations

import re
from numbers import Real
from pathlib import Path
from typing import BinaryIO, Iterable

import numpy as np
from scipy import special, stats

Cellwise = dict[str, np.ndarray]

TARGET_SUM = 1e4
# Strain names become S3 keys/file names, so only allow what the data folders use
# (AX4, acaA-, acaA-pkaC).
STRAIN_PATTERN = re.compile(r"^[A-Za-z0-9_.+-]{1,64}$")
# Fewer cells than this in either group gives no usable variance estimate.
MIN_GROUP_CELLS = 3
# Cells per group a time point needs, as in scran.
MIN_BLOCK_CELLS = 2
BLOCKS = (None, "time")
# Cells summed per batch; bounds the per-request temporaries to a few hundred MB.
BATCH_CELLS = 4096
# Pseudocount for the fold change of means, as in scanpy's rank_genes_groups.
FOLD_CHANGE_EPS = 1e-9
# A replicate takes part in the pseudobulk test only with this many cells in both groups,
# and the test needs at least MIN_REPLICATES of them.
MIN_REPLICATE_CELLS = 10
MIN_REPLICATES = 2
# Genes need this many counts in a pseudobulk sample of median size (edgeR filterByExpr).
MIN_PSEUDOBULK_COUNT = 10
# Test for changes larger than twofold by default (0 restores the zero-effect test).
DEFAULT_MIN_LOG2_FOLD_CHANGE = 1.0


def validate_min_log2_fold_change(value: object) -> float:
    """Require a finite, non-negative numeric threshold in log2 units."""
    if isinstance(value, bool) or not isinstance(value, Real) or not np.isfinite(value) or value < 0:
        raise ValueError("'min_log2_fold_change' must be a finite, non-negative number.")
    return float(value)


def load_cellwise(*sources: Path | str | BinaryIO) -> Cellwise:
    """Load a cell-wise counts artifact from NumPy .npz files (counts, then time totals)."""
    cellwise: Cellwise = {}
    for source in sources:
        loaded = np.load(source, allow_pickle=False)
        cellwise.update({key: loaded[key] for key in loaded.files})
    return cellwise


def whole_time_points(cellwise: Cellwise, cells: np.ndarray) -> np.ndarray | None:
    """Codes of the time points `cells` covers completely, or None if it covers any partially."""
    if "time_codes" not in cellwise:
        return None
    codes = cellwise["time_codes"]
    n_times = len(cellwise["time_names"])
    covered = np.bincount(codes[cells], minlength=n_times)
    sizes = np.bincount(codes, minlength=n_times)
    if np.any((covered > 0) & (covered < sizes)):
        return None
    return np.flatnonzero(covered)


def group_sums(
    cellwise: Cellwise, cells: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Per-gene sum, sum of squares and nonzero count of log-normalized values."""
    n_genes = len(cellwise["genes"])
    indptr = cellwise["indptr"]
    counts = cellwise["counts"]
    gene_index = cellwise["gene_index"]
    size_factors = cellwise["size_factors"]

    total = np.zeros(n_genes, dtype=np.float64)
    total_sq = np.zeros(n_genes, dtype=np.float64)
    nnz = np.zeros(n_genes, dtype=np.int64)

    for batch_start in range(0, len(cells), BATCH_CELLS):
        batch = cells[batch_start : batch_start + BATCH_CELLS]
        starts = indptr[batch]
        lengths = indptr[batch + 1] - starts
        if lengths.sum() == 0:
            continue
        # Positions of every nonzero entry of the batch's CSR rows.
        offsets = np.cumsum(lengths) - lengths
        positions = np.arange(lengths.sum()) + np.repeat(starts - offsets, lengths)

        values = np.log1p(
            counts[positions] * np.repeat(size_factors[batch].astype(np.float64), lengths)
        )
        genes = gene_index[positions]
        total += np.bincount(genes, weights=values, minlength=n_genes)
        total_sq += np.bincount(genes, weights=values * values, minlength=n_genes)
        nnz += np.bincount(genes, minlength=n_genes)

    return total, total_sq, nnz


def pseudobulk_counts(cellwise: Cellwise, cells: np.ndarray) -> np.ndarray:
    """Raw counts per gene summed over the given cells."""
    n_genes = len(cellwise["genes"])
    indptr = cellwise["indptr"]
    total = np.zeros(n_genes, dtype=np.float64)
    for batch_start in range(0, len(cells), BATCH_CELLS):
        batch = cells[batch_start : batch_start + BATCH_CELLS]
        starts = indptr[batch]
        lengths = indptr[batch + 1] - starts
        if lengths.sum() == 0:
            continue
        offsets = np.cumsum(lengths) - lengths
        positions = np.arange(lengths.sum()) + np.repeat(starts - offsets, lengths)
        total += np.bincount(
            cellwise["gene_index"][positions],
            weights=cellwise["counts"][positions],
            minlength=n_genes,
        )
    return total


def parse_cells(cells: Iterable[int], n_cells: int, name: str = "Cell") -> np.ndarray:
    """Validate requested cell indices and return them sorted and unique."""
    parsed = np.unique(np.asarray(list(cells), dtype=np.int64))
    if len(parsed) and (parsed[0] < 0 or parsed[-1] >= n_cells):
        raise ValueError(f"{name} indices must be between 0 and {n_cells - 1}.")
    return parsed


def _check_group_size(n: int, name: str) -> None:
    if n < MIN_GROUP_CELLS:
        raise ValueError(f"The {name} cells need at least {MIN_GROUP_CELLS} cells, got {n}.")


def _mean_var(total: np.ndarray, total_sq: np.ndarray, n: int) -> tuple[np.ndarray, np.ndarray]:
    mean = total / n
    var = np.maximum(total_sq - n * mean * mean, 0.0) / (n - 1)
    return mean, var


def log_t_sf(t: np.ndarray, df: np.ndarray) -> np.ndarray:
    """log P(T > t) for finite t, without underflow in the positive tail.

    scipy's t.logsf is log(sf), so it hits -inf once sf drops below ~1e-308, which
    thousands of cells reach easily. There, use the exact identity
    sf = I_x(df/2, 1/2) / 2 with x = df / (df + t^2) and
    I_x(a, b) = x^a (1-x)^b / (a B(a, b)) * 2F1(a+b, 1; a+1; x)  (DLMF 8.17.8),
    whose log is finite; x is tiny there, so 2F1 converges at once.
    """
    log_sf = stats.t.logsf(t, df)
    tail = ~np.isfinite(log_sf) | (log_sf < -600)
    if np.any(tail):
        tt, nu = t[tail], df[tail]
        a = nu / 2.0
        x = nu / (nu + tt * tt)
        log_sf[tail] = (
            np.log(0.5)
            + a * np.log(x)
            + 0.5 * np.log1p(-x)
            - np.log(a)
            - special.betaln(a, 0.5)
            + np.log(special.hyp2f1(a + 0.5, 1.0, a + 1.0, x))
        )
    return log_sf


def trigamma_inverse(y: np.ndarray | float) -> np.ndarray:
    """Solve trigamma(x) = y for x > 0 (limma::trigammaInverse, Newton's method)."""
    y = np.atleast_1d(np.asarray(y, dtype=np.float64))
    x = 0.5 + 1.0 / y
    for _ in range(50):
        tri = special.polygamma(1, x)
        step = tri * (1.0 - tri / y) / special.polygamma(2, x)
        x = x + step
        if np.max(-step / x) < 1e-8:
            break
    x = np.where(y > 1e7, 1.0 / np.sqrt(y), x)
    return np.where(y < 1e-6, 1.0 / y, x)


def fit_f_dist(variances: np.ndarray, df: float) -> tuple[float, float]:
    """Prior (d0, s0^2) for the gene variances, as limma::fitFDist (eBayes, robust=FALSE)."""
    if len(variances) == 1:
        return 0.0, float(variances[0])
    x = np.maximum(variances, 0.0)
    median = np.median(x)
    x = np.maximum(x, 1e-5 * (median if median > 0 else 1.0))
    e = np.log(x) - special.digamma(df / 2.0) + np.log(df / 2.0)
    e_mean = e.mean()
    e_var = e.var(ddof=1) - special.polygamma(1, df / 2.0)
    if e_var > 0:
        d0 = 2.0 * float(trigamma_inverse(e_var)[0])
        s0_squared = float(np.exp(e_mean + special.digamma(d0 / 2.0) - np.log(d0 / 2.0)))
    else:
        # With no between-gene excess variation, limma pools the variances.
        d0, s0_squared = np.inf, float(x.mean())
    return d0, s0_squared


def replicate_test(
    cellwise: Cellwise,
    selected: np.ndarray,
    reference: np.ndarray | None,
    times: np.ndarray | None = None,
    *,
    by_time: bool = False,
    min_log2_fold_change: float = DEFAULT_MIN_LOG2_FOLD_CHANGE,
) -> dict[str, object]:
    """Pseudobulk test across biological replicates.

    Per replicate, the raw counts of its selected and its reference cells are summed into
    two pseudobulk samples. This is limma's unweighted paired design (~ replicate + group)
    on log-CPM, with empirical-Bayes variance moderation and the original TREAT test
    (trend=False, robust=False; upshot=False in newer limma versions). The null is
    |true log2 fold change| <= min_log2_fold_change; 0 gives the usual moderated t-test.
    This uses the log-CPM transform without voom precision weights.
    The variation it accounts for is between replicates, not between cells.

    `times`, when given, are the whole time points selected + reference cover; the
    reference pseudobulks are then their precomputed totals minus the selection.

    `by_time` compares within time points and averages them per replicate.
    """
    min_log2_fold_change = validate_min_log2_fold_change(min_log2_fold_change)
    metadata = {"method": "limma-treat", "min_log2_fold_change": min_log2_fold_change}
    n_genes = len(cellwise["genes"])
    if "replicate_codes" not in cellwise:
        return {**metadata, "status": "This strain has no replicate labels."}
    codes = cellwise["replicate_codes"]
    names = cellwise["replicate_names"]
    labelled = codes >= 0
    if by_time:
        time_codes = cellwise["time_codes"]
        time_names = cellwise["time_names"]
        sizes = np.zeros((len(time_names), len(names)), dtype=np.int64)
        np.add.at(sizes, (time_codes[labelled], codes[labelled]), 1)
        strata = [int(t) for t in np.unique(time_codes[selected])]
    else:
        sizes = np.bincount(codes[labelled], minlength=len(names))[None, :]
        strata = [None]

    replicates = [
        {"name": str(name), "n_selected": 0, "n_reference": 0, "used": False} for name in names
    ]
    # Per replicate: (selected, reference, weight) per time point.
    pairs: list[list[tuple[np.ndarray, np.ndarray, float]]] = [[] for _ in names]
    for t in strata:
        sel_t = selected if t is None else selected[time_codes[selected] == t]
        ref_t = None
        if reference is not None:
            ref_t = reference if t is None else reference[time_codes[reference] == t]
        whole_t = t is not None and (
            ref_t is None or len(ref_t) + len(sel_t) == int(np.sum(time_codes == t))
        )
        for code in range(len(names)):
            sel_cells = sel_t[codes[sel_t] == code]
            if ref_t is None:
                n_ref = int(sizes[0 if t is None else t, code]) - len(sel_cells)
            else:
                ref_cells = ref_t[codes[ref_t] == code]
                n_ref = len(ref_cells)
            entry = replicates[code]
            entry["n_selected"] += len(sel_cells)
            entry["n_reference"] += n_ref
            if len(sel_cells) < MIN_REPLICATE_CELLS or n_ref < MIN_REPLICATE_CELLS:
                continue
            sel_sum = pseudobulk_counts(cellwise, sel_cells)
            if t is None and ref_t is None:
                ref_sum = cellwise["replicate_counts"][code] - sel_sum
            elif t is None and times is not None:
                ref_sum = cellwise["time_replicate_counts"][times, code].sum(axis=0) - sel_sum
            elif whole_t:
                ref_sum = cellwise["time_replicate_counts"][t, code] - sel_sum
            else:
                ref_sum = pseudobulk_counts(cellwise, ref_cells)
            pairs[code].append((sel_sum, ref_sum, float(len(sel_cells) * n_ref)))
            if by_time:
                entry.setdefault("time_points", []).append(str(time_names[t]))
    for entry, replicate_pairs in zip(replicates, pairs):
        entry["used"] = bool(replicate_pairs)

    used_pairs = [replicate_pairs for replicate_pairs in pairs if replicate_pairs]
    k = len(used_pairs)
    if k < MIN_REPLICATES:
        unit = "replicates" if not by_time else "replicates (within a time point)"
        return {
            **metadata,
            "status": f"Fewer than {MIN_REPLICATES} {unit} have at least "
            f"{MIN_REPLICATE_CELLS} selected and {MIN_REPLICATE_CELLS} reference cells.",
            "replicates": replicates,
        }

    flat = [pair for replicate_pairs in used_pairs for pair in replicate_pairs]
    n_pairs = len(flat)
    samples = np.vstack([pair[0] for pair in flat] + [pair[1] for pair in flat])
    libraries = samples.sum(axis=1, keepdims=True)
    log_cpm = np.log2((samples + 0.5) / (libraries + 1.0) * 1e6)
    # edgeR filterByExpr.
    cpm_cutoff = MIN_PSEUDOBULK_COUNT / np.median(libraries) * 1e6
    expressed = (samples / libraries * 1e6 >= cpm_cutoff).sum(axis=0) >= n_pairs
    kept = np.flatnonzero(expressed)
    if not len(kept):
        return {
            **metadata,
            "status": "No genes pass the pseudobulk expression filter.",
            "replicates": replicates,
            "n_genes_tested": 0,
        }

    pair_differences = (log_cpm[:n_pairs] - log_cpm[n_pairs:])[:, kept]
    differences = np.empty((k, len(kept)))
    start = 0
    for row, replicate_pairs in enumerate(used_pairs):
        weights = np.array([pair[2] for pair in replicate_pairs])
        block = pair_differences[start : start + len(replicate_pairs)]
        differences[row] = weights @ block / weights.sum()
        start += len(replicate_pairs)
    mean_difference = differences.mean(axis=0)
    df = k - 1
    variances = differences.var(axis=0, ddof=1)
    d0, s0_squared = fit_f_dist(variances, df)
    if np.isfinite(d0):
        posterior = (d0 * s0_squared + df * variances) / (d0 + df)
        df_total = min(d0 + df, df * len(kept))  # limma caps at the pooled residual df
    else:
        posterior = np.full_like(variances, s0_squared)
        df_total = df * len(kept)
    se = np.sqrt(posterior / k)
    # Original limma::treat: both tails at the nearest boundary of the interval
    # null. Do not clamp the right statistic before computing its probability:
    # estimates inside the null interval must retain p-values above 0.5.
    t_right = (np.abs(mean_difference) - min_log2_fold_change) / se
    t_left = (np.abs(mean_difference) + min_log2_fold_change) / se
    degrees = np.full_like(mean_difference, df_total)
    log_p = np.minimum(
        np.logaddexp(log_t_sf(t_right, degrees), log_t_sf(t_left, degrees)), 0.0
    )

    pvalue = np.full(n_genes, np.nan)
    fdr = np.full(n_genes, np.nan)
    log2_fold_change = np.full(n_genes, np.nan)
    pvalue[kept] = np.exp(log_p)
    fdr[kept] = benjamini_hochberg(np.exp(log_p))
    log2_fold_change[kept] = mean_difference
    return {
        **metadata,
        "status": "ok",
        "replicates": replicates,
        "n_genes_tested": len(kept),
        "df_prior": d0 if np.isfinite(d0) else None,
        "pvalue": pvalue,
        "fdr": fdr,
        "log2_fold_change": log2_fold_change,
    }


def benjamini_hochberg_log10(neg_log10_p: np.ndarray) -> np.ndarray:
    """-log10 of Benjamini-Hochberg adjusted p-values, from -log10 p (no underflow)."""
    n = len(neg_log10_p)
    order = np.argsort(-neg_log10_p)  # ascending p
    ranked = neg_log10_p[order] - np.log10(n / np.arange(1, n + 1))
    # adjusted p = running min from the largest p down -> running max of -log10.
    adjusted = np.maximum.accumulate(ranked[::-1])[::-1]
    result = np.empty(n, dtype=np.float64)
    result[order] = np.maximum(adjusted, 0.0)
    return result


def benjamini_hochberg(pvalues: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values."""
    n = len(pvalues)
    order = np.argsort(pvalues)
    ranked = pvalues[order] * n / np.arange(1, n + 1)
    adjusted = np.minimum.accumulate(ranked[::-1])[::-1]
    result = np.empty(n, dtype=np.float64)
    result[order] = np.minimum(adjusted, 1.0)
    return result


def _group_vs_reference(
    cellwise: Cellwise, selected: np.ndarray, ref_cells: np.ndarray | None
) -> tuple[dict[str, np.ndarray | int], np.ndarray | None]:
    """Sums of the selected cells and of the reference (all other cells when None)."""
    n_cells = len(cellwise["indptr"]) - 1
    n_selected = len(selected)
    times = None
    if ref_cells is None:
        n_ref = n_cells - n_selected
        # Sum whichever group is smaller and derive the other from the totals.
        if n_selected <= n_ref:
            sel = group_sums(cellwise, selected)
            ref = _difference(_totals(cellwise), sel)
        else:
            rest = np.setdiff1d(np.arange(n_cells), selected, assume_unique=True)
            ref = group_sums(cellwise, rest)
            sel = _difference(_totals(cellwise), ref)
    else:
        n_ref = len(ref_cells)
        sel = group_sums(cellwise, selected)
        times = whole_time_points(cellwise, np.union1d(ref_cells, selected))
        if times is not None:
            ref = _difference(_totals(cellwise, times), sel)
        else:
            ref = group_sums(cellwise, ref_cells)
    return _block(n_selected, sel, n_ref, ref), times


def _totals(cellwise: Cellwise, times: np.ndarray | int | None = None) -> tuple[np.ndarray, ...]:
    if times is None:
        return cellwise["gene_sum"], cellwise["gene_sumsq"], cellwise["gene_nnz"]
    return tuple(
        np.atleast_2d(cellwise[key][times]).sum(axis=0)
        for key in ("time_gene_sum", "time_gene_sumsq", "time_gene_nnz")
    )


def _difference(total: tuple[np.ndarray, ...], part: tuple[np.ndarray, ...]):
    return tuple(a - b for a, b in zip(total, part))


def _block(n_sel: int, sel: tuple, n_ref: int, ref: tuple) -> dict[str, np.ndarray | int]:
    return {"n_selected": n_sel, "n_reference": n_ref, "selected": sel, "reference": ref}


def _time_blocks(
    cellwise: Cellwise, selected: np.ndarray, ref_cells: np.ndarray | None
) -> tuple[list[dict[str, np.ndarray | int]], list[dict[str, object]]]:
    """One block per time point of the selection: its selected vs its reference cells."""
    if "time_codes" not in cellwise:
        raise ValueError("This strain has no time point totals to compare within.")
    codes = cellwise["time_codes"]
    names = cellwise["time_names"]
    sizes = np.bincount(codes, minlength=len(names))
    blocks, report = [], []
    for t in np.unique(codes[selected]):
        sel_t = selected[codes[selected] == t]
        ref_t = None if ref_cells is None else ref_cells[codes[ref_cells] == t]
        n_ref = int(sizes[t]) - len(sel_t) if ref_t is None else len(ref_t)
        used = len(sel_t) >= MIN_BLOCK_CELLS and n_ref >= MIN_BLOCK_CELLS
        report.append(
            {"name": str(names[t]), "n_selected": len(sel_t), "n_reference": n_ref, "used": used}
        )
        if not used:
            continue
        sel = group_sums(cellwise, sel_t)
        if n_ref + len(sel_t) == sizes[t]:
            ref = _difference(_totals(cellwise, int(t)), sel)
        else:
            ref = group_sums(cellwise, ref_t)
        blocks.append(_block(len(sel_t), sel, n_ref, ref))
    if not blocks:
        raise ValueError(
            f"No time point has at least {MIN_BLOCK_CELLS} selected and "
            f"{MIN_BLOCK_CELLS} reference cells."
        )
    return blocks, report


def _combine(blocks: list[dict[str, np.ndarray | int]]) -> dict[str, np.ndarray]:
    """Statistics over blocks, weighted by n_selected * n_reference as in scran."""
    weights = np.array([b["n_selected"] * b["n_reference"] for b in blocks], dtype=np.float64)
    weights /= weights.sum()
    n_genes = len(blocks[0]["selected"][0])
    mean_sel, mean_ref = np.zeros(n_genes), np.zeros(n_genes)
    pct_sel, pct_ref = np.zeros(n_genes), np.zeros(n_genes)
    cohens_d = np.zeros(n_genes)
    se2 = np.zeros(n_genes)
    df_denominator = np.zeros(n_genes)
    for w, b in zip(weights, blocks):
        n_sel, n_ref = b["n_selected"], b["n_reference"]
        (s_sum, s_sq, s_nnz), (r_sum, r_sq, r_nnz) = b["selected"], b["reference"]
        m_sel, v_sel = _mean_var(s_sum, s_sq, n_sel)
        m_ref, v_ref = _mean_var(r_sum, r_sq, n_ref)
        mean_sel += w * m_sel
        mean_ref += w * m_ref
        pct_sel += w * s_nnz / n_sel
        pct_ref += w * r_nnz / n_ref
        # Cohen's d with the standard deviation averaged over the two groups, as in
        # scran's scoreMarkers (OSCA), so a small selection doesn't dominate it.
        pooled_sd = np.sqrt((v_sel + v_ref) / 2.0)
        has_sd = pooled_sd > 0
        cohens_d[has_sd] += w * (m_sel - m_ref)[has_sd] / pooled_sd[has_sd]
        # t-test_overestim_var: the reference counts as having n_sel cells.
        parts = (w * w * v_sel / n_sel, w * w * v_ref / n_sel)
        se2 += parts[0] + parts[1]
        df_denominator += (parts[0] ** 2 + parts[1] ** 2) / (n_sel - 1)

    testable = se2 > 0
    t_stat = np.zeros(n_genes)
    t_stat[testable] = (mean_sel - mean_ref)[testable] / np.sqrt(se2[testable])
    df = np.ones(n_genes)
    df[testable] = se2[testable] ** 2 / df_denominator[testable]
    return {
        "mean_selected": mean_sel,
        "mean_reference": mean_ref,
        "pct_selected": pct_sel,
        "pct_reference": pct_ref,
        "cohens_d": cohens_d,
        "t": t_stat,
        "df": df,
        "testable": testable,
    }


def compare_cells(
    cellwise: Cellwise,
    cells: Iterable[int],
    reference: Iterable[int] | None = None,
    *,
    block: str | None = None,
    min_log2_fold_change: float = DEFAULT_MIN_LOG2_FOLD_CHANGE,
) -> dict[str, np.ndarray | int]:
    """Test every gene: selected cells vs reference cells (default: all others).

    Selected cells are dropped from an explicit reference, so a caller can pass
    e.g. all cells of the same time points without excluding the selection.
    block="time" compares cells within each time point.
    """
    min_log2_fold_change = validate_min_log2_fold_change(min_log2_fold_change)
    if block not in BLOCKS:
        raise ValueError(f"'block' must be one of {sorted(b for b in BLOCKS if b)} or omitted.")
    n_cells = len(cellwise["indptr"]) - 1
    selected = parse_cells(cells, n_cells)
    _check_group_size(len(selected), "selected")
    ref_cells = None
    if reference is not None:
        ref_cells = np.setdiff1d(
            parse_cells(reference, n_cells, "Reference cell"), selected, assume_unique=True
        )
        _check_group_size(len(ref_cells), "reference")

    block_report = None
    if block == "time":
        blocks, block_report = _time_blocks(cellwise, selected, ref_cells)
        times = None
    else:
        if ref_cells is None:
            _check_group_size(len(cellwise["indptr"]) - 1 - len(selected), "reference")
        pooled, times = _group_vs_reference(cellwise, selected, ref_cells)
        blocks = [pooled]
    stats_ = _combine(blocks)

    replicates = replicate_test(
        cellwise,
        selected,
        ref_cells,
        times,
        by_time=block == "time",
        min_log2_fold_change=min_log2_fold_change,
    )

    testable = stats_["testable"]
    # Two-sided p in log space: with thousands of cells p is often far below 1e-308,
    # so `pvalue` underflows to 0 but `neg_log10_pvalue` stays exact.
    log_p = np.zeros_like(stats_["t"])
    log_p[testable] = np.minimum(
        np.log(2.0) + log_t_sf(np.abs(stats_["t"][testable]), stats_["df"][testable]), 0.0
    )
    pvalue = np.exp(log_p)
    neg_log10_pvalue = -log_p / np.log(10.0)

    mean_sel, mean_ref = stats_["mean_selected"], stats_["mean_reference"]
    log2_fold_change = np.log2(
        (np.expm1(mean_sel) + FOLD_CHANGE_EPS) / (np.expm1(mean_ref) + FOLD_CHANGE_EPS)
    )

    result = {
        "n_selected": sum(b["n_selected"] for b in blocks),
        "n_reference": sum(b["n_reference"] for b in blocks),
        "genes": cellwise["genes"],
        "symbols": cellwise["symbols"],
        "log2_fold_change": log2_fold_change,
        "cohens_d": stats_["cohens_d"],
        "t": stats_["t"],
        "pvalue": pvalue,
        "neg_log10_pvalue": neg_log10_pvalue,
        "fdr": benjamini_hochberg(pvalue),
        "neg_log10_fdr": benjamini_hochberg_log10(neg_log10_pvalue),
        "mean_selected": mean_sel,
        "mean_reference": mean_ref,
        "pct_selected": stats_["pct_selected"],
        "pct_reference": stats_["pct_reference"],
        "replicate_test": replicates,
    }
    if block_report is not None:
        result["block"] = block
        result["blocks"] = block_report
    return result


def _rounded(values: np.ndarray) -> list[float]:
    """Six significant digits keep the ~13k-gene response small; never NaN/inf."""
    finite = np.nan_to_num(values.astype(np.float64), nan=0.0, posinf=1e300, neginf=-1e300)
    return [float(f"{value:.6g}") for value in finite]


def result_to_json(result: dict[str, np.ndarray | int]) -> dict[str, object]:
    """Columnar JSON body: one list per field, aligned by gene."""
    body: dict[str, object] = {
        "test": "t-test_overestim_var",
        "block": result.get("block"),
        "n_selected": int(result["n_selected"]),
        "n_reference": int(result["n_reference"]),
        "genes": [str(gene) for gene in result["genes"]],
        "symbols": [str(symbol) for symbol in result["symbols"]],
    }
    if "blocks" in result:
        body["blocks"] = result["blocks"]
    for key, values in result.items():
        if key not in body and key not in ("replicate_test", "block"):
            body[key] = _rounded(np.asarray(values))

    # Replicate test: arrays with null for genes it didn't test; absent if it didn't run.
    replicate = dict(result["replicate_test"])
    for key in ("pvalue", "fdr", "log2_fold_change"):
        if key in replicate:
            values = np.asarray(replicate[key], dtype=np.float64)
            body[f"replicate_{key}"] = [
                None if np.isnan(v) else float(f"{v:.6g}") for v in values
            ]
            del replicate[key]
    body["replicate_test"] = replicate
    return body
