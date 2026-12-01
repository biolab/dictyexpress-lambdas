"""Tests for cell-de: run with `python -m pytest` from the service directory."""

from __future__ import annotations

import importlib.util
import io
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from scipy import sparse, stats

from build_cellwise import cellwise_from_csr, time_totals
from core import pseudobulk_counts
from core import (
    MIN_REPLICATE_CELLS,
    TARGET_SUM,
    benjamini_hochberg,
    benjamini_hochberg_log10,
    compare_cells,
    fit_f_dist,
    log_t_sf,
    parse_cells,
    result_to_json,
    trigamma_inverse,
)
from scipy import special


@pytest.fixture(scope="module")
def dataset():
    rng = np.random.default_rng(0)
    n_cells, n_genes = 300, 40
    counts = rng.poisson(0.6, size=(n_cells, n_genes)).astype(np.float64)
    # Gene 0 is a marker of the first 60 cells; gene 1 is never expressed.
    counts[:60, 0] += rng.poisson(8, size=60)
    counts[:, 1] = 0
    genes = np.array([f"DDB_G{i:07d}" for i in range(n_genes)])
    symbols = np.array([f"gene{i}" for i in range(n_genes)])
    cellwise = cellwise_from_csr(sparse.csr_matrix(counts), genes, symbols)

    totals = counts.sum(axis=1, keepdims=True)
    log_normalized = np.log1p(counts / totals * TARGET_SUM)
    return cellwise, log_normalized


def _expected(log_normalized: np.ndarray, selected: np.ndarray, reference: np.ndarray):
    """scanpy's t-test_overestim_var: the reference counts as n_selected cells."""
    group, ref = log_normalized[selected], log_normalized[reference]
    with np.errstate(divide="ignore", invalid="ignore"):
        return stats.ttest_ind_from_stats(
            mean1=group.mean(axis=0),
            std1=group.std(axis=0, ddof=1),
            nobs1=len(selected),
            mean2=ref.mean(axis=0),
            std2=ref.std(axis=0, ddof=1),
            nobs2=len(selected),
            equal_var=False,
        )


@pytest.mark.parametrize(
    "selected, reference",
    [
        (np.arange(60), None),
        # Most cells: the reference sums come from the complement path.
        (np.arange(40, 280), None),
        # Explicit reference that overlaps the selection.
        (np.arange(60), np.arange(30, 200)),
    ],
)
def test_matches_scanpy_overestim_var(dataset, selected, reference):
    cellwise, log_normalized = dataset
    n_cells = len(log_normalized)
    expected_reference = np.setdiff1d(
        np.arange(n_cells) if reference is None else reference, selected
    )
    result = compare_cells(
        cellwise, selected.tolist(), None if reference is None else reference.tolist()
    )
    expected = _expected(log_normalized, selected, expected_reference)

    testable = ~np.isnan(expected.pvalue)
    np.testing.assert_allclose(result["t"][testable], expected.statistic[testable], rtol=1e-6)
    np.testing.assert_allclose(result["pvalue"][testable], expected.pvalue[testable], rtol=1e-6)
    assert result["n_selected"] == len(selected)
    assert result["n_reference"] == len(expected_reference)


def test_rare_gene_absent_from_selection_is_not_significant():
    # Gene 0 is in 1% of cells, none of them among the 100 selected. The
    # selection's variance is 0, so plain Welch calls it a strong hit.
    rng = np.random.default_rng(1)
    counts = rng.poisson(0.6, size=(3000, 30)).astype(np.float64)
    counts[:, 0] = 0
    counts[100::100, 0] = 3
    genes = np.array([f"DDB_G{i:07d}" for i in range(30)])
    cellwise = cellwise_from_csr(sparse.csr_matrix(counts), genes, genes)

    log_normalized = np.log1p(counts / counts.sum(axis=1, keepdims=True) * TARGET_SUM)
    welch = stats.ttest_ind(log_normalized[:100, 0], log_normalized[100:, 0], equal_var=False)
    result = compare_cells(cellwise, range(100))

    assert welch.pvalue < 1e-3
    assert result["pvalue"][0] > 0.05


def test_marker_gene_ranks_first(dataset):
    cellwise, _ = dataset
    result = compare_cells(cellwise, range(60))

    assert np.argmin(result["pvalue"]) == 0
    assert result["log2_fold_change"][0] > 2
    assert result["pct_selected"][0] == 1.0
    assert result["fdr"][0] < 1e-10


def test_unexpressed_gene_is_untestable_not_nan(dataset):
    cellwise, _ = dataset
    result = compare_cells(cellwise, range(60))

    assert result["pvalue"][1] == 1.0
    assert result["log2_fold_change"][1] == 0.0
    for key in ("t", "pvalue", "fdr", "neg_log10_pvalue", "log2_fold_change"):
        assert np.all(np.isfinite(result[key]))


def test_fdr_is_monotone_in_pvalue(dataset):
    cellwise, _ = dataset
    result = compare_cells(cellwise, range(100))
    order = np.argsort(result["pvalue"])

    assert np.all(np.diff(result["fdr"][order]) >= 0)
    assert np.all(result["fdr"] >= result["pvalue"])


@pytest.mark.parametrize(
    "t, df",
    [(3.0, 10.0), (50.0, 100.0), (40.0, 30000.0), (435.0, 25000.0), (60.0, 5.0)],
)
def test_log_t_sf_matches_high_precision(t, df):
    mpmath = pytest.importorskip("mpmath")
    mpmath.mp.dps = 50
    x = mpmath.mpf(df) / (df + mpmath.mpf(t) ** 2)
    expected = float(mpmath.log(mpmath.betainc(df / 2, 0.5, 0, x, regularized=True) / 2))

    got = log_t_sf(np.array([t]), np.array([df]))[0]

    assert np.isfinite(got)
    assert got == pytest.approx(expected, rel=1e-9)


def test_strong_markers_have_finite_neg_log10_pvalue():
    # One gene perfectly separates the groups: p underflows, -log10 p must not.
    rng = np.random.default_rng(2)
    counts = rng.poisson(0.6, size=(4000, 30)).astype(np.float64)
    counts[:2000, 0] = rng.poisson(30, size=2000)
    counts[2000:, 0] = 0
    genes = np.array([f"DDB_G{i:07d}" for i in range(30)])
    result = compare_cells(cellwise_from_csr(sparse.csr_matrix(counts), genes, genes), range(2000))

    assert result["pvalue"][0] == 0.0
    assert np.isfinite(result["neg_log10_pvalue"][0])
    assert result["neg_log10_pvalue"][0] > 1000


def test_cohens_d_uses_the_average_group_variance(dataset):
    cellwise, log_normalized = dataset
    selected, reference = np.arange(60), np.arange(60, 300)
    result = compare_cells(cellwise, selected.tolist())

    group, ref = log_normalized[selected], log_normalized[reference]
    sd = np.sqrt((group.var(axis=0, ddof=1) + ref.var(axis=0, ddof=1)) / 2)
    expected = np.divide(
        group.mean(axis=0) - ref.mean(axis=0), sd, out=np.zeros_like(sd), where=sd > 0
    )
    np.testing.assert_allclose(result["cohens_d"], expected, rtol=1e-6, atol=1e-12)
    assert result["cohens_d"][1] == 0.0  # never expressed


def test_cohens_d_does_not_grow_with_the_number_of_cells(dataset):
    # Same gene-0 marker population, 30 vs 60 selected cells: t grows, d doesn't.
    cellwise, _ = dataset
    small = compare_cells(cellwise, range(30), range(60, 300))
    large = compare_cells(cellwise, range(60), range(60, 300))

    assert large["t"][0] > 1.3 * small["t"][0]
    assert large["cohens_d"][0] == pytest.approx(small["cohens_d"][0], rel=0.2)


def test_log_fdr_matches_linear_fdr(dataset):
    cellwise, _ = dataset
    result = compare_cells(cellwise, range(100))
    expected = benjamini_hochberg(result["pvalue"])

    np.testing.assert_allclose(10 ** -result["neg_log10_fdr"], expected, rtol=1e-9)
    assert np.all(np.isfinite(benjamini_hochberg_log10(np.array([5000.0, 3.0, 0.1]))))


@pytest.fixture(scope="module")
def replicated():
    """Three replicates of 400 cells; gene 0 marks the first 100 cells of each, and
    replicate 'c' is shifted up for every gene (a batch effect the test must absorb)."""
    rng = np.random.default_rng(3)
    blocks, labels = [], []
    for name, scale in [("a", 1.0), ("b", 1.0), ("c", 1.5)]:
        counts = rng.poisson(0.8 * scale, size=(400, 200)).astype(np.float64)
        counts[:100, 0] += rng.poisson(6, size=100)
        blocks.append(counts)
        labels += [name] * 400
    labels[-5:] = [None] * 5  # unassigned cells
    counts = np.vstack(blocks)
    genes = np.array([f"DDB_G{i:07d}" for i in range(200)])
    cellwise = cellwise_from_csr(sparse.csr_matrix(counts), genes, genes, labels)
    marker_cells = np.concatenate([np.arange(100) + 400 * r for r in range(3)])
    return cellwise, marker_cells


def test_trigamma_inverse_inverts_trigamma():
    y = np.array([1e-3, 0.05, 1.0, 12.0])
    np.testing.assert_allclose(special.polygamma(1, trigamma_inverse(y)), y, rtol=1e-7)


def test_fit_f_dist_recovers_prior():
    # Variances drawn from the limma model: s2 ~ s0^2 * F(df, d0).
    rng = np.random.default_rng(4)
    variances = 0.2 * rng.f(2, 8, size=20000)
    d0, s0_squared = fit_f_dist(variances, 2)
    assert d0 == pytest.approx(8, rel=0.15)
    assert s0_squared == pytest.approx(0.2, rel=0.1)


def test_replicates_are_stored_with_their_counts(replicated):
    cellwise, _ = replicated
    assert cellwise["replicate_names"].tolist() == ["a", "b", "c"]
    assert np.bincount(cellwise["replicate_codes"] + 1).tolist() == [5, 400, 400, 395]
    a_cells = np.flatnonzero(cellwise["replicate_codes"] == 0)
    np.testing.assert_allclose(
        cellwise["replicate_counts"][0], pseudobulk_counts(cellwise, a_cells)
    )


def test_replicate_test_finds_the_marker(replicated):
    cellwise, marker_cells = replicated
    result = compare_cells(cellwise, marker_cells.tolist())
    test = result["replicate_test"]

    assert test["status"] == "ok"
    assert [r["used"] for r in test["replicates"]] == [True, True, True]
    assert np.nanargmin(test["pvalue"]) == 0
    assert test["fdr"][0] < 0.05
    assert test["log2_fold_change"][0] > 1


def test_replicate_test_is_quiet_on_random_cells(replicated):
    cellwise, _ = replicated
    rng = np.random.default_rng(5)
    cells = np.sort(rng.choice(np.arange(1, 1200, 2), 150, replace=False))  # skips marker
    test = compare_cells(cellwise, cells.tolist())["replicate_test"]

    assert test["status"] == "ok"
    assert np.nansum(test["fdr"] < 0.05) == 0


def test_same_time_reference_uses_time_totals(replicated):
    cellwise, _ = replicated
    times = [("t0", "t1", "t2")[cell % 3] for cell in range(1200)]
    with_times = {**cellwise, **time_totals(cellwise, times)}
    rng = np.random.default_rng(6)
    selected = np.sort(rng.choice(np.flatnonzero(np.array(times) == "t1"), 120, replace=False))
    whole = [cell for cell in range(1200) if times[cell] in ("t1", "t2")]  # includes selected
    partial = whole[::2]

    for reference in (whole, partial):
        expected = compare_cells(cellwise, selected.tolist(), reference)
        result = compare_cells(with_times, selected.tolist(), reference)
        for key in ("cohens_d", "neg_log10_pvalue", "pct_reference"):
            np.testing.assert_allclose(result[key], expected[key], rtol=1e-9, atol=1e-12)
        np.testing.assert_allclose(
            result["replicate_test"]["pvalue"], expected["replicate_test"]["pvalue"], rtol=1e-9
        )


def test_replicate_test_needs_cells_in_two_replicates(replicated):
    cellwise, _ = replicated
    # All selected cells come from replicate a.
    test = compare_cells(cellwise, list(range(50)))["replicate_test"]

    assert test["status"].startswith("Fewer than 2 replicates")
    assert "pvalue" not in test
    assert [r["n_selected"] for r in test["replicates"]] == [50, 0, 0]
    assert MIN_REPLICATE_CELLS == 10


def test_replicate_results_serialize_with_nulls(replicated):
    cellwise, marker_cells = replicated
    body = result_to_json(compare_cells(cellwise, marker_cells.tolist()))

    assert body["replicate_test"]["status"] == "ok"
    assert body["replicate_test"]["method"] == "limma-treat"
    assert body["replicate_test"]["min_log2_fold_change"] == 1.0
    assert len(body["replicate_pvalue"]) == 200
    assert all(v is None or isinstance(v, float) for v in body["replicate_fdr"])
    assert "pvalue" not in body["replicate_test"]


def test_strain_without_replicates_says_so(dataset):
    cellwise, _ = dataset
    body = result_to_json(compare_cells(cellwise, range(60)))
    assert body["replicate_test"]["status"] == "This strain has no replicate labels."
    assert "replicate_pvalue" not in body


def test_parse_cells_validates_indices():
    assert parse_cells([5, 3, 3, 4], 10).tolist() == [3, 4, 5]
    with pytest.raises(ValueError):
        parse_cells([0, 1, 10], 10)
    with pytest.raises(ValueError):
        parse_cells([-1, 1, 2], 10)


def test_groups_need_enough_cells(dataset):
    cellwise, log_normalized = dataset
    n_cells = len(log_normalized)
    with pytest.raises(ValueError, match="selected"):
        compare_cells(cellwise, [0, 1])
    with pytest.raises(ValueError, match="reference"):
        compare_cells(cellwise, range(n_cells - 2))
    with pytest.raises(ValueError, match="reference"):
        # The reference is all selected cells, so nothing is left after removing them.
        compare_cells(cellwise, range(10), range(5))


def test_result_to_json_is_columnar(dataset):
    cellwise, _ = dataset
    body = result_to_json(compare_cells(cellwise, range(60)))

    assert body["test"] == "t-test_overestim_var"
    assert body["genes"][0] == "DDB_G0000000"
    assert len(body["pvalue"]) == len(body["genes"]) == 40
    assert all(isinstance(value, float) for value in body["log2_fold_change"])


@pytest.fixture(scope="module", params=["heterogeneous", "homogeneous"])
def limma_reference(request):
    """Saved R/limma outputs, including finite and infinite prior degrees of freedom.

    Distribute each input pseudobulk exactly over ten cells so the comparison
    exercises aggregation, filtering, fitting and BH adjustment end to end.
    """
    fixture = json.loads((Path(__file__).parent / "fixtures/limma_reference.json").read_text())
    case = fixture["cases"][request.param]
    samples = np.asarray(case["counts"], dtype=np.int64)
    counts = np.vstack([
        np.tile(sample // 10, (10, 1)) + (np.arange(10)[:, None] < sample % 10)
        for sample in samples
    ])
    k = len(samples) // 2
    genes = np.array([f"gene{i}" for i in range(samples.shape[1])])
    labels = np.repeat(list(range(k)) * 2, 10).astype(str)
    cellwise = cellwise_from_csr(sparse.csr_matrix(counts), genes, genes, labels)
    return cellwise, np.arange(k * 10), case["tests"]


@pytest.mark.parametrize("test_index", [0, 1, 2])
def test_matches_saved_r_limma(limma_reference, test_index):
    cellwise, selected, expected_tests = limma_reference
    expected = expected_tests[test_index]
    result = compare_cells(
        cellwise, selected, min_log2_fold_change=expected["min_log2_fold_change"]
    )["replicate_test"]
    for field in ("log2_fold_change", "pvalue", "fdr"):
        np.testing.assert_allclose(
            result[field], np.asarray(expected[field], dtype=float), rtol=1e-9, atol=1e-12
        )
    if expected["df_prior"] is None:
        assert result["df_prior"] is None
    else:
        assert result["df_prior"] == pytest.approx(expected["df_prior"], rel=1e-9)
    assert result["n_genes_tested"] == len(cellwise["genes"]) - 1


def test_treat_rejects_small_effects_and_keeps_large_effects(limma_reference):
    cellwise, selected, _ = limma_reference
    zero = compare_cells(cellwise, selected, min_log2_fold_change=0)["replicate_test"]
    treat = compare_cells(cellwise, selected)["replicate_test"]
    # Both directions: precise small effects are significant only against zero.
    assert np.all(zero["fdr"][:2] < 0.05)
    assert np.all(treat["pvalue"][:2] > 0.5)
    assert np.all(treat["fdr"][2:4] < 0.05)
    assert np.all(np.abs(treat["log2_fold_change"][2:4]) > 1)
    tested = np.isfinite(zero["pvalue"])
    assert np.all(treat["pvalue"][tested] >= zero["pvalue"][tested])


def test_treat_is_symmetric_when_groups_are_reversed(limma_reference):
    cellwise, selected, _ = limma_reference
    rest = np.arange(len(selected), len(cellwise["indptr"]) - 1)
    forward = compare_cells(cellwise, selected)["replicate_test"]
    reverse = compare_cells(cellwise, rest)["replicate_test"]
    np.testing.assert_allclose(forward["pvalue"], reverse["pvalue"], rtol=1e-10)
    np.testing.assert_allclose(forward["log2_fold_change"], -reverse["log2_fold_change"])


@pytest.mark.parametrize("threshold", [-1, np.nan, np.inf, -np.inf, None, True, "1", [], {}])
def test_invalid_minimum_fold_change_is_rejected(dataset, threshold):
    cellwise, _ = dataset
    with pytest.raises(ValueError, match="min_log2_fold_change"):
        compare_cells(cellwise, range(60), min_log2_fold_change=threshold)


def test_custom_threshold_is_reported_without_changing_cell_effects(replicated):
    cellwise, selected = replicated
    default = compare_cells(cellwise, selected)
    custom = compare_cells(cellwise, selected, min_log2_fold_change=0.5)
    body = result_to_json(custom)
    assert body["replicate_test"]["min_log2_fold_change"] == 0.5
    for field in ("cohens_d", "log2_fold_change", "pvalue", "fdr"):
        np.testing.assert_array_equal(default[field], custom[field])


@pytest.fixture(params=["local", "lambda"])
def request_endpoint(request, monkeypatch, replicated):
    """Exercise the HTTP adapters without network, AWS credentials or S3 access."""
    cellwise, selected = replicated
    if request.param == "local":
        from local_server import CellDeHandler

        def post(body):
            handler = CellDeHandler.__new__(CellDeHandler)
            payload = json.dumps(body).encode()
            handler.path = "/cell-de"
            handler.headers = {"Content-Length": str(len(payload))}
            handler.rfile = io.BytesIO(payload)
            handler.store = SimpleNamespace(get=lambda strain: cellwise)
            response = []
            handler.write_json = lambda status, result: response.extend([status, result])
            handler.do_POST()
            return response
    else:
        import boto3

        monkeypatch.syspath_prepend(str(Path(__file__).parent.parent))
        monkeypatch.setattr(boto3, "client", lambda *args, **kwargs: None)
        spec = importlib.util.spec_from_file_location(
            "cell_de_handler_test", Path(__file__).with_name("handler.py")
        )
        handler = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(handler)
        monkeypatch.setattr(handler, "load_strain", lambda strain: cellwise)

        def post(body):
            response = handler.lambda_handler(
                {"httpMethod": "POST", "body": json.dumps(body)}, None
            )
            return response["statusCode"], json.loads(response["body"])

    return post, {"strain": "AX4", "cells": selected.tolist()}


@pytest.mark.parametrize(
    "options, expected",
    [({}, 1.0), ({"min_log2_fold_change": 0}, 0), ({"min_log2_fold_change": 0.5}, 0.5)],
)
def test_endpoints_apply_and_report_threshold(request_endpoint, options, expected, replicated):
    post, body = request_endpoint
    status, result = post({**body, **options})
    assert status == 200
    assert result["replicate_test"]["min_log2_fold_change"] == expected
    cellwise, selected = replicated
    direct = result_to_json(compare_cells(cellwise, selected, min_log2_fold_change=expected))
    assert result["replicate_pvalue"] == direct["replicate_pvalue"]


@pytest.mark.parametrize("threshold", [-1, None, "1", True])
def test_endpoints_reject_invalid_thresholds(request_endpoint, threshold):
    post, body = request_endpoint
    status, result = post({**body, "min_log2_fold_change": threshold})
    assert status == 400
    assert "min_log2_fold_change" in result["error"]


def test_fit_f_dist_with_one_gene_does_not_shrink():
    assert fit_f_dist(np.array([0.25]), 3) == (0.0, 0.25)


def test_replicate_test_reports_when_no_genes_pass_filter():
    # Two total counts per pseudobulk: neither gene reaches the 10-count cutoff.
    counts = np.zeros((40, 2))
    counts[::10, 1] = 1
    counts[1::10, 0] = 1
    genes = np.array(["a", "b"])
    cellwise = cellwise_from_csr(
        sparse.csr_matrix(counts), genes, genes, np.repeat(["r1", "r2"], 20)
    )
    result = compare_cells(cellwise, list(range(10)) + list(range(20, 30)))
    assert result["replicate_test"]["n_genes_tested"] == 0
    assert result["replicate_test"]["status"] == "No genes pass the pseudobulk expression filter."


# Within-time comparisons (block="time").


def _with_times(counts: np.ndarray, times: list[str], replicates=None):
    genes = np.array([f"DDB_G{i:07d}" for i in range(counts.shape[1])])
    cellwise = cellwise_from_csr(sparse.csr_matrix(counts), genes, genes, replicates)
    return {**cellwise, **time_totals(cellwise, times)}


@pytest.fixture(scope="module")
def confounded():
    """Gene 0 depends only on time; the groups differ only in time mix."""
    n_genes = 10
    times = ["early"] * 200 + ["late"] * 200
    counts = np.full((400, n_genes), 5.0)
    counts[:200, 0] = 1
    counts[200:, 0] = 20
    selected = np.r_[0:10, 200:110 + 200]  # 10 early, 110 late
    reference = np.setdiff1d(np.r_[0:200, 200:300], selected)  # ~equal early and late
    return _with_times(counts, times), selected, reference


def test_within_time_removes_a_time_effect(confounded):
    cellwise, selected, reference = confounded
    pooled = compare_cells(cellwise, selected, reference)
    within = compare_cells(cellwise, selected, reference, block="time")

    assert pooled["cohens_d"][0] > 0.5
    assert pooled["log2_fold_change"][0] > 0.5
    assert within["cohens_d"][0] == 0
    assert within["log2_fold_change"][0] == pytest.approx(0, abs=1e-12)
    assert within["neg_log10_pvalue"][0] == 0
    assert within["pct_selected"][0] == pytest.approx(within["pct_reference"][0])


def test_within_time_matches_scran_blocked_cohens_d():
    reference = json.loads((Path(__file__).parent / "fixtures/scran_reference.json").read_text())
    counts = np.array(reference["counts"], dtype=np.float64)
    genes = np.array([f"DDB_G{i:07d}" for i in range(counts.shape[1])])
    cellwise = cellwise_from_csr(sparse.csr_matrix(counts), genes, genes)
    # Exact size factors; the artifact's are float32.
    cellwise["size_factors"] = TARGET_SUM / counts.sum(axis=1)
    cellwise = {**cellwise, **time_totals(cellwise, reference["time"])}
    selected = np.array(reference["selected"])

    result = compare_cells(cellwise, selected, block="time")
    np.testing.assert_allclose(result["cohens_d"], reference["cohens_d"], rtol=1e-12, atol=1e-13)
    used = {b["name"]: b["used"] for b in result["blocks"]}
    assert used == {"t0": True, "t1": True, "t2": True, "t3": False}


def _time_labels(n_cells: int) -> list[str]:
    return [("t0", "t1", "t2")[cell % 3] for cell in range(n_cells)]


def test_one_time_point_equals_the_pooled_comparison(replicated):
    cellwise, marker_cells = replicated
    times = _time_labels(1200)
    with_times = {**cellwise, **time_totals(cellwise, times)}
    selected = marker_cells[np.array(times)[marker_cells] == "t1"]
    same_time = [cell for cell in range(1200) if times[cell] == "t1"]

    pooled = compare_cells(with_times, selected, same_time)
    within = compare_cells(with_times, selected, block="time")
    for key in ("cohens_d", "log2_fold_change", "neg_log10_pvalue", "pct_selected",
                "pct_reference", "mean_selected", "mean_reference"):
        np.testing.assert_allclose(within[key], pooled[key], rtol=1e-12, atol=1e-12)
    for key in ("pvalue", "log2_fold_change"):
        np.testing.assert_allclose(
            within["replicate_test"][key], pooled["replicate_test"][key], rtol=1e-12
        )
    assert within["n_reference"] == pooled["n_reference"]


def test_within_time_uses_totals_or_cells_alike(replicated):
    cellwise, marker_cells = replicated
    times = _time_labels(1200)
    with_times = {**cellwise, **time_totals(cellwise, times)}
    whole = list(range(1200))
    partial = whole[::2]
    for reference in (None, whole, partial):
        result = compare_cells(with_times, marker_cells, reference, block="time")
        expected_d = []
        weights = []
        for t in ("t0", "t1", "t2"):
            in_t = np.array(times) == t
            sel = marker_cells[in_t[marker_cells]]
            ref_pool = np.arange(1200) if reference is None else np.array(reference)
            ref = np.setdiff1d(ref_pool[in_t[ref_pool]], sel)
            one = compare_cells(cellwise, sel, ref)
            expected_d.append(one["cohens_d"])
            weights.append(len(sel) * len(ref))
        expected = np.average(expected_d, axis=0, weights=weights)
        np.testing.assert_allclose(result["cohens_d"], expected, rtol=1e-9, atol=1e-12)


def test_within_time_replicate_test_removes_a_time_effect():
    # Gene 0 changes only with time.
    rng = np.random.default_rng(11)
    times, replicates, rows = [], [], []
    for replicate in ("a", "b", "c"):
        for t, level in (("early", 2.0), ("late", 12.0)):
            block = rng.poisson(3.0, size=(150, 40)).astype(np.float64)
            block[:, 0] = rng.poisson(level, size=150)
            rows.append(block)
            times += [t] * 150
            replicates += [replicate] * 150
    cellwise = _with_times(np.vstack(rows), times, replicates)
    labels = np.array(times)
    # Selection: 20 early and 100 late cells per replicate.
    selected = np.concatenate([
        np.flatnonzero((labels == t) & (np.array(replicates) == r))[:n]
        for r in ("a", "b", "c") for t, n in (("early", 20), ("late", 100))
    ])

    pooled = compare_cells(cellwise, selected, list(range(len(labels))), min_log2_fold_change=0)
    within = compare_cells(cellwise, selected, block="time", min_log2_fold_change=0)
    pooled_test, within_test = pooled["replicate_test"], within["replicate_test"]

    assert pooled_test["log2_fold_change"][0] > 0.5
    assert pooled_test["fdr"][0] < 0.05
    assert abs(within_test["log2_fold_change"][0]) < 0.2
    assert within_test["fdr"][0] > 0.05
    assert [r["time_points"] for r in within_test["replicates"]] == [["early", "late"]] * 3


def test_within_time_drops_sparse_time_points_and_reports_them(replicated):
    cellwise, _ = replicated
    times = _time_labels(1200)
    with_times = {**cellwise, **time_totals(cellwise, times)}
    t0 = [c for c in range(1200) if times[c] == "t0"]
    t1 = [c for c in range(1200) if times[c] == "t1"]
    result = compare_cells(with_times, t0[:20] + t1[:1], block="time")

    assert result["blocks"] == [
        {"name": "t0", "n_selected": 20, "n_reference": 380, "used": True},
        {"name": "t1", "n_selected": 1, "n_reference": 399, "used": False},
    ]
    assert result["n_selected"] == 20
    with pytest.raises(ValueError, match="No time point"):
        t2 = [c for c in range(1200) if times[c] == "t2"]
        compare_cells(with_times, t0[:1] + t1[:1] + t2[:1], block="time")


def test_within_time_needs_time_points_and_a_known_block(dataset, replicated):
    cellwise, _ = dataset
    with pytest.raises(ValueError, match="no time point totals"):
        compare_cells(cellwise, list(range(60)), block="time")
    cellwise, marker_cells = replicated
    with_times = {**cellwise, **time_totals(cellwise, _time_labels(1200))}
    with pytest.raises(ValueError, match="'block'"):
        compare_cells(with_times, marker_cells, block="replicate")


def test_within_time_serializes_its_blocks(replicated):
    cellwise, marker_cells = replicated
    with_times = {**cellwise, **time_totals(cellwise, _time_labels(1200))}
    body = json.loads(json.dumps(result_to_json(compare_cells(with_times, marker_cells, block="time"))))
    assert body["block"] == "time"
    assert [b["name"] for b in body["blocks"]] == ["t0", "t1", "t2"]
    pooled = result_to_json(compare_cells(with_times, marker_cells))
    assert pooled["block"] is None and "blocks" not in pooled


def test_endpoints_accept_and_validate_block(request_endpoint, replicated, monkeypatch):
    post, body = request_endpoint
    status, result = post({**body, "block": "nonsense"})
    assert status == 400
    assert "'block'" in result["error"]
    status, result = post(body)
    assert status == 200
    assert result["block"] is None
