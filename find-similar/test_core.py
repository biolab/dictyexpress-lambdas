"""Distance calculations of the find-similar service."""

from __future__ import annotations

import numpy as np
import pytest

from core import build_samples_arrays, compute_distances, correlation_distance, select_samples_genes


def _ranks(values: np.ndarray) -> np.ndarray:
    return np.argsort(np.argsort(values, axis=1), axis=1).astype(float)


@pytest.fixture
def matrix():
    rng = np.random.default_rng(0)
    expression = rng.gamma(2.0, 5.0, size=(40, 7))
    expression[5] = expression[0] * 3 + 1          # same shape as gene 0
    expression[6] = -expression[0]                  # opposite shape
    expression[7] = 4.0                             # constant
    return {
        "genes": np.array([f"DDB_G{i:07d}" for i in range(40)]),
        "expression": expression,
        "rank_expression": _ranks(expression),
        "timepoints": np.arange(7),
    }


def test_correlation_distance_matches_numpy(matrix):
    expression = matrix["expression"]
    distances = correlation_distance(expression, expression[0])
    expected = 1 - np.array([np.corrcoef(expression[0], row)[0, 1] for row in expression])
    finite = np.isfinite(distances)
    assert not finite[7]
    np.testing.assert_allclose(distances[finite], expected[finite], atol=1e-12)


@pytest.mark.parametrize("distance", ["pearson", "spearman", "euclidean"])
def test_query_gene_is_excluded_and_results_are_sorted(matrix, distance):
    result = compute_distances(matrix, "DDB_G0000000", distance)
    genes = [row["gene"] for row in result]
    assert "DDB_G0000000" not in genes
    assert len(genes) == 39
    values = [row["distance"] for row in result]
    assert values == sorted(values)


def test_pearson_ranks_linear_copy_first_and_opposite_last(matrix):
    result = compute_distances(matrix, "DDB_G0000000", "pearson")
    assert result[0]["gene"] == "DDB_G0000005"
    assert result[0]["distance"] == pytest.approx(0.0, abs=1e-12)
    finite = [row for row in result if np.isfinite(row["distance"])]
    assert finite[-1]["gene"] == "DDB_G0000006"
    assert finite[-1]["distance"] == pytest.approx(2.0)
    assert result[-1]["gene"] == "DDB_G0000007"  # constant profile: no correlation


def test_spearman_uses_ranks(matrix):
    result = compute_distances(matrix, "DDB_G0000000", "spearman")
    ranks = matrix["rank_expression"]
    expected = {
        gene: 1 - np.corrcoef(ranks[0], ranks[i])[0, 1]
        for i, gene in enumerate(matrix["genes"]) if i not in (0, 7)
    }
    for row in result:
        if row["gene"] in expected:
            assert row["distance"] == pytest.approx(expected[row["gene"]], abs=1e-12)


def test_euclidean(matrix):
    result = {row["gene"]: row["distance"] for row in compute_distances(matrix, "DDB_G0000000", "euclidean")}
    expression = matrix["expression"]
    assert result["DDB_G0000003"] == pytest.approx(np.linalg.norm(expression[3] - expression[0]))


def test_limit_returns_the_nearest_genes_in_order(matrix):
    full = compute_distances(matrix, "DDB_G0000000", "euclidean")
    assert compute_distances(matrix, "DDB_G0000000", "euclidean", limit=5) == full[:5]


def test_unknown_gene_and_metric(matrix):
    with pytest.raises(KeyError):
        compute_distances(matrix, "DDB_G9999999", "pearson")
    with pytest.raises(ValueError):
        compute_distances(matrix, "DDB_G0000000", "cosine")


def test_samples_round_trip():
    artifact = build_samples_arrays([(2, {"b": 1.5}), (1, {"a": 2.0, "b": 0.5})])
    assert select_samples_genes(artifact, ["a", "b", "z"]) == {
        "2": {"b": 1.5},
        "1": {"a": 2.0, "b": 0.5},
    }
