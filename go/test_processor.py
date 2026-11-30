"""Compile the gotea processor and check its statistics on a small ontology."""

from __future__ import annotations

import json
import os
import platform
import shutil
import subprocess
from math import comb
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
SRC = HERE / "gotea"
FIXTURES = HERE / "fixtures"
PRE_SRC = ["preprocessor.cpp", "oboparser.cpp", "gafparser.cpp", "termbuilder.cpp", "linkbuilder.cpp"]


def _compile(out: Path) -> tuple[Path, Path]:
    if platform.system() == "Linux" and shutil.which("g++"):
        cxx, extra = "g++", ["-fopenmp"]
    elif shutil.which("clang++"):
        # No OpenMP on macOS clang; the processor only needs the header to exist.
        (out / "omp.h").write_text("")
        cxx, extra = "clang++", [f"-I{out}"]
    else:
        pytest.skip("No C++ compiler.")
    flags = ["-std=c++11", "-O2", *extra]
    subprocess.run([cxx, *flags, str(SRC / "processor.cpp"), "-o", str(out / "processor")], check=True)
    subprocess.run(
        [cxx, *flags, *(str(SRC / f) for f in PRE_SRC), "-o", str(out / "preprocessor")], check=True
    )
    return out / "processor", out / "preprocessor"


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    out = tmp_path_factory.mktemp("gotea")
    processor, preprocessor = _compile(out)
    subprocess.run([preprocessor, "obo", FIXTURES / "onto_obo.txt", out / "obo_obj"],
                   check=True, capture_output=True)
    subprocess.run([preprocessor, "gaf", FIXTURES / "gaf.txt", out / "gaf_obj"],
                   check=True, capture_output=True)

    def _run(pval: float, genes: list[str]) -> dict:
        genes_file = out / "genes.txt"
        genes_file.write_text(" ".join(genes))
        result = subprocess.run(
            [processor, str(pval), "1", out / "obo_obj", out / "gaf_obj", genes_file],
            check=True, capture_output=True, env={**os.environ, "OMP_NUM_THREADS": "1"},
        )
        return json.loads(result.stdout)

    return _run


def _nodes(result: dict) -> dict[str, dict]:
    nodes: dict[str, dict] = {}

    def walk(children: list[dict]) -> None:
        for node in children:
            nodes[node["term_id"]] = node
            walk(node["children"])

    for aspect in result["tree"].values():
        walk(aspect)
    return nodes


def _upper_tail(k: int, n: int, big_k: int, big_n: int) -> float:
    return sum(comb(big_k, i) * comb(big_n - big_k, n - i)
               for i in range(k, min(n, big_k) + 1)) / comb(big_n, n)


def _bh(pvalues: dict[str, float]) -> dict[str, float]:
    ordered = sorted(pvalues, key=pvalues.get)
    m = len(ordered)
    adjusted, running = {}, 1.0
    for rank in range(m, 0, -1):
        term = ordered[rank - 1]
        running = min(running, pvalues[term] * m / rank)
        adjusted[term] = running
    return adjusted


GENES = (FIXTURES / "genes.txt").read_text().split()
# The processor draws only the query genes that have annotations.
ANNOTATED = {line.split("\t")[1] for line in (FIXTURES / "gaf.txt").read_text().splitlines()
             if line and not line.startswith("!")}


def test_pval_is_upper_tail_hypergeometric(run):
    result = run(1.0, GENES)
    nodes = _nodes(result)
    assert nodes
    n_query = len(set(GENES) & ANNOTATED)
    assert 0 < n_query < len(GENES)
    for node in nodes.values():
        expected = _upper_tail(node["matched"], n_query, node["total"], result["total_genes"])
        assert node["pval"] == pytest.approx(expected, rel=1e-9)


def test_fdr_is_benjamini_hochberg_over_terms_with_matches(run):
    result = run(1.0, GENES)
    nodes = _nodes(result)
    expected = _bh({term: node["pval"] for term, node in nodes.items()})
    assert set(result["fdr"]) == set(nodes)
    for term, value in result["fdr"].items():
        assert value == pytest.approx(expected[term], rel=1e-9)


def test_threshold_filters_on_upper_tail_and_keeps_fdr_of_all_tests(run):
    full = run(1.0, GENES)
    pvalues = {term: node["pval"] for term, node in _nodes(full).items()}
    threshold = sorted(pvalues.values())[len(pvalues) // 2]
    result = run(threshold, GENES)
    shown = _nodes(result)
    assert set(shown) == {term for term, p in pvalues.items() if p <= threshold}
    assert set(result["gene_associations"]) == set(shown)
    for term in shown:
        assert result["fdr"][term] == pytest.approx(full["fdr"][term], rel=1e-9)


def test_long_gene_name_is_truncated_safely(run):
    result = run(1.0, [*GENES, "X" * 5000])
    assert _nodes(result) == _nodes(run(1.0, GENES))
