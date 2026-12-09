"""Soundness of the exact feasibility core.

A refutation rests entirely on this module, so the tests here check the claim
that matters: when it reports no solution, brute force finds none either.
"""

from __future__ import annotations

import random
from fractions import Fraction
from itertools import product as iter_product

import pytest

from valence.numeric.linalg import (
    bounded_integer_solution,
    feasible_strictly_positive,
    phase_one_feasible,
    search_space,
)


def test_phase_one_solves_a_feasible_system():
    # x0 + 2*x1 == 4 has non-negative solutions.
    solution = phase_one_feasible([[1], [2]], [4])
    assert solution is not None
    assert solution[0] + 2 * solution[1] == 4
    assert all(v >= 0 for v in solution)


def test_phase_one_rejects_a_negative_only_target():
    # x0 >= 0 with x0 == -1 has none.
    assert phase_one_feasible([[1]], [-1]) is None


def test_phase_one_handles_an_empty_column_set():
    assert phase_one_feasible([], [0]) == []
    assert phase_one_feasible([], [3]) is None


def test_strictly_positive_requires_every_required_column():
    # Columns +1 and -1: x0 == x1, both strictly positive. Feasible.
    solution = feasible_strictly_positive([[1], [-1]], [0, 1])
    assert solution is not None
    assert solution[0] == solution[1] >= 1


def test_strictly_positive_rejects_a_one_sided_system():
    # Only a positive column: x0 > 0 cannot satisfy x0 == 0.
    assert feasible_strictly_positive([[1]], [0]) is None


def test_returned_witness_actually_solves_the_system():
    columns = [[6, 6], [7, 8], [-13, -14]]
    solution = feasible_strictly_positive(columns, [0, 1, 2])
    if solution is not None:
        for row in range(2):
            assert sum(solution[j] * columns[j][row] for j in range(3)) == 0
        assert all(v >= 1 for v in solution)


def test_bounded_integer_search_finds_a_known_solution():
    # 2*A -> B with A = C3, B = C6.
    assert bounded_integer_solution([[3], [-6]], [(1, 8), (1, 4)]) == [2, 1]


def test_bounded_integer_search_reports_absence():
    # C6 cannot give C7 with a product coefficient of at most 4.
    assert bounded_integer_solution([[6], [-7]], [(1, 8), (1, 4)]) is None


def test_bounded_integer_search_rejects_mismatched_bounds():
    with pytest.raises(ValueError):
        bounded_integer_solution([[1], [-1]], [(1, 2)])


def test_search_space_counts_the_grid():
    assert search_space([(1, 8), (1, 4)]) == 32
    assert search_space([(1, 0)]) == 0


def _brute_force_has_integer_solution(columns, limit=12):
    rows = len(columns[0])
    ranges = [range(1, limit + 1)] * len(columns)
    for assignment in iter_product(*ranges):
        if all(
            sum(assignment[j] * columns[j][r] for j in range(len(columns))) == 0
            for r in range(rows)
        ):
            return True
    return False


@pytest.mark.parametrize("seed", range(40))
def test_infeasible_report_is_never_contradicted_by_brute_force(seed):
    """The direction that licenses a refutation.

    If no positive rational solution exists then no positive integer solution
    exists either, so brute force must agree. A disagreement here would mean the
    engine can call correct chemistry impossible.
    """
    rng = random.Random(seed)
    n = rng.randint(2, 3)
    rows = rng.randint(1, 3)
    columns = [[rng.randint(-6, 6) for _ in range(rows)] for _ in range(n)]
    if feasible_strictly_positive(columns, range(n)) is None:
        assert not _brute_force_has_integer_solution(columns)


@pytest.mark.parametrize("seed", range(40))
def test_feasible_witness_is_exact_when_reported(seed):
    rng = random.Random(seed)
    n = rng.randint(2, 4)
    rows = rng.randint(1, 3)
    columns = [[rng.randint(-5, 5) for _ in range(rows)] for _ in range(n)]
    solution = feasible_strictly_positive(columns, range(n))
    if solution is not None:
        assert all(isinstance(v, Fraction) for v in solution)
        assert all(v >= 1 for v in solution)
        for row in range(rows):
            assert sum(solution[j] * columns[j][row] for j in range(n)) == 0
