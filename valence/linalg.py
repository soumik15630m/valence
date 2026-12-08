"""Exact rational linear feasibility, used by the conservation layer.

Floating point has no place here. A refutation says "no solution exists", and a
rounding error in that claim means telling a chemist their correct reaction is
impossible. Everything in this module is exact over `Fraction`, and the simplex
uses Bland's rule so that termination is guaranteed rather than typical.
"""

from __future__ import annotations

from collections.abc import Sequence
from fractions import Fraction
from itertools import product as iter_product

Matrix = Sequence[Sequence[Fraction]]
Vector = Sequence[Fraction]


def _as_fraction_rows(rows: Sequence[Sequence[int | Fraction]]) -> list[list[Fraction]]:
    return [[Fraction(v) for v in row] for row in rows]


def phase_one_feasible(
    columns: Sequence[Sequence[int | Fraction]],
    target: Sequence[int | Fraction],
) -> list[Fraction] | None:
    """Return a non-negative rational `z` with `columns @ z == target`, or None.

    `columns[j]` is the j-th column, given as its entries down the rows. The
    result is exact; None means provably no non-negative rational solution
    exists, which is the only basis on which this module permits a refutation.
    """
    if not columns:
        return [] if all(Fraction(t) == 0 for t in target) else None
    rows = len(target)
    n = len(columns)
    if any(len(col) != rows for col in columns):
        raise ValueError("Every column must have one entry per row")

    # Constraint rows, normalised so the right-hand side is non-negative.
    body: list[list[Fraction]] = []
    rhs: list[Fraction] = []
    for i in range(rows):
        row = [Fraction(columns[j][i]) for j in range(n)]
        value = Fraction(target[i])
        if value < 0:
            row = [-v for v in row]
            value = -value
        body.append(row)
        rhs.append(value)

    # Tableau: [ body | identity (artificials) | rhs ], plus a Phase-I objective
    # row minimising the sum of artificials.
    width = n + rows
    tableau: list[list[Fraction]] = []
    for i in range(rows):
        artificial = [Fraction(1) if k == i else Fraction(0) for k in range(rows)]
        tableau.append([*body[i], *artificial, rhs[i]])
    objective = [Fraction(0)] * (width + 1)
    for i in range(rows):
        for j in range(n):
            objective[j] -= body[i][j]
        objective[width] -= rhs[i]
    tableau.append(objective)

    basis = [n + i for i in range(rows)]

    while True:
        # Bland's rule: lowest-index column with a negative reduced cost.
        entering = next((j for j in range(width) if tableau[rows][j] < 0), None)
        if entering is None:
            break
        candidates = [i for i in range(rows) if tableau[i][entering] > 0]
        if not candidates:
            # Phase-I objective is bounded below by zero, so this cannot happen
            # for a well-formed tableau.
            raise ArithmeticError("Unbounded Phase-I objective")
        best = min(
            candidates,
            key=lambda i: (tableau[i][width] / tableau[i][entering], basis[i]),
        )
        pivot = tableau[best][entering]
        tableau[best] = [v / pivot for v in tableau[best]]
        for i in range(rows + 1):
            if i == best:
                continue
            factor = tableau[i][entering]
            if factor:
                pivot_row = tableau[best]
                tableau[i] = [a - factor * b for a, b in zip(tableau[i], pivot_row, strict=True)]
        basis[best] = entering

    if -tableau[rows][width] != 0:
        return None

    solution = [Fraction(0)] * n
    for i in range(rows):
        if basis[i] < n:
            solution[basis[i]] = tableau[i][width]
    return solution


def feasible_strictly_positive(
    columns: Sequence[Sequence[int | Fraction]],
    required: Sequence[int],
) -> list[Fraction] | None:
    """Solve `columns @ x == 0` with x >= 0, and x > 0 on `required`.

    Scaling is free in a homogeneous system, so "strictly positive" and ">= 1"
    are the same question; substituting `x_i = 1 + u_i` on the required columns
    turns it into the Phase-I problem above.
    """
    n = len(columns)
    if not n:
        return None
    required_set = set(required)
    if any(i < 0 or i >= n for i in required_set):
        raise ValueError("Required index out of range")
    rows = len(columns[0])
    offset = [Fraction(0)] * rows
    for i in required_set:
        for r in range(rows):
            offset[r] += Fraction(columns[i][r])
    target = [-v for v in offset]
    shifted = phase_one_feasible(columns, target)
    if shifted is None:
        return None
    return [shifted[j] + (Fraction(1) if j in required_set else Fraction(0)) for j in range(n)]


def bounded_integer_solution(
    columns: Sequence[Sequence[int]],
    bounds: Sequence[tuple[int, int]],
) -> list[int] | None:
    """Enumerate `columns @ x == 0` for integer x inside per-column bounds.

    Deliberately an exhaustive search. The systems are tiny (a product plus a
    handful of precursors) and exhaustiveness is what licenses the refutation;
    a heuristic that merely failed to find a solution would not.
    """
    if len(columns) != len(bounds):
        raise ValueError("One bound per column is required")
    if not columns:
        return None
    rows = len(columns[0])
    ranges = [range(low, high + 1) for low, high in bounds]
    for assignment in iter_product(*ranges):
        if all(
            sum(assignment[j] * columns[j][r] for j in range(len(columns))) == 0
            for r in range(rows)
        ):
            return list(assignment)
    return None


def search_space(bounds: Sequence[tuple[int, int]]) -> int:
    total = 1
    for low, high in bounds:
        total *= max(0, high - low + 1)
    return total
