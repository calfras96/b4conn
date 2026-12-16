"""Dimension lattice Z^4 and the six B4 bridge generators.

Basis order: [kg, m, s, A]. A physical dimension is an integer 4-vector
of exponents. The six generators are the 90-degree coordinate-plane
rotations of Paper 1.
"""
from __future__ import annotations
from itertools import combinations

AXES = ("kg", "m", "s", "A")
IDX = {a: i for i, a in enumerate(AXES)}


def generator(i: int, j: int):
    """90-degree rotation in the (i, j) coordinate plane: e_i -> e_j -> -e_i."""
    R = [[1 if r == c else 0 for c in range(4)] for r in range(4)]
    R[i][i] = 0
    R[j][j] = 0
    R[j][i] = 1   # e_i -> +e_j
    R[i][j] = -1  # e_j -> -e_i
    return tuple(tuple(row) for row in R)


GENERATORS = {
    (AXES[i], AXES[j]): generator(i, j) for i, j in combinations(range(4), 2)
}


def matmul(A, B):
    return tuple(
        tuple(sum(A[r][k] * B[k][c] for k in range(4)) for c in range(4))
        for r in range(4)
    )


def rotation_group_order() -> int:
    """Closure of the six generators; Paper 1 asserts order 192."""
    gens = list(GENERATORS.values())
    group = set(gens)
    frontier = set(gens)
    while frontier:
        new = set()
        for g in frontier:
            for h in gens:
                p = matmul(g, h)
                if p not in group:
                    group.add(p)
                    new.add(p)
        frontier = new
    return len(group)
