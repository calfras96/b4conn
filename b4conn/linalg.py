"""Exact rational linear algebra over Fraction - no external dependencies.

Matrices are lists of rows; entries are ints or fractions.Fraction.
"""
from fractions import Fraction as Fr
from math import gcd
from functools import reduce


def _fr(M):
    return [[Fr(x) for x in row] for row in M]


def rref(M):
    """Reduced row echelon form. Returns (R, pivot_columns)."""
    R = _fr(M)
    rows = len(R)
    cols = len(R[0]) if rows else 0
    pivots = []
    r = 0
    for c in range(cols):
        pivot = next((i for i in range(r, rows) if R[i][c] != 0), None)
        if pivot is None:
            continue
        R[r], R[pivot] = R[pivot], R[r]
        pv = R[r][c]
        R[r] = [x / pv for x in R[r]]
        for i in range(rows):
            if i != r and R[i][c] != 0:
                f = R[i][c]
                R[i] = [a - f * b for a, b in zip(R[i], R[r])]
        pivots.append(c)
        r += 1
        if r == rows:
            break
    return R, pivots


def rank(M):
    return len(rref(M)[1])


def transpose(M):
    return [list(col) for col in zip(*M)]


def nullspace(M):
    """Basis of {x : M x = 0} as lists of Fractions."""
    R, pivots = rref(M)
    cols = len(M[0]) if M else 0
    free = [c for c in range(cols) if c not in pivots]
    basis = []
    for f in free:
        v = [Fr(0)] * cols
        v[f] = Fr(1)
        for i, p in enumerate(pivots):
            v[p] = -R[i][f]
        basis.append(v)
    return basis


def integerise(v):
    """Scale a rational vector to a primitive integer vector, first nonzero
    entry positive."""
    denoms = [x.denominator for x in v]
    scale = reduce(lambda a, b: a * b // gcd(a, b), denoms, 1)
    w = [int(x * scale) for x in v]
    g = reduce(gcd, (abs(x) for x in w if x != 0))
    w = [x // g for x in w]
    if next(x for x in w if x != 0) < 0:
        w = [-x for x in w]
    return w


def in_span(target, rows):
    """Is target a rational combination of the given row vectors?"""
    A = [list(r) for r in rows]
    return rank(transpose(A)) == rank(transpose(A + [list(target)]))
