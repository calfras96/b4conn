"""Convention test: rebuild the connection in Gaussian/CGS units.

In Gaussian units there is no independent charge dimension: the esu has
half-integer mechanical exponents, esu = g^(1/2) cm^(3/2) s^(-1). The
dimension lattice is therefore rank 3 but *finer* than Z^3 (half-integer
entries allowed), and mu0/eps0 do not exist as constants.

If the holonomy structure, the degenerate frame, and the G-obstruction
functional survive translation into this lattice, they are properties of
the physics, not of the SI convention.
"""
from __future__ import annotations
from fractions import Fraction as Fr
from itertools import product, combinations
from .linalg import rank as _rank, transpose as _T, nullspace as _null, integerise

# Gaussian base order: [g, cm, s]
G_AXES = ("g", "cm", "s")

# CGS values
C_CGS = 2.99792458e10          # cm/s
HBAR_CGS = 1.054571817e-27     # erg s
G_CGS = 6.67430e-8             # cm^3 g^-1 s^-2
E_ESU = 4.80320471e-10         # statcoulomb

GAUSS_CONSTANTS = {
    "c":    ((Fr(0), Fr(1), Fr(-1)), C_CGS),
    "hbar": ((Fr(1), Fr(2), Fr(-1)), HBAR_CGS),
    "G":    ((Fr(-1), Fr(3), Fr(-2)), G_CGS),
    "e":    ((Fr(1, 2), Fr(3, 2), Fr(-1)), E_ESU),
}

# Embedding of the SI axes into the Gaussian lattice:
# kg -> g, m -> cm, s -> s, A -> esu/s = [1/2, 3/2, -2]
SI_TO_GAUSS = {
    "kg": (Fr(1), Fr(0), Fr(0)),
    "m":  (Fr(0), Fr(1), Fr(0)),
    "s":  (Fr(0), Fr(0), Fr(1)),
    "A":  (Fr(1, 2), Fr(3, 2), Fr(-2)),
}


def _exp_matrix(names):
    return [list(GAUSS_CONSTANTS[n][0]) for n in names]


def gauss_loop_lattice(names=("c", "hbar", "G", "e")):
    """Integer generators of the dimensionless-monomial lattice."""
    M = _exp_matrix(list(names))
    return [dict(zip(names, integerise(v))) for v in _null(_T(M))]


def gauss_value(expo):
    v = 1.0
    for n, k in expo.items():
        v *= GAUSS_CONSTANTS[n][1] ** k
    return v


def gauss_frame_ranks():
    """Rank of every 3-subset of the four Gaussian constants."""
    out = {}
    for sub in combinations(("c", "hbar", "G", "e"), 3):
        out[sub] = _rank(_exp_matrix(list(sub)))
    return out


def gauss_g_obstruction():
    """Normal to span{c, hbar, e} in Q^3 (integer, sign-normalised)."""
    M = _exp_matrix(["c", "hbar", "e"])
    null = _null(M)
    assert len(null) == 1
    return tuple(integerise(null[0]))


def chi_pullback():
    """Pull the Gaussian obstruction back along the SI embedding: the value
    of chi_gauss on each SI axis. If this is +/-(1, -1, -1, 1) the SI
    functional chi = (kg + A) - (m + s) is convention-invariant."""
    chi = gauss_g_obstruction()
    out = {}
    for axis, vec in SI_TO_GAUSS.items():
        out[axis] = sum(Fr(c) * x for c, x in zip(chi, vec))
    return chi, out


def sixth_edge_gauss():
    """The mass<->current transport target in Gaussian units and its
    minimal representatives. Target dim: g - (esu/s) = [1/2, -3/2, 2].

    Integer exponents in {c, hbar, e} solve it via e; the e-free
    representative sqrt(hbar/c^5) needs half-integer exponents - the
    Gaussian shadow of the D4* half-weights."""
    target = (Fr(1, 2), Fr(-3, 2), Fr(2))
    sols = []
    names = ("c", "hbar", "e")
    dims = [GAUSS_CONSTANTS[n][0] for n in names]
    # search integer and half-integer exponents
    halves = [Fr(k, 2) for k in range(-12, 13)]
    best, best_norm = [], None
    for combo in product(halves, repeat=3):
        d = tuple(sum(k * dims[i][ax] for i, k in enumerate(combo))
                  for ax in range(3))
        if d != target:
            continue
        norm = sum(abs(k) for k in combo)
        if best_norm is None or norm < best_norm:
            best, best_norm = [combo], norm
        elif norm == best_norm:
            best.append(combo)
    return target, [dict(zip(names, c)) for c in best]
