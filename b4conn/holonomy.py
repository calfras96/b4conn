"""The bridge connection and its holonomy.

Multiplication by a constant translates the exponent lattice by that
constant's dimension vector. A dimensionless monomial in the constants is
a closed loop; the set of loops is the integer nullspace of the exponent
matrix (the "loop lattice"), and the numeric values of its generators are
the holonomy group of the connection.

An *ideal edge constant* for the K4 edge (i, j) is a monomial in the
physical constants with dimension e_i - e_j: the pure-ratio transport
coefficient the bridge picture wants. Edge constants are well defined
only modulo the loop lattice (i.e. modulo powers of 4*pi*alpha): this is
gauge freedom, and face curvature is correspondingly a gauge-dependent
distribution of a gauge-invariant total.
"""
from __future__ import annotations
from itertools import product, combinations
from .linalg import rank as _rank, transpose as _T, nullspace as _null, integerise, in_span
from .constants import CONSTANTS, monomial_value, monomial_dim, fmt_monomial
from .lattice import AXES, IDX


def _exponent_matrix(names):
    return [list(CONSTANTS[n][0]) for n in names]  # rows = constants


def loop_lattice(names):
    """Integer generators of the nullspace of the exponent matrix
    (combinations a with sum_i a_i * dim_i = 0)."""
    M = _exponent_matrix(names)
    return [dict(zip(names, integerise(v))) for v in _null(_T(M))]


def solve_edge(target, names, max_exp=6):
    """All minimal-L1 integer monomials in `names` with dimension `target`.

    Brute force over exponent range; exact and transparent. Returns a list
    of solutions of minimal L1 norm (may be empty)."""
    dims = [CONSTANTS[n][0] for n in names]
    best, best_norm = [], None
    rng = range(-max_exp, max_exp + 1)
    for combo in product(rng, repeat=len(names)):
        d = [sum(k * dims[idx][i] for idx, k in enumerate(combo)) for i in range(4)]
        if tuple(d) != tuple(target):
            continue
        norm = sum(abs(k) for k in combo)
        if best_norm is None or norm < best_norm:
            best, best_norm = [combo], norm
        elif norm == best_norm:
            best.append(combo)
    return [dict(zip(names, c)) for c in best]


def in_rational_span(target, names) -> bool:
    """Is `target` a rational combination of the given constants' dims?"""
    return in_span(target, _exponent_matrix(names))


def edge_targets():
    """K4 edges (i, j) with target dimension e_i - e_j."""
    out = {}
    for a, b in combinations(range(4), 2):
        t = [0, 0, 0, 0]
        t[a], t[b] = 1, -1
        out[(AXES[a], AXES[b])] = tuple(t)
    return out


def canonical_edges(names, max_exp=6):
    """Deterministic gauge choice: minimal-L1 monomial per edge, ties broken
    lexicographically by exponent tuple."""
    chosen = {}
    for edge, target in edge_targets().items():
        sols = solve_edge(target, names, max_exp)
        if not sols:
            chosen[edge] = None
            continue
        sols.sort(key=lambda s: tuple(s[n] for n in names))
        chosen[edge] = sols[0]
    return chosen


def _edge_monomial(edges, i, j):
    """Exponents for transport i -> j (inverse if stored as (j, i))."""
    if (i, j) in edges:
        return edges[(i, j)]
    inv = edges[(j, i)]
    return {k: -v for k, v in inv.items()}


def face_holonomies(edges):
    """Loop monomial around each oriented triangle and 4-cycle of K4."""
    faces = {}
    for tri in combinations(AXES, 3):
        cyc = list(tri) + [tri[0]]
        expo = {}
        for a, b in zip(cyc, cyc[1:]):
            for k, v in _edge_monomial(edges, a, b).items():
                expo[k] = expo.get(k, 0) + v
        faces["-".join(tri)] = expo
    # the three 4-cycles (complementary pairs give the quads)
    quads = [("kg", "m", "s", "A"), ("kg", "m", "A", "s"), ("kg", "s", "m", "A")]
    for q in quads:
        cyc = list(q) + [q[0]]
        expo = {}
        for a, b in zip(cyc, cyc[1:]):
            for k, v in _edge_monomial(edges, a, b).items():
                expo[k] = expo.get(k, 0) + v
        faces["-".join(q) + " (quad)"] = expo
    return faces


def g_obstruction_functional():
    """The linear functional chi with chi(v) = 0 iff v is reachable without G.

    Computed as the normal vector to span{c, hbar, e, mu0}."""
    M = _exponent_matrix(["c", "hbar", "e", "mu0"])
    null = _null(M)  # normal vectors to the row span
    assert len(null) == 1
    return tuple(integerise(null[0]))


# --- physical gauge -------------------------------------------------------

# The constant each bridge law actually uses (Paper 1, Section 4 table).
PHYSICAL_ASSIGNMENT = {
    ("kg", "m"): "G",     # GR:  r = 2Gm/c^2
    ("kg", "s"): "hbar",  # QM:  E = hbar*omega
    ("m", "s"):  "c",     # SR:  L = ct
    ("m", "A"):  "mu0",   # EM1: F = qvB
    ("s", "A"):  "e",     # EM2: I = dq/dt
}
# kg-A: the sixth bridge uses X = hbar/(c^2 e), expanded in the base constants.
X_EXPANDED = {"hbar": 1, "c": -2, "e": -1}


def solve_edge_required(target, names, required, max_exp=6):
    """Minimal-L1 integer monomial with the required constant's exponent != 0."""
    from itertools import product as _prod
    dims = [CONSTANTS[n][0] for n in names]
    ridx = names.index(required)
    best, best_norm = None, None
    rng = range(-max_exp, max_exp + 1)
    for combo in _prod(rng, repeat=len(names)):
        if combo[ridx] == 0:
            continue
        d = [sum(k * dims[idx][i] for idx, k in enumerate(combo)) for i in range(4)]
        if tuple(d) != tuple(target):
            continue
        norm = sum(abs(k) for k in combo)
        if best_norm is None or norm < best_norm or \
           (norm == best_norm and combo < best):
            best, best_norm = combo, norm
    return dict(zip(names, best)) if best else None


def physical_gauge(names=("c", "hbar", "G", "e", "mu0")):
    """Edge monomials forced to contain their physically assigned constant."""
    names = list(names)
    edges = {}
    for edge, target in edge_targets().items():
        if edge == ("kg", "A"):
            edges[edge] = dict(X_EXPANDED)
            continue
        req = PHYSICAL_ASSIGNMENT[edge]
        edges[edge] = solve_edge_required(target, names, req)
    return edges


def alpha_twist(edges, names=("c", "hbar", "G", "e", "mu0")):
    """Per-edge twist t: physical rep = canonical rep * (alpha loop)^t."""
    loop = loop_lattice(list(names))[0]  # the 4*pi*alpha loop
    canon = canonical_edges(list(names))
    twists = {}
    for edge, phys in edges.items():
        diff = {n: phys.get(n, 0) - canon[edge].get(n, 0) for n in names}
        ts = {round(diff[n] / loop[n]) for n in names if loop.get(n, 0) != 0}
        # consistency: diff must be an exact multiple of the loop
        t = ts.pop() if len(ts) == 1 else None
        if t is not None and all(diff[n] == t * loop.get(n, 0) for n in names):
            twists[edge] = t
        else:
            twists[edge] = None  # not a pure loop multiple (shouldn't happen)
    return twists
