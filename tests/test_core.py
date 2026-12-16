import math
from b4conn.lattice import rotation_group_order
from b4conn.constants import CONSTANTS, ALPHA, monomial_value, monomial_dim
from b4conn.holonomy import loop_lattice, canonical_edges, edge_targets, in_rational_span

def test_group_order():
    assert rotation_group_order() == 192

def test_loop_lattice_rank_and_values():
    gens = loop_lattice(["c", "hbar", "G", "e", "mu0", "X"])
    assert len(gens) == 2
    vals = sorted(monomial_value(g) for g in gens)
    # one loop is the X definition (value 1), one is 4*pi*alpha (or inverse)
    assert any(abs(v - 1) < 1e-9 for v in vals)
    assert any(abs(v - 4*math.pi*ALPHA) < 1e-6 * 4*math.pi*ALPHA
               or abs(1/v - 4*math.pi*ALPHA) < 1e-6 * 4*math.pi*ALPHA for v in vals)

def test_G_not_in_any_loop():
    for g in loop_lattice(["c", "hbar", "G", "e", "mu0", "X"]):
        assert g.get("G", 0) == 0

def test_every_edge_solvable_with_G():
    edges = canonical_edges(["c", "hbar", "G", "e", "mu0"])
    for e, sol in edges.items():
        assert sol is not None, e
        assert monomial_dim(sol) == edge_targets()[e]

def test_qm_edge_needs_G():
    assert not in_rational_span((1, 0, -1, 0), ["c", "hbar", "e", "mu0"])


from b4conn.gaussian import gauss_loop_lattice, gauss_frame_ranks, chi_pullback, gauss_value

def test_gaussian_unique_loop_is_alpha():
    gens = gauss_loop_lattice()
    assert len(gens) == 1 and gens[0].get("G", 0) == 0
    v = gauss_value(gens[0])
    assert abs(v - 1/ALPHA) < 1e-5 * (1/ALPHA) or abs(v - ALPHA) < 1e-5 * ALPHA

def test_gaussian_degenerate_frame():
    ranks = gauss_frame_ranks()
    degen = [s for s, r in ranks.items() if r < 3]
    assert degen == [("c", "hbar", "e")]

def test_chi_convention_invariant():
    _, pull = chi_pullback()
    assert (pull["kg"], pull["m"], pull["s"], pull["A"]) == (1, -1, -1, 1)


import math as _m
from b4conn.holonomy import physical_gauge, alpha_twist, face_holonomies

def test_physical_gauge_twists():
    tw = alpha_twist(physical_gauge())
    assert tw[("kg", "s")] == -1 and tw[("kg", "A")] == -1
    assert all(t == 0 for e, t in tw.items() if e not in (("kg", "s"), ("kg", "A")))

def test_curvature_on_gravity_faces():
    faces = face_holonomies(physical_gauge())
    from b4conn.constants import monomial_value, ALPHA
    n = {}
    for f, expo in faces.items():
        v = monomial_value({k: x for k, x in expo.items() if x})
        n[f] = round(_m.log(v, 4 * _m.pi * ALPHA)) if abs(v - 1) > 1e-9 else 0
    assert n["kg-m-s"] == 1 and n["kg-m-A"] == 1
    assert n["kg-s-A"] == 0 and n["m-s-A"] == 0
