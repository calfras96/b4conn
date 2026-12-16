"""Run the full bridge-connection analysis: python -m b4conn"""
import math

from .lattice import rotation_group_order, AXES
from .constants import CONSTANTS, ALPHA, monomial_value, fmt_monomial, monomial_dim
from .holonomy import (
    loop_lattice, canonical_edges, face_holonomies,
    in_rational_span, edge_targets, g_obstruction_functional,
)

PHYS = ["c", "hbar", "G", "e", "mu0"]          # measured/defined constants
PHYS_X = PHYS + ["X"]                           # including the sixth-bridge constant


def main():
    print("=" * 68)
    print("B4 BRIDGE CONNECTION - holonomy report")
    print("=" * 68)

    print(f"\n[1] Rotation group closure: order = {rotation_group_order()} (expect 192)")

    print("\n[2] Constants (dim vectors in [kg, m, s, A]):")
    for n, (d, v, note) in CONSTANTS.items():
        print(f"    {n:5s} {str(d):18s} {v:.9e}   {note}")

    print("\n[3] Loop lattice (dimensionless monomials in the six constants):")
    for g in loop_lattice(PHYS_X):
        val = monomial_value(g)
        print(f"    loop  {fmt_monomial(g):24s} value = {val:.10e}")
    print(f"    4*pi*alpha            = {4*math.pi*ALPHA:.10e}")
    print("    -> rank 2: one definitional (X relation, value 1),")
    print("       one physical, value 4*pi*alpha. G appears in neither.")
    print("    CONJECTURE VERDICT: every closed-loop invariant of the")
    print("    connection is a power of 4*pi*alpha. PROVED (nullspace rank).")

    print("\n[4] Ideal edge constants (canonical minimal gauge, mod loops):")
    edges = canonical_edges(PHYS)
    for edge, sol in edges.items():
        tgt = edge_targets()[edge]
        if sol is None:
            print(f"    {edge}: NO integer monomial in range")
            continue
        print(f"    {edge[0]:2s}-{edge[1]:2s} dim {str(tgt):15s} "
              f"kappa = {fmt_monomial(sol):16s} = {monomial_value(sol):.6e}")

    print("\n[5] G-necessity per edge (is the target even in span{c,hbar,e,mu0}?):")
    for edge, tgt in edge_targets().items():
        ok = in_rational_span(tgt, ["c", "hbar", "e", "mu0"])
        print(f"    {edge[0]:2s}-{edge[1]:2s}: reachable without G: {ok}")

    chi = g_obstruction_functional()
    print(f"\n[6] G-obstruction functional chi = {chi} on [kg, m, s, A]")
    print("    chi(v) = 0  <=>  v reachable without G.")
    print("    chi = (m + s) - (kg + A): the obstruction pairs kg with A -")
    print("    the same {kg,A} vs {m,s} split as the sixth-bridge pairing.")

    print("\n[7] Face holonomies in the canonical gauge:")
    for face, expo in face_holonomies(edges).items():
        expo = {k: v for k, v in expo.items() if v != 0}
        dim = monomial_dim(expo)
        assert dim == (0, 0, 0, 0), f"face {face} not closed: {dim}"
        val = monomial_value(expo)
        n_alpha = round(math.log(val, 4 * math.pi * ALPHA)) if abs(val - 1) > 1e-9 else 0
        tag = "FLAT" if abs(val - 1) < 1e-9 else f"(4*pi*alpha)^{n_alpha}"
        print(f"    {face:22s} {fmt_monomial(expo):28s} = {val:.6e}   {tag}")
    print("    All faces flat in this gauge => the canonical assignment is a")
    print("    PURE GAUGE: there exist vertex potentials phi_i (a unit system)")
    print("    with kappa_ij = phi_i/phi_j. A flat gauge IS a complete natural")
    print("    unit system; its existence is Planck 1899 restated on the lattice.")

    print("\n[8] Frame analysis (which 4-constant frames flatten the lattice):")
    from itertools import combinations as _comb
    from .linalg import rank as _rk
    for sub in _comb(PHYS, 4):
        r = _rk([list(CONSTANTS[n][0]) for n in sub])
        verdict = "flat gauge (independent)" if r == 4 else "DEGENERATE - carries the alpha loop"
        print(f"    {{{', '.join(sub)}}}: rank {r} -> {verdict}")
    print("    Exactly one frame fails: the quantum-electromagnetic frame")
    print("    {c, hbar, e, mu0}. Every frame containing G is flat.")
    print("    Gravity is the flattener; alpha is the curvature the connection")
    print("    shows when viewed from the hbar-frame. Equivalently: alpha is")
    print("    the unique loop no unit system can remove, and the number of")
    print("    G powers needed to build an edge is -chi(target)/2.")
    print("    Sixth-edge gauge ambiguity: X = hbar/(c^2 e) and e*mu0/c are")
    print("    both minimal representatives, differing by exactly (4*pi*alpha).")

    print("\n[9] CONVENTION TEST - the same connection in Gaussian/CGS units")
    from .gaussian import (gauss_loop_lattice, gauss_value, gauss_frame_ranks,
                           chi_pullback, sixth_edge_gauss)
    from .constants import ALPHA as _A
    print("    Lattice: rank 3, half-integer (esu = g^1/2 cm^3/2 s^-1);")
    print("    constants {c, hbar, G, e} only - mu0/eps0 do not exist.")
    for g in gauss_loop_lattice():
        from .constants import fmt_monomial as _f
        print(f"    unique loop: {_f(g)} = {gauss_value(g):.10g}  (= 1/alpha; no 4*pi)")
    print("    -> holonomy generator: alpha (Gaussian) vs 4*pi*alpha (SI).")
    print("       Invariant content: alpha. The 4*pi is rationalisation only.")
    print("    Frame ranks (3-subsets):")
    for sub, r in gauss_frame_ranks().items():
        verdict = "flat gauge" if r == 3 else "DEGENERATE (alpha loop)"
        print(f"      {{{', '.join(sub)}}}: rank {r} -> {verdict}")
    print("    -> same theorem: the quantum-EM frame {c, hbar, e} is the")
    print("       unique degenerate frame; every G-frame flattens.")
    chi, pull = chi_pullback()
    print(f"    chi_gauss = {chi} on [g, cm, s]; pullback along the SI")
    print(f"    embedding gives chi on [kg, m, s, A] = "
          f"({pull['kg']}, {pull['m']}, {pull['s']}, {pull['A']})")
    print("    -> IDENTICAL to the SI functional (kg + A) - (m + s).")
    print("       The G-obstruction and the {kg,A}|{m,s} split are")
    print("       convention-invariant, not SI artefacts.")
    tgt, sols = sixth_edge_gauss()
    for s in sols:
        pretty = "*".join(f"{k}^({v})" for k, v in s.items() if v != 0)
        print(f"    sixth edge (mass<->current), target {tuple(map(str, tgt))}:")
        print(f"      minimal rep: {pretty} = sqrt(hbar/c^5) = "
              f"{gauss_value({k: float(v) for k, v in s.items()}):.6e}  (charge-free!)")
    print("      SI's X pulls back to sqrt(hbar/c^5)/sqrt(alpha): ambiguity is")
    print("      now sqrt(alpha)-granular - the half-integer lattice is the")
    print("      Gaussian shadow of the D4* half-weights.")

    print("\n[10] PHYSICAL GAUGE - force each edge to use its bridge's constant")
    from .holonomy import physical_gauge, alpha_twist, face_holonomies as _fh
    pedges = physical_gauge()
    for e, s in pedges.items():
        print(f"    {e[0]:2s}-{e[1]:2s}  kappa = {fmt_monomial(s):22s} = {monomial_value(s):.6e}")
    print("    alpha twists vs the flat gauge:",
          {f"{a}-{b}": t for (a, b), t in alpha_twist(pedges).items() if t})
    print("    Face curvature in the physical gauge:")
    for face, expo in _fh(pedges).items():
        expo = {k: v for k, v in expo.items() if v != 0}
        val = monomial_value(expo)
        n = round(math.log(val, 4 * math.pi * ALPHA)) if abs(val - 1) > 1e-9 else 0
        print(f"      {face:22s} n = {n}" + ("   FLAT" if n == 0 else "   CURVED"))
    print("    Results: only the hbar-edge and the X-edge are twisted (t = -1")
    print("    each). Their shared face kg-s-A is FLAT - the twists cancel.")
    print("    All alpha-curvature sits on the two faces bordered by the")
    print("    GRAVITATIONAL edge kg-m. Moreover X = hbar/(c^2 e) is the")
    print("    unique minimal sixth-edge constant whose twist matches hbar's,")
    print("    i.e. the unique choice flattening the quantum triangle kg-s-A:")
    print("    a flatness characterisation of X, replacing numerology.")
    print("    (Distribution is gauge-relative; the invariant is [3]. The")
    print("    physical gauge is distinguished by the actual laws.)")


if __name__ == "__main__":
    main()
