"""Bridge constants: dimension vectors in [kg, m, s, A] and SI values.

Post-2019 SI: c, h, e are exact. G and mu0 are measured (mu0 carries the
alpha measurement). X := hbar/(c^2 e) is exact by construction.
"""
import math

HBAR = 6.62607015e-34 / (2 * math.pi)          # exact h / 2pi
C = 299_792_458.0                               # exact
E = 1.602176634e-19                             # exact
G = 6.67430e-11                                 # CODATA 2022
MU0 = 1.25663706127e-6                          # CODATA 2022
X = HBAR / (C ** 2 * E)                         # = 7.3236e-33 kg/A, exact
ALPHA = 7.2973525643e-3                         # CODATA 2022

# name -> (dimension vector [kg, m, s, A], numeric value, note)
CONSTANTS = {
    "c":   ((0, 1, -1, 0),  C,    "SR bridge (m-s)"),
    "hbar": ((1, 2, -1, 0), HBAR, "QM bridge (kg-s)"),
    "G":   ((-1, 3, -2, 0), G,    "GR bridge (kg-m)"),
    "e":   ((0, 0, 1, 1),   E,    "EM2 bridge (s-A)"),
    "mu0": ((1, 1, -2, -2), MU0,  "EM1 bridge (m-A)"),
    "X":   ((1, 0, 0, -1),  X,    "sixth bridge (kg-A), := hbar/(c^2 e)"),
}


def monomial_value(exponents: dict) -> float:
    """Numeric value of prod const^k."""
    v = 1.0
    for name, k in exponents.items():
        v *= CONSTANTS[name][1] ** k
    return v


def monomial_dim(exponents: dict):
    """Dimension vector of prod const^k."""
    d = [0, 0, 0, 0]
    for name, k in exponents.items():
        vec = CONSTANTS[name][0]
        for i in range(4):
            d[i] += k * vec[i]
    return tuple(d)


def fmt_monomial(exponents: dict) -> str:
    num, den = [], []
    for name, k in sorted(exponents.items()):
        if k == 0:
            continue
        s = name if abs(k) == 1 else f"{name}^{abs(k)}"
        (num if k > 0 else den).append(s)
    ns = "*".join(num) or "1"
    return f"{ns}/({'*'.join(den)})" if den else ns
