# b4conn

**Exact integer and rational linear algebra over the dimensions of physical constants, written to test a research hypothesis.**

`b4conn` is research software from my independent physics project on the symmetry structure of the SI dimension lattice (the "B4" framework). It treats each physical constant as a vector of unit exponents over `[kg, m, s, A]` and asks structural questions that can be answered exactly: which combinations of constants are dimensionless, which sets of constants can serve as a complete unit system, and which results survive a change of unit convention.

Everything is computed exactly with Python's `fractions.Fraction`. There is no floating-point linear algebra and there are no dependencies outside the standard library.

## What it computes

- **Loop lattice.** The integer nullspace of the constants' exponent matrix: every dimensionless monomial in {c, Ä§, G, e, Î¼â‚€}. It has rank 1 (rank 2 once the derived constant X is added), and its physical generator evaluates to 4Ï€Î±. G appears in no loop.
- **Frame analysis.** Of the five 4-constant frames, exactly one is degenerate: {c, Ä§, e, Î¼â‚€}, the frame that carries the Î± loop. Every frame containing G is independent and works as a complete natural unit system.
- **Obstruction functional.** A linear functional on the lattice that vanishes exactly on the dimensions reachable without G.
- **Convention test.** The whole analysis is rebuilt in Gaussian/CGS units, where charge has half-integer exponents and Î¼â‚€ doesn't exist. The degenerate frame and the obstruction functional come out identical, so they reflect the physics rather than the SI convention.
- **Group closure check.** The six 90Â° coordinate-plane rotations generate a group of order 192, as the framework requires.

## Run it

```bash
python -m b4conn            # full report, standard library only
python -m pytest tests -q   # the test suite
```

## Design

| Module | Role |
|---|---|
| `linalg.py` | Exact rational row reduction, rank, nullspace and span tests over `Fraction` |
| `lattice.py` | The dimension lattice and the six rotation generators |
| `constants.py` | Dimension vectors and CODATA values for each constant |
| `holonomy.py` | Loop lattice, minimal edge constants, gauge choices, face holonomies |
| `gaussian.py` | The same analysis in Gaussian units, as a convention test |
| `report.py` | The printed report (`python -m b4conn`) |

The linear algebra is exact so that every result is a proof about integers and rationals, not a numerical estimate. Physical values are used only to label results (for example, to show a loop equals 4Ï€Î±), never to decide them.

## Testing

`tests/test_core.py` checks each headline result directly: the group order, the rank and values of the loop lattice, that G is in no loop, that every lattice edge can be built once G is included, the unique degenerate frame in both unit conventions, and that the obstruction functional is identical in SI and Gaussian units. GitHub Actions runs the suite and the full report on every push.

## How I work

I build with AI-assisted development. I own the research questions, the hypotheses and how they're tested, and the checking of results; the AI writes most of the code. I'm currently learning Java so I can write production code unaided.

## Context

This is an early snapshot of the project's software. The first B4 paper was endorsed for arXiv by Prof. Friedrich Hehl (University of Cologne).