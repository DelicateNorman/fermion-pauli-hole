# Density correlations in finite-range fermion chains

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposers.

[Research note](proof.pdf) · [Source](proof.tex) · [Overlap and gap plot](profiles.png)

How evenly can a half-filled Fermi chain spread the deficit in its off-site density correlations when hoppings have range at most R? The total deficit is fixed. We minimize the sum of its squares. A geometric lower bound is strictly unattainable for R ≥ 2. The question is whether its gap can fall faster along any subsequence than the order R^(−13/4) reached by the construction in the note.

## Reproduction

Run `sh run.sh` with Python 3.12 and assertions enabled. Compare with [output.txt](output.txt). We used Python 3.12.3, NumPy 2.5.5, SciPy 1.18.1 and mpmath 1.3.0. The exact verifier itself only needs the Python standard library.

- [verify.py](verify.py) computes each integrated squared overlap as a rational number by sweeping the endpoint differences. At all fourteen ranges it checks a reduction of more than 15% in the excess above the geometric bound compared with uniform expansion.
- [direct.py](direct.py) computes all cell overlaps by a zero-padded real FFT, folds them around the circle and rounds the near-integer counts. Their exact linear interpolation integrals agree with all 28 rational answers.
- [controls.py](controls.py) tests 130 negative inputs and checks the lower bound and equality classification on all patterns of at least two runs through 11 cells.
- [fit.py](fit.py) documents a seeded trial search. Its optional main program also uses SymPy 1.14.0 for primality checks. Floating-point selection has no role in the exact acceptance test.

Run `python3 -B figure.py` with Matplotlib 3.11.2 for the figure and `latexmk -pdf proof.tex` with TeX Live and newtx for the paper.

## Certificate

Run `python3 -B verify.py offsets.json`. The JSON object has the fourteen decimal range strings listed by the verifier as keys, each with an ordered list of integer displacements. Use the grouping in Section 5 of the note. Order positive reflection pairs and negative reflection pairs separately by increasing smaller index j in 0,…,p−1. Zip the two lists, leaving any remainder ungrouped. Each integer in [−8R,8R] gives the common group displacement in units of 1/(32Rp) before adding the deterministic outward displacement. The all-zero lists yield the uniform expansion for comparison.

The finite tests do not certify optimality or asymptotic estimates. See [audit.md](audit.md) and the [development notes](log.md).
