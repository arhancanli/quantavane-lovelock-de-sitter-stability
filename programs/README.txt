Programs for "Low multipoles decide: static Lovelock black holes with a positive cosmological constant or with charge"
(Arhan Canli, Quantavane), version 3.0

Python 3.9 or newer, no packages, except: check_extremal.py needs sympy, make_certificates.py needs numpy. The C programs need a C compiler.
Run everything inside this folder. The last line of a check is RESULT ALL CHECKS PASSED; a check that does not pass stops with an error.
./run_and_check.sh python3 PROGRAM runs a program and fails unless this line is there. The programs in A, B and C contain controls:
changed statements that must be rejected (except check_extremal.py, an exact computation).

A. Parts of proofs
check_d7_l3.py               Theorem 4 (b), D=7, l=3. Interval arithmetic in two variables.
check_extremal.py            Theorem 6 (a): the polynomial with 118 terms (computer algebra). Also the closed matrix of Theorem 5 against the
                             printed potential, and the triple zero of Theorem 7.
check_counterexample.py      Theorem 8. Exact fractions at the horizon, interval arithmetic outside.
check_certificates.py        Section 7. Interval proof of the two-sided bounds in certificates.json (19 pairs). The certificates were found by
                             make_certificates.py in floating point; the proof does not depend on how they were found.
charged_gb6/                 Theorem 12 (c). Interval arithmetic, two programs, with its own README.md and controls.
                             The whole computation is started by hand (workflow charged-gb6); short.sh is a short check, not a proof.
B. Tests of proofs that are on paper
check_charged_criterion.py   Theorem 11. Part 1: the printed potential (72) of Takahashi in the variables of the proof, exact at random data.
                             Part 2: the three identities of the proof, computer algebra with n symbolic.
check_charged_d6.py          Section 9: the condition of Theorem 12, the corollary for Lambda=0, Theorems 13 and 14. Exact fractions at random
                             data; polynomial identities on grids that prove them; end points of the corollary and the comparison with
                             Cai, Li and Sun in floating point.
check_l2_decides.py          Theorem 2, Lemma 4: the formulas of the proof, exact fractions at random values.
check_threshold_series.py    Theorem 10: the first two coefficients for D=5 to 11 against thresholds computed in floating point.
check_identity_ds.py         Theorem 9 (i), from the potential (6.19) of Takahashi and Soda, W of degree 1 to 5. Exact fractions.
check_general_ds.py          Theorem 9 (ii) in the same way; the polynomials of Section 5.
check_corner.py              Theorem 7. Exact, on a grid that is large enough to prove the polynomial identity.
check_tensor_lemma.py        Theorem 6 (b), and the example in D=5 after Theorem 6.
C. The master equations in the full linearised field equations, exact arithmetic modulo a prime, random data
field_equations_charged.py   Takahashi's charged scalar system in Lovelock-Maxwell theory, D=5 to 9.
field_equations_neutral.py   The neutral scalar, tensor and vector equations with a cubic term, D=7.
horizon_regularity.py        Charged scalar modes: smooth metric components at the future horizon, D=5 to 9.
D. Floating point, illustrations only
thresholds_ds.c              l=2, 3, 4, 12: critical couplings and closed bounds. (Section 1.5)
rate_ds.c                    Theorem 3: the growth rate for r_h close to r_c. (Section 7)
small_holes.c                Hole sizes at which no coupling gives a growing l=2 mode. (Section 7)
low_multipoles.py            Theorem 2: couplings at which l=2, 3, 4, 5 begin to grow, D=6 with y_h=0.9; the example for D=5 in Section 1.3.
charged_modes.c              Random charged Gauss-Bonnet holes with Lambda<=0. (Section 1.6)
cubic_modes.c                The hole of Theorem 8 and its non-extremal neighbours.

An identity checked at sample points is a test of the proof on paper, not a proof.
