# Low multipoles decide: static Lovelock black holes with a positive cosmological constant or with charge

**Arhan Canli** (Quantavane). Preprint, version 1.0, 24 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

A static black hole of Lovelock gravity is unstable at large multipole number l unless T and 1/T, two functions of the radius introduced by Takahashi and Soda ([1008.1385](https://arxiv.org/abs/1008.1385), [1008.1618](https://arxiv.org/abs/1008.1618)), are convex outside the horizon. For a neutral hole with cosmological constant Λ ≤ 0 this test is exact ([quantavane-lovelock-stability-test](https://github.com/arhancanli/quantavane-lovelock-stability-test)). For Λ > 0 and for charged holes it is not. This paper says what replaces it.

## Results
D = n + 2 is the dimension, γ = l(l + n − 1), J = 2 − TT''/T'².

**Λ > 0, neutral, between the black hole horizon r_h and the cosmological horizon r_c (Theorems 1 to 4)**
- No mode grows if T and T^(−1/(n+1)) are convex. The exponent is optimal for every D ≥ 5. It is necessary that T and 1/T are convex.
- If r_h is close to r_c, the scalar l-mode grows if J < 2n/γ and does not if J > 2n/γ, with growth rate σ/κ → √(9/4 − γJ/n) − 1/2 (κ the surface gravity).
- Gauss–Bonnet gravity: closed thresholds for the l = 2 instability near r_h = r_c. For positive coupling and D ≥ 7, l = 2 is the only multipole that can grow. In D = 5 (and in D = 6 for part of the holes) l = 2 together with the test at large l decides. For negative coupling the stable holes are given in closed form.

**With charge (Theorems 5 to 8)**
- The near-horizon criterion for every Lovelock–Maxwell theory in closed form, for extremal holes and for r_h close to r_c.
- Extremal Gauss–Bonnet holes with Λ ≤ 0 and positive coupling: no scalar instability from the near-horizon region, for every l and D ≥ 5; a closed condition for tensor modes.
- Cubic Lovelock gravity, D = 7, Λ = 0: an explicit charged hole for which T and 1/T are convex and l = 2 modes grow.

**For r_h/r_c < 1** there is no closed threshold. Two-sided bounds are proved with interval arithmetic for 19 pairs (D, r_h/r_c).

## Limits
- Single modes of the linearised equations. No decay rate, no sums of infinitely many modes, nothing non-linear.
- The master equations are cited (Takahashi and Soda; Takahashi for charged holes). They were tested, not proved, in the full linearised field equations at random points: with a cubic term in D = 7 (neutral), and in D = 5 to 9 (charged).
- For charged holes "growing" means an eigenfunction of Takahashi's system. That the metric is then smooth at a non-extremal horizon was checked by program at random data only.
- Three results use a computer: D = 7, l = 3 in Theorem 4(b), Theorem 6(a), and Theorem 8; also the table of two-sided bounds.
- Open: D = 6 for 4/5 < y_h ≤ 2√6/5; charged Gauss–Bonnet holes with Λ ≤ 0 away from the horizon; rotation.

## Credits
- Cuyubamba, Konoplya and Zhidenko ([1604.03604](https://arxiv.org/abs/1604.03604)): the discovery of the l = 2 instability for Λ > 0 and its numerical thresholds, which our formulas reproduce.
- Chen and Li ([1703.06381](https://arxiv.org/abs/1703.06381)): a closed condition for D → ∞, charged and neutral, and l = 2 as the most unstable mode. For neutral holes with positive coupling and Λ > 0 we have not been able to bring it into agreement with the present equations; the comparison is open.
- Dotti, Gleiser and Beroiz ([gr-qc/0409005](https://arxiv.org/abs/gr-qc/0409005), [gr-qc/0510069](https://arxiv.org/abs/gr-qc/0510069), [hep-th/0703074](https://arxiv.org/abs/hep-th/0703074)); Konoplya and Zhidenko ([1701.01652](https://arxiv.org/abs/1701.01652)): the thresholds at large l in Gauss–Bonnet gravity, D = 5 and 6, the latter for every Λ.
- Durkee and Reall ([1012.4805](https://arxiv.org/abs/1012.4805)), Hollands and Ishibashi ([1408.0801](https://arxiv.org/abs/1408.0801)): the near-horizon criterion for extremal holes.
- Takahashi and Soda; Takahashi ([1102.1785](https://arxiv.org/abs/1102.1785), [1209.2867](https://arxiv.org/abs/1209.2867)): the master equations, the function T, tensor and vector modes, the test at large l.
- Cardoso, Lemos and Marques ([1001.0019](https://arxiv.org/abs/1001.0019)): the threshold for r_h close to r_c in Einstein–Maxwell theory. The method goes back to Cardoso and Lemos ([gr-qc/0301078](https://arxiv.org/abs/gr-qc/0301078)) and Molina ([gr-qc/0304053](https://arxiv.org/abs/gr-qc/0304053)).
- Cai, Li and Sun ([2109.06425](https://arxiv.org/abs/2109.06425)): the near-horizon matrix in Gauss–Bonnet gravity with Λ > 0, evaluated numerically.
- Konoplya and Zhidenko ([0809.2822](https://arxiv.org/abs/0809.2822)); Dias and Santos ([2005.03673](https://arxiv.org/abs/2005.03673)): the instability of charged holes in Einstein gravity and its near-horizon origin.
- Reall, Tanahashi and Way ([1406.3379](https://arxiv.org/abs/1406.3379)): the effective speeds of gravitons.

Section 1.7 of the paper lists where we looked for earlier work and where we did not.

## Programs
Details are in `programs/README.txt`.

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
