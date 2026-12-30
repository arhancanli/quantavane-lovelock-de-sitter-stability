# Low multipoles decide: static Lovelock black holes with a positive cosmological constant or with charge

**Arhan Canli** (Quantavane). Preprint, version 3.1, 30 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

A static black hole of Lovelock gravity is unstable at large multipole number l unless T and 1/T, two functions of the radius introduced by Takahashi and Soda ([1008.1385](https://arxiv.org/abs/1008.1385), [1008.1618](https://arxiv.org/abs/1008.1618)), are convex outside the horizon. For a neutral hole with cosmological constant Λ ≤ 0 this test is exact ([quantavane-lovelock-stability-test](https://github.com/arhancanli/quantavane-lovelock-stability-test)). For Λ > 0 and for charged holes it is not. This paper says what replaces it.

## Main result (Theorem 2, since version 2.0)
Take a neutral static black hole of any Lovelock theory in any dimension D ≥ 5 with a black hole horizon and a cosmological horizon (round, both non-degenerate), without ghosts. **No mode grows if and only if T and 1/T are convex between the horizons and no scalar mode with l = 2 grows.** Whether l = 2 grows is a question about the zeros of one solution of one linear ordinary differential equation.

In Gauss–Bonnet gravity with positive coupling this shows that the unstable regions drawn by Cuyubamba, Konoplya and Zhidenko for D = 5 and D = 6 (Figures 4 and 5 of [1604.03604](https://arxiv.org/abs/1604.03604)), the union of the region for l = 2 and the region at large l, miss no multipole. This is a statement about the union, not about the accuracy of the drawn curves.

## Charged Gauss–Bonnet holes in D = 6 (Section 9, added in version 3.0)
Λ ≤ 0, L = −Λ/10, coupling α ≥ 0, round horizon r_h, charge up to and including the extremal value Q_ext, modes with l ≥ 2.
- **Theorem 12.** If T''(r_h) < 0, tensor modes of every sufficiently large l grow. If T''(r_h) ≥ 0, no tensor and no vector mode grows, and no scalar mode grows if at least one of these holds: α ≥ r_h²/20, or L r_h² ≤ 1, or Q² ≤ 0.85 Q_ext². So in this range **no mode grows if and only if T''(r_h) ≥ 0**. The scalar part is a proof by interval arithmetic with two programs.
- **Λ = 0.** Nothing is left out. For every charge there is one critical mass: holes below it have growing modes, all others have none. It equals the mass of the extremal hole, so that no hole of charge Q has a growing mode, if and only if |Q| ≥ (2/3)(2 + √3)² α^(3/2) ≈ 9.285 α^(3/2).
- **Theorem 13** (any D ≥ 5, Λ > 0, r_h close to r_c, charge not tending to 0): l = 2 decides for the scalar modes, uniformly in l, with a closed threshold.
- **Theorem 14** (extremal holes, Λ ≥ 0): the near-horizon bound is violated only by l = 2, exactly where an explicit polynomial is negative, and only if α/r_h² < 0.0031880…. A violation makes modes grow. Its absence does not exclude growing modes that do not come from the horizon.

What others had: Takahashi drew the region of Theorem 12 for Λ = 0 and proved the tensor and vector parts; he left the scalar modes in D = 6 undecided. Chen and Li found the absence of growing scalar modes for α ≥ 0, Λ ≤ 0 at leading order in 1/D. The phenomenon of Theorem 14 and the critical coupling in units of r_c were found numerically by Cai, Li and Sun.

## Other results
D = n + 2 is the dimension, γ = l(l + n − 1), J = 2 − TT''/T'². Theorems 1 to 9 have the numbers of version 1.0.

**Λ > 0, neutral, between the black hole horizon r_h and the cosmological horizon r_c (Theorems 1, 3, 4, 10)**
- A closed sufficient condition: no mode grows if T and T^(−1/(n+1)) are convex. The exponent is optimal for every D ≥ 5.
- If r_h is close to r_c, the scalar l-mode grows if J < 2n/γ and does not if J > 2n/γ, with growth rate σ/κ → √(9/4 − γJ/n) − 1/2 (κ the surface gravity).
- Gauss–Bonnet gravity: closed thresholds for the l = 2 instability near r_h = r_c. For positive coupling and D ≥ 7, l = 2 is the only multipole that can grow; in D = 5 and 6 every multipole grows for some holes, together with l = 2 as long as T and 1/T are convex. For negative coupling the stable holes are given in closed form.
- Since 2.0: the threshold continues as a convergent even power series in ln(r_c/r_h)/2 (positive coupling, D ≥ 5). The first two coefficients are given for D = 5 to 11. There is no error bound.

**With charge, every D (Theorems 5 to 8 and 11)**
- The near-horizon criterion for every Lovelock–Maxwell theory in closed form, for extremal holes and for r_h close to r_c.
- Extremal Gauss–Bonnet holes with Λ ≤ 0 and positive coupling: no scalar instability from the near-horizon region, for every l and D ≥ 5; a closed condition for tensor modes.
- Cubic Lovelock gravity, D = 7, Λ = 0: an explicit charged hole for which T and 1/T are convex and l = 2 modes grow.
- Since 2.0: a sufficient criterion for the absence of growing scalar modes, in every Lovelock theory (an inequality for functions of the radius). It is a tool; we do not claim that it is necessary. Theorem 12 is an application.

**For r_h/r_c < 1** there is no closed threshold. Two-sided bounds are proved with interval arithmetic for 19 pairs (D, r_h/r_c).

## Limits
- Single modes of the linearised equations. No decay rate, no sums of infinitely many modes, nothing non-linear.
- The master equations are cited (Takahashi and Soda; Takahashi for charged holes). They were tested, not proved, in the full linearised field equations at random points: with a cubic term in D = 7 (neutral), and in D = 5 to 9 (charged, scalar type). The charged vector and tensor equations were not tested by us.
- For charged holes "growing" means an eigenfunction of Takahashi's system. That the metric is then smooth at a non-extremal horizon was checked by program at random data only.
- These results use a computer: D = 7, l = 3 in Theorem 4(b), Theorem 6(a), Theorem 8, Theorem 12(c) with the statement for Λ = 0, and the table of two-sided bounds. Theorems 2, 10, 11, 13 and 14 do not.
- Theorem 12(c) does not decide the scalar modes of holes with α < r_h²/20, L r_h² > 1 and Q² > 0.85 Q_ext², all three at once: large, nearly extremal anti-de Sitter holes with small coupling. For Λ < 0 "no mode grows" means that the master variables vanish at infinity; other boundary conditions are not treated.
- Not treated with charge: the electromagnetic mode with l = 1, flat and hyperbolic horizons, the growth of derivatives at an extremal horizon. With a cubic term the statement of Theorem 12 is false in D = 7 (Theorem 8).
- Open: which multipoles grow for positive coupling in D = 5 if y_h > 1/2 and in D = 6 if y_h > 4/5, and in general Lovelock theories; charged Gauss–Bonnet holes with Λ ≤ 0 in other dimensions or with negative coupling; whether l = 2 decides for charged Gauss–Bonnet holes with Λ > 0; rotation.
- With charge l = 2 does not decide in general, also when T and 1/T are convex: Gauss–Bonnet gravity with negative coupling and Λ < 0, and cubic Lovelock gravity with Λ = 0 or small Λ > 0. See [quantavane-one-multipole-decides](https://github.com/arhancanli/quantavane-one-multipole-decides).

## Credits
- Cuyubamba, Konoplya and Zhidenko ([1604.03604](https://arxiv.org/abs/1604.03604)): the discovery of the l = 2 instability for Λ > 0, its numerical thresholds, which our formulas reproduce, and the picture of the unstable region as a union of two regions, which Theorem 2 proves to be complete.
- Chen and Li ([1703.06381](https://arxiv.org/abs/1703.06381)): a closed condition for D → ∞, charged and neutral, l = 2 as the most unstable mode, and no growing scalar mode for α ≥ 0, Λ ≤ 0 at that order. For neutral holes with positive coupling and Λ > 0 we have not been able to bring it into agreement with the present equations; the comparison is open.
- Dotti, Gleiser and Beroiz ([gr-qc/0409005](https://arxiv.org/abs/gr-qc/0409005), [gr-qc/0510069](https://arxiv.org/abs/gr-qc/0510069), [hep-th/0703074](https://arxiv.org/abs/hep-th/0703074)); Konoplya and Zhidenko ([1701.01652](https://arxiv.org/abs/1701.01652)): the thresholds at large l in Gauss–Bonnet gravity, D = 5 and 6, the latter for every Λ.
- Ge, Matsuo, Shu, Sin and Tsukioka ([0808.2354](https://arxiv.org/abs/0808.2354)); Ge and Sin ([0903.2527](https://arxiv.org/abs/0903.2527)): the tensor instability of charged Gauss–Bonnet black branes with Λ < 0. The limit of large holes in Theorem 6(b) gives their bound 1/24 in D = 5. Versions 1.0 and 2.0 did not cite these papers.
- Durkee and Reall ([1012.4805](https://arxiv.org/abs/1012.4805)), Hollands and Ishibashi ([1408.0801](https://arxiv.org/abs/1408.0801)): the near-horizon criterion for extremal holes.
- Takahashi and Soda; Takahashi ([1102.1785](https://arxiv.org/abs/1102.1785), [1209.2867](https://arxiv.org/abs/1209.2867)): the master equations, the function T, tensor and vector modes, the test at large l, and for charged holes with Λ = 0 the diagrams of charge and mass in D = 5 to 8.
- Cardoso, Lemos and Marques ([1001.0019](https://arxiv.org/abs/1001.0019)): the threshold for r_h close to r_c in Einstein–Maxwell theory. The method goes back to Cardoso and Lemos ([gr-qc/0301078](https://arxiv.org/abs/gr-qc/0301078)) and Molina ([gr-qc/0304053](https://arxiv.org/abs/gr-qc/0304053)).
- Cai, Li and Sun ([2109.06425](https://arxiv.org/abs/2109.06425)): the near-horizon matrix in Gauss–Bonnet gravity with Λ > 0, evaluated numerically; in D = 6 a violation of the bound only for small coupling, and growth rates. Where the instability itself ends in D = 6 is open in their paper and here.
- Konoplya and Zhidenko ([0809.2822](https://arxiv.org/abs/0809.2822)); Dias and Santos ([2005.03673](https://arxiv.org/abs/2005.03673)): the instability of charged holes in Einstein gravity and its near-horizon origin.
- Kimura and Tanaka ([1805.08625](https://arxiv.org/abs/1805.08625), [1809.00795](https://arxiv.org/abs/1809.00795)): deformations of the potential built from a static solution, the idea behind the proof of Theorem 2.
- E. Vitchev ([10.5281/zenodo.24478146](https://doi.org/10.5281/zenodo.24478146)): in Einstein gravity with Λ = 0, D = 6 to 11, no growing scalar mode of charged holes, for every charge.
- A. D. Ignatius ([10.5281/zenodo.25172862](https://doi.org/10.5281/zenodo.25172862)): Gauss–Bonnet holes with Λ = 0, D = 5 and 6; the growing tensor modes are those above some l; the same for scalar modes in D = 5 is named as an open problem, which Theorem 2 does not answer.
- D. Coates ([10.5281/zenodo.20945927](https://doi.org/10.5281/zenodo.20945927)): the limit of three equal horizons in D = 4.
- Reall, Tanahashi and Way ([1406.3379](https://arxiv.org/abs/1406.3379)): the effective speeds of gravitons.

Section 1.7 of the paper lists where we looked for earlier work and where we did not. The search was made mostly by title.

## Programs
Details are in `programs/README.txt`. Every check ends with one line `RESULT ALL CHECKS PASSED` or with exit code 1. The interval arithmetic for Theorem 12(c) is in `programs/charged_gb6`; the whole computation (38 jobs) is the workflow `charged-gb6`, started by hand, and only its last line `RESULT COMPLETE: all shares closed` counts. On each push only a short check runs.

## Versions
- 3.1 (30 December 2026): the item on open questions is corrected. A random search with negative coupling had shown no growing mode; such modes exist near the extremal charge, at larger l. No theorem and no proof has changed.
- 3.0: Section 9 (Theorems 12, 13, 14, the statement for Λ = 0, D = 6) with programs; it replaces the paragraph on an incomplete computation in 2.0. Credit to Ge and others, which was missing. Limits and search extended. All theorems of 2.0 keep their numbers and statements.
- 2.0: Theorem 2 without a condition on signs (it closes the case D = 6, 4/5 < y_h ≤ 2√6/5, left open in 1.0); Theorem 4(c) for D = 6 without a bound on y_h, and 4(f); Theorems 10 and 11; the corollary on the stability diagrams; more credits. The other theorems are unchanged, except that Theorem 9 allows a slightly larger class of functions.
- 1.0 (24 December 2026): first version.

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
