# Theorem 12 (c): interval arithmetic

Paper: "Low multipoles decide", version 3.0, Section 9. Static charged black holes with a round horizon in Einstein-Gauss-Bonnet-Maxwell theory, D = 6, coupling alpha >= 0, L = -Lambda/10 >= 0, 0 <= Q^2 <= Q_ext^2, with T''(r_h) >= 0. The programs prove the criterion of Theorem 11, box by box, for scalar modes with every l >= 2 when at least one of these holds:

1. alpha >= r_h^2/20 (shares a1);
2. alpha <= r_h^2/20 and L r_h^2 <= 1 (shares a2 and c1);
3. L r_h^2 >= 1 and Q^2 <= 0.85 Q_ext^2 (shares a3).

Not covered: alpha < r_h^2/20 together with L r_h^2 > 1 and Q^2 > 0.85 Q_ext^2. Tensor and vector modes are treated on paper. The case Q = 0, the conditions Z > 0 and R_1 > 0 of Theorem 11, and the region r >= 10 r_h/3 for choice 1 (`far_bound.py`, exact fractions) are explained in Section 9.

**Two programs.** `check2_12c.py` closed the same range with other formulas and another subdivision. The control job of the first program recomputes the tested expression in a second way. It does not repeat the proof on the boxes.

## Names
`e` in the program is q in the paper, `sg` is g, `om` is 1 - Q^2/Q_ext^2, `h` is 1 - r_h/r, `x` is r_h/r, `corner` 1 is choice 2, `corner` 0 is choice 1. The number 11/10 in choice 2 is the nearest double, 1.1.
Parts of a share: near1 and near2 are r <= r_h/0.7 with h >= om and h <= om, mid and far lie outside; `neutral` is om >= 0.9 with g = (1+3h)/40; a2 uses g = h/10 for every charge. In a1 the second parameter is A = 1 - 4 alpha L in [0.02,1]; smaller A or alpha > 3.02 r_h^2 is impossible with T''(r_h) >= 0. In a3 the unit is L = 1.

## Files
| file | purpose |
|---|---|
| `charged_gb6.cpp` | the proof on the boxes; prints CLOSED or LEFT for each part |
| `run_share.sh SHARE I N SECONDS` | slice I of N of one share; `RESULT CLOSED` or `RESULT LEFT`, the latter with exit code 1. LEFT is not a counterexample |
| `cover.py` | exact comparison: are all parts of all shares there, and do the shares together contain the range stated above? |
| `complete.sh` | the last job: `RESULT COMPLETE: all shares closed` only if every job succeeded and `cover.py` agrees |
| `control.sh` | outward rounding; the expression against Theorem 11, in 90 digits (`check_formula.py`); two shares that must stay open; a missing part, a wrong name, a box limit and a deadline must be noticed. `RESULT CONTROL PASSED` |
| `far_bound.py` | the region r >= 10 r_h/3 with exact fractions |
| `check2_12c.py` | the second program (Python, numpy): `python3 check2_12c.py test ./check_formula.py`, `python3 check2_12c.py SHARE I N SECONDS`; own names of 16 shares, printed by the program |
| `complete2.py` | reads the output files of all slices of the second program: every one of the 256 parts of every share closed exactly once |
| `short.sh` | a short version for every push: some of the controls and the share a2_mid. It is not a proof of the theorem |

## The long run
Workflow `charged-gb6`, started by hand (Actions, "Run workflow"): one control job, 36 share jobs of at most 4.5 hours, and the job `complete`. Only the line `RESULT COMPLETE` counts.
The run quoted in the paper is https://github.com/arhancanli/quantavane-two-source-de-sitter/actions/runs/51610381972 (branch `interval-tests-74`). The programs there are the same, except for comments.

The second program closed its 16 shares in the runs 51627349463 (branch `interval-tests-84`, 14 shares), 51637271754 (`interval-tests-84b`, share a3_near2, after a change in the order of the search) and 51640854195 (`interval-tests-84c`, share c1_mid, with a second form of f and F that avoids a cancellation) of the same repository. The last job of 51640854195 compares all 4096 parts and prints `RESULT COMPLETE`. The scripts `same_path_1.py` and `same_path_2.py` on that branch show that the two changes leave the steps of the other shares as they were.

One share by hand: `./run_share.sh a2_mid 0 1 3000` (needs g++).
