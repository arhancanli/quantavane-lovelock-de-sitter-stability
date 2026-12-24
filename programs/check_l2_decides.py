#!/usr/bin/env python3
"""Theorem 2 and Lemma 4 ("the mode l=2 decides"): the formulas of the proof, exact fractions at random values of n, X, f, tau, J, gamma_0, gamma.
A dot is r d/dr. Background relations (1.3): f. = 2f+d, X. = H. = -tau X, d = (2/n)(X-n).
R(gamma,theta) = (gamma/n-f theta)(rho-2 tau X/H) + d theta + f(3 theta+theta.-theta^2), rho = tau J.
In every test theta_0 is a random number and theta_0. is fixed by R = 0 for gamma_0.
1. theta_0 > 0: the function theta of the proof is the function (ii) of Theorem 9 for gamma, with the same Z as theta_0, and
   R(gamma,theta) = (2 gamma tau X H/(n N^2)) (H-H_0) [J Z^2/(2X) + f tau X s/(H H_0)],  s = Z-f. ,  N = H Z+2 tau X f.
2. theta_0 < 0: (H/gamma) R(gamma,theta) = (gamma-gamma_0) { tau J/n + f|beta|/(H H_0) (3 tau X-(X-n)|beta|) },  beta = H_0 theta_0/gamma_0.
3. X > n, eta = -theta_0 = eta_* := 3 gamma_0 tau X/(H_0(X-n)):
   f (eta-eta_*). = (gamma_0 tau/n)(J-8X/H_0) - f eta_* [4+2 tau(2X/(X-n)-J)];  and at f = 0:  d (eta-eta_*) = (gamma_0 tau/n)(J-8X/H_0).
4. Gauss-Bonnet, D=6: 3-J = 3(5-2t)/(3-t)^2 and 1/2-tau(J-2) = (5-2t)(t+3)/(2(3-t));  D=5: J = 3(1-t)/(2-t).
Controls: one constant changed in 1, 2 and 3. These are tests of a proof that is on paper."""
from fractions import Fraction as F
import random, sys
rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
q = lambda a, b: F(rng.randint(a, b), rng.randint(1, 9))
class Dual:                                              # value and r d/dr
    def __init__(s, v, w=0): s.v = F(v); s.w = F(w)
    def __add__(s, o): o = o if isinstance(o, Dual) else Dual(o); return Dual(s.v + o.v, s.w + o.w)
    __radd__ = __add__
    def __neg__(s): return Dual(-s.v, -s.w)
    def __sub__(s, o): return s + (-(o if isinstance(o, Dual) else Dual(o)))
    def __rsub__(s, o): return -s + o
    def __mul__(s, o): o = o if isinstance(o, Dual) else Dual(o); return Dual(s.v * o.v, s.v * o.w + s.w * o.v)
    __rmul__ = __mul__
    def __truediv__(s, o): o = o if isinstance(o, Dual) else Dual(o); return Dual(s.v / o.v, (s.w * o.v - s.v * o.w) / o.v ** 2)
def background():
    n = rng.randint(3, 9); X = q(1, 40); g0 = n + q(1, 40); g = g0 + q(1, 40); tau = q(1, 9); J = F(rng.randint(0, 20), 10); f = F(rng.randint(1, 99), 100); d = F(2, n) * (X - n)
    return n, X, g0, g, g0 - n + X, g - n + X, tau, J, f, d
def R(n, gam, H, X, tau, J, f, d, th): return (F(gam) / n - f * th.v) * (tau * J - 2 * tau * X / H) + d * th.v + f * (3 * th.v + th.w - th.v ** 2)
def solve(n, g0, H0, X, tau, J, f, d, t): return Dual(t, -R(n, g0, H0, X, tau, J, f, d, Dual(t, 0)) / f)       # theta_0 with R = 0
def test1(c=0):
    n, X, g0, g, H0, H, tau, J, f, d = background(); th0 = solve(n, g0, H0, X, tau, J, f, d, q(1, 9) / 7)
    fD, HD, H0D = Dual(f, 2 * f + d), Dual(H, -tau * X), Dual(H0, -tau * X); den = g0 * HD - (n + c) * (g - g0) * fD * th0; qq = 1 - n * f * th0.v / g0
    if qq <= 0 or den.v == 0: return None
    th = g * H0D * th0 / den; Z = 2 * tau * X * g0 * qq / (n * H0 * th0.v); s = Z - (2 * f + d); N = H * Z + 2 * tau * X * f
    return th.v == 2 * g * tau * X / (n * N) and R(n, g, H, X, tau, J, f, d, th) == 2 * g * tau * X * H / (n * N ** 2) * (H - H0) * (J * Z ** 2 / (2 * X) + f * tau * X * s / (H * H0))
def test2(c=0):
    n, X, g0, g, H0, H, tau, J, f, d = background(); th0 = solve(n, g0, H0, X, tau, J, f, d, -q(1, 30)); beta = Dual(H0, -tau * X) * th0 / g0; th = g * beta / Dual(H, -tau * X); b = -beta.v
    return H / g * R(n, g, H, X, tau, J, f, d, th) == (g - g0) * (tau * J / n + f * b / (H * H0) * ((3 + c) * tau * X - (X - n) * b))
def test3(c=0):
    n, X, g0, g, H0, H, tau, J, f, d = background(); X += n; H0 += n; d = F(2, n) * (X - n); rho = tau * J
    es = 3 * g0 * tau * X / (H0 * (X - n)); esd = es * (1 - rho + tau * X / H0 + tau * X / (X - n)); ed = -solve(n, g0, H0, X, tau, J, f, d, -es).w; k = 8 + c
    eta_h = F(g0, 1) / n * (rho - 2 * tau * X / H0) / d
    return f * (ed - esd) == g0 * tau / n * (J - k * X / H0) - f * es * (4 + 2 * tau * (2 * X / (X - n) - J)) and d * (eta_h - es) == g0 * tau / n * (J - k * X / H0)
def test4():
    t = F(rng.randint(1, 999), 400); J = lambda n, t: (n * (n - 1) - 3 * n * t + 3 * t * t) / (n - 1 - t) ** 2; s = F(rng.randint(1, 999), 500)
    return 3 - J(4, t) == 3 * (5 - 2 * t) / (3 - t) ** 2 and F(1, 2) - (3 - t) * (J(4, t) - 2) == (5 - 2 * t) * (t + 3) / (2 * (3 - t)) and J(3, s) == 3 * (1 - s) / (2 - s)
def many(fn, k, *a):
    out = []
    while len(out) < k:
        v = fn(*a)
        if v is not None: out.append(v)
    return sum(out)
good = [many(t, 400) for t in (test1, test2, test3)] + [many(test4, 400)]; ctl = [many(test1, 100, 1), many(test2, 100, 1), many(test3, 100, 1)]
print('tests 1 to 4, correct of 400:', good, '; controls accepted, of 100:', ctl)
if good != [400] * 4 or any(ctl): print('FAILED'); sys.exit(1)
print('RESULT ALL CHECKS PASSED')
