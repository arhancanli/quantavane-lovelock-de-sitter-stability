#!/usr/bin/env python3
"""Floating point, an illustration of Theorem 2; nothing here is part of a proof. Gauss-Bonnet holes, alpha > 0, scalar modes, method of
check_threshold_series.py (Legendre polynomials in ln r). Couplings at which the l-mode begins to grow.
1. D=6, y_h = 0.9 (tensor modes do not grow, 1/T and T are convex): alpha/r_h^2 for l = 2 to 5. The smallest value belongs to l=2.
2. D=5, fixed r_h/r_c: alpha/r_h^2 for l = 2, 3, and the end of the test at large l (y_h = 1/2). For r_h/r_c = 0.95, l=3 begins to grow after l=2
   while 1/T is still convex. For r_h/r_c = 0.30, l=3 begins before l=2; there 1/T is not convex, and Theorem 2 does not apply to l=2 alone."""
import math
from check_threshold_series import stable, alpha, hole
def bisect(fn, lo, hi):
    for _ in range(40): mid = (lo + hi) / 2; lo, hi = (mid, hi) if fn(mid) else (lo, mid)
    return lo
def first(fn, lo, hi, steps=40):                         # first place where fn changes from True to False
    a = lo
    for i in range(1, steps + 1):
        b = lo + (hi - lo) * i / steps
        if not fn(b): return bisect(fn, a, b)
        a = b
    return None
n, y = 4, .9
def tm(delta): v = y / (1 - y) * math.exp(-(n + 1) * delta); return (n + 1) / 2 * v / (1 + v)
print('D=6, y_h=0.9:', ', '.join('l=%d: alpha/r_h^2 = %.3f (r_c/r_h = %.3f)' % (l, alpha(n, d, tm(d)), math.exp(2 * d)) for l in (2, 3, 4, 5) for d in [first(lambda d: stable(n, l, .95 - d, tm(.95 - d), 22, 50), 0, .85)] for d in [.95 - d]))
n = 3
for q in (.95, .3):
    d = -math.log(q) / 2; r = [first(lambda t: stable(n, l, d, t, 22, 50), .05, 1.6, 60) for l in (2, 3)]; th = 1.; e = 2 * d; v = 1.                  # t(r_h) = 1 means v = 1 at r_h
    v *= math.exp(-(n + 1) * d); big = 2 * v / (1 + v); print('D=5, r_h/r_c=%.2f: alpha/r_h^2 = %s; 1/T convex up to %.4f' % (q, ', '.join('l=%d: %.4f' % (l, alpha(n, d, t)) for l, t in zip((2, 3), r)), alpha(n, d, big)))
