#!/usr/bin/env python3
"""Theorem 10: the first two coefficients of the l=2 threshold of Gauss-Bonnet holes with alpha > 0, D = 5 to 11, and a comparison with
thresholds computed in floating point. The theorem is proved on paper; this is a test of the formula for b, not a proof.
Units r_m = sqrt(r_h r_c) = 1, delta = ln(r_c/r_h)/2, x = ln r. Every hole is given by delta and t_m = t(r_m):
 v = v_m exp(-(n+1)x), v_m = 2 t_m/(n+1-2 t_m), t = (n+1)/2 v/(1+v), S = sqrt((1+v)/(1+v_m)), K = sinh(2 delta)/(S(-delta)-S(delta)),
 k = k_m exp(2x) = r^2/(4 alpha), k_m = K S(delta)-exp(-2 delta)/2, k' = K exp(2x) S, f = 1-2(k'-k), X = n k' t.
 energy: int (r g)[ f u_x^2 + s u^2 ] dx,  s = (gamma/n)(rho-2 tau X/H),  r g = tau/(T H^2),  T = exp((n-1)x) S  (up to constant factors).
A. b from the closed formula of Section 8.  Exact fractions where t_c is rational (D = 5, 10).
B. thresholds: the matrix of the energy on Legendre polynomials is positive definite or not (Cholesky); bisection in t_m; delta = 0.015, 0.03, 0.045, 0.06, 0.075;
   extrapolation in delta^2 gives t_c and b.   Control: b changed by 0.01 must not fit.
C. For the eight pairs of the table in Section 1.5: alpha/r_h^2 from t_c+b delta^2 next to the proved bounds (information, no test)."""
import json, math, sys
from fractions import Fraction as F
def legendre(G):                                         # Gauss-Legendre nodes and weights
    out = []
    for i in range(G):
        x = math.cos(math.pi * (i + .75) / (G + .5))
        for _ in range(100):
            p0, p1 = 1., x
            for k in range(2, G + 1): p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = G * (x * p1 - p0) / (x * x - 1); dx = p1 / dp; x -= dx
            if abs(dx) < 1e-15: break
        out.append((x, 2 / ((1 - x * x) * dp * dp)))
    return out
NODES = {}
def basis(N, G):
    if (N, G) not in NODES:
        rows = []
        for z, w in legendre(G):
            P = [1., z]; D = [0., 1.]
            for k in range(2, N): P.append(((2 * k - 1) * z * P[-1] - (k - 1) * P[-2]) / k); D.append(D[-2] + (2 * k - 1) * P[k - 1])
            rows.append((z, w, P[:N], D[:N]))
        NODES[N, G] = rows
    return NODES[N, G]
def hole(n, delta, tm):
    vm = 2 * tm / (n + 1 - 2 * tm); S = lambda x: math.sqrt((1 + vm * math.exp(-(n + 1) * x)) / (1 + vm)); K = math.sinh(2 * delta) / (S(-delta) - S(delta)); return vm, S, K, K * S(delta) - math.exp(-2 * delta) / 2
def stable(n, l, delta, tm, N=8, G=24):                  # True if the energy of the scalar l-mode is positive on polynomials of degree < N
    g = l * (l + n - 1); m = g - n; vm, S, K, km = hole(n, delta, tm); M = [[0.] * N for _ in range(N)]
    for z, w, P, D in basis(N, G):
        x = delta * z; v = vm * math.exp(-(n + 1) * x); t = (n + 1) / 2 * v / (1 + v); tau = n - 1 - t; e = math.exp(2 * x); kp = K * e * S(x); f = 1 - 2 * (kp - km * e); X = n * kp * t; H = m + X
        s = g / n * ((n * (n - 1) - 3 * n * t + 3 * t * t) / tau - 2 * tau * X / H); W = w * tau / (math.exp((n - 1) * x) * S(x) * H * H); A = W * f / delta ** 2; B = W * s
        for i in range(N):
            a, b = A * D[i], B * P[i]; r = M[i]
            for j in range(i + 1): r[j] += a * D[j] + b * P[j]
    d = [abs(M[i][i]) ** -.5 for i in range(N)]
    for i in range(N):
        for j in range(i + 1):
            q = M[i][j] * d[i] * d[j] - sum(M[i][k] * M[j][k] for k in range(j))
            if i == j:
                if q <= 0: return False
                M[i][i] = math.sqrt(q)
            else: M[i][j] = q / M[j][j]
    return True
def threshold(n, l, delta, lo, hi, N=8, G=24):           # stable at lo, not at hi
    for _ in range(48): mid = (lo + hi) / 2; lo, hi = (mid, hi) if stable(n, l, delta, mid, N, G) else (lo, mid)
    return lo
def alpha(n, delta, tm): return math.exp(2 * delta) / (4 * hole(n, delta, tm)[3])                     # alpha/r_h^2
def coefficients(n):
    disc = n * n * (n + 5) ** 2 - 8 * n * (n - 1) * (2 * n + 3); s = math.isqrt(disc); exact = s * s == disc
    if not exact: s = math.sqrt(disc)
    num = F if exact else (lambda a, b=1: a / b)
    t = num(n * (n + 5) - s, 2 * (2 * n + 3)); g = 2 * (n + 1); m = g - n; tau = n - 1 - t; J = num(n, n + 1); rho = tau * J                      # X = n, H = gamma, f = 0
    t1 = -t * (n + 1 - 2 * t); t2 = -t1 * (n + 1 - 4 * t); c = n * (n - 1) - 3 * n * t + 3 * t * t; c1 = (6 * t - 3 * n) * t1; c2 = 6 * t1 * t1 + (6 * t - 3 * n) * t2
    r1 = c1 / tau + c * t1 / tau ** 2; r2 = c2 / tau + 2 * c1 * t1 / tau ** 2 + c * t2 / tau ** 2 + 2 * c * t1 ** 2 / tau ** 3              # rho = c/tau, tau. = -t.
    Y = tau * n; Y1 = Y * (1 - rho); Y2 = Y1 * (1 - rho) - Y * r1; H1 = -Y; H2 = -Y1; q = num(1, g)                                              # Y = tau X, Y. = Y(1-rho)
    Z1 = Y1 * q - Y * H1 * q ** 2; Z2 = Y2 * q - 2 * Y1 * H1 * q ** 2 - Y * H2 * q ** 2 + 2 * Y * H1 ** 2 * q ** 3                           # Y/H
    s1 = num(g, n) * (r1 - 2 * Z1); s2 = num(g, n) * (r2 - 2 * Z2); dJ = (3 * (n - 2) * t - n * (n - 1)) / tau ** 3
    b = n / (g * tau * dJ) * (-s2 / 6 - s1 / 3 + s1 ** 2 / (6 * tau) - m * tau ** 2 * (rho + 3) / (3 * g)); return t, b
if __name__ == '__main__':
    good = True; ctl = []; tab = {}
    for n in range(3, 10):
        tc, b = coefficients(n); tab[n] = float(tc), float(b); ds = [.015, .03, .045, .06, .075]; y = [threshold(n, 2, d, .8 * float(tc), 1.2 * float(tc)) for d in ds]; q = [d * d for d in ds]
        c = list(y)                                      # divided differences in delta^2, then the coefficients at delta = 0
        for k in range(1, 5):
            for i in range(4, k - 1, -1): c[i] = (c[i] - c[i - 1]) / (q[i] - q[i - k])
        poly = [c[4]]
        for i in (3, 2, 1, 0): poly = [(poly[j - 1] if j else 0) - q[i] * (poly[j] if j < len(poly) else 0) for j in range(len(poly) + 1)]; poly[0] += c[i]
        e0, e1 = abs(poly[0] - float(tc)), abs(poly[1] - float(b)); good &= e0 < 1e-6 and e1 < 1e-3; ctl.append(abs(poly[1] - float(b) - .01) < 1e-3)
        show = lambda v: ('%s = %.6f' % (v, v)) if isinstance(v, F) else '%.6f' % v; print('D=%2d  t_c = %s  b = %s   floating point: t_c %.9f, b %.5f, next coefficient about %.1f' % (n + 2, show(tc), show(b), poly[0], poly[1], poly[2]))
    good &= coefficients(3) == (F(2, 3), F(-8, 3))
    for w in json.load(open('certificates.json')):
        n, d = int(w['n']), -math.log(float(w['q'])) / 2; tc, b = tab[n]; k = 2 / ((n - 1) * (n - 2)); print('  D=%d r_h/r_c=%s: two terms %.4f; proved bounds %.4f, %.4f' % (n + 2, w['q'], k * alpha(n, d, tc + b * d * d), k * float(w['am']), k * float(w['ap'])))
    print('controls accepted:', sum(ctl), 'of', len(ctl))
    if not good or any(ctl): print('FAILED'); sys.exit(1)
    print('RESULT ALL CHECKS PASSED')
