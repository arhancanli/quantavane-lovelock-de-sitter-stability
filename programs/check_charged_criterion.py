#!/usr/bin/env python3
"""Theorem 11 (charged Lovelock holes, scalar modes): the identities of the proof.
A dot is r d/dr. e^2 = n(n-1)Q^2, p = 1/T, tau = T./T, rho = 1+tau-tau./tau, xi = n e^2 r^(1-n)/T, H = m+X, gamma = m+n, P = tau p/H^2.
f. = 2f+(2/n)(X-n),  X. = -tau X+xi,  xi. = -(n-1+tau) xi,  tau. = tau(1-rho+tau),  p. = -tau p.
Fields: u = (HT/(r sqrt T')) Psi,  y^ = sqrt(m/n)(T/e) r^((n-2)/2) zeta,  Z = u+H y^,  y = Z-u.
PART 1. The energy density of Takahashi's system, from the potential printed in (72) of arXiv:1209.2867, is D0 dr/r plus a total derivative, where
   D0 = f P u.^2 + (f p xi/m)(y^.-tau y^)^2 + U1 u^2 + 2 U3 u y^ + U2 y^^2   (U1, U2, U3 in the program).
   Exact arithmetic modulo the prime 2^61-1, random Lovelock polynomials of degree 1 to 4, n = 3 to 9, random jets of the fields. (A test at random data.)
PART 2. Identities of Laurent polynomials with rational coefficients, n symbolic: computer algebra, valid for all values.
 (a) D0 = P { f a^2+(2g/n) u a+(g/n) u^2+(f xi/(m tau)) b^2+(g xi/(m tau))(1+2 xi/(nH)) y^2-(2 g xi/(nH)) u y } + total derivative,  g = gamma,
     a = u.-xi Z/H,  b = Z.-((m tau+xi)/H) Z-a.
 (b) the bracket, times P, plus (P[(f th-g/n)u^2+(f xi ph/(m tau)) y^2]).
     = P { f(a+th u)^2+(f xi/(m tau))(b+ph y)^2+R u^2+(2 xi/H)(f th+f ph-2g/n) u y+(xi/(m tau)) R1 y^2 },
     R = (g/n-f th)(rho-2 tau X/H)+(f th).+f th-f th^2,  R1 = g(1+2 xi/(nH))+(f ph).-(n-1) f ph-2 f ph xi/H-f ph^2.
 (c) for 1/th = (n/g)(f+H Zs/(2 tau X)), Zs = f.+s:  R = (n th^2/g)(H/(2 tau X)) B,
     B = J H Zs^2/(2X)-s^2-(f.-2f) s-f(s.+s tau X/H)+f xi(m Zs/(XH)-2/n).
Controls: a changed coefficient in each part."""
import random, sys
from fractions import Fraction as Q
# ---- PART 1
PR = (1 << 61) - 1; N = 7; rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 1); rnd = lambda: rng.randrange(2, PR - 2); iv = lambda a: pow(a, PR - 2, PR)
class S:                                                 # truncated Taylor series in r-r0
    def __init__(s, c): s.c = ([c % PR] + [0] * (N - 1)) if isinstance(c, int) else c
    def __add__(s, o): o = o if isinstance(o, S) else S(o); return S([(a + b) % PR for a, b in zip(s.c, o.c)])
    __radd__ = __add__
    def __neg__(s): return S([-a % PR for a in s.c])
    def __sub__(s, o): return s + (-(o if isinstance(o, S) else S(o)))
    def __rsub__(s, o): return -s + o
    def __mul__(s, o): o = o if isinstance(o, S) else S(o); return S([sum(s.c[i] * o.c[k - i] for i in range(k + 1)) % PR for k in range(N)])
    __rmul__ = __mul__
    def __truediv__(s, o):
        o = o if isinstance(o, S) else S(o); i0 = iv(o.c[0]); r = []
        for k in range(N): r.append((s.c[k] - sum(o.c[j] * r[k - j] for j in range(1, k + 1))) * i0 % PR)
        return S(r)
    def __rtruediv__(s, o): return S(o) / s
    def d(s): return S([(i + 1) * s.c[i + 1] % PR for i in range(N - 1)] + [0])
    def __pow__(s, k): r = S(1); [r := r * s for _ in range(abs(k))]; return r if k >= 0 else 1 / r
def part1(n, deg, bad=0):
    c = [rnd(), 1] + [rnd() for _ in range(deg - 1)]; r0, psi0, g, e2 = rnd(), rnd(), rnd(), rnd(); m = g - n; Q2 = e2 * iv(n * (n - 1)) % PR; r = S([r0, 1] + [0] * (N - 2)); inn = iv(n)
    W = lambda x: sum((c[k] * x ** k for k in range(1, len(c))), S(c[0])); W1 = lambda x: sum((k * c[k] * x ** (k - 1) for k in range(1, len(c))), S(0))
    psi = S(psi0); w1 = iv(W1(psi).c[0]); mu = (W(psi).c[0] + Q2 * pow(iv(r0), 2 * n, PR)) * pow(r0, n + 1, PR) % PR; rhs = mu * r ** (-n - 1) - Q2 * r ** (-2 * n)
    for k in range(1, N): psi = S(psi.c[:k] + [(psi.c[k] - (W(psi).c[k] - rhs.c[k]) * w1) % PR] + psi.c[k + 1:])
    f = 1 - r * r * psi; T = r ** (n - 1) * W1(psi); T1 = T.d(); A = 2 * g + n * r * f.d() - 2 * n * f; AT = A * T; L = lambda x: x.d() / x; h = iv(2); rn = r ** (-n); dd = lambda l: f * f * (l * l + l.d()) + f * f.d() * l
    la = 1 / r + h * L(T1) - L(AT); lb = -(n - 2) * h * (1 / r); br = L(f) + L(T1) - (n - 2) * (1 / r) - 2 * L(AT)
    V11 = g * inn * (f / r) * ((4 + bad) * m * T1 / AT - L(T1)) + 2 * n * e2 * f * f * rn / AT * br + dd(la)                       # (72)
    V22 = dd(lb) + g * f / (r * r) * (1 + 4 * e2 * r * rn / AT) + 2 * n * e2 * f * f * rn / AT * ((2 * n - 2) * (1 / r) + 2 * L(AT) - L(f))
    eX0 = -4 * g * e2 * f / (r * T) + 2 * n * e2 * f * f / T * br                                                                # e times the bracket of V12 = sqrt(m T'/n) r^(-n/2) X0/A
    H = A * h; a2 = r * r * T1 / (H * T) ** 2; b2 = n * iv(m) * e2 * r ** (2 - n) / T ** 2; lz = lb - L(T); u, y = [S([rnd() for _ in range(N)]) for _ in range(2)]
    printed = f * a2 * (u.d() + la * u) ** 2 + f * b2 * (y.d() + lz * y) ** 2 + (V11 * a2 * u * u + V22 * b2 * y * y + eX0 * T1 * r ** (2 - n) / (H * H * T * T) * u * y) / f
    tau = r * T1 / T; X = H - m; p = 1 / T; xi = n * e2 * r * rn * p; P = p * tau / H ** 2; dot = lambda x: r * x.d(); rho = 1 + tau - dot(tau) / tau
    rel = [dot(f) - 2 * f - 2 * inn * (X - n), dot(X) + tau * X - xi, dot(xi) + (n - 1 + tau) * xi]
    D0 = density(n, inn, m, iv(m), f, H, xi, tau, p, rho, u, y, dot(u), dot(y), X, dot(f), dot(X))
    diff = r * printed - D0 - dot(f * a2 * la * u * u + f * b2 * lb * y * y)
    return all(v == 0 for z in rel + [diff] for v in z.c[:2])
def density(n, inn, m, im, f, H, xi, tau, p, rho, u, y, ux, yx, X, fx, Xx, bad=0):      # D0
    g = m + n; iH = 1 / H; P = p * tau * iH * iH; Tpp = 2 * tau - rho; Lg = 2 * (Xx * iH + tau); fl = fx + f * (Tpp - (n - 2) - Lg); fk = f * (2 * n - 2 + Lg) - fx; v = yx - tau * y
    return f * P * ux * ux + f * p * xi * im * v * v + P * (g * inn * (2 * m * tau * iH - Tpp) + xi * fl * iH) * u * u + p * xi * im * (g + (2 + bad) * g * inn * xi * iH + xi * fk * iH) * y * y + 2 * P * xi * inn * (n * fl - 2 * g) * u * y
# ---- PART 2
NAMES = 'n m f H xi tau p rho u y ux yx th thx ph phx Y Yx'.split()
class L:                                                 # Laurent polynomials over Q: exponent tuple -> coefficient
    def __init__(s, d): s.d = {k: v for k, v in d.items() if v}
    def __add__(s, o):
        o = o if isinstance(o, L) else con(o); d = dict(s.d)
        for k, v in o.d.items(): d[k] = d.get(k, 0) + v
        return L(d)
    __radd__ = __add__
    def __neg__(s): return L({k: -v for k, v in s.d.items()})
    def __sub__(s, o): return s + (-(o if isinstance(o, L) else con(o)))
    def __rsub__(s, o): return -s + o
    def __mul__(s, o):
        o = o if isinstance(o, L) else con(o); d = {}
        for k, v in s.d.items():
            for j, w in o.d.items(): t = tuple(map(int.__add__, k, j)); d[t] = d.get(t, 0) + v * w
        return L(d)
    __rmul__ = __mul__
    def __truediv__(s, o):                               # by a number or a monomial
        if not isinstance(o, L): return s * Q(1, o)
        assert len(o.d) == 1; (k, v), = o.d.items(); return s * L({tuple(-i for i in k): 1 / Q(v)})
    def __rtruediv__(s, o): return con(o) / s
con = lambda v: L({(0,) * len(NAMES): Q(v)})
def part2(bad=0):
    n, m, f, H, xi, tau, p, rho, u, y, ux, yx, th, thx, ph, phx, Y, Yx = [L({tuple(int(i == j) for j in range(len(NAMES))): Q(1)}) for i in range(len(NAMES))]
    X = H - m; g = m + n; fx = 2 * f + 2 * (X - n) / n; Xx = xi - tau * X; xix = -(n - 1 + tau) * xi; taux = tau * (1 - rho + tau); P = p * tau / (H * H); lP = 1 - rho - 2 * Xx / H
    W = H * y; Wx = Xx * y + H * yx; Z = u + W; a = ux - xi * Z / H; b = ux + Wx - (m * tau + xi) * Z / H - a; mt = m * tau
    D0 = density(n, 1 / n, m, 1 / m, f, H, xi, tau, p, rho, u, y, ux, yx, X, fx, Xx, int(bad == 1))
    Dn = P * (f * a * a + 2 * g / n * u * a + g / n * u * u + f * xi / mt * b * b + g * xi / mt * (1 + 2 * xi / (n * H)) * W * W - 2 * g * xi / (n * H) * u * W)
    c2 = P * f * xi / H; c2x = c2 * lP + P * fx * xi / H + P * f * xix / H - c2 * Xx / H; c3 = -f * xi * xi * p / (m * H); c3x = -(fx * xi * xi + 2 * f * xi * xix - f * xi * xi * tau - f * xi * xi * Xx / H) * p / (m * H)
    total = -g / n * P * (lP * u * u + 2 * u * ux) + c2x * (u * u + 2 * H * u * y) + c2 * (2 * u * ux + 2 * Xx * u * y + 2 * H * (ux * y + u * yx)) + c3x * y * y + 2 * c3 * y * yx     # (-(g/n)P u^2 + c2(u^2+2H u y^) + c3 y^^2).
    A = f * th - g / n; C = f * xi * ph / mt
    add = P * ((lP * A + fx * th + f * thx) * u * u + 2 * A * u * ux + (C * lP + (fx * xi * ph + f * xix * ph + f * xi * phx) / mt - C * taux / tau) * W * W + 2 * C * W * Wx)
    R = (g / n - f * th) * (rho - 2 * tau * X / H) + fx * th + f * thx + f * th - f * th * th; R1 = g * (1 + 2 * xi / (n * H)) + fx * ph + f * phx - (n - 1 + int(bad == 2)) * f * ph - 2 * f * ph * xi / H - f * ph * ph
    ib = Dn + add - P * (f * (a + th * u) * (a + th * u) + f * xi / mt * (b + ph * W) * (b + ph * W) + R * u * u + 2 * xi / H * (f * th + f * ph - 2 * g / n) * u * W + xi / mt * R1 * W * W)
    # (c), with 1/th = (n/g)E, E = f+Y, Y = H Zs/(2 tau X); both sides times 2 tau X E^2 n/g
    E = f + Y; Zs = 2 * tau * X * Y / H; Zx = 2 * (tau * X * Yx + Y * (taux * X + tau * Xx)) / H - 2 * tau * X * Y * Xx / (H * H); s = Zs - fx; sx = Zx - 2 * fx - 2 * Xx / n
    left = 2 * tau * X * ((E * E - f * E) * (rho - 2 * tau * X / H) + fx * E - f * (fx + Yx) + f * E - f * g / n)
    B = 2 * rho * tau * X * Y * Y / H - s * s - (fx - 2 * f) * s - f * (sx + (1 + int(bad == 3)) * s * tau * X / H) + f * xi * (2 * m * tau * Y / (H * H) - 2 / n)
    return [not z.d for z in (D0 - Dn - total, ib, left - H * B)]
one = [part1(n, k) for n in range(3, 10) for k in range(1, 5) for _ in range(3)]; c1 = [part1(5, 2, 1) for _ in range(5)]
print('PART 1, printed potential (72):', sum(one), 'of', len(one), '; control (4 replaced by 5) accepted:', sum(c1), 'of', len(c1))
two = part2(); c2 = [part2(1)[0], part2(2)[1], part2(3)[2]]; print('PART 2, identities (a), (b), (c) hold:', two, '; controls accepted:', c2)
if not (all(one) and all(two)) or any(c1) or any(c2): print('FAILED'); sys.exit(1)
print('RESULT ALL CHECKS PASSED')
