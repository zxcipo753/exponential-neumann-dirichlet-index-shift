#!/usr/bin/env python3
"""Directed interval certificates for the spectral comparison. Requires python-flint.
The proof and numerical bounds are in main.tex. The only input file is
certificates.json. The separate model5 diagnostic is not used by the proof.
"""

import json
from fractions import Fraction
from pathlib import Path
from math import comb, factorial
from functools import lru_cache

from flint import arb as A, arb_poly as AP, fmpq as Q, fmpq_poly as P, ctx

ctx.prec = 560
X = P([0, 1])
pi = A.pi()


def rat(v):
    if isinstance(v, int):
        return Q(v)
    if isinstance(v, str):
        x = Fraction(v)
        return Q(x.numerator, x.denominator)
    return v


def binom(x, n):
    y = Q(1)
    for j in range(n):
        y = y * (x - j) / (j + 1)
    return y


def poly_arb(p):
    return AP([A(c) for c in p.coeffs()])


def enforce(b, msg):
    if not b:
        raise ArithmeticError(msg)


@lru_cache(None)
def ratio(d):
    return A(Q(d, 2) + 1).gamma() / pi.sqrt() / A(Q(d + 1, 2)).gamma()


def c(d):
    return ratio(d - 2)


def lens_polys(d, terms):
    """Integrate (1-y^2)^((d-1)/2) sum_h h^k f_k(y) from h to 1.
    Output P(h) for odd d, or P(h)*acos(h)+Q(h)*sqrt(1-h^2) for even d.
    """
    polys = [f * (1 - X**2) ** (d // 2) for f in terms]
    if d % 2:
        tot = P([])
        for k, f in enumerate(polys):
            u = f.integral()
            tot += (u(1) - u).left_shift(k)
        return tot, None
    n = max(f.degree() for f in polys)
    C = [P([1]), P([])]
    S = [P([]), P([1])]
    for i in range(2, n + 1):
        C.append(C[-2] * Q(i - 1, i))
        S.append((X ** (i - 1) + S[-2] * (i - 1)) / i)
    return tuple(
        sum(
            sum((b[i] * v for i, v in enumerate(f.coeffs())), P([])).left_shift(k)
            for k, f in enumerate(polys)
        )
        for b in [C, S]
    )


def lens_val(d, p, q, h):
    if h >= 1:
        return A(0)
    enforce(h < 1, "lens endpoint")
    if d % 2:
        return p(h)
    return p(h) * h.acos() + q(h) * (1 - h * h).sqrt()


def vector_polys(d, L, U, n):
    # t = |xi|^2/U.  J(t) is the endpoint Jacobi polynomial with J(0)=1.
    a = Q(d, 2)
    q = Q(d - 1, 2)
    j = [Q(1)]
    for i in range(n):
        j.append(j[-1] * (i - n) * (i + n + a + 1) / ((i + 1) * (i + a + 1)))
    J = P(j)
    p = (1 - J**2).right_shift(1) * (L / U) - 1
    # Check the exact leakage integral and the numerator identity.
    eps = L * U ** (d // 2) / binom(n + a, n) ** 2
    if d % 2:
        eps = A(eps) * A(U).sqrt()
    enforce(
        sum(a * t / (a + i) for i, t in enumerate((J**2).coeffs()))
        == 1 / binom(n + a, n) ** 2,
        "Jacobi mass",
    )
    enforce(U * X * p == L * (1 - J**2) - U * X, "symbol")
    enforce(0 < L - 1 <= Q(4, d - 2) and U > L, "slope")
    # In the half of the lens with axial coordinate y >= h, t=1-z and t'=t-4h(y-h)
    b = p(1 - X)
    n0 = b.degree()
    terms = [P([]) for _ in range(2 * n0 + 2)]
    moments = [P([1])]
    for j in range(1, 2 * n0 + 2):
        moments.append(moments[-1] * (1 - X**2) * j / (q + j))
    for l in range(n0 + 1):
        part = b * P([b[j] * comb(j, l) for j in range(l, n0 + 1)])
        h0 = sum((moments[i] * a for i, a in enumerate(part.coeffs())), P([]))
        h1 = h0 - sum((moments[i + 1] * a for i, a in enumerate(part.coeffs())), P([]))
        for j in range(l + 1):
            f = ((-1) ** j * 4**l * comb(l, j)) * X ** (l - j)
            terms[l + j] += f * h1
            terms[l + j + 1] -= 2 * X * f * h0
    h, k = lens_polys(d, terms)
    # bound the second derivative in the axial displacement
    der = p.derivative()

    def bern(f):
        return max(
            abs(sum(f[u] * Q(comb(i, u), comb(f.degree(), u)) for u in range(i + 1)))
            for i in range(f.degree() + 1)
        )

    def refined(f, depth=3):
        if not depth:
            return bern(f)
        return max(refined(f(X / 2), depth - 1), refined(f((X + 1) / 2), depth - 1))

    energy = p**2 + Q(4, d) * (X * p * der + X**2 * der**2)
    e = sum(a * t / (a + i) for i, t in enumerate(energy.coeffs()))
    # For F(z)=z p(|z|^2) on the unit ball the derivative has a surface term.
    lip = max(refined(p), refined(p + 2 * X * der))
    B = e + 2 * d * lip * abs(p(1)) + d * c(d) * p(1) ** 2
    return poly_arb(h), poly_arb(k) if k is not None else None, A(eps), A(B)


class Vector:
    def __init__(self, d, L, U, n):
        self.d = d
        self.p, self.q, eps, b = vector_polys(d, L, U, n)
        self.R = 2 * A(U).sqrt()
        fac = A(U) ** (Q(d + 2, 2)) / (2 * (L - 1) ** 2)
        self.corr = 2 * ratio(d) * fac
        self.err = 2 * eps / (L - 1)
        self.d2 = b * fac / U

    def __call__(self, s):
        return self.err + self.corr * lens_val(self.d, self.p, self.q, s / self.R)


def section6():
    # 5-dimensional overlap of (1-xi.eta)^2 at displacement 2h
    q = Q(4, 2)
    a = (1 - X**2) / (q + 1)
    b = 2 * (1 - X**2) ** 2 / ((q + 1) * (q + 2))
    h, _ = lens_polys(5, [b, 4 * X * a, 4 * X**2])
    # mean of (sin theta)^k on S^5
    m = [A(1), A(128) / (45 * pi)]
    for i in range(2, h.degree() + 1):
        m.append(m[i - 2] * (i + 3) / (i + 4))
    co = [m[i] * v / (2**i * h[0]) for i, v in enumerate(h.coeffs())]
    return AP(co), sum(
        abs(v) * i * (i - 1) * Q(2) ** (i - 2) for i, v in enumerate(co) if i >= 2
    )


def bernmax(p, a, b, parts):
    """Rigorous max modulus via Bernstein coefficients of exact polynomial."""
    best = Q(0)
    x = (b - a) / parts
    N = p.degree()
    if N < 0:
        return best
    tbl = [[Q(comb(i, j), comb(N, j)) for j in range(i + 1)] for i in range(N + 1)]
    for k in range(parts):
        f = p(a + x * (X + k))
        best = max(
            best, max(abs(sum(u * f[j] for j, u in enumerate(row))) for row in tbl)
        )
    return best


def angular_moments(d, V, N):
    alpha = Q(d - 3, 2)
    if d == 6:
        b = V.sqrt()
        x = 1 + V
        m = [3 * b.atan() / 4 - 5 * b / (4 * x) + b / (2 * x * x)]
    else:
        enforce(d == 7, "dimension of angular moment")
        x = 1 + V
        m = [(V / x) ** 3 / 3, x.log() + 2 / x - 1 / (2 * x * x) - Q(3, 2)]
    z = V ** (alpha + 1) * (1 + V) ** (len(m) - 2 * alpha)
    for k in range(len(m), N + 1):
        m.append((z + (k - 2 * alpha) * m[-1]) / (k + 1 - alpha))
        z *= 1 + V
    return m


def angular_poly(weights):
    P0 = P([1])
    P1 = 1 - 2 * X
    H = P([])
    fold = P([])
    u = Q(0)
    for j in range(max(weights) + 1):
        h = comb(j + 4, 4) - (comb(j + 2, 4) if j >= 2 else 0)
        H += h * P0
        if j in weights:
            u += weights[j]
            fold += weights[j] * H
        P0, P1 = P1, ((2 * j + 5) * (1 - 2 * X) * P1 - (j + 1) * P0) / (j + 4)
    return (1 - X) * fold, u


class Angular:
    def __init__(self, d, weights):
        self.d = d
        p, self.total = angular_poly(weights)
        self.coeffs = p.coeffs()
        m = angular_moments(d, A(1), p.degree())
        C = 3 * 2 ** (d - 3)
        self.head = AP(
            [
                A(0)
                if i < 8 - d or (i - 8 + d) % 2
                else C
                * p[(i - 8 + d) // 2]
                * m[(i - 8 + d) // 2]
                / 4 ** ((i - 8 + d) // 2)
                for i in range(2 * p.degree() + 9 - d)
            ]
        )
        # On s in [0,sqrt(2)] use y=s/sqrt(2). Bound the second
        # derivative via local Bernstein on the polynomial in y.
        g = [(self.head[i] * A(2) ** Q(i, 2)) for i in range(self.head.degree() + 1)]
        dec = 10**40
        gq = [Q(int((a * dec).mid().floor().unique_fmpz()), dec) for a in g]
        err = sum(
            i * (i - 1) * abs(a - A(q)) for i, (a, q) in enumerate(zip(g, gq)) if i > 1
        )
        self.d2 = (bernmax(P(gq).derivative().derivative(), Q(0), Q(1), 32) + err) / 2
        # On sqrt(2) .. 2 differentiate the shifted-power integral.
        F = bernmax(p, Q(1, 2), Q(1), 4)
        a = Q(d - 3, 2)
        M = [
            A(F)
            * (A(2) ** (2 * a))
            * (A(2) ** (j - a - 1))
            * [1, a, a * (a - 1)][j]
            / (a - j + 1)
            for j in range(3)
        ]
        self.d2 = self.d2.max(12 * (12 * M[0] + 28 * M[1] + 8 * M[2]))

    def __call__(self, s):
        if s >= 2:
            return A(0)
        if s * s < 2:
            return self.head(s)
        enforce(s < 2, "angular endpoint")
        t = s * s / 4
        m = angular_moments(self.d, 1 / t - 1, len(self.coeffs) - 1)
        out = A(0)
        for i in reversed(range(len(self.coeffs))):
            out = out * t + self.coeffs[i] * m[i]
        return (3 * 2 ** (self.d - 3)) * s ** (8 - self.d) * out


def ball_gaussian(d, M, b):
    # e^{-bs^2} against the Fourier probability of the equimeasurable ball.
    # Compare the radial overlap by integrating the Gaussian on each section.
    enforce(d == 6, "Gaussian dimension")
    x = 4 * (A(M) * 36) ** Q(1, 3) / b
    a = Q(1, 2)
    k = Q(d - 1, 2) + 1
    return 1 - sum(
        A(-x).hypgeom_1f1(a + j, a + k + j)
        * A(a).rising(j)
        * x**j
        / (A(a + k).rising(j) * factorial(j))
        for j in range(3)
    )


def scale(d):
    return 2 * pi * ratio(d) * A(d + 3).sqrt() / ((d + 1) * A(12).sqrt())


# All roots on (0,R) are detected. Adjacent positive zeros and the
# origin are at least pi apart for the orders used (Sturm comparison).
@lru_cache(None)
def zeros(d, l, R=26):
    def sign(t):
        w = A(-t * t / 4).hypgeom_0f1(A(d) / 2 + l)
        enforce(w > 0 or w < 0, "undecided Bessel sign")
        return 1 if w > 0 else -1

    roots = []
    prev = 1
    for end in range(2, R + 1, 2):
        hi = Q(end)
        lo = hi - 2
        v = sign(hi)
        if prev != v:
            for _ in range(16):
                mid = (lo + hi) / 2
                if sign(mid) == prev:
                    lo = mid
                else:
                    hi = mid
            roots.append(lo)
        prev = v
    return roots


def small(d, end):
    Z = scale(d) / A(Q(1293, 1000)).sqrt()
    g = A(1 + Q(d, 2)).gamma()
    F = (A(zeros(d, 0)[0]) / 2) ** d / g**2
    if d == 5:
        enforce(A(Q(16, 4900)).exp() < Q(101, 100), "Gaussian multiplier correction")
        enforce(
            A(Q(-4900, 16)).exp() < 6 * A(70) ** (-4), "Gaussian multiplier small radii"
        )
        enforce(2 * F > end and Z * F > 2, "dimension 5 first level")
        C = Q(101, 100) / (2 * pi.sqrt()) + Q(18, 125)
        enforce(
            end == 10 and 20 * C**2 / (c(d) * A(3200) ** Q(1, 3)) < Q(34, 100),
            "extension coefficient",
        )
        return
    if d == 6:
        # Strengthening the second moment via a translation cut.
        sec, B = section6()
        endS = sec(A(2))
        enforce(endS > 0, "endS")

        def val(k):
            s = A(k)
            S = sec(s) if k <= 2 else endS * (2 / s) ** 5
            return S + Q(9, 10) * trans(6, Q(2), k, 0)

        limit = Q(107, 100)
        for i in range(16 * 128 + 1):
            w = val(Q(i, 128))
            enforce(
                w + (B + 30 * endS / 4 + 4) / (8 * 128**2) < limit, ("S6", i, float(w))
            )
        enforce(
            endS / 8**5 + Q(9, 10) * (1 + Q(9, 4) * 12 * c(6) / 32**2) < limit,
            "S6 tail",
        )
        enforce(scale(d) * F / A(limit).sqrt() > d, "first level")
    else:
        enforce(Z * F > d, "first level")
    if d >= 9:
        enforce(2 * F > end, "two nodal sets")
        print("FK", d, round(float(2 * F), 4), flush=True)
        return
    start = {6: Q(158, 10), 7: Q(24), 8: Q(37)}[d]
    enforce(2 * F > start, "two nodal sets")
    t = d - 1
    R = 26
    tab = []
    for l in range(R):
        mult = comb(d + l - 1, l) - (comb(d + l - 3, l - 2) if l >= 2 else 0)
        for z in zeros(d, l, R):
            tab.append((mult, z * z))
    least = A(100)
    a = start
    while a < end:
        b = min(a + Q(1, 10), end)
        r2 = 4 * (b * g * g) ** Q(2, d)
        mass = sum(h * (t - t * z / r2).exp() for h, z in tab)
        tail = g * b * (t - (t - 1) * R * R / r2).exp()
        gap = Z * a - mass - tail - (d - 1)
        enforce(gap > 0, ("heat", d, a, float(gap)))
        least = least.min(gap)
        a = b
    # Lower bounds for the residual after subtracting d-1 in the heat test.
    enforce(least > {6: Q(13, 20), 7: Q(5), 8: Q(25, 2)}[d], "heat margin")
    print("heat", d, "minimum gap approx.", float(least), flush=True)


@lru_cache(maxsize=150000)
def trans(d, t, k, y):
    # y = k sqrt(2) or k, or 2 + k*(sqrt(2)-2)
    s = A(k) if y == 0 else (A(2).sqrt() * k if y == 1 else 2 + (A(2).sqrt() - 2) * k)
    with ctx.workprec(225):
        arg = -((s * t) ** 2)
        return 1 + A(arg).hypgeom_0f1(A(d) / 2) - 2 * A(arg / 4).hypgeom_0f1(A(d) / 2)


class Angular5:
    def __init__(self, w):
        # Use a two-sphere in a three-dimensional linear subspace.
        p0 = P([1])
        p1 = 1 - 2 * X
        H = P([])
        p = P([])
        for j in range(max(w) + 1):
            H += (2 * j + 1) * p0
            p += w.get(j, 0) * H
            p0, p1 = p1, ((2 * j + 3) * (1 - 2 * X) * p1 - (j + 1) * p0) / (j + 2)
        self.p = p.coeffs()

        def mom(i):
            return A(2).log() if i == -1 else A((Q(2) ** (i + 1) - 1) / (i + 1))

        h = [A(0)] * (2 * p.degree() + 2)
        for i, r in enumerate(self.p):
            h[2 * i + 1] = 2 * r * (2 * mom(-i) - mom(1 - i)) / 2**i
        self.head = AP(h)
        dec = 10**40
        g = [v * A(2) ** Q(i, 2) for i, v in enumerate(h)]
        gq = [Q(int((a * dec).mid().floor().unique_fmpz()), dec) for a in g]
        err = sum(
            i * (i - 1) * abs(a - A(q)) for i, (a, q) in enumerate(zip(g, gq)) if i > 1
        )
        b = (bernmax(P(gq).derivative().derivative(), Q(0), Q(1), 16) + err) / 2
        # For I(z) = int_z^1 (x-z)/x^3 p(x) dx, I''=p(z)/z^3.
        F = bernmax(p, Q(1, 2), Q(1), 8)
        self.d2 = b.max(2 * (12 + 28 * 4 + 8 * 8) * F)

    def __call__(self, s):
        if s * s < 2:
            return self.head(s)
        if s >= 2:
            return A(0)
        z = s * s / 4

        def moment(i):
            return -z.log() if i == -1 else (1 - z ** (i + 1)) / (i + 1)

        m = [moment(i) for i in range(-3, len(self.p) - 2)]
        return 2 * s**3 * sum(r * (m[i + 1] - z * m[i]) for i, r in enumerate(self.p))


def section5():
    # Taylor upper majorant of the 4-dimensional sliced overlap.
    def beta(k):
        x = A(Q(7 - k, 2))
        return x.gamma() * A(Q(3, 2)).gamma() / (x + Q(3, 2)).gamma() / 2

    co = {0: 1, 2: Q(5, 2), 3: Q(-5, 2), 5: -1}
    n = 4
    out = [A(0)] * (8 + 2 * n)
    for k, v in co.items():
        out[k] = v * beta(k) / beta(0)
    for i in range(n + 1):
        l = 7 + 2 * i
        out[l] = (
            (-1) ** i
            * binom(Q(1, 2), i)
            * sum(-Q(v) / (l - k) for k, v in co.items())
            / beta(0)
        )
    for i in range(len(out)):
        x = A(Q(i + 4, 2))
        out[i] *= A(Q(3, 4)) * pi.sqrt() * x.gamma() / (x + Q(1, 2)).gamma() / 2**i
    return AP(out), sum(
        abs(v) * i * (i - 1) * Q(2) ** (i - 2) for i, v in enumerate(out) if i >= 2
    )


def check(obj):
    d = obj["d"]
    lo = rat(obj["lo"])
    hi = rat(obj["hi"])
    enforce(0 < lo and (hi is None or hi > lo), "volumes")
    V = Vector(d, rat(obj["L"]), rat(obj["U"]), obj["n"])
    w = {j: rat(t) for j, t in obj["angle"]}
    enforce(len(w) == len(obj["angle"]), "duplicate harmonic degree")
    enforce(
        all(type(i) == int and i >= 0 and t >= 0 for i, t in w.items()), "angle weights"
    )
    ang = Angular5(w) if d == 5 else (Angular(d, w) if w else None)
    Z = scale(d)
    base = Z * 3 / 2 if d <= 6 else Z / A(Q(1293, 1000)).sqrt()
    z = base - (d - 1) / lo - Q(1, 1000)
    u = rat(obj["cost"])
    enforce(u >= 0, "cost")
    wcost = 2 * (d - 1) * sum(w.values()) + u
    cap = d == 5 and hi is not None
    if d == 5:
        if cap:
            enforce(u == 0, "volume cap")
            z = A(rat(obj["capz"])) + Q(1, 100)
            wcost = 2 * sum(w.values())
            u = base - 1 / lo - z - Q(1, 1000)
        else:
            enforce(lo == 3200, "extension threshold")
            z = base - Q(1, 3200) - Q(1, 1000) - Q(34, 100) * (u + 2 * sum(w.values()))
            wcost = Q(0)
        enforce(u > 0, "dimension five budget")
    T = [(rat(t), rat(b)) for t, b in obj["trans"]]
    G = [(rat(t), rat(b)) for t, b in obj["gauss"]]
    enforce(all(t > 0 and b >= 0 for t, b in T + G) and (hi or not G), "moment weights")
    gc = sum((b * ball_gaussian(d, hi, t) for t, b in G), A(0))
    a = Q(d - 3, 2)
    sec, sk = section5() if d == 5 else section6()
    endS = sec(A(2))
    enforce(endS > 0, "section tail")
    trK = sum(6 * t * t * b / d for t, b in T)
    der = V.d2 + trK + sum(2 * t * b for t, b in G)
    if ang:
        der += ang.d2
    if d <= 6:
        der += Z / 2 * sk.max(30 * endS / 4)
    W2 = 12 + 28 * a + 16 * a * (a - 1)

    def value(s, k, y, head):
        f = V(s) + gc - z
        if ang and head:
            f -= ang(s)
        if d <= 6:
            f += Z / 2 * (sec(s) if head else endS * (2 / s) ** (d - 1))
        for t, b in T:
            f += b * trans(d, t, k, y)
        for t, b in G:
            f -= b * (-t * s * s).exp()
        return f

    def W(s):
        return s**3 * (1 - s * s / 4) ** a

    # Integral up to sqrt(2) using the positive part and its maximal
    # endpoint on each cell. Second derivative interpolation error added.
    N = 3500 if d == 5 else (2600 if d == 6 else 1050)
    h = A(2).sqrt() / N
    interp = (der + wcost * W2) * h * h / 8
    left = value(A(0), Q(0), 1, True)
    prev = A(0)
    cost = A(0)
    for i in range(1, N + 1):
        s = h * i
        right = value(s, Q(i, N), 1, True) + wcost * W(s)
        power = s ** (5 if cap else d - 4)
        cost += ((right.max(left) + interp).max(0)) * (power - prev)
        left = right
        prev = power
    cost *= hi if cap else (4 * c(d) if d == 5 else 4 * (d - 1) * c(d) / (d - 4))
    enforce(cost < u, ("density", d, str(lo), float(cost), float(u)))
    # W decreases after sqrt(2) for d>=6. At d=5 interpolate the
    # polynomial W separately up to the endpoint 2.
    least = A(100)
    # Keep the length rational on [2,4] before dividing by the mesh count.
    for head, nodes, length in [(True, N // 2, 2 - A(2).sqrt()), (False, N, Q(2))]:
        left = None
        old = None
        for i in range(nodes + 1):
            if head:
                k, y = Q(nodes - i, nodes), 2
                s = 2 + (A(2).sqrt() - 2) * k
            else:
                k, y = 2 + Q(2 * i, nodes), 0
                s = A(k)
            right = value(s, k, y, head)
            if head and d == 5:
                right += wcost * W(s)
            if left is not None:
                e = right.max(left) + der * (length / nodes) ** 2 / 8
                if head:
                    e += (
                        wcost * W(old)
                        if d != 5
                        else wcost * W2 * (length / nodes) ** 2 / 8
                    )
                enforce(e < 0, ("outside", d, str(lo), float(s), float(e)))
                least = least.min(-e)
            old = s
            left = right
    # Beyond 4, remove the negative Gaussians and use the monotone
    # section bound. For the tail use the variation of the first
    # derivative of the latitude density, integrating by parts twice.
    enforce(V.R < 4, "finite vector support")

    def Sbound(s):
        return Z / 2 * endS * (2 / s) ** (d - 1) if d <= 6 else A(0)

    ct = V.err + gc - z + sum(b for t, b in T)
    var = (
        4 * c(d) * 2 * a / A(2 * a - 1).sqrt()
    )  # coarse upper bound on 4*max |rho prime|

    def far(s):
        return ct + Sbound(s) + sum(b * var * Q(9, 4) / (t * s) ** 2 for t, b in T)

    tail = 4
    while not far(A(tail)) < 0:
        tail *= 2
        enforce(tail <= 256, ("tail", d, str(lo), float(far(A(tail)))))
    left = None
    for i in range(4 * 16, tail * 16 + 1):
        k = Q(i, 16)
        right = V.err + gc - z + sum(b * trans(d, t, k, 0) for t, b in T)
        if left is not None:
            e = right.max(left) + Sbound(A(k - Q(1, 16))) + trK / (8 * 16**2)
            enforce(e < 0, ("middle tail", d, str(lo), float(k), float(e)))
            least = least.min(-e)
        left = right
    # Appendix A. The finite exterior margin stops at the analytic cutoff.
    # The monotone bound far(tail) < 0 above covers the entire final ray.
    if cap:
        integral_min, exterior_min, cutoff_max = Q(15, 1000), Q(5, 1000), 32
    elif d == 5:
        integral_min, exterior_min, cutoff_max = Q(77, 1000), Q(99, 1000), 8
    elif d == 6:
        integral_min, exterior_min, cutoff_max = Q(94, 100000), Q(218, 100000), 32
    else:
        integral_min, exterior_min, cutoff_max = Q(32, 1000), Q(54, 1000), 8
    enforce(u - cost > integral_min, ("integral margin", d, str(lo)))
    enforce(least > exterior_min, ("finite exterior margin", d, str(lo)))
    enforce(tail <= cutoff_max, ("cutoff", d, str(lo)))
    print(
        "dual",
        d,
        str(lo),
        str(hi),
        "cost slack %.7g finite exterior slack %.7g tail %d"
        % (float(u - cost), float(least), tail),
        flush=True,
    )


def low_extra():
    # Chord H3 exactly, and H4 with an upper polynomial majorant.
    d = 4
    co = {0: Q(1), 2: Q(5, 2), 3: Q(-5, 2), 5: -Q(1)}
    p = [A(0)] * 8
    for i, v in co.items():
        p[i] = A(7 * v / (7 - i))
        p[7] -= p[i]
    for i in range(8):
        q = A(Q(3 + i, 2))
        p[i] *= c(4) * pi.sqrt() * q.gamma() / (q + Q(1, 2)).gamma() / 2**i
    four = (
        AP(p),
        sum(abs(v) * i * (i - 1) * Q(2) ** (i - 2) for i, v in enumerate(p) if i >= 2),
    )
    for d, t, b, H, limit, need in [
        (4, Q(8, 5), Q(7, 10), four, Q(11, 10), 5),
        (5, Q(9, 5), Q(84, 100), section5(), Q(107, 100), 8),
    ]:
        poly, D = H
        ss = poly(A(2))
        enforce(ss > 0, "tail sign")
        for i in range(32 * 160 + 1):
            k = Q(i, 160)
            s = A(k)
            y = poly(s) if k <= 2 else ss * (2 / s) ** (d - 1)
            err = (D + 30 * ss / 4 + 6 * b * t * t / d) / (8 * 160**2)
            enforce(y + b * trans(d, t, k, 0) + err < limit, ("low moment", d, i))
        enforce(
            ss / 16 ** (d - 1) + b * (1 + 5 * c(d) / (32 * t)) < limit,
            "one integration by parts",
        )
        g = A(1 + Q(d, 2)).gamma()
        f = (A(zeros(d, 0)[0]) / 2) ** d / g**2
        enforce(2 * f * scale(d) / A(limit).sqrt() > need, ("small k", d))
        print("low-index bound", d, "n >", need, flush=True)
    # The normalized chord extension estimate in dimension 4.
    y = A(2) ** Q(3, 2) * A(-1).hypgeom_0f1(A(2))
    yp = Q(3, 4) * y - A(2).sqrt() * A(-1).hypgeom_0f1(A(3))
    enforce(y * y + yp * yp / Q(13, 16) < 9, "Sonin")
    C = Q(101, 100) * 5 / (8 * pi.sqrt()) + 3 / (5 * A(5).sqrt())
    enforce(C < Q(63, 100), "four extension")
    # Correlation at sqrt(2) for the clipped multiplier with R^2=3/2.
    L = Q(3, 2)
    h = A(Q(1, 3)).sqrt()
    u = (1 - X**2) * Q(2, 5)
    v = (1 - X**2) ** 2 * Q(8, 35)
    p, q = lens_polys(4, [v, 4 * X * u, -4 * u])
    f = 2 * ratio(4) * L**4 / (L - 1) ** 2 * lens_val(4, poly_arb(p), poly_arb(q), h)
    enforce(f < Q(2, 5), "four lens")
    m0 = A(10) ** 24
    B = (
        Q(3, 10) ** 4
        + 64 * 9 * C**2 * m0 ** Q(-1, 5) * (A(2).sqrt() * m0 ** Q(1, 4) * 10 / 3).log()
    )
    enforce(
        Q(2, 5) + Q(27, 8) * B + 3 / m0 < scale(4) / A(Q(1293, 1000)).sqrt(),
        "four cutoff",
    )
    for j, k in [(2, 474953), (3, 5410005), (4, 30396951)]:
        enforce(3200 * j**6 * A(Q(7, 5)) ** Q(5, 2) < k, "five threshold")
    print("explicit high-index thresholds passed", flush=True)


def model5():
    # Auxiliary test of a radial model, independent of the 42 certificates.
    # Use density p(s)g(s)/norm, with p(s)=1/(pi*(s^2+a)) and
    # g(s)=1-(1+k)exp(-b*s^2)+k*exp(-h*b*s^2).  There is no claim
    # that these scalar data arise from a domain or an eigenspace.
    a = Q(1, 4)
    k = Q(2, 25)
    b = 400
    h = 1 + 1 / k
    F = A(4) / pi

    def mass(u):
        # half Cauchy integrated against exp(-u s^2)
        return (A(u) * a).exp() * (A(u) * a).sqrt().erfc()

    rem = (1 + k) * mass(b) - k * mass(h * b)
    norm = 1 - rem
    M = F * h * b * b / (10 * norm)
    r = 2 * (M * A(Q(7, 2)).gamma() ** 2) ** Q(1, 5)
    x = 257000 / M
    enforce(
        norm > Q(94, 100) and norm < Q(95, 100) and r > 40 and r < 41, "density model"
    )
    enforce(x > Q(87, 100) and x < Q(88, 100), "model mass ratio")
    # Raw moments against f0(s) on [0,2].
    mot = [2 * A(4).atan() / pi, A(17).log() / (2 * pi)]
    for i in range(2, 16):
        mot.append(A(2) ** (i - 1) / (pi * (i - 1)) - a * mot[-2])
    B = (mot[3] - mot[5] / 4 - F * (1 + k) / (2 * b * b)) / norm
    Bstar = Q(99, 100)
    C = Q(101, 100) / (2 * pi.sqrt()) + Q(18, 125)
    enforce(
        B > Q(253, 1000)
        and 4 * B > Bstar
        and 20 * C**2 * 16 / (c(5) * M ** Q(1, 3)) > Bstar,
        "trace caps",
    )
    enforce(F * (1 + k) / norm < 2 * c(5) * Bstar, "all spherical projections")

    # H4 minorant. For the correction in section5 use 1-b^2.
    def beta(l):
        y = A(Q(7 - l, 2))
        return y.gamma() * A(Q(3, 2)).gamma() / (y + Q(3, 2)).gamma() / 2

    co = {0: 1, 2: Q(5, 2), 3: Q(-5, 2), 5: -1}
    lower = sum(
        v
        * beta(l)
        / beta(0)
        * mot[l]
        / 2**l
        * (c(5) * pi.sqrt() * A(Q(4 + l, 2)).gamma() / A(Q(5 + l, 2)).gamma())
        for l, v in co.items()
    )
    for l, sign in [(7, 1), (9, -1)]:
        y = A(Q(4 + l, 2))
        lower += (
            sign
            * sum(-Q(v) / (l - j) for j, v in co.items())
            / beta(0)
            * mot[l]
            / 2**l
            * (c(5) * pi.sqrt() * y.gamma() / (y + Q(1, 2)).gamma())
        )
    S = (lower - Q(1293, 1000) * rem) / norm
    enforce(S > Q(85, 100) and scale(5) / S.sqrt() < x, "Neumann second trace")

    # Check the physical-space comparisons on the cutoffs.
    def C0(t):
        return 3 / t - 24 / t**3 + (12 / t**2 + 24 / t**3) * (-t / 2).exp()

    loss2 = F * (1 + k) * pi.sqrt() / (4 * A(b) ** Q(3, 2))
    enforce(loss2 < Q(1, 10000) and 1 - C0(A(1)) > Q(15, 100), "low translation loss")
    enforce(
        1 - Q(149, 1000) < 1 - Q(15, 16) * 6 / 40
        and 3 / (6 * norm) < 1 - Q(15, 16) * 19 / 40
        and 3 / (19 * norm) < Q(53, 256),
        "overlap",
    )
    # Concavity of log(ball overlap) as a function of q^2 on [1/2,1].
    L = Q(8, 15) - X + Q(2, 3) * X**3 - X**5 / 5
    P0 = X * (1 - X**2) ** 3 - (1 + 3 * X**2) * L
    enforce(P0 == ((1 - X) ** 3) * (P0 // ((1 - X) ** 3)), "concavity factor")
    f = (P0 // ((1 - X) ** 3))((1 + X) / 2)
    enforce(all(i >= 0 for i in f.coeffs()), "concavity")
    # Enough ball levels to make the heat majorization hold at every t.
    count = 0
    energy = 0
    for l in range(41):
        mult = comb(l + 4, 4) - (comb(l + 2, 4) if l >= 2 else 0)
        old = 1
        for i in range(1, 42):
            y = A(Q(-i * i, 4)).hypgeom_0f1(A(Q(5, 2) + l))
            enforce(y > 0 or y < 0, "model heat zero")
            v = 1 if y > 0 else -1
            if old != v:
                count += mult
                energy += mult * i * i
            old = v
    enforce(count > 257000 and energy < 1600 * count, "model heat count")
    # Compare simultaneous scalar and derivative costs via a smooth test f.
    # Check its Bessel caps at maxima r^2=2/7 and r^2=4/7.
    const = A(Q(7, 2)) ** Q(7, 2) / (Q(5, 2) * A(Q(7, 2)).gamma())
    for j in [1, 2]:
        enforce(x * const * Q(2 * j, 7) ** j * A(-j).exp() < 1, "Fourier cap")
    H = [A(0), A(0)]
    fact = 5 / (32 * A(Q(7, 2)).gamma() ** 2)
    N = 512
    for i in range(24 * N):
        lo = A(i) / N
        hi = A(i + 1) / N
        lb = (C0(hi) - rem) / norm
        enforce(lb > 0, "covariogram")
        w = fact * hi**4 * (-lo * lo / 7).exp() / lb / N
        for j in [0, 1]:
            K = A(1) + Q(2 * j, 5)
            H[j] += (
                w
                * (hi / 7) ** (2 * j)
                * abs(K - lo * lo / 35).max(abs(K - hi * hi / 35)) ** 2
            )
    # Lower C via Laplace parameters 40..50 and 1..2.
    alpha = Q(1, 7) - Q(1, 4 * 41)
    D = (
        F
        / 4
        * 10
        * 40
        * A(Q(-1, 2)).exp()
        * A(Q(5, 2)).gamma()
        / (2 * A(52) ** Q(5, 2))
    )
    for j in [0, 1]:
        # bound the integrand by fact/D * t^(8+2j) exp(-alpha t^2)
        deg = 8 + 2 * j
        tail = fact / D * 24**deg * A(-576 * alpha).exp() / (48 * alpha - Q(deg, 24))
        H[j] += tail
        enforce(x * H[j] < [Q(68, 100), Q(49, 100)][j], ("Cauchy cost", j, float(H[j])))
    print(
        "auxiliary radial model  M %.7f  B lower %.7f  S lower %.7f  approx xH0 bound %.7f  xH1 bound %.7f"
        % (float(M), float(B), float(S), float(x * H[0]), float(x * H[1])),
        flush=True,
    )


def distinct_keys(items):
    result = dict(items)
    enforce(len(result) == len(items), "duplicate JSON key")
    return result


def reject_constant(value):
    raise ValueError("nonfinite JSON number: " + value)


def main():
    model5()
    low_extra()
    enforce(
        bernmax(1 + Q(5, 2) * X**2 * (1 - X) - X**5, Q(0), Q(1), 32) < Q(1293, 1000),
        "chord",
    )
    data = json.loads(
        Path(__file__).with_name("certificates.json").read_text(encoding="utf-8"),
        parse_float=str, parse_constant=reject_constant, object_pairs_hook=distinct_keys,
    )
    enforce(len(data) == 42, "row count")
    for d in range(5, 30):
        cells = [r for r in data if r["d"] == d]
        enforce(len(cells) == {5: 5, 6: 14}.get(d, 1), "number of intervals")
        first = rat(cells[0]["lo"])
        start = {5: 10, 6: 26, 7: 45, 8: 55, 9: 54}.get(d, 80)
        enforce(first == start, "starting volume")
        small(d, first)
        hi = first
        for obj in cells:
            enforce(rat(obj["lo"]) == hi, "coverage")
            enforce(type(obj["n"]) is int and obj["n"] > 0, "Jacobi degree")
            enforce(d in (5, 6, 7) or not obj["angle"], "angular dimension")
            enforce(not obj["gauss"] or (d == 6 and obj["hi"] is not None),
                    "Gaussian range")
            check(obj)
            hi = rat(obj["hi"])
        enforce(hi is None, "infinite volume endpoint")
    print(
        "PASS 37 rows for d=6..29, 5 supplementary rows for d=5, low and high index bounds, and auxiliary scalar checks."
    )


if __name__ == "__main__":
    main()
