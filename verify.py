#!/usr/bin/env python3
"""Exact arithmetic checks for the Neumann--Dirichlet index shift.

Run with Python 3 and no inputs. These checks cover rational identities,
selected finite examples and endpoint inequalities. The spectral, probabilistic
and real-variable arguments are proved in the manuscript.
"""

from fractions import Fraction as Q
from math import factorial

D0 = 30
A = Q(21, 20) ** 2
B = 1 - A / 4
SLOPE = Q(8, 19)
Z_LIMIT = Q(11, 20)


def check(label, condition):
    """Keep the checks active even under python -O."""
    if not condition:
        raise AssertionError(label)
    print("PASS  " + label)


def chord(h, u):
    """Use an orthogonal frame with the squared lengths built into its metric."""
    z = (u - h) / (1 - h)
    if abs(z) > 1:
        return False
    weights = (h, 1 - h, (1 - h) * (1 - z**2))

    def dot(x, y):
        return sum(w * a * b for w, a, b in zip(weights, x, y))

    p1, p2 = (1, 1, 0), (1, z, 1)
    q1, q2 = (-1, 1, 0), (-1, z, 1)
    for p, q in ((p1, q1), (p2, q2)):
        if tuple(a - b for a, b in zip(p, q)) != (2, 0, 0):
            return False
        if dot(p, p) != 1 or dot(q, q) != 1 or 1 - dot(p, q) != 2 * h:
            return False
    return dot(p1, p2) == dot(q1, q2) == u


def sphere():
    hs = (Q(0), Q(1, 7), A / 4, Q(1, 2))
    us = (Q(0), Q(1, 5), Q(4, 5), Q(1))
    check("Lemma 3: equal chords and both endpoint Gram matrices (16 cases)",
          all(chord(h, u) for h in hs for u in us))
    check("Admissibility fails beyond the cutoff or with a signed input",
          not chord(Q(51, 100), 0) and not chord(Q(1, 2), -Q(1, 2)))

    # t = 1 - s^2/2. The latitude, Jacobian and squared kernel supply
    # powers d-3, 1 and 4. The radial probability already includes d-1.
    radii = [Q(i, 20) for i in range(1, 41)]
    check("Chord Jacobian and residual power in W",
          all(1 - (1 - s*s/2)**2 == s*s*(1 - s*s/4) for s in radii)
          and (-3 + 1 + 4) - (-1) == 3)
    # Equation (3) divides by s^4/4 and multiplies by 4. Substitution
    # of H in (5) contributes another 1/4 and cancels d*M.
    check("Density coefficient in (5)",
          4 * 4 * Q(1, 4) * Q(2, 5) == Q(8, 5))


def atan_sum(x, n):
    return sum((-1)**i * x**(2*i + 1) / (2*i + 1) for i in range(n))


def volume():
    # pi/4 = atan(1/2) + atan(1/3), using alternating series bounds.
    pi_lo, pi_hi = (4 * (atan_sum(Q(1, 2), n) + atan_sum(Q(1, 3), n))
                    for n in (6, 7))
    e_lo = sum(Q(1, factorial(i)) for i in range(9))
    e_hi = e_lo + Q(10, 9 * factorial(9))
    check("Bounds for pi, e and the spherical density constant",
          Q(25, 8) < pi_lo < pi_hi < Q(22, 7)
          and Q(8, 3) < e_lo < e_hi < Q(68, 25)
          and 1 / (2 * pi_lo) < Q(2, 5)**2)
    check("Integer and half-integer gamma bases; multiplier bound",
          e_hi**2 < 8 and pi_hi * e_hi**3 / 9 < 8 and e_hi**2 / 2 < Q(15, 4))

    # With t = |x|^2, Delta = 4t d^2/dt^2 + 2d d/dt and z = 1-t.
    # After removing the exponential, compare the coefficients of 1,z,z^2
    # in -Delta u. Each is a polynomial of degree at most two in d.
    for d in (D0, D0 + 1, D0 + 2):
        c = Q(d, 2) - 2
        radial = (2*d - 4*c, d*c + 4*c - c*c, c*c)
        target = (8, Q(d*d, 2) - c*c - 8, c*c)
        excess = Q(d*d, 2) - (c - Q(5, 2))**2 - Q(d*d, 4) - Q(7*d, 2)
        if radial != target or excess != d - Q(81, 4):
            raise AssertionError("unit ball potential")
    check("Unit ball potential and strict margin in Lemma 4",
          D0 > Q(81, 4) and (Q(D0, 2) - 2)**2 > 8 > Q(5, 2)**2)
    d = D0
    lower = Q(4, 3)**d * (1 + Q(14, d))**(d // 2) / (4*d)
    check("Volume at d = 30 and lower bound on its logarithmic slope",
          lower > 5*d*(d+2) and Q(1, 4) - Q(1, 32) - Q(2, d) - Q(1, d+2) > 0)


def multiplier():
    grid = [Q(i, 4) for i in range(-8, 9)]
    check("Clipped overlap (289 cases, including zero and opposite signs)",
          all(max(0, x+y)*max(0, x-y) <= max(0, x)**2
              for x in grid for y in grid))
    for d in (3, 30, 31, 64, 101):
        moment = 1 - Q(2*d, d+2) + Q(d, d+4)
        r2 = 1 + Q(4, d)
        if moment != Q(8, (d+2)*(d+4)):
            raise AssertionError("radial moment")
        if moment*r2/(r2-1)**2 != Q(d, 2*(d+2)):
            raise AssertionError("multiplier prefactor")
        x = Q(2, d)
        if 2 - (1 + 1/(1+2*x) + x/(1+x)) != x/((1+x)*(1+2*x)):
            raise AssertionError("trapezoid bound")
    check("Radial integration and multiplier normalization (5 dimensions)",
          (2 - Q(1, 5)) / Q(15, 4) == Q(12, 25))


def comparison():
    d = D0
    ell = A / (4 - A)
    check("First slope in (9)", 0 < A < 2 and 0 < (d-3)*ell - 3
          and ell < SLOPE < 1)
    # The second slope comparison is quadratic after clearing denominators.
    # Three arguments determine the polynomial, whose quotient by d^2
    # increases for d > 0 since both lower coefficients are negative.
    def margin(n):
        return (32-27*A)*n*n - 44*A*n - 512

    check("Second slope in (9) and exact positive endpoint margin",
          all(8*(n-4)*(4*(n+4)-n*A) - 19*A*n*(n+4) == margin(n)
              for n in (0, 1, d))
          and margin(d) == Q(839, 20) and 32-27*A > 0)
    delta = d - 4
    j = SLOPE * delta
    gain = delta * (1/(delta-j) - Q(1, delta))
    check("Centered integral in (10) and common bound for both averages",
          gain == Q(8, 11) and gain * Z_LIMIT == Q(2, 5)
          and 1/(1-gain*Z_LIMIT) == Q(5, 3))
    z2 = Q(64*d**3, 25*delta**2) * A**(d-1) * B**(d-3)
    check("Z(30)^2 and upper bound on the logarithmic slope of Z",
          B == Q(1159, 1600) and z2 < Z_LIMIT**2
          and Q(1, 32) + Q(3, 2*d) + (A*B-1)/2 < 0)
    check("Omitting the subtraction would lose the required margin",
          z2 * (1+gain)**2 > Q(2, 5)**2)
    y = d*A / (4*(d+4))
    psi = (1-y)**((d+4)//2)
    check("Strict endpoint for psi and negative slope bound for (d+2) psi",
          0 < psi < Q(9, 1000) and Q(1, d+2) - y/2 < 0)
    check("Outer comparison is equality only after replacing psi by 9/1000",
          (d+2)*Q(5, 3)*psi < Q(12, 25) == (d+2)*Q(5, 3)*Q(9, 1000))


if __name__ == "__main__":
    sphere()
    volume()
    multiplier()
    comparison()
    print("All finite arithmetic checks passed.")
