"""Auxiliary linear algebra, independent of the spectral comparisons.

For each p, count the dimension of maps L from covectors to (p+1)-forms
subject to x wedge L(x) = 0 at x = e_i +/- sqrt(-1) e_j for i < j.
The expected dimension is binom(d,p) + 1_{p=d-2}.  The two families of
linear equations have real entries, so their rank over C equals that over Q.
All matrices have integer entries. Elimination is over the rationals.
"""

from math import comb
from itertools import combinations
from fractions import Fraction


def dimension(d, p):
    # the unknown is a matrix with input columns j and (p+1)-form output rows S
    ids = list(range(d))
    cols = d * comb(d, p + 1)
    pivots = {}

    def cut(row):
        row = {k: Fraction(x) for k, x in row.items() if x}
        while row:
            k = min(row)
            if k not in pivots:
                pivots[k] = {j: y / row[k] for j, y in row.items()}
                break
            x = row[k]
            for j, y in pivots[k].items():
                val = row.get(j, 0) - x * y
                if val:
                    row[j] = val
                else:
                    row.pop(j, None)

    # coefficient of wedge basis T in e_i wedge L(e_j)
    def coeff(T, i, j):
        if i not in T:
            return {}
        return {(tuple(k for k in T if k != i), j): (-1) ** T.index(i)}

    for T in combinations(ids, p + 2):
        for i, j in combinations(ids, 2):
            # real and imaginary parts at e_i + i e_j
            cut({**coeff(T, i, i), **{k: -v for k, v in coeff(T, j, j).items()}})
            cut({**coeff(T, i, j), **coeff(T, j, i)})
    return cols - len(pivots)


for d in range(2, 9):
    seq = [dimension(d, p) for p in range(d - 1)]
    if seq != [comb(d, p) + (p == d - 2) for p in range(d - 1)]:
        raise ArithmeticError((d, seq))
    print("d =", d, "dimensions of admissible symbols in degrees p=0,...,d-2", seq)
print("PASS 28 finite dimension checks (2 <= d <= 8).")
