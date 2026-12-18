"""Independent rational cross-check of the decoder laws (see log.md)."""

from fractions import Fraction as F
from math import comb

for k in range(2, 101):
    n = 2**k
    for ell in (0, 1, 2):
        p, b2 = [(F(1, 2), F(1, k)), (F(2, n), 1 - F(1, k)), (F(4, n), 1 - F(2, k))][
            ell
        ]
        # decoder Hamming shells from overlaps: midpoint P_y P_x gives 2(1-h/k)/n
        dist = (
            [2 * (1 - F(h, k)) * F(comb(k, h), n) for h in range(k + 1)]
            if ell == 0
            else [F(1, 2), F(1, 2)] if ell == 1 else [F(1, 4), F(1, 2), F(1, 4)]
        )
        assert sum(dist) == 1 and dist[0] * p * n == 1
        assert sum(h * x for h, x in enumerate(dist)) == (1 - b2) * k / 2
        assert sum((-1) ** h * x for h, x in enumerate(dist)) == 0
        L = p * k * b2
        rhs = (1 - p, (k - 2) * p + F(2, n), (k - 3) * p + F(4, n))
        assert L == min(rhs) == rhs[ell]
print("Exact shell, parity, diagonal mass and active face checks: 297")
