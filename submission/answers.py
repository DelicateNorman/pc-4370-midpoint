"""Check the even-m construction and rank bounds; no shared random seed."""

import numpy as np


def check(m):
    q = m // 2
    basis = []
    for a in range(m - 1):
        edges = [(m - 1, a)] + [
            ((a + h) % (m - 1), (a - h) % (m - 1)) for h in range(1, q)
        ]
        for phases in np.fft.fft(np.eye(q)):
            block = np.zeros((m, m), complex)
            for (i, j), z in zip(edges, phases):
                block[i, j] = z
            B = block + block.conj().T
            C = 1j * (block - block.conj().T)
            assert np.linalg.norm(B @ C + C @ B) < 1e-10
            basis.extend((B, C))
    U = np.array(basis)
    assert len(U) == m * (m - 1)
    assert np.allclose(U @ U, np.eye(m), atol=1e-11, rtol=0)
    assert np.all(U.trace(axis1=1, axis2=2) == 0)
    assert np.allclose(
        np.einsum("aij,bji->ab", U, U), m * np.eye(len(U)), atol=1e-11, rtol=0
    )


for m in range(2, 19, 2):
    check(m)
for k in range(2, 16):
    lo = next(m for m in range(2, 16, 2) if m * m >= 2 * k + 1)
    hi = next(
        m
        for m in range(2, 16, 2)
        if m * (m - 1) >= 2 * k or (m & (m - 1) == 0 and m * m > 2 * k)
    )
    assert hi == lo == (4 if k <= 7 else 6)
print("Even answer dimensions 2..18: trace, squares, orthogonality and pairs passed")
print("Optimal unseeded midpoint rank factors for k=2..7 and 8..15: 4 and 6")
