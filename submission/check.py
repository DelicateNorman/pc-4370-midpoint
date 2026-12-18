"""Check the decoder inequalities without equal herald rates or commuting states."""

import numpy as np
from itertools import product, combinations

rng = np.random.default_rng(43694370)


def complex_g(d):
    return rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))


def random_effect(d):
    U, _ = np.linalg.qr(complex_g(d))
    return (U * rng.uniform(0, 1, d)) @ U.conj().T


def power(M, t):
    ev, U = np.linalg.eigh(M)
    assert ev.min() > 0
    return (U * ev**t) @ U.conj().T


tr = lambda x: np.trace(x).real
norm = lambda x: np.linalg.norm(x, "fro")


def probe(k, d):
    n = 2**k
    y = np.array(list(product((-1, 1), repeat=k)))
    rho = random_effect(d) + 0.25 * np.eye(d)
    rho /= tr(rho)
    rt = power(rho, 0.5)
    A = np.array([rt @ random_effect(d) @ rt for _ in y])
    S = np.mean(A, axis=0)
    p = tr(S)
    assert np.ptp([tr(t) for t in A]) > 1e-6
    assert norm(S @ A[0] - A[0] @ S) > 1e-8
    G = power(S, -0.5)
    P = G @ A @ G / n
    L = np.einsum("xij,zji->xz", A, P).real / n
    assert abs(L.sum() - p) < 1e-9 and np.min(L) > -1e-9
    H = (k - y @ y.T) // 2
    assert np.trace(L) <= 1 / n + 1e-9 and L[H % 2 == 1].sum() <= p / 2 + 1e-9
    vals = []
    higher = 0
    for h in range(k + 1):
        for sub in combinations(range(k), h):
            chi = np.prod(y[:, sub], axis=1)
            D = np.einsum("x,xij->ij", chi, A) / n
            val = tr(G @ D @ G @ D)
            assert abs(chi @ L @ chi - val) < 1e-8
            if h == 1:
                vals.append(val)
            if h >= 2:
                higher += val
    assert abs(sum(vals) + higher + p - n * np.trace(L)) < 1e-8
    assert abs(sum(vals) - (k * p - 2 * (L * H).sum())) < 1e-8
    C = [2 * random_effect(d) - np.eye(d) for _ in range(k)]
    # Evaluate the steered square-root scores, upper bounds on the observed scores.
    score = sum(
        tr(t @ power((np.eye(d) + s * c) / 2, 0.5))
        for word, t in zip(y, A)
        for s, c in zip(word, C)
    ) / (n * p * k)
    assert k * p * (2 * score**2 - 1) <= sum(vals) + 1e-8
    assert sum(vals) <= min(1 - p, (k - 2) * p + 2 / n, (k - 3) * p + 4 / n) + 1e-8


for k, d in product(range(2, 7), [2, 3, 6]):
    for _ in range(4):
        probe(k, d)
print("60 noncommuting, unequal-success decoder checks passed")
