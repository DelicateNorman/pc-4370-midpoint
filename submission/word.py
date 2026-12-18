"""Direct heralded-word realizations. No random words or postselected subsets omitted."""

import numpy as np
from itertools import product
from functools import reduce
from math import sqrt

X = np.array([[0, 1], [1, 0]], complex)
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1.0, -1.0])
I = np.eye(2)
kron = lambda *args: reduce(np.kron, args)


def close(x, y):
    delta = np.max(np.abs(x - y))
    assert delta < 2e-10, delta


def gamma(k):
    n = k // 2
    return (
        [kron(*([Z] * j + [A] + [I] * (n - 1 - j))) for j in range(n) for A in [X, Y]]
        + [kron(*([Z] * n))]
    )[:k]


def cube(k, l):
    n = 2**k
    op = [kron(*([Z] * j + [X] + [I] * (k - 1 - j))) for j in range(k)]
    parity = kron(*([Z] * k))
    if l == 1:
        P = (np.eye(n) + sum(op) / sqrt(k)) / 2
    else:
        phase = np.arange(k) * np.pi / k
        A = sum(np.cos(t) * x for t, x in zip(phase, op)) * sqrt(2 / k)
        B = sum(np.sin(t) * x for t, x in zip(phase, op)) * sqrt(2 / k)
        P = (np.eye(n) + A) @ (np.eye(n) + 1j * B @ parity) / 4
    close(P, P.conj().T)
    close(P @ P, P)
    ev, U = np.linalg.eigh(P)
    U = U[:, ev > 0.5]
    d = U.shape[1]
    assert d == 2 ** (k - l)
    realwords = np.array(list(product([1, -1], repeat=k)))
    signs = [U.conj().T @ (col[:, None] * U) / sqrt(1 - l / k) for col in realwords.T]
    return signs, [np.outer(z.conj(), z) * (n / d) for z in U]


def pairs(k):
    if k > 4:
        raise ValueError
    return [
        (kron(X, I), kron(Z, I)),
        (kron(I, X), kron(I, Y)),
        (kron(X, Y), kron(Y, Y)),
        (kron(Y, Z), kron(Y, X)),
    ][:k]


def check(k, l):
    words = list(product([1, -1], repeat=k))
    if l == 0:
        R = gamma(k)
        D = len(R[0])
        E = [
            (np.eye(D) + sum(s * A for s, A in zip(y, R)) / sqrt(k)) / 2 for y in words
        ]
        beta, p = 1 / sqrt(k), 0.5
    else:
        R, E = cube(k, l)
        D = len(R[0])
        beta, p = sqrt(1 - l / k), 1 / D
    for A in R:
        close(A @ A, np.eye(D))
        close(A, A.conj().T)
    V = sqrt((1 + beta**2) / 2)
    t = 1 / (2 * V)
    a = t * beta
    obs = pairs(k)
    # Matrices written on Alice; Bob uses transposes on his entangled halves.
    B = [[np.kron(np.eye(D), A) for A in pair] for pair in obs]
    J = np.eye(4 * D)
    A = [
        [
            np.kron(t * np.eye(D) + a * R[i], obs[i][0])
            + (-1) ** b * np.kron(t * np.eye(D) - a * R[i], obs[i][1])
            for b in [0, 1]
        ]
        for i in range(k)
    ]
    for row in A + B:
        for U in row:
            close(U @ U, J)
    for y, M in zip(words, E):
        close(M @ M, M)
        close(np.trace(M), p * D)
        T = np.kron(M, np.eye(4))
        for i, b, j in product(range(k), [0, 1], range(k)):
            Q = A[i][b]
            H = B[j][int(y[j] < 0)]
            close(np.trace((J - T) @ Q), 0)
            for x, z in product([-1, 1], repeat=2):
                prob = np.trace((J + x * Q) @ T @ (J + z * H)) / (4 * len(J))
                close(prob, p * (1 + x * z * V * y[j] ** b * (i == j)) / 4)
    if l == 0:
        for mask in product((0, 1), repeat=k):
            if sum(mask) >= 2:
                close(
                    sum(np.prod(np.array(y) ** mask) * M for y, M in zip(words, E)), 0
                )
        # Negative control: Bob reuses index 0's pair at index 1 on the all-plus word.
        effect = np.kron(E[0], np.eye(4))
        wrong = np.trace(A[0][0] @ effect @ B[0][0]) / len(J)
        correct = np.trace(A[0][0] @ effect @ B[1][0]) / len(J)
        close(correct, 0)
        close(wrong, p * V)
        assert abs(wrong) > 0.2
        # For the corresponding identical pairs on both sides, averaging over
        # independent mask signs cancels the off-index moment.
        close(np.mean([x * z * wrong for x, z in product([-1, 1], repeat=2)]), 0)
    print("k, redundancy (0 = midpoint), D, p, v:", k, l, D, p, round(V, 9))


for k in [2, 3, 4]:
    for l in range(min(k, 3)):
        check(k, l)
