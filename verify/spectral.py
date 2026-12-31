"""Lemma 3.1 and the proof of Theorem 1.1(a): U, V identities, W^2 = 15I - 2W on C^20 (as a real-linear map on R^40), the invariant 40-dimensional
spaces of cell contrasts at a core point (adjacency acts as -I + 3W there, also for random flag members),
and the spectrum of the five supplied graphs (eigenvalues 192, 8^390, (-16)^207)."""
import numpy as np
from itertools import product
from common import *
w = np.exp(2j * np.pi / 3)
U = np.array([[0 if r == s else w ** F[r][s] for s in range(4)] for r in range(4)])
V = np.array([[0 if x == y else w ** C[x][y] for y in range(5)] for x in range(5)])
I4, J4, I5 = np.eye(4), np.ones((4, 4)), np.eye(5)
ok = lambda X, Y: np.allclose(X, Y, atol=1e-9)
print('U symmetric', ok(U, U.T), ' U J = 0', ok(U @ J4, 0), ' U conj(U) = 4I - J', ok(U @ U.conj(), 4 * I4 - J4))
print('V = [[0,1^T],[1,U]]', ok(V, np.block([[np.zeros((1, 1)), np.ones((1, 4))], [np.ones((4, 1)), U]])),
      ' V conj(V) = 4I', ok(V @ V.conj(), 4 * I5))
M = np.kron(U, V); D = np.kron(J4 - I4, I5)
W = np.block([[D + M.real, M.imag], [M.imag, D - M.real]])      # z = x + i y,  T z = M conj(z)
print('W^2 = 15 I - 2 W', ok(W @ W, 15 * np.eye(40) - 2 * W), ' eigenvalues of W', sorted(set(np.round(np.linalg.eigvalsh(W), 9))))

def contrast_basis(beta, pi, p):
    """Columns indexed by (real/imag, r, local index): f(w) = Re(z omega^{-a(w)}) on the cell, z in {1, i}."""
    B = np.zeros((N, 40))
    for r, i in enumerate(PENCIL[p]):
        a, b = FORMS[LINES[i].index(p)]
        for x in range(5):
            y = beta[p][r][x]
            for u, v in product(range(3), repeat=2):
                sym = pi[p][r][x][(a * u + b * v) % 3]
                z = w ** (-sym)
                B[vid(i, x, u, v), 5 * r + y] = z.real          # z = 1
                B[vid(i, x, u, v), 20 + 5 * r + y] = (1j * z).real   # z = i
    return B
rng = np.random.default_rng(598)
for flags in (False, True):
    beta, pi = random_member(rng, flags)
    A = build(beta, pi).astype(float)
    good = True
    for p in range(13):
        B = contrast_basis(beta, pi, p)
        X = np.linalg.lstsq(B, A @ B, rcond=None)[0]
        good &= ok(B @ X, A @ B) and ok(X, -np.eye(40) + 3 * W)
    print(f'random {"flag" if flags else "original"} member: at all 13 points A B = B (-I + 3W):', good)
    assert good
for name, path in GRAPHS:
    ev = np.round(np.linalg.eigvalsh(read_graph6(path).astype(float)), 6)
    vals, cnt = np.unique(ev, return_counts=True)
    print(name, dict(zip(vals.tolist(), cnt.tolist())))
    assert dict(zip(vals.tolist(), cnt.tolist())) == {-16.0: 207, 8.0: 390, 192.0: 1}
# Section 1: in the global family the equality links between the 13 cells of one index (cells as cocliques)
# form an srg(117,36,15,9) of Wallis-Fon-Der-Flaass type
beta, pi = random_member(rng, False)
A = build(beta, pi).astype(np.int64)
for x in range(5):
    V = [vid(i, x, u, v) for i in range(13) for u in range(3) for v in range(3)]
    B = A[np.ix_(V, V)].copy()
    for t in range(13): B[9 * t:9 * t + 9, 9 * t:9 * t + 9] = 0
    assert is_srg(B, 36, 15, 9)
print('random global member: equality links on the cells of each index form srg(117,36,15,9): True')
