"""Independent implementation of the srg(598,192,56,64) construction, written from the text of proof.tex and the
flag598 note (not from construct.py / build.py).

Data of one member:
  beta[p][r]  : tuple of length 5, beta[p][r][x] = local index at point p of cell x of the r-th line through p
                (original family: identity at every flag);
  pi[p][r][x] : permutation of F3 (tuple of length 3) applied to the symbol of cell x of the r-th line through p.
Conventions (README of the package): points and line normals are the normalized nonzero triples over F3 (first nonzero
entry 1) in lexicographic order; incidence by dot product 0; line point order and pencil order inherited; the four
points of a line get the forms u, v, u+v, u-v in that order; vertex 13 + 45 i + 9 x + 3 u + v."""
from itertools import product, permutations, combinations
import numpy as np

PKG = '../construct/srg598_20261230/'
FLAG = '../construct/from598_20261230/flag598/'
GRAPHS = [(name, f'../graphs/srg598_192_56_64_{name}.g6') for name in ('orig0', 'orig1', 'flag1', 'flag2', 'flag3')]
SOURCE = {'orig0': PKG + 'srg598.g6', 'orig1': PKG + 'twist598.g6', 'flag1': FLAG + 'flag1.g6', 'flag2': FLAG + 'flag2.g6',
          'flag3': FLAG + 'flag3.g6'}

F = [[None, 0, 1, 2], [0, None, 2, 1], [1, 2, None, 0], [2, 1, 0, None]]          # proof.tex, Section 1
C = [[None, 0, 0, 0, 0]] + [[0] + [F[x][y] for y in range(4)] for x in range(4)]   # new vertex first, color 0
for x in range(1, 5): C[x][x] = None
PTS = sorted(v for v in product(range(3), repeat=3) if any(v) and next(a for a in v if a) == 1)
LINES = [[i for i, p in enumerate(PTS) if sum(a * b for a, b in zip(p, l)) % 3 == 0] for l in PTS]
PENCIL = [[i for i, L in enumerate(LINES) if p in L] for p in range(13)]
FORMS = [(1, 0), (0, 1), (1, 1), (1, 2)]                                           # u, v, u+v, u-v
S3 = list(permutations(range(3)))
S5 = list(permutations(range(5)))
N = 598
assert len(PTS) == 13 and all(len(L) == 4 for L in LINES) and all(len(P) == 4 for P in PENCIL)

def vid(i, x, u, v):
    return 13 + 45 * i + 9 * x + 3 * u + v

def identity_beta():
    return [[tuple(range(5)) for r in range(4)] for p in range(13)]

def zero_pi():
    return [[[(0, 1, 2)] * 5 for r in range(4)] for p in range(13)]

def random_member(rng, flags=False):
    beta = [[tuple(S5[rng.integers(120)]) if flags else tuple(range(5)) for r in range(4)] for p in range(13)]
    pi = [[[S3[rng.integers(6)] for x in range(5)] for r in range(4)] for p in range(13)]
    return beta, pi

def build(beta, pi, tau=None):
    """Adjacency matrix (numpy int8) following the rule of Construction 2.1 with local indices beta.
    tau (Section 6): tau[p] = -1 twists core point p (F_rs -> -F_rs in the links between index 0 and the other indices);
    the default None is the untwisted construction of Theorem 1.1."""
    tau = tau or [1] * 13
    A = np.zeros((N, N), dtype=np.int8)
    for a, b in combinations(range(13), 2): A[a, b] = A[b, a] = 1
    for i, L in enumerate(LINES):
        for x in range(5):
            cell = [vid(i, x, u, v) for u, v in product(range(3), repeat=2)]
            for a, b in combinations(cell, 2): A[a, b] = A[b, a] = 1
            for a in cell:
                for p in L: A[a, p] = A[p, a] = 1
    def info(w, p):
        """(position r of the group's line at p, local index, symbol at p) of exterior vertex w (whose line contains p)."""
        i, rem = divmod(w - 13, 45); x, rem = divmod(rem, 9); u, v = divmod(rem, 3)
        r = PENCIL[p].index(i)
        a, b = FORMS[LINES[i].index(p)]
        return r, beta[p][r][x], pi[p][r][x][(a * u + b * v) % 3]
    ext = range(13, N)
    group = [(w - 13) // 45 for w in range(N)]
    for w, z in combinations(ext, 2):
        i, j = group[w], group[z]
        if i == j: continue
        p = (set(LINES[i]) & set(LINES[j])).pop()
        r, x, a = info(w, p); s, y, b = info(z, p)
        e = tau[p] if 0 in (x, y) else 1
        if (x == y and a == b) or (x != y and (a + b - e * F[r][s] - C[x][y]) % 3 == 0):
            A[w, z] = A[z, w] = 1
    return A

def is_srg(A, k=192, lam=56, mu=64):
    M = A.astype(np.int64)
    S = M @ M
    n = len(M)
    return bool((np.diag(M) == 0).all() and (M == M.T).all() and (M.sum(1) == k).all()
                and (S == k * np.eye(n, dtype=np.int64) + lam * M + mu * (1 - M - np.eye(n, dtype=np.int64))).all())

def graph6(A):
    n = len(A)
    bits = [int(A[i, j]) for j in range(n) for i in range(j)]
    bits += [0] * (-len(bits) % 6)
    head = [126, 63 + (n >> 12), 63 + ((n >> 6) & 63), 63 + (n & 63)]
    return bytes(head + [63 + sum(b << (5 - k) for k, b in enumerate(bits[t:t + 6])) for t in range(0, len(bits), 6)]) + b'\n'

def read_graph6(path):
    s = open(path, 'rb').read().strip()
    assert s[:1] == b'~'
    n = sum((s[j + 1] - 63) << (12 - 6 * j) for j in range(3))
    data = np.frombuffer(s[4:], dtype=np.uint8) - 63
    bits = np.unpackbits(data[:, None], axis=1)[:, 2:].ravel()
    A = np.zeros((n, n), dtype=np.int8)
    iu = [(i, j) for j in range(n) for i in range(j)]
    I = np.array([t[0] for t in iu]); J = np.array([t[1] for t in iu])
    A[I, J] = bits[:len(iu)]; A[J, I] = bits[:len(iu)]
    return A
