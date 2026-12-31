"""Finite facts used in Lemma 4.1, Section 5 (sign matrix, Lemma 5.1) and the proofs of Theorem 1.1(b),(c), checked by
brute force and exact arithmetic."""
from itertools import product, permutations, combinations
from fractions import Fraction
from math import log2, comb
import numpy as np
from common import *
# --- local four-cliques at a core point: tokens (index x, symbol a) at the four positions
tok = list(product(range(5), range(3)))
def compat(r, t, s, u):
    (x, a), (y, b) = t, u
    return a == b if x == y else (a + b - F[r][s] - C[x][y]) % 3 == 0
H = [h for h in product(tok, repeat=4) if all(compat(r, h[r], s, h[s]) for r, s in combinations(range(4), 2))]
kinds = {}
for h in H: kinds[len({t[0] for t in h})] = kinds.get(len({t[0] for t in h}), 0) + 1
print('local four-cliques', len(H), 'by number of distinct indices', kinds)
assert len(H) == 75 and kinds == {1: 15, 4: 60}
spec = max(sum(1 for h in H if h[r][0] == x and len({t[0] for t in h}) == 4) for r in range(4) for x in range(5))
print('max distinct-index four-cliques with a prescribed cell index at one position:', spec)
assert spec <= 12
# opposite sums
def opp(M, q):
    a, b, c, d = q
    return sorted([(M[a][b] + M[c][d]) % 3, (M[a][c] + M[b][d]) % 3, (M[a][d] + M[b][c]) % 3])
print('opposite sums of C on every 4-set are 0,1,2:', all(opp(C, q) == [0, 1, 2] for q in combinations(range(5), 4)),
      ' of F:', opp(F, (0, 1, 2, 3)) == [0, 1, 2])
# --- collineations of PG(2,3)
mats = [np.array(m).reshape(3, 3) for m in product(range(3), repeat=9)]
mats = [m for m in mats if round(np.linalg.det(m)) % 3]
def norm(v):
    v = [int(a) % 3 for a in v]; c = next(a for a in v if a); inv = 1 if c == 1 else 2
    return tuple(a * inv % 3 for a in v)
idx = {p: i for i, p in enumerate(PTS)}
colls = {tuple(idx[norm(m @ np.array(p))] for p in PTS) for m in mats}
print('collineations (PGL(3,3) acting on points):', len(colls), ' frame bound 13*12*9*4 =', 13 * 12 * 9 * 4)
assert len(colls) == 5616
line_of = {frozenset(L): i for i, L in enumerate(LINES)}
def order(g):
    k, h = 1, g
    while h != tuple(range(13)): h = tuple(g[a] for a in h); k += 1
    return k
fp_max = fl_max = ff_max = f_max = 0; inv = 0
for g in colls:
    if g == tuple(range(13)): continue
    gl = [line_of[frozenset(g[a] for a in L)] for L in LINES]
    fp = [p for p in range(13) if g[p] == p]; fl = [i for i in range(13) if gl[i] == i]
    ff = sum(1 for i in fl for p in fp if p in LINES[i])
    fp_max, fl_max, ff_max, f_max = max(fp_max, len(fp)), max(fl_max, len(fl)), max(ff_max, ff), max(f_max, len(fp) + len(fl))
    inv += order(g) == 2
print(f'nonidentity collineations: fixed points <= {fp_max}, fixed lines <= {fl_max}, fixed flags <= {ff_max}, '
      f'fixed vertices of the incidence graph <= {f_max}; involutions {inv}')
assert fp_max <= 5 and fl_max <= 5 and ff_max <= 12 and f_max <= 10 and inv == 117
# --- S5: largest centralizer of a nonidentity element
S5p = list(permutations(range(5)))
mul = lambda a, b: tuple(a[b[i]] for i in range(5))
cent = max(sum(mul(a, b) == mul(b, a) for b in S5p) for a in S5p if a != tuple(range(5)))
print('largest centralizer of a nonidentity element of S5:', cent); assert cent == 12
# --- admissible sigma: d_x + d_y = C[sx][sy] - C[x][y] (x != y) solvable over F3
adm = [s for s in S5p if any(all((d[x] + d[y] - C[s[x]][s[y]] + C[x][y]) % 3 == 0 for x, y in combinations(range(5), 2))
                              for d in product(range(3), repeat=5))]
sign = lambda s: (-1) ** sum(s[a] > s[b] for a, b in combinations(range(5), 2))
print(f'admissible index permutations sigma: {len(adm)}, a subgroup: {all(mul(a, b) in adm for a in adm for b in adm)}, '
      f'equal to the alternating group A5: {sorted(adm) == sorted(s for s in S5p if sign(s) == 1)}')
assert len(adm) == 60 and all(mul(a, b) in adm for a in adm for b in adm)
# --- sign matrix 2I - J: row/column sign changes taking it to a row/column permutation of itself
S = 2 * np.eye(5, dtype=int) - 1
perm_mats = [np.eye(5, dtype=int)[list(p)] for p in S5p]
rowsets = {tuple(sorted(map(tuple, (P @ S).T.tolist()))) for P in perm_mats}
good = []
for d1 in product((1, -1), repeat=5):
    for d2 in product((1, -1), repeat=5):
        T = np.diag(d1) @ S @ np.diag(d2)
        if any(tuple(sorted(map(tuple, (P @ T).T.tolist()))) in rowsets for P in perm_mats[:1]) or \
           any(sorted(map(tuple, (P @ T).T.tolist())) == sorted(map(tuple, S.T.tolist())) for P in perm_mats):
            good.append((d1, d2))
print('sign changes (D1, D2) with D1 (2I-J) D2 a row/column permutation of 2I-J:', good)
assert sorted(good) == sorted([((1,) * 5, (1,) * 5), ((-1,) * 5, (-1,) * 5)])
# --- maps of a cell F3^2 preserving the four parallel classes with prescribed direction permutation
cells = list(product(range(3), repeat=2))
classes = [[frozenset(c for c in cells if (a * c[0] + b * c[1]) % 3 == t) for t in range(3)] for a, b in FORMS]
part = [frozenset(cl) for cl in classes]
cnt_id = 0; cnt_all = 0
for g in permutations(range(9)):
    img = lambda X: frozenset(cells[g[cells.index(c)]] for c in X)
    newp = [frozenset(img(X) for X in P) for P in part]
    if all(P in part for P in newp):
        cnt_all += 1
        cnt_id += all(newp[d] == part[d] for d in range(4))
print('cell maps preserving the parallel classes:', cnt_all, '; inducing the identity on directions:', cnt_id)
assert cnt_all == 432 and cnt_id == 18
# --- the bounds
orig = Fraction(6 ** 260, 5616 * 120 * 18 ** 65)
assert orig == Fraction(72 ** 65, 5616 * 120)
print(f'original family: 6^260/(5616*120*18^65) = 2^{log2(72 ** 65) - log2(5616 * 120):.3f}')
assert orig > 2 ** 381
eps = Fraction(1, 15 ** 13) + Fraction(119, 10 ** 27) + Fraction(117, 120 ** 2) + Fraction(5616, 120 ** 6)
print(f'flag family: discarded fraction <= {float(eps):.6f}')
assert eps < Fraction(9, 1000)
assert Fraction(45 ** 13) * Fraction(75, 15 ** 4) ** 13 == Fraction(1, 15 ** 13)
flag = Fraction(991, 1000) * Fraction(120 ** 52 * 6 ** 260, 60 ** 13 * 5616 * 120 ** 13 * 18 ** 65)
assert flag == Fraction(991, 1000) * Fraction(2 ** 13 * 120 ** 26 * 72 ** 65, 5616)
print(f'flag family: 0.991*120^52*6^260/(60^13*5616*120^13*18^65) = 2^{log2(flag.numerator) - log2(flag.denominator):.3f}')
assert flag > 2 ** 581
