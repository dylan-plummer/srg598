"""Section 6: the local graph at a core point and the twist.
(1) For the rule and the twisted rule, the local graph is srg(64,18,2,6), W^2 = 15I - 2W, and its 4-cliques, frame
    stabilizers and description groups are as stated (untwisted: GQ(3,5), A5; twisted: 27 local cliques, order 12).
(2) Optional, if the file of Spence's 167 srg(64,18,2,6) is given (argument or $SPENCE64): only two of them contain a
    frame, and the two framed local graphs are those of the rule and of the twisted rule.
(3) Twisted members: the examples twist1-3 are rebuilt and are strongly regular; their 13-cliques; the edges in no
    13-clique; automorphism groups; all eight distributed graphs pairwise non-isomorphic; random twisted members are srg.
(4) The bound of Theorem 6.3 in exact arithmetic."""
import sys, os, hashlib, itertools, time
T0 = time.time()
from fractions import Fraction
from math import log2
import numpy as np, igraph as ig
from common import *

# ---------- (1) local graphs: frame 0..3 (positions), token (r, x, a) -> 4 + 15r + 3x + a
def eps(t, x, y): return t if 0 in (x, y) else 1
def linked(t, r, s, x, a, y, b):
    return a == b if x == y else (a + b - eps(t, x, y) * F[r][s] - C[x][y]) % 3 == 0
def tid(r, x, a): return 4 + 15 * r + 3 * x + a
def local_graph(t):
    A = np.zeros((64, 64), dtype=np.int64)
    for a, b in combinations(range(4), 2): A[a, b] = A[b, a] = 1
    for r, x in product(range(4), range(5)):
        for a in range(3):
            A[r, tid(r, x, a)] = A[tid(r, x, a), r] = 1
            for b in range(a + 1, 3): A[tid(r, x, a), tid(r, x, b)] = A[tid(r, x, b), tid(r, x, a)] = 1
    for r, s in combinations(range(4), 2):
        for x, y, a, b in product(range(5), range(5), range(3), range(3)):
            if linked(t, r, s, x, a, y, b): A[tid(r, x, a), tid(s, y, b)] = A[tid(s, y, b), tid(r, x, a)] = 1
    return A
def srg64(A):
    I = np.eye(64, dtype=np.int64)
    return bool((A.sum(1) == 18).all() and (A @ A == 18 * I + 2 * A + 6 * (1 - I - A)).all())
def W_real(t):
    """W on sum-zero symbol functions (two real coordinates per cell): the matrix of z -> Dz + T conj(z)"""
    B = np.array([[1, -0.5, -0.5], [0, np.sqrt(3) / 2, -np.sqrt(3) / 2]]); B /= np.linalg.norm(B, axis=1, keepdims=True)
    cells = list(product(range(4), range(5)))
    W = np.zeros((40, 40))
    for i, (r, x) in enumerate(cells):
        for j, (s, y) in enumerate(cells):
            if r == s: continue
            P = np.array([[1.0 if linked(t, r, s, x, a, y, b) else 0.0 for b in range(3)] for a in range(3)])
            W[2 * i:2 * i + 2, 2 * j:2 * j + 2] = B @ P @ B.T
    return W
def colored_aut(g, col): return g.count_automorphisms(sh='fl', color=col)
def canon(A):
    """canonical form of the local graph with the frame (vertices 0..3) as a color class"""
    g = ig.Graph.Adjacency((A > 0).tolist(), mode='undirected')
    p = g.canonical_permutation(sh='fl', color=[1 if v < 4 else 0 for v in range(64)])
    return tuple(sorted(g.permute_vertices(p).get_edgelist())), tuple(sorted(i for i in range(64) if p[i] < 4))
LOC = {}
for t in (1, -1):
    A = local_graph(t)
    W = W_real(t)
    off = [q for q in combinations(range(4, 64), 4) if all(A[a, b] for a, b in combinations(q, 2))]
    kinds = {}
    for q in off:
        k = len({(v - 4) % 15 // 3 for v in q}); kinds[k] = kinds.get(k, 0) + 1
    per = {}
    for q in off:
        for v in q: per[v] = per.get(v, 0) + 1
    inq = set()
    for q in off: inq |= {frozenset(e) for e in combinations(q, 2)}
    links = [(u, v) for u, v in combinations(range(4, 64), 2) if A[u, v] and (u - 4) // 15 != (v - 4) // 15]
    free = [(u, v) for u, v in links if frozenset((u, v)) not in inq]
    free0 = all(((u - 4) % 15 // 3 == 0) != ((v - 4) % 15 // 3 == 0) or
                ((u - 4) % 15 // 3 != (v - 4) % 15 // 3 and 0 not in ((u - 4) % 15 // 3, (v - 4) % 15 // 3)) for u, v in free)
    g = ig.Graph.Adjacency((A > 0).tolist(), mode='undirected')
    aut = g.count_automorphisms(sh='fl')
    setw = colored_aut(g, [1 if v < 4 else 0 for v in range(64)]); ptw = colored_aut(g, [v + 1 if v < 4 else 0 for v in range(64)])
    # description group: sigma in S5 with slope e and shifts d: e(eps F + C)_xy + d_x + d_y = (eps F + C)_{sigma x, sigma y}
    grp = []
    for sg in S5:
        ok = False
        for e, d in product((1, 2), product(range(3), repeat=5)):
            if all((e * (eps(t, x, y) * F[r][s] + C[x][y]) + d[x] + d[y] - eps(t, sg[x], sg[y]) * F[r][s] - C[sg[x]][sg[y]]) % 3 == 0
                   for r, s in combinations(range(4), 2) for x, y in permutations(range(5), 2)):
                ok = True; break
        if ok: grp.append(sg)
    even = all(sum(1 for i, j in combinations(range(5), 2) if sg[i] > sg[j]) % 2 == 0 for sg in grp)
    name = 'untwisted' if t == 1 else 'twisted'
    print(f'{name} rule: local graph srg(64,18,2,6) {srg64(A)}; W^2 = 15I - 2W {np.allclose(W @ W, 15 * np.eye(40) - 2 * W)}; '
          f'{len(off)} local 4-cliques off the frame (by number of distinct indices {dict(sorted(kinds.items()))}), per token '
          f'{sorted(set(per.values()))}; link edges {len(links)}, in no 4-clique {len(free)} (all of type index 0 - other, '
          f'or distinct nonzero indices: {free0}); |Aut| {aut}, frame stabilizer {setw}, pointwise {ptw}; '
          f'description group order {len(grp)} (fixes index 0: {all(sg[0] == 0 for sg in grp)}, even: {even})')
    assert srg64(A) and np.allclose(W @ W, 15 * np.eye(40) - 2 * W)
    if t == 1:
        assert len(off) == 75 and len(free) == 0 and setw == 1440 and ptw == 60 and len(grp) == 60 and even
        # every edge in exactly one 4-clique (lines: frame, 20 cells + their frame point, 75 local): GQ(3,5)
        lines = [tuple(range(4))] + [(r,) + tuple(tid(r, x, a) for a in range(3)) for r in range(4) for x in range(5)] + off
        cover = {}
        for q in lines:
            for e in combinations(q, 2): cover[frozenset(e)] = cover.get(frozenset(e), 0) + 1
        gq = len(lines) == 96 and len(cover) == int(A.sum()) // 2 and set(cover.values()) == {1}
        print('  untwisted: 96 four-cliques, every edge in exactly one -> collinearity graph of a GQ(3,5):', gq); assert gq
    else:
        assert len(off) == 27 and kinds == {1: 15, 4: 12} and len(free) == 288 and free0 and setw == 288 and ptw == 12 and len(grp) == 12
    LOC[canon(A)] = name

# ---------- (2) classification over the 167 srg(64,18,2,6), if available
path = sys.argv[1] if len(sys.argv) > 1 else os.environ.get('SPENCE64')
if path and os.path.exists(path):
    mats, cur = [], []
    for line in open(path):
        s = line.strip()
        if len(s) == 64 and set(s) <= {'0', '1'}:
            cur.append([int(ch) for ch in s])
            if len(cur) == 64: mats.append(np.array(cur, dtype=np.int64)); cur = []
    assert len(mats) == 167 and all(srg64(M) for M in mats)
    found = {}
    for gi, M in enumerate(mats):
        nb = [set(np.flatnonzero(M[v])) for v in range(64)]
        good = [v for v in range(64) if all(len(nb[u] & nb[v]) == 2 and M[tuple(sorted(nb[u] & nb[v]))] for u in nb[v])]
        frames = [q for q in combinations(good, 4) if all(M[a, b] for a, b in combinations(q, 2))]
        for q in frames:
            order = list(q) + [v for v in range(64) if v not in q]
            found.setdefault(gi, set()).add(LOC.get(canon(M[np.ix_(order, order)]), 'other'))
    print(f'167 srg(64,18,2,6): graphs containing a frame {sorted(found)}; framed local graphs are {dict((k, sorted(v)) for k, v in found.items())}')
    assert len(found) == 2 and sorted(x for v in found.values() for x in v) == ['twisted', 'untwisted']
else:
    print('(2) skipped: pass the file 64-18-2-6 from E. Spence, http://www.maths.gla.ac.uk/~es/srgraphs.php')

# ---------- (3) twisted members
def pick(seed, i, bound): return int(hashlib.sha256(f'598t/{seed}/{i}'.encode()).hexdigest(), 16) % bound
def example(k):
    if k == 1: return identity_beta(), zero_pi(), [-1] * 13
    beta = [[tuple(S5[pick(k, 4 * p + r, 120)]) for r in range(4)] for p in range(13)]
    pi = [[[S3[pick(k, 52 + 20 * p + 5 * r + x, 6)] for x in range(5)] for r in range(4)] for p in range(13)]
    tau = [-1] * 13 if k == 2 else [(-1) ** pick(k, 312 + p, 2) for p in range(13)]
    return beta, pi, tau
graphs = {name: read_graph6(path) for name, path in GRAPHS}
for k in (1, 2, 3):
    beta, pi, tau = example(k)
    A = build(beta, pi, tau)
    path = f'../graphs/srg598_192_56_64_twist{k}.g6'
    if not os.path.exists(path): open(path, 'wb').write(graph6(A))
    same = graph6(A) == open(path, 'rb').read()
    nt = sum(1 for x in tau if x == -1)
    G = ig.Graph.Adjacency((A > 0).tolist(), mode='undirected')
    Q = G.cliques(13, 13)
    from collections import Counter
    by_core = Counter(sum(1 for v in q if v < 13) for q in Q)
    per = Counter(v for q in Q for v in q)
    E = Counter()
    for q in Q:
        for a, b in combinations(sorted(q), 2): E[a, b] += 1
    edges = int(A.sum()) // 2
    aut = G.count_automorphisms(sh='fl')
    from holonomy import matchings, holonomy_hist
    hol = holonomy_hist(matchings(A))['11111']
    Md = {}
    for i, j in combinations(range(13), 2):
        p = (set(LINES[i]) & set(LINES[j])).pop(); bi = beta[p][PENCIL[p].index(i)]; bj = beta[p][PENCIL[p].index(j)]
        Md[i, j] = tuple(bj.index(bi[x]) for x in range(5)); Md[j, i] = tuple(bi.index(bj[y]) for y in range(5))
    assert holonomy_hist(Md)['11111'] == hol
    print(f'[{time.time() - T0:.0f} s] twist{k}: {nt} twisted points; trivial holonomies {hol} (from the graph = from beta); rebuilt = graphs/twist{k}.g6 {same}; srg {is_srg(A)}; 13-cliques {len(Q)} by number of core '
          f'points {dict(sorted(by_core.items()))}; core vertices in {sorted({per[v] for v in range(13)})}, exterior max '
          f'{max(per[v] for v in range(13, N))}; edges in no 13-clique {edges - len(E)} (= 2592 x {nt}: {edges - len(E) == 2592 * nt}); |Aut| {aut}')
    assert same and is_srg(A) and edges - len(E) == 2592 * nt
    graphs[f'twist{k}'] = A
cf = {}
for n, A in graphs.items():
    G = ig.Graph.Adjacency((A > 0).tolist(), mode='undirected')
    cf[n] = sorted(G.permute_vertices(G.canonical_permutation(sh='fl')).get_edgelist())
noniso = all(cf[a] != cf[b] for a, b in combinations(cf, 2))
print('all eight distributed graphs pairwise non-isomorphic (bliss canonical forms):', noniso); assert noniso
rng = np.random.default_rng(20261231)
n = 10
ok = 0
for _ in range(n):
    beta, pi = random_member(rng, True)
    tau = [int(x) for x in rng.choice([1, -1], 13)]
    ok += is_srg(build(beta, pi, tau))
print(f'random members with random flag bijections and twists: {ok}/{n} strongly regular'); assert ok == n

# ---------- (4) the bound
bound = (1 - Fraction(1, 15 ** 13)) * (6 ** 13 - 1) * Fraction(2 ** 13 * 120 ** 26 * 72 ** 65, 5616)
print(f'Theorem 6.3: (1 - 15^-13)(6^13 - 1) 2^13 120^26 72^65 / 5616 = 2^{log2(bound.numerator) - log2(bound.denominator):.2f} > 2^614:',
      bound > 2 ** 614); assert bound > 2 ** 614
