"""Proposition 4.2 and Table 1 of the note: 13-cliques (= Delsarte cliques, 1 - k/s = 13) by igraph, classified by the number of core
points; per-vertex counts (core 96; exterior <= 56, <= 53 without transversals); edges covered by 13-cliques
(a pg(12,15,4) point graph needs every edge in exactly one); automorphism group orders and canonical forms (bliss)."""
import sys, time
import numpy as np, igraph as ig
from collections import Counter
from common import *
canon = {}
for name, path in GRAPHS:
    A = read_graph6(path)
    G = ig.Graph.Adjacency((A > 0).tolist(), mode='undirected')
    t = time.time()
    Q = G.cliques(13, 13)
    assert G.clique_number() == 13
    by_core = Counter(sum(1 for v in q if v < 13) for q in Q)
    per = Counter(v for q in Q for v in q)
    core = [per[v] for v in range(13)]; ext = [per[v] for v in range(13, N)]
    trans = [q for q in Q if all(v >= 13 for v in q)]
    groups_ok = all(len({(v - 13) // 45 for v in q}) == 13 for q in trans)
    idx = Counter(len({((v - 13) % 45) // 9 for v in q}) for q in trans)
    E = Counter()
    for q in Q:
        for a in q:
            for b in q:
                if a < b: E[a, b] += 1
    edges = int(A.sum()) // 2
    cover = Counter(E[e] for e in E); cover[0] = edges - len(E)
    aut = G.count_automorphisms(sh='fl')
    perm = G.canonical_permutation(sh='fl')
    canon[name] = G.permute_vertices(perm).get_edgelist()
    print(f'{name}: {len(Q)} 13-cliques ({time.time() - t:.0f} s); by number of core points {dict(sorted(by_core.items()))}; '
          f'core vertices in {sorted(set(core))}; exterior max {max(ext)}; transversals {len(trans)} (all meet 13 groups: {groups_ok}, '
          f'distinct cell indices per transversal {dict(idx)}); edges by number of 13-cliques {dict(sorted(cover.items()))}; |Aut| = {aut}')
names = list(canon)
print('pairwise non-isomorphic (bliss canonical forms):', all(sorted(canon[a]) != sorted(canon[b]) for i, a in enumerate(names) for b in names[i + 1:]))
