"""Proof of Theorem 1.1(d): no example is the point graph of a pg(12,15,4).
For an exterior vertex w in group i and another group j, let p be the common core point. Count the neighbors z of w in
group j such that every 13-clique containing w and z contains p. In a pg(12,15,4) point graph each such edge wz lies
on the unique line through w and p, which has only 11 further points; so any count >= 12 rules the geometry out."""
import numpy as np, igraph as ig
from itertools import combinations
from collections import Counter
from common import *
for name, path in GRAPHS:
    A = read_graph6(path)
    Q = [frozenset(q) for q in ig.Graph.Adjacency((A > 0).tolist(), mode='undirected').cliques(13, 13)]
    through = {}
    for q in Q:
        for a, b in combinations(sorted(q), 2): through.setdefault((a, b), []).append(q)
    hist = Counter()
    for w in range(13, N):
        i = (w - 13) // 45
        for j in range(13):
            if j == i: continue
            p = (set(LINES[i]) & set(LINES[j])).pop()
            zs = [z for z in range(13 + 45 * j, 13 + 45 * j + 45) if A[w, z]]
            assert len(zs) == 15
            hist[sum(all(p in q for q in through[min(w, z), max(w, z)]) for z in zs)] += 1
    print(name, 'over all (exterior vertex, other group):', dict(sorted(hist.items())), '-> min', min(hist), '> 11:', min(hist) > 11)
    assert min(hist) > 11
