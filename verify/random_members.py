"""Sanity check of the probabilistic statements in the flag note (not used in any proof): random members of the flag
family are strongly regular, have no core-free 13-clique, and have trivial automorphism group (bliss);
random members of the original family for comparison."""
import sys
import numpy as np, igraph as ig
from collections import Counter
from common import *
n = int(sys.argv[1]) if len(sys.argv) > 1 else 10
rng = np.random.default_rng(31122026)
for flags in (True, False):
    stats = Counter()
    for t in range(n):
        A = build(*random_member(rng, flags))
        assert is_srg(A)
        G = ig.Graph.Adjacency((A > 0).tolist(), mode='undirected')
        Q = G.cliques(13, 13)
        tr = sum(1 for q in Q if min(q) >= 13)
        stats[(len(Q), tr, G.count_automorphisms(sh='fl'))] += 1
    fam = 'flag' if flags else 'original'
    print(f'{n} random {fam} members: (13-cliques, core-free 13-cliques, |Aut|) -> {dict(sorted(stats.items()))}', flush=True)
