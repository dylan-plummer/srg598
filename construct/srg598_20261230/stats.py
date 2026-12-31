"""Separate checks of each stored graph6 file. Requires NetworkX, NumPy."""
from pathlib import Path
from collections import Counter
import numpy as np
import networkx as nx

for path in sorted(Path(__file__).resolve().parent.glob('*.g6')):
    G = nx.read_graph6(path)
    print(path.name, len(G), G.number_of_edges(), flush=True)
    assert len(G) == 598 and G.number_of_edges() == 57408
    A = nx.to_numpy_array(G, dtype=np.int64)
    assert np.array_equal(A, A.T) and not np.any(A.diagonal()) and np.all(A.sum(0) == 192)
    assert np.array_equal(A@A + 8*A, 128*np.eye(598, dtype=int) + 64)
    B = 1 - A - np.eye(598, dtype=int)
    assert np.all(B.sum(0) == 405) and np.array_equal(B@B, 135*np.eye(598, dtype=int) + 6*B + 270)
    print('Matrix identities passed for graph and complement.', flush=True)
    # Count exterior transversals by choosing one vertex from each group.
    groups = [set(range(13+45*i, 58+45*i)) for i in range(13)]
    neigh = list(map(set, (G[i] for i in G)))
    def visit(L, P):
        if not L:
            yield P
            return
        t = min(range(len(L)), key=lambda i: len(L[i]))
        for i in sorted(L[t]):
            yield from visit([r & neigh[i] for k, r in enumerate(L) if k != t], P + [i])
    H = list(visit(groups, []))
    assert all(len({(x-13)%45//9 for x in row}) == 1 for row in H)
    print('Exterior transversals', len(H), 'by cell', sorted(Counter((x[0]-13)%45//9 for x in H).items()))
    print('Total 13-cliques using the classification', 1+65+13*75+len(H))
