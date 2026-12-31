"""Section 5 and Table 1: recover the equal-index matchings between the cells of two groups from the graph alone (sign matrix
D1 (2I-J) D2, unique up to a global sign), compose them around the 286 triples of groups, and compare with the
holonomy computed directly from the flag bijections used to build the examples (build.py inputs).
Original-family members have all 286 holonomies trivial; any graph isomorphic to one of them would too."""
import hashlib
from itertools import combinations, product, permutations
from collections import Counter
import numpy as np
from common import *
S2 = 2 * np.eye(5, dtype=int) - 1
def cyc(perm):
    seen, out = set(), []
    for i in range(5):
        if i in seen: continue
        k, j = 0, i
        while j not in seen: seen.add(j); j = perm[j]; k += 1
        out.append(k)
    return ''.join(map(str, sorted(out)))
def matchings(A):
    cells = {(i, x): list(range(vid(i, x, 0, 0), vid(i, x, 0, 0) + 9)) for i in range(13) for x in range(5)}
    M = {}
    for i, j in combinations(range(13), 2):
        S = np.zeros((5, 5), dtype=int)
        for x, y in product(range(5), repeat=2):
            B = A[np.ix_(cells[i, x], cells[j, y])]
            rows = sorted({tuple(r) for r in B.tolist()}, key=lambda r: r.index(1))     # classes ordered by first neighbor
            cols = sorted({tuple(c) for c in B.T.tolist()}, key=lambda c: c.index(1))
            # row class (ordered by smallest member) -> column class
            rclass = sorted({frozenset(np.flatnonzero((B == np.array(r)).all(1)).tolist()) for r in rows}, key=min)
            cclass = sorted({frozenset(np.flatnonzero((B.T == np.array(c)).all(1)).tolist()) for c in cols}, key=min)
            perm = [next(t for t, cc in enumerate(cclass) if B[min(rc), min(cc)]) for rc in rclass]
            assert len(rclass) == len(cclass) == 3 and sorted(perm) == [0, 1, 2]
            S[x, y] = 1 if sum(perm[a] > perm[b] for a, b in combinations(range(3), 2)) % 2 == 0 else -1
        sols = []
        for d1 in product((1, -1), repeat=5):
            for d2 in product((1, -1), repeat=5):
                T = np.diag(d1) @ S @ np.diag(d2)
                if (T == 1).sum() == 5 and ((T == 1).sum(0) == 1).all() and ((T == 1).sum(1) == 1).all():
                    sols.append(T)
        # (D1, D2) and (-D1, -D2) give the same matrix; the count lemma (count.py) says there is nothing else
        assert len(sols) == 2 and (sols[0] == sols[1]).all()
        T = sols[0]
        m = tuple(int(np.flatnonzero(T[x] == 1)[0]) for x in range(5))
        M[i, j] = m; M[j, i] = tuple(m.index(y) for y in range(5))
    return M
def holonomy_hist(M):
    comp = lambda a, b: tuple(b[a[x]] for x in range(5))         # first a then b
    return Counter(cyc(comp(comp(M[i, j], M[j, k]), M[k, i])) for i, j, k in combinations(range(13), 3))
def pick(seed, i, bound): return int(hashlib.sha256(f'598/{seed}/{i}'.encode()).hexdigest(), 16) % bound
if __name__ == '__main__':
    results = open(FLAG + 'results.txt').read()
    for name, path in GRAPHS:
        seed = int(name[4]) if name.startswith('flag') else None
        H = holonomy_hist(matchings(read_graph6(path)))
        line = f'{name}: from the graph {sorted(H.items())}'
        if seed:
            beta = [[tuple(S5[pick(seed, 4 * p + r, 120)]) for r in range(4)] for p in range(13)]
            Md = {}
            for i, j in combinations(range(13), 2):
                p = (set(LINES[i]) & set(LINES[j])).pop(); bi = beta[p][PENCIL[p].index(i)]; bj = beta[p][PENCIL[p].index(j)]
                Md[i, j] = tuple(bj.index(bi[x]) for x in range(5)); Md[j, i] = tuple(bi.index(bj[y]) for y in range(5))
            Hd = holonomy_hist(Md)
            line += f'; from the flag bijections: same {Hd == H}; in results.txt: {str(sorted(H.items())) in results}'
            assert Hd == H and H['11111'] < 286 and str(sorted(H.items())) in results
        else:
            assert H == Counter({'11111': 286})
        print(line)
