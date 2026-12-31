"""Enumerate isomorphisms using the intrinsic core and the local links in the note."""
from construct import *


def collineations():
    # Read a projective map by its action on the points, then on the lines.
    def normalize(v):
        k = next(a for a in v if a)
        return tuple((x*k) % 3 for x in v)
    S = set()
    for a,b,c in permutations(points,3):
        if any(all(k in L for k in (points.index(a),points.index(b),points.index(c)))
               for L in lines):
            continue
        for s,t in product([1,2],repeat=2):
            g = tuple(points.index(normalize(tuple((x*p+s*y*q+t*z*r)%3
                                   for p,q,r in zip(a,b,c)))) for x,y,z in points)
            assert g not in S
            S.add(g)
            h = [lines.index(sorted(g[p] for p in L)) for L in lines]
            perms = [tuple(pencils[g[p]].index(h[i]) for i in pencils[p]) for p in range(13)]
            yield g,h,perms
    assert len(S) == 5616


def lift(tau, sigma):
    # The maps on the 15 tokens must have shape (x,h) -> (sigma(x),a*h+d[x]).
    a = (F[tau[0]][tau[2]] - F[tau[0]][tau[1]]) % 3
    f = (F[tau[0]][tau[1]] - a*F[0][1]) % 3
    assert all((F[tau[r]][tau[s]]-a*F[r][s])%3 == f for r,s in combinations(range(4),2))
    def val(x,y):
        return (C[sigma[x]][sigma[y]] - a*C[x][y] + f) % 3
    d0 = 2*(val(0,1)+val(0,2)-val(1,2)) % 3
    d = [d0]+[(val(0,y)-d0)%3 for y in range(1,5)]
    if all((d[x]+d[y])%3 == val(x,y) for x,y in combinations(range(5),2)):
        return [tuple((a*j+k)%3 for j in range(3)) for k in d]


def maps_on_cells(labels):
    # List the four ternary labels of each of the nine vertices in each cell.
    A = {}
    for i, L in enumerate(lines):
        for x in range(5):
            A[i,x] = [tuple(T[labels[20*p+5*pencils[p].index(i)+x]][(a*u+b*v)%3]
                      for (a,b), p in zip(forms,L)) for u,v in product(range(3),repeat=2)]
    return A


def try_map(g,h,sigma,perms,A):
    w = list(g)
    for i,L in enumerate(lines):
        ls = [g.index(p) for p in lines[h[i]]]
        pos = [L.index(p) for p in ls]
        for x in range(5):
            D = A[h[i],sigma[x]]
            for v in A[i,x]:
                z = tuple(perms[p][x][v[k]] for p,k in zip(ls,pos))
                if z not in D:
                    return
                w.append(13+45*h[i]+9*sigma[x]+D.index(z))
    return w


if __name__ == '__main__':
    tables = {tau:{sigma:L for sigma in permutations(range(5))
                   if (L:=lift(tau,sigma))} for tau in permutations(range(4))}
    cases = [(seed, maps_on_cells(example(seed)),construct(example(seed))) for seed in (0,1)]
    orders = [0,0]
    for g,h,perms in collineations():
        choices = set.intersection(*(set(tables[tau]) for tau in perms))
        for sigma in sorted(choices):
            D = [tables[tau][sigma] for tau in perms]
            for seed,A,rows in cases:
                w = try_map(g,h,sigma,D,A)
                if w is not None:
                    assert sorted(w) == list(range(N))
                    assert all({w[j] for j in row} == rows[w[i]] for i,row in enumerate(rows))
                    orders[seed] += 1
                    print('seed',seed,'on core',g,'on five labels',sigma)
    print('Automorphism group orders',orders)
