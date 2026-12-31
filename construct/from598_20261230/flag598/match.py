"""Invariant from graph6 alone. The supplied graphs list the core first."""
from pathlib import Path
from itertools import combinations,permutations
from collections import Counter
import networkx as nx
import numpy as np
here=Path(__file__).resolve().parent
def mult(a,b):return tuple(a[j] for j in b)
def cyc(a):
    cycles=[]
    S=set(range(5))
    while S:
        i=S.pop()
        k=1
        i=a[i]
        while i in S:
            S.remove(i)
            k+=1
            i=a[i]
        cycles.append(k)
    return ''.join(map(str,sorted(cycles)))
def analyze(path):
    G=nx.read_graph6(path)
    assert len(G)==598
    A=nx.to_numpy_array(G,dtype=np.int64)
    assert (A@A+8*A==64+128*np.eye(598)).all()
    assert (A.sum(axis=1)==192).all()
    groups={}
    for i in range(13,598):
        groups.setdefault(tuple(np.flatnonzero(A[i,:13])),[]).append(i)
    assert len(groups)==13
    cells=[sorted((sorted(c) for c in nx.connected_components(G.subgraph(group)))) for group in groups.values()]
    assert all(len(L)==5 and all(len(c)==9 for c in L) for L in cells)
    P={}
    for i,j in combinations(range(13),2):
        S=np.empty((5,5),dtype=int)
        for x,u in enumerate(cells[i]):
            for y,v in enumerate(cells[j]):
                B=A[np.ix_(u,v)]
                # ordering a partition by its first representative
                f=sorted(np.unique(B,axis=0,return_index=True)[1])
                g=sorted(np.unique(B,axis=1,return_index=True)[1])
                assert len(f)==len(g)==3
                S[x,y]=round(np.linalg.det(B[np.ix_(f,g)]))
        R=S@S.T
        T=S.T@S
        D=S*np.sign(R[:,0,None])*np.sign(T[None,0,:])
        if D.sum()>0:D=-D
        assert sorted(D.sum(0))==sorted(D.sum(1))==[-3]*5
        P[i,j]=tuple(D.argmax(1))
        P[j,i]=tuple(D.argmax(0))
    hol=lambda i,j,k:mult(P[k,i],mult(P[j,k],P[i,j]))
    H=Counter(cyc(hol(*t)) for t in combinations(range(13),3))
    print(path.name,sorted(H.items()))
    # Any induced permutation of groups preserves the triangle histograms.
    colors=[tuple(sorted(Counter(cyc(hol(i,j,k)) for j,k in combinations(set(range(13))-{i},2)).items())) for i in range(13)]
    generators=set(hol(0,j,k) for j,k in combinations(range(1,13),2))
    centralizer=sum(all(mult(x,g)==mult(g,x) for g in generators) for x in permutations(range(5)))
    print('group colors',len(set(colors)),'centralizer',centralizer)
    if path.stem.startswith('flag'):
        assert H['11111']<286
    return sorted(H.items())
if __name__=='__main__':
    H=[analyze(p) for p in sorted(here.glob('*.g6'))]
    assert len(set(map(tuple,H)))==len(H)
    analyze(here.parents[1]/'srg598_20261230'/'twist598.g6')
