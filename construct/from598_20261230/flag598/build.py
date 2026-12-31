"""Independent incidence orders for the 598 graph."""
from itertools import combinations, permutations, product
from pathlib import Path
from hashlib import sha256
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'srg598_20261230'))
from construct import points, lines, pencils, forms, vertex, F,C,T,graph6
from verify import check_file

def pick(seed,i,bound):
    return int(sha256(f'598/{seed}/{i}'.encode()).hexdigest(),16)%bound

def build(seed):
    A=[set() for i in range(598)]
    def join(a,b):
        assert a!=b and b not in A[a]
        A[a].add(b)
        A[b].add(a)
    for a,b in combinations(range(13),2):
        join(a,b)
    for i,I in enumerate(lines):
        for x in range(5):
            cell=list(range(vertex(i,x,0,0),vertex(i,x,0,0)+9))
            for a,b in combinations(cell,2):join(a,b)
            for a,b in product(cell,I):join(a,b)
    for p,L in enumerate(pencils):
        tokens={}
        for r,i in enumerate(L):
            a,b=forms[lines[i].index(p)]
            order=list(permutations(range(5)))[pick(seed,4*p+r,120)]
            for x,y in enumerate(order):
                g=T[pick(seed,52+20*p+5*r+x,6)]
                for u,v in product(range(3),repeat=2):
                    tokens.setdefault((r,y,g[(a*u+b*v)%3]),[]).append(vertex(i,x,u,v))
        for r,s in combinations(range(4),2):
            for x,y,h in product(range(5),range(5),range(3)):
                k=h if x==y else (F[r][s]+C[x][y]-h)%3
                for u,v in product(tokens[r,x,h],tokens[s,y,k]):join(u,v)
    path=HERE/f'flag{seed}.g6'
    path.write_bytes(graph6(A))
    print(path.name,sha256(path.read_bytes()).hexdigest())
    check_file(path)

if __name__=='__main__':
    for seed in (1,2,3):build(seed)
