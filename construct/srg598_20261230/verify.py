#!/usr/bin/env python3
"""Standalone graph6 and local identity checks. Python >= 3.10, no imports from the builder."""
from itertools import combinations, product
from collections import Counter
from pathlib import Path


def check(ok):
    if not ok:
        raise ValueError("verification failed")


def check_file(file):
    s = file.read_bytes().strip()
    check(s[:1] == b'~' and all(63 <= x <= 126 for x in s))
    n = sum((s[j+1]-63) << (12-6*j) for j in range(3))
    check(n == 598)
    check(len(s) == 4 + (n*(n-1)//2+5)//6)
    words = [0]*n
    k = 0
    for j in range(n):
        for i in range(j):
            if (s[4+k//6]-63) & (32 >> (k%6)):
                words[i] |= 1 << j
                words[j] |= 1 << i
            k += 1
    check(not ((s[-1]-63) & ((1 << (-k % 6))-1)))
    check(all(x.bit_count() == 192 for x in words))
    c = Counter(((words[i] >> j) & 1, (words[i] & words[j]).bit_count())
                for i,j in combinations(range(n), 2))
    check(c == {(1,56):57408, (0,64):121095})
    print(file.name, '598 vertices, degree 192, (adjacent, common neighbors) counts', dict(c))

    def cliques(candidates, target):
        if target == 1:
            return candidates.bit_count()
        total = 0
        while candidates.bit_count() >= target:
            vertex = candidates & -candidates
            candidates ^= vertex
            total += cliques(candidates & words[vertex.bit_length()-1], target-1)
        return total

    # Direct clique count splitting at the lowest labelled vertex.
    total = sum(cliques(row & (-2 << i), 12) for i,row in enumerate(words))
    print('13-cliques by direct enumeration',total)
    check(1041 <= total <= 1176)


def check_local():
    # Encode four points by the Klein group. Its three nonzero differences give
    # a one-factorization independently of the numerical matrix implementation.
    def good(token):
        for i,j in combinations(range(4),2):
            x,h = token[i]
            y,k = token[j]
            if x == y:
                if h != k:
                    return False
            else:
                z = ((x-1) ^ (y-1)) - 1 if x and y else 0
                if (h+k - ((i ^ j)-1) - z) % 3:
                    return False
        return True
    tokens = list(product(range(5), range(3)))
    H = [t for t in product(tokens, repeat=4) if good(t)]
    check(Counter(len({v[0] for v in t}) for t in H) == {1:15,4:60})
    for i in range(4):
        check(Counter(t[i] for t in H) == {v:5 for v in tokens})
    print('Local four-cliques', len(H), 'with 5 through each token')


if __name__ == '__main__':
    check_local()
    for name in ('srg598.g6','twist598.g6'):
        check_file(Path(__file__).with_name(name))
