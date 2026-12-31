"""Theorem 1.1(a): (1) the supplied graphs are exactly the described construction; (2) random members of both families are srg."""
import sys, hashlib
from itertools import permutations
import numpy as np
from common import *
def sha(b): return hashlib.sha256(b).hexdigest()
# original family examples: labels digit at offset 20p + 5r + x
for stem in ('srg598', 'twist598'):
    digits = open(PKG + stem + '.txt').read().strip()
    assert len(digits) == 260
    pi = [[[S3[int(digits[20 * p + 5 * r + x])] for x in range(5)] for r in range(4)] for p in range(13)]
    A = build(identity_beta(), pi)
    name = 'orig0' if stem == 'srg598' else 'orig1'
    same = graph6(A) == open(PKG + stem + '.g6', 'rb').read() == open(dict(GRAPHS)[name], 'rb').read()
    print(f'{name}: rebuilt from the text with labels {stem}.txt; srg {is_srg(A)}; identical to {stem}.g6 and graphs/: {same}')
    assert same
# flag examples: inputs derived as in build.py (cell x of the r-th line at p -> local index order[x]; symbol perm by cell)
def pick(seed, i, bound): return int(hashlib.sha256(f'598/{seed}/{i}'.encode()).hexdigest(), 16) % bound
for seed in (1, 2, 3):
    beta = [[tuple(S5[pick(seed, 4 * p + r, 120)]) for r in range(4)] for p in range(13)]
    pi = [[[S3[pick(seed, 52 + 20 * p + 5 * r + x, 6)] for x in range(5)] for r in range(4)] for p in range(13)]
    A = build(beta, pi)
    same = graph6(A) == open(FLAG + f'flag{seed}.g6', 'rb').read() == open(dict(GRAPHS)[f'flag{seed}'], 'rb').read()
    print(f'flag{seed}: rebuilt from the text with the build.py inputs; srg {is_srg(A)}; identical to flag{seed}.g6 and graphs/: {same}')
    assert same
# random members
n = int(sys.argv[1]) if len(sys.argv) > 1 else 20
rng = np.random.default_rng(20261231)
for flags in (False, True):
    ok = sum(is_srg(build(*random_member(rng, flags))) for _ in range(n))
    print(f'random members ({"flag" if flags else "original"} family): {ok}/{n} strongly regular (598,192,56,64)')
    assert ok == n
