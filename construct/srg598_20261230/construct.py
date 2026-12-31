#!/usr/bin/env python3
"""Build srg(598,192,56,64) by hand formulas, using only Python 3."""
from itertools import combinations, permutations, product
from pathlib import Path
from hashlib import sha256

ROOT = Path(__file__).resolve().parent
F = ((0, 0, 1, 2),
     (0, 0, 2, 1),
     (1, 2, 0, 0),
     (2, 1, 0, 0))
C = tuple(tuple(F[x-1][y-1] if x*y else 0 for y in range(5)) for x in range(5))
T = tuple(permutations(range(3)))
points = [v for v in product(range(3), repeat=3) if next((a for a in v if a), 0) == 1]
lines = [[i for i, p in enumerate(points) if sum(x*y for x, y in zip(p, l)) % 3 == 0]
         for l in points]
pencils = [[i for i, l in enumerate(lines) if p in l] for p in range(13)]
forms = [(1, 0), (0, 1), (1, 1), (1, 2)]
N = 598


def vertex(i, x, u, v):
    return 13 + 45*i + 9*x + 3*u + v


def example(seed):
    """Reproducible inputs in flag order (point, incident line, cell)."""
    if not seed:
        return [0] * 260
    return [int.from_bytes(sha256(f'{seed}-{k}'.encode()).digest(), 'big') % 6
            for k in range(260)]


def construct(labels):
    if len(labels) != 260 or not all(t in range(6) for t in labels):
        raise ValueError('Need 260 indices in 0..5')
    rows = [set() for _ in range(N)]

    def connect(i, j):
        if i == j or j in rows[i]:
            raise ValueError('Loop or repeated edge')
        rows[i].add(j)
        rows[j].add(i)

    for p, q in combinations(range(13), 2):
        connect(p, q)
    for i, line in enumerate(lines):
        for x in range(5):
            cell = [vertex(i, x, u, v) for u, v in product(range(3), repeat=2)]
            for a, b in combinations(cell, 2):
                connect(a, b)
            for a, p in product(cell, line):
                connect(a, p)

    for p, pencil in enumerate(pencils):
        triples = {}
        for r, i in enumerate(pencil):
            a, b = forms[lines[i].index(p)]
            for x in range(5):
                perm = T[labels[20*p + 5*r + x]]
                for u, v in product(range(3), repeat=2):
                    h = perm[(a*u + b*v) % 3]
                    triples.setdefault((r, x, h), []).append(vertex(i, x, u, v))
        for r, s in combinations(range(4), 2):
            for x, y, h in product(range(5), range(5), range(3)):
                k = h if x == y else (F[r][s] + C[x][y] - h) % 3
                for a, b in product(triples[r, x, h], triples[s, y, k]):
                    connect(a, b)
    return rows


def graph6(rows):
    bits = [int(i in rows[j]) for j in range(N) for i in range(j)]
    bits += [0] * (-len(bits) % 6)
    header = [126, 63 + (N >> 12), 63 + ((N >> 6) & 63), 63 + (N & 63)]
    return bytes(header + [63 + sum(b << (5-k) for k, b in enumerate(bits[i:i+6]))
                           for i in range(0, len(bits), 6)]) + b'\n'


def export(stem, seed):
    labels = example(seed)
    rows = construct(labels)
    assert all(len(row) == 192 and i not in row for i, row in enumerate(rows))
    for i, j in combinations(range(N), 2):
        assert len(rows[i] & rows[j]) == (56 if i in rows[j] else 64)
    data = graph6(rows)
    (ROOT / (stem + '.g6')).write_bytes(data)
    (ROOT / (stem + '.txt')).write_text(''.join(map(str, labels)) + '\n')
    print(stem, sha256(data).hexdigest(), 'all pairs passed')


if __name__ == '__main__':
    export('srg598', 0)
    export('twist598', 1)
