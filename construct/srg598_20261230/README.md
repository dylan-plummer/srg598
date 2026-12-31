# Strongly regular graphs on 598 vertices

The [construction and proof](proof.pdf) give more than 2^381 isomorphism classes of srg(598,192,56,64). [Brouwer's 551–600 page](https://aeb.win.tue.nl/graphs/srg/srgtab551-600.html) lists this row with a question mark. The complements have parameters (598,405,276,270). None of these degree-192 examples is the point graph of a partial geometry pg(12,15,4). The existence of that geometry is a separate question.

| graph6 | 13-cliques | exterior transversals | automorphism group |
|---|---:|---:|---|
| [srg598.g6](srg598.g6) | 1,046 | 5 | Klein four |
| [twist598.g6](twist598.g6) | 1,041 | 0 | trivial |

## How to verify

Run from this directory. The first command checks the supplied graph6 files without using the constructor or any third-party package. Python 3.10 or later suffices.

    python verify.py
    python construct.py
    python verify.py
    python autom.py
    python stats.py

* [verify.py](verify.py) reads graph6 bits directly, checks all degrees and unordered pairs via integer bit sets and counts all 13-cliques by increasing vertex order. It also enumerates the local four-cliques. See [verify.out](verify.out).
* [construct.py](construct.py) rewrites the graph6 files and label lists, checking neighborhood intersections as sets. See [construct.out](construct.out).
* [autom.py](autom.py) checks the automorphisms of the constructed examples. See [autom.out](autom.out). The order-four group fixes the core and acts by the three double transpositions on the four old indices of the colouring, together with the identity.
* [stats.py](stats.py) separately parses graph6 with NetworkX, checks the matrix identities of both graphs and their complements in 64-bit integer arithmetic using NumPy, then enumerates transversals by groups. See [stats.out](stats.out). Run these checks with assertions enabled.
* The proof can be built with two runs of `pdflatex proof.tex`. The arithmetic and counting argument in it use no search results.

## Coordinates

Read [proof.tex](proof.tex) or [proof.pdf](proof.pdf) for the definitions. Points and line normals are nonzero triples over the field of three elements, normalized with first nonzero entry one and sorted lexicographically. Point indices are 0 through 12. Exterior indices are 13 + 45i + 9x + 3u + v, with line index i, cell x and coordinates (u,v), all zero-based. The line orders and pencil orders are inherited from the same list of triples. The 260 digits in each txt file are permutation indices in lexicographic order on the permutations of (0,1,2). The digit for core point p, pencil position r, cell x is at offset 20p + 5r + x.

## Automorphism calculation

The intrinsic core and equal-cell matching in Section 6 restrict an automorphism to a projective transformation and one permutation of the five indices. The 5,616 projective matrices modulo scalar attain the frame upper bound. For each core point let τ be the corresponding reordering of its four lines. The induced map of symbols at a cell index x is independent of the line by equality links and must have the form a ↦ e a + d_x with a common slope. For the index permutation σ it satisfies

    d_x + d_y = F[τr,τs] − e F[r,s] + C[σx,σy] − e C[x,y].

The slope is determined by subtracting two equations of different F colour. The remaining five translations are determined by sums on the edges of a triangle and two more edges. The script checks all equations and all choices of the projective map and σ. The four resulting symbol coordinates at each vertex determine its image uniquely if it exists. Every accepted map is checked on the entire adjacency relation.
