# Strongly regular graphs with parameters (598,192,56,64) from the projective plane of order three

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25840582.svg)](https://doi.org/10.5281/zenodo.25840582)

Graphs, code and a preprint ([`note/srg598.pdf`](note/srg598.pdf)) by Dylan Plummer. Version 1.0, 31 December 2026, archived at [doi:10.5281/zenodo.25840582](https://doi.org/10.5281/zenodo.25840582).

## Results
- **Strongly regular graphs with parameters (598,192,56,64).**
  - There are more than 2^581 pairwise non-isomorphic such graphs with trivial automorphism group.
  - There are more than 2^381 further ones in the global family (see below).
  - Both this parameter set and its complement (598,405,276,270) are listed as open in Brouwer's table.
- **Not a partial geometry.** These are also the parameters of the point graph of a partial geometry pg(12,15,4), but no member in which some vertex outside the core lies in at most three 13-cliques disjoint from the core is such a point graph. This covers the global family, every member with fewer than 180 such cliques, both families counted above and all five distributed graphs.
- **The construction.** There are 598 vertices:
  - the 13 points of PG(2,3), the *core*, which form a clique;
  - five 9-cliques (*cells*), each a copy of F3^2, at each of the 13 lines. Every vertex of a cell is joined to the four points of its line.
- **How cells are joined.** Each pair of lines meets in a point p. Every vertex of a cell has a *token* at each point p of its line: a local index of its cell in {0,...,4} and a ternary symbol, obtained from one of the forms u, v, u+v, u-v and a permutation of F3. Two vertices in different groups meeting at p are adjacent when one of these holds:
  - their indices are equal and their symbols are equal;
  - their indices x ≠ y differ and the symbols satisfy a + b = F_rs + C_xy. Here F is a one-factorization of K4 on the positions of the two lines at p, and C extends it to K5 on the indices.
- **The two families.**
  - **Global family:** each cell carries the same index at all four of its points.
  - **Flag family:** each flag (point, line) chooses its own bijection from the cells to the indices.
- **Why every choice works.** The proof is a 40-dimensional eigenspace computation at each core point, based on W^2 = 15I - 2W.
- **Related constructions.** The mechanism (copies of an affine design joined along parallel classes) is that of the prolific constructions of Wallis (1971), Fon-Der-Flaass (2002) and Muzychuk (2007). In the global family the equality links between the 13 cells of one index form an srg(117,36,15,9) of Wallis–Fon-Der-Flaass type. The reflection links and the core fall outside those constructions.

## Layout
- **`note/`:** the preprint, written from the two construction packages and the audit (LaTeX source and PDF).
- **`construct/srg598_20261230/`:** the original construction package, unchanged, with its own checksums:
  - the global family and its proof (`proof.pdf`);
  - the examples `srg598.g6` and `twist598.g6`;
  - a standard-library builder and verifier.
- **`construct/from598_20261230/flag598/`:** the flag extension, unchanged:
  - the note `NOTE.md`;
  - the builder `build.py`, which imports the original package via the relative path;
  - the graph-invariant script `match.py` and the three examples.
- **`graphs/`:** the five examples in graph6 format:
  - `orig0` = `srg598.g6`, the global family with identity labels;
  - `orig1` = `twist598.g6`, the global family with the labels in `twist598.txt`;
  - `flag1`, `flag2`, `flag3` from `build.py`.
- **`verify/`:** independent checks written from the text of the note, not from the builders. `common.py` builds the construction.
  - `rebuild.py`: Theorem 1.1(a). The five graphs are rebuilt byte-for-byte, and 20 random members of each family are strongly regular.
  - `spectral.py`: Lemma 3.1, the invariant spaces E_p with A = -I + 3W in random members, and the spectra of the five graphs.
  - `count.py`: Lemma 4.1, the sign-matrix step and Lemma 5.1 (the admissible index permutations form A5), the collineation and S5 facts and the 18 maps per cell used in Theorem 1.1(b),(c), and both bounds in exact arithmetic.
  - `cliques.py`: Proposition 4.2 and Table 1, with 13-cliques by igraph and automorphism groups and canonical forms by bliss.
  - `geometric.py`: the premise of the proof of Theorem 1.1(d) in all five graphs.
  - `holonomy.py`: the equal-index matchings are recovered from the graphs (Section 5), and their triangle holonomies (Table 1) are compared with the flag bijections and with `results.txt`.
  - `random_members.py`: 12 random members of each family have no transversals and trivial automorphism group. This is a sanity check, not used in any proof.
- **`verify_all.sh`:** runs everything in about 3 minutes on one core. `FULL=1` adds `random_members.py`.

## Coordinates
- **Points and lines.** The points of PG(2,3) and the line normals are the nonzero triples over F3 whose first nonzero entry is 1, in lexicographic order. These give the point indices 0–12 and the line indices 0–12, with incidence by dot product 0.
- **Orders at lines and points.** The four points of a line, in increasing index order, carry the forms u, v, u+v, u-v. The positions of the four lines through a point are their increasing index order.
- **Vertex numbering.** Vertex 13 + 45i + 9c + 3u + v is the vertex (u,v) of cell c of line i.
- **Labels.** In the package `.txt` files, the digit for core point p, position r and cell c is at offset 20p + 5r + c. Each digit indexes the permutations of (0,1,2) in lexicographic order.
- **Flag examples.** The flag bijections and labels of the flag examples are derived from SHA-256 seeds as in `build.py`. `verify/rebuild.py` reproduces them from the text.

## Reproduce
```sh
PY=python3 ./verify_all.sh
```

## Credit
GPT 6.3 Astra (OpenAI) found the construction, the flag extension and their proofs. Claude Opus 5.5 (Anthropic) produced the independent audit, the verification scripts and a first draft of the note. The author has verified every proof and every computational claim.

## License
CC BY 4.0 (see `LICENSE-CC-BY-4.0.txt`).
