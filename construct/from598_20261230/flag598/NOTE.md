# Independent cell orders in the 598 construction

**Claim.** More than 2^581 pairwise nonisomorphic asymmetric srg(598,192,56,64) arise outside the entire original family. None is the point graph of a pg(12,15,4).

Keep all conventions and the proof of Sections 1–3 of [the original note](../../srg598_20261230/proof.pdf). At each of the 52 flags (i,p) choose an independent bijection from the five cells of group i to the five local indices at p. In the rule for a link at p use these new indices. The matrix W at p has only undergone a permutation of its coordinates. Different points use orthogonal contrasts, so every choice works.

## Cliques

The old count of 1 + 65 + 13·75 = 1041 cliques of size 13 meeting the core is unchanged. Any further one has to be a transversal of the 13 groups by the two-vertex argument of Section 4. Take independent uniform random flag bijections and ternary permutations. A specified transversal chooses one of 45 vertices per group. At each point the four tokens (index, symbol) are independent and uniform among 15, and 75 choices give all six edges. Different points use independent variables even at a common cell. The expected number of transversals is

    45^13 (75/15^4)^13 = 15^(−13).

Discard every choice giving even one. The core is intrinsic by the 96 versus at most 53 clique counts in Sections 4–5. The groups and cells follow. No such graph is geometric. For example, the 15 neighbors of a vertex in a second group would have to be covered by geometry lines through the vertex and the same core point. That pair is on a unique geometry line and each line has size 13.

## The five local indices can be recovered

For a pair of groups the sign matrix of the matches of the ternary partitions is 2I−J up to row and column permutations and sign switches. Its row and column Gram matrices recover the switches up to global signs, and the sum fixes the last sign, as in Section 6. This recovers the bijection between the two sets of cells. At p these bijections identify the five cells at each of four lines with a common five-set. Thus the graph determines the flag bijections up to one common permutation at each p.

In fact a graph has at most 60^13 descriptions on fixed labels. At p suppose two descriptions of the same graph have local index permutation σ. Equality links force the symbol change in all four groups at index x to be the same bijection e_x a + d_x. The reflection links force a common slope, and varying the colour in F forces it to be 1. Hence

    d_x + d_y = C[σx,σy] − C[x,y]    (x ≠ y).

For fixed σ there is at most one solution (solve on a triangle). Admissible σ form a subgroup, by addition and permutation of the d's. It is proper, since a transposition of two old indices fixes one opposite pair sum of the old four and interchanges the other two. The equations would translate all three sums by the same constant, impossible. Thus there are at most 60 possibilities at p. This argument also shows that an automorphism fixing the core, groups and cells pointwise on their index sets fixes every vertex, by taking σ to be the identity.

## Asymmetry

The intrinsic matching system consists of a five-set over each of 26 vertices of the point-line incidence graph and a bijection at each edge. An automorphism of the SRG induces a symmetry of this system over a collineation, faithfully by the preceding paragraph. The following bounds concern the random system even before discarding transversals.

* Over the identity, propagate a relabeling along a spanning tree. The 52−25 = 27 remaining independent uniform permutations have to commute with the initial one. Every nonidentity element of S5 has centralizer size at most 12, so the chance of a nonidentity symmetry over the identity is at most 119·10^(−27).
* Otherwise, if the kernel is trivial, take a symmetry of prime order p projecting to that order. A nonidentity collineation fixes at most five points and five lines by the eigenspaces of a nonscalar three-dimensional matrix over F3. At most 12 flags are fixed, since 13 incidences between five points and five lines would repeat a point pair (the sum of the five binomial coefficients is at least 11).
* There are at most 10 + 16/p vertex orbits. There are at most 120 choices of maps over each fixed vertex and 120^(p−1) over a p-cycle because the product is identity. Thus with f fixed vertices there are at most 120^(26−(26−f)/p) lifts. Once a lift is given, each edge orbit is determined by its first bijection, so the probability is at most 120^(−40(1−1/p)) for that lift. For p=2 this costs at most 120^(−2) per collineation. There are only 117 projective involutions, each specified by its fixed line and a center off it. Indeed a matrix squaring to −I in odd dimension over F3 is impossible by determinants, so the lift squares to I and has the two distinct eigenspaces. For p≥3 the cost is at most 120^(−(14−24/p)) ≤ 120^(−6) per collineation.

The total fraction discarded is at most

    15^(−13) + 119·10^(−27) + 117/120² + 5616/120^6 < 0.009.

The original globally indexed family always has nonidentity symmetries of the *matching system* over the identity, whether or not the SRG has them. An isomorphism with any retained graph would force the original graph to have exactly 1041 cliques and hence an intrinsic core as well. This proves disjointness.

Finally each isomorphism between retained graphs has at most 5616 choices on the core, 120^13 choices on the cells, and 18^65 choices within cells by the final paragraph of Section 6. Consequently the number of classes is at least

    0.991 · 120^52 · 6^260 / (60^13 · 5616 · 120^13 · 18^65)
       = 0.991 · 2^13 · 120^26 · 72^65 / 5616 > 2^581.

## Reproduction

Run `python build.py` then `python match.py`. The first uses the earlier independent graph6 verifier for every pair and the clique count. The second checks the matrix identity and reads the matching system from graph6 given the first 13 vertices as the core. It computes the cycle type of the bijection obtained around each triangle of groups. The three examples have respectively 54, 53 and 57 identity products out of 286, proving inequivalence to each other and the original family. In each example the triangle histograms distinguish all 13 groups. The centralizer at the first group has size one, so all three graphs are asymmetric. See [results.txt](results.txt).
