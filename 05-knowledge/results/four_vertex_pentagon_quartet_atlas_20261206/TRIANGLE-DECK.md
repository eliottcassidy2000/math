# The quartet deck has a seven-site inverse

This supplements the [four-vertex pentagon atlas](README.md). A card must retain the names of its four vertices, but the two black classes can share a value. Write d(Q) = 0, 1, 2 for a transitive, chiral, or strong quartet. Equivalently, d(Q) is the number of directed triangles in Q.

**Result.** Among orders at least four, five is the only order at which the named ternary quartet deck fails to determine the total Hamilton path count. At orders seven and above it determines the numbers of Hamilton paths and directed Hamilton cycles on *every named support*, and the exact structure of its ambiguity in labelled orientations. This is about named cards, not mere histograms. It does not in general determine endpoints. For instance, even a whole transitive tournament can be reversed without changing the deck, but its unique spanning path changes its start vertex.

## Seven-site recovery

Put c(A)=1 or 0 according as the triple A is cyclic or not. For a seven-set W containing A,

    12 c(A) = sum_{Q ⊂ W, |Q|=4} w(|Q ∩ A|) d(Q),
    w(0), w(1), w(2), w(3) = −3, 1, −1, 3.

Substitute d(Q)=Σ_{B⊂Q, |B|=3}c(B). For a fixed B with j=|A∩B|, the coefficient is (3−j)w(j+1)+(1+j)w(j), omitting the first term at j=3. These four coefficients are 0,0,0,12. This is a concrete rational inverse of the inclusion matrix; compare the general inclusion methods of [Ben Amira–Dammak–Si Kaddour](https://arxiv.org/abs/1302.4249). Starting at seven sites every named triple can be decoded, including triples inside the exceptional five-site window, using the cards that overlap it.

By the inversion theorem of [Boussaïri–Ille–Lopez–Thomassé](https://perso.ens-lyon.fr/stephan.thomasse/liste/bilt.pdf), two finite tournaments with the same cyclic triples differ by a sequence of reversals inside modules (intervals: every outside vertex sees the module in a uniform direction). Reverse each maximal consecutive run inside that module in a directed path. All edges within these runs reverse, and both exterior contacts still work because of uniformity. This is an involutive path bijection preserving the vertex support. Use cyclic runs for a directed cycle, and reverse the whole cycle when contained in the module. Consequently the deck also preserves numbers of path or cycle packings on specified disjoint supports, including the full odd-cycle packing polynomial. There is no analogous bijection fixing arbitrary labelled endpoints.

## What remains inside a deck fibre

There is an exact recursive catalogue, using the same paper's strong-component and canonical-partition invariance results and its rigidity for indecomposable tournaments (Lemma 2 and Corollaries 1–2). For a cyclic-triple hypergraph known to come from a tournament, start from one realization and form its modular decomposition:

- At a nonstrong node, the children are its named strongly connected components. Their sets are encoded by the cyclic-triple structure, but their order is free: any of the k! orders of the k children.
- At a strong nonsingleton node, the children are its canonical maximal proper modules. Their sets are encoded too. A triple with one vertex per child reads a quotient triple, so the indecomposable quotient has precisely its two oriented readings, itself and its converse.
- Recurse inside each child. A triple meeting exactly two children is always transitive, so the choices at separate nodes are independent.

Thus the number of **labelled** orientations over a realized cyclic-triple deck is exactly 2^s times the product of k! at the linear nodes, where s is the number of strong nonsingleton nodes. In particular, a prime (indecomposable) tournament of order at least seven is recovered up to global converse from those named cards. For isomorphism classes in a fixed unlabelled deck, take orbits of the resulting labelled orientations under the automorphism group of the cyclic-triple hypergraph; for merged converse classes also divide by the *action* of global reversal, not by two unconditionally. This gives an exact fibre description, not an efficient enumeration of all realizable hypergraphs or a closed formula for A000568.

The quotient is not a continuation state if you freeze an arbitrary oriented representative. On an old transitive order 0,1,2,3,…, let a new v beat 0 and all sites other than 1. The only new cyclic triple is {v,0,1}. On the same named sites with transitive order 0,2,1,3,…, this target triple forces v→0 and 1→v. Either choice at 2 now creates another cyclic triple, {v,0,2} or {v,2,1}. Both old decks were identically zero. To realize the new cards, one has to change the old representative or retain its order. This is the direct distinction between a complete statistic for the count and a complete interface for physical extension.

## A growing, nonadaptive basis of cards

Only binom(n,3) named quartets need to be read for n≥7, with a fixed nested choice.
Use all 35 on the first seven sites. On adding a site v to m old sites, define h_ij=c(v,i,j). Every read {v,i,j,k} gives h_ij+h_ik+h_jk after subtracting the old c(i,j,k).

Read the ten triples of five initial old sites. These ten sums recover the ten h entries: the inverse weight by intersection 0,1,2 is (2,−1,2) divided by 6, by the same coefficient argument. Then add the remaining old sites x one by one. For each x, the new unknowns are g_i=h_xi for i already processed. A read for (x,i,j) gives g_i+g_j after subtracting h_ij. Choose the three pairs on 0,1,2 and the pairs from 0 to each remaining processed site. The triangle recovers g_0,g_1,g_2, then the star recovers all others. This reads one card per newly recovered pair, or binom(m,2) at the whole v step. Summing gives exactly binom(n,3) readings, never revising older readings. This is optimal for recovering arbitrary real triple weights through a linear map by rank, not an information lower bound for actual tournaments.

## Orders four, five, six

At order four the card value d gives H=1+2d. At order five, the full indexed four-class deck can have H=13 or 15, as shown explicitly in the atlas. At order six the [exact replay](triangle-deck-replay.js) checked all 32,768 orientations by both subset DP and literal path permutations. There are 8,143 named ternary decks; each has a single total path count and, separately, a single spanning directed-cycle count. The path checksum is 737,280. In contrast, 420 of those decks permit more than one named cyclic-triple set, so the seven-site theorem does not apply one site earlier. For example, lexicographic reversal masks 344 and 4501 have common signature 122212222212210, and triangle masks 38372 and 23252. Therefore the six-site result is stated for full-support counts only, not all subsets.

**Chan–Pak boundary.** The black-pair quotient can retain *all* information needed to read the long counts, yet it does not by itself select a physically realizable deck of the prescribed count. The extension example isolates the missing choice: a quotient may merge the parent configurations that permit and forbid a particular new set of cards.
