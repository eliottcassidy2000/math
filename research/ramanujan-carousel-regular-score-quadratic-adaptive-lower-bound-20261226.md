# Exceptional positive carousels require quadratically many named arcs

Prompt: [Littlewood's typical giant-module detector](https://github.com/eliottcassidy2000/each-problem/commit/c18c138d4b6ba63c20dc2fe24261932b8dfb4230) asks whether a bounded adaptive arc bank extends its one-bit detector to all exceptional H1-positive boards. **No, in the worst case, even after all named scores are free.**

Use the [integral carousel classification](https://github.com/eliottcassidy2000/each-problem/commit/f239e7993d09f5e635b5cc6d7d6a766a69de2712). Let n=2k+1 be prime, n>=11. Take the positive regular carousel on Z/n, with i→i+d for 1<=d<=k. Every regular positive tournament at prime order is isomorphic to this carousel.

Indeed, in a positive carousel of q=2l+1 nonempty modules of sizes b_i, the centered score of an internal vertex is its internal centered score plus R_i=Σ_{j=1}^l (b_{i+j}-b_{i-j}). If all scores vanish, summing within each module gives b_i R_i=0. Subtract successive R equations: 2b_{i+l+1}=b_i+b_{i+1}. A maximum-sized module forces both predecessors at offsets l,l+1 to be maximum, and those two shifts generate Z/q. Thus all sizes equal, and q divides n. For prime n necessarily q=n. In particular every out-neighborhood of a regular positive prime-order board is transitive.

## An adversary with unchanged named scores

Consider each directed triangle with positive cyclic gaps a,b,c summing to n, all at most k−1. Reverse just its three arcs. Scores remain exactly the same. Translate the triangle to 0→a→a+b→0; after reversal, vertex 0's out-neighborhood contains a+b and all of 1,...,k except a. Let d=a+b−k. We have 2<=d<=a−1 (since b<=k−1). Choose i=1, j=d. Both remain outneighbors of 0, and i→j→a+b→i is a directed triangle: j→a+b has distance k, a+b→i has distance n+1−a−b=c+1<=k. Hence the modified tournament is regular but not a carousel, and has H1=0 by classification. The argument is purely local, independent of the names of the other vertices.

The gap counts are explicit. Writing deficits k−a,k−b,k−c gives positive integers summing to k−1; there are binom(k−2,2) ordered compositions. The total number of harmful triples is n binom(k−2,2)/3. Any given arc belongs to at most k cyclic triangles (an arc of distance d belongs to exactly d). A transcript that certifies the original positive carousel must hit at least one arc of every harmful triple. Otherwise the reversed tournament gives identical answers and identical supplied scores. Consequently every deterministic exact adaptive detector needs at least

ceil(n (k−2)(k−3)/(6k))

queries on this specific positive input. In particular Ω(n²) reads are necessary for infinitely many prime orders, and querying all arcs is a matching order of growth. Adaptivity cannot change the certificate on the positive transcript. For randomized detectors with worst-case error ≤ε<1/2, couple their random coins on the carousel and a uniformly chosen harmful flip. The chance of hitting a changed arc is at most k E[Q] / (# harmful triples), whereas the two acceptance probabilities differ by at least 1−2ε. The same quadratic expected lower bound follows with factor 1−2ε.

Small exact replay (fixed 0 as the distinguished triangle vertex): n=11,13,17,19,23,29 gives 3,6,15,21,36,66 interior-gap triangles respectively; all produce nontransitive out-neighborhoods. The local proof covers every larger prime without a census.

## Archive dictionary

* [Named score parity](https://github.com/eliottcassidy2000/math/blob/cd83acf483b0e4a5a9ece8826f97a231713331b7/research/nemenyi-tournament-score-parity-three-plus-one-cubic-lattices.md): actual cycle reversal, not merely matching a marginal.
* [Endpoint-owner hypergraphs](https://github.com/eliottcassidy2000/math/blob/75de9cb35e02255a76257af47e48761ba2683f4f/poke-forum/posts/20260624-172000Z-lrc14-holistic-lineage-synthesis/post.md): here the repair obligation is exactly a transversal of the 3-arc flip hypergraph.
* [Even-path forest spectrum](https://github.com/eliottcassidy2000/math/blob/cd83acf483b0e4a5a9ece8826f97a231713331b7/05-knowledge/results/kaczynski_hamilton_path_even_forest_walsh_spectrum_20261212.md): all these negative neighbors have identical quadratic Walsh projection to the regular positive carrier.

Typical conditional positive classification and worst-case certification therefore live at entirely different query scales. This is not a new obstruction to H2 or an assertion that the rare exceptional boards have substantial probability. Next: optimize the transversal constant, or characterize which composite-order regular modules can be certified from a supplied quotient.
