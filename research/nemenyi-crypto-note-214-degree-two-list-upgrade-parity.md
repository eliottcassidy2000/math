# Exact list-upgrade tariff for sum-distinguishing paths and cycles

Second pass on [note 214 List 1-2-3](https://github.com/anthropics/crypto-notes/tree/main/notes/000214-list-1-2-3-conjecture), pulling the degree-two vs degree-three Moore and parity-chain ideas into the original undirected problem.

Let every edge have an arbitrary list of two distinct real values. A fixed upgrade bank replaces specified edge lists by arbitrary lists of three. The smallest bank guaranteed to allow a sum-distinguishing edge weighting on a path with m≥2 edges is:
- zero if m is even or m=3;
- one if m is odd and m≥5, on any even-indexed edge (and only there).

For a simple cycle with m≥3 edges the tariff is zero if 4|m, one if m is odd, and two if m=2 mod4. In the last case one upgrade must be in each edge parity class.

Proof. On either graph, the difference of the sums at the endpoints of edge i is the difference of the weights of its two neighboring edges, treating absent edges as zero. For a path, the constraints are w_{i−1}≠w_{i+1} at internal edges and w_2,w_{m−1}≠0. Thus the even and odd edge positions are independent ordinary list-coloring paths, with at most two endpoint lists diminished by deleting zero. For even m these diminutions occur in different paths, each greedily colorable from the constrained endpoint. For m=3 both constraints apply to the same edge, leaving at least one value. For odd m≥5 the even chain has L=(m−1)/2≥2 sites with both ends constrained. An arbitrary list3 at either endpoint makes it list2 after excluding zero; greedily color beginning at the singly constrained opposite end. An internal upgraded site can be colored last after greedily coloring inward from both ends, as at most two colors are forbidden. Without such an upgrade the L-site chain has a counterexample: start with {0,c_1} where c_1≠0; each internal list is {c_(j−1),c_j} with adjacent forced colors distinct and nonzero; final list is {0,c_(L−1)}. All internal choices are forced, and the final one conflicts. Upgrades in the odd chain cannot help.

For a cycle the step-two graph on positions is one cycle of length m if m odd, or two cycles each length m/2 if m even (length two interpreted as a single edge). Every even cycle is 2-list-colorable: if all lists coincide alternate; otherwise begin at an adjacent difference with a color absent from the last vertex list and color greedily. Identical two-color lists obstruct every odd cycle, and a single upgraded vertex resolves it by coloring the rest greedily and that site last. This proves the exact tariff and sites.

Common alphabet of K≥2 elements including zero also gives an exact counting law. Put q=K−1. For m=2L path edges the number is q^(2L). For m=2L+1 it is K q^L[(K−2)q^(L−1)+(q^(L−1)+q(-1)^(L−1))/K]. This counts a free odd chain of length L+1 and an even chain of length L with both endpoints nonzero. The latter formula subtracts forbidden endpoint choices using the powers of J_K−I_K. For odd m cycles the count is q^m−q; for even m it is [q^(m/2)+q(-1)^(m/2)]². Thus 3,5,7 have the same one-upgrade obstruction, but 6 and 10 have two independent obstructions, 4 and 8 have none. These are ordinary edge sums, not directed out-scores.

Three roots:
- [The odd-cycle divisor folding law](https://github.com/eliottcassidy2000/math/commit/2deeb61d59c9b5924b7855ba961948a3087d94da): reflection retains an odd/even endpoint obstruction.
- [Named two-lane parity geometry](https://github.com/eliottcassidy2000/math/commit/139a8f96fb745aa9f2ec88f7963d965cc5e2108c): the step-two graph must be viewed as separate parity lanes.
- [Exact cycle-space memory](https://github.com/eliottcassidy2000/math/commit/4d02b8adf68667447bde8f8067f44096f8939679): distinguish number of physical constraints from the independent component structure.
- [Hardy's theta block hypersimplices](https://github.com/eliottcassidy2000/math/commit/2bc59bbc174a536810e30a52807d3bcea2efccc7) give a different product factorization into local score fibers; here the two factors are induced by step-two parity.
