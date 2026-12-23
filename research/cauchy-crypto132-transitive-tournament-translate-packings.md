# 000132 — linear packings of whole transitive tournament orbits

Cycle 173/223. Source [README at pinned revision](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000132-pke-perfect-correctness/README.md) contains the elementary set identity that a subset and its translate in a binary cube are disjoint iff the translation is outside its pairwise XOR set. Here use that fact only for finite labeled tournaments. No cryptographic construction, security reduction, brute-force attack or key-related extension. Full paper not reviewed.

Let E_n=F₂^(binom(n,2)) be the labeled orientation cube, indexed by lexicographically ordered unordered vertex pairs. S_n is the n! transitive tournaments, encoded by pair-order bits of all total orders. Seek a linear subspace L with disjoint translates S_n+l for l∈L. Exact criterion:
```
 L ∩ (S_n+S_n) = {0}.
```
The XOR graph of two total orders is their pair-disagreement graph (a permutation graph). No induced C5 is possible: orient disagreements by the first order. The second order reverses every such edge. Any directed 2-path forces its third disagreement edge, giving a transitive orientation. A chordless odd cycle cannot be so oriented, since each vertex would have to be source or sink on the cycle. Every restriction of a disagreement graph is likewise a disagreement graph.

## Small exact dimensions and the anchored extension

For n=2,3,4 the difference set is the entire cube; max dim L=0. For n=5 the complement consists exactly of the twelve labeled five-cycles, so max dim L=1: the sum of two odd-weight five-cycles has even weight, hence cannot lie in the complement. In fact any nonlinear translate packing at n=5 contains at most two translates, by translating one offset to zero and applying the same argument.

For n=6 the difference set has size 29,744 of 32,768, leaving 3,024 graphs; an exact subspace search gives max dim L=3. In lex edge order on vertices 0,...,5, one basis vector bank is (691,6506,11339) in integer bitmask notation. All seven nonzero sums lie outside the difference set. There is a 3-dimensional bank avoiding the common anchor edge 01 altogether: (700,6490,18548). For the restriction in which all edges among r anchor vertices are zero, the exact results are
```
r    complement count  max dim
2         1512            3
3          216            2
4            0            0
5            0            0
```
A three-anchor basis at dim2 is (1880,2956). These are finite exact classifications. The two-anchor bank leads to an all-size constructive bound: attach disjoint groups of four private vertices around the same two anchor vertices. On each six-set use the named three-dimensional bank. Their edge supports are disjoint (anchor-edge coordinates zero). Any nonzero combination restricts on one six-set to a nonzero forbidden graph; restrictions of disagreement graphs are disagreement graphs. Thus
```
 dim L ≥ 3 floor((n−2)/4)  (n≥6).
```
A leftover three private vertices permit one extra C5 generator sharing the two nonadjacent anchors; its support likewise avoids their edge. The earlier n=5 obstruction is therefore not an isolated finite curiosity but a reusable marked local incompatibility.

## General existence envelope

Writing m=binom(n,2), disjointness gives 2^dimL n!≤2^m, hence dimL≤m−ceil(log₂(n!)). Conversely a random binary linear map E_n→F₂^s sends each fixed nonzero forbidden difference to zero with probability 2^(−s). If 2^s>|S_n+S_n|−1, the union bound provides a map with no kernel intersection except zero. Thus dimL≥max(0,m−ceil(log₂|S_n+S_n|)), and the elementary bound |S_n+S_n|≤1+binom(n!,2) gives m−O(n log n). This is nonconstructive existence for the mathematical packing; the small anchored bank is explicit and local, not asymptotically optimal. The gap in codimension is between approximately log₂(n!) and 2 log₂(n!), not a claim about efficient comparison complexity.

## Exact replay

Encode each permutation by its pairwise order vector. Compute forbidden[x XOR y]=1 for all transitive x,y. Let C be its complement in the cube. The recursive exhaustive subspace search below lists all independent extensions in increasing numeric order:
```
search(span, candidates, basis):
    update best with basis
    for i from 0 to len(candidates)-1:
        a = candidates[i]          # a+span entirely in C
        newspan = span union {a XOR x : x in span}
        newcand = [b for b in candidates[i+1:]
                   if all((b XOR x) in C for x in newspan)]
        search(newspan,newcand,basis+[a])
```
Start with span={0}, candidates=C. Since 0∉C, no dependent extensions survive. Each valid independent basis has an increasing ordering, so all valid subspaces are represented; repeated representations don't change the optimum. At n=6 the unrestricted recursion visited 505,344 extension branches, with largest basis dimension 3. Restrict candidates to zero on anchor edges for the anchored searches; branch counts r=2,3: 113,652 and 1,320. All counts use exact integer XOR. |D_n| at n=2,3,4,5,6 is 2,8,64,1012,29744. One can verify C5 independently by the transitive-orientation argument; its twelve labelings exhaust the computed n=5 complement.

## Archive connections

- [March S263 GF(2) cut/cycle Burnside factorization](https://github.com/eliottcassidy2000/math/commit/472c8c3500e22d270cdd5326232406c0987f4a78): the full orientation cube supports different symmetry-sensitive binary subspaces. Here an actual disagreement relation defines a nonlinear forbidden set, and the admissible linear subspace is not determined by Burnside orbit counts.
- [July THM-1465 score parity and fixed switching representatives](https://github.com/eliottcassidy2000/math/commit/22a781f67bf0cd3e98b70a77ba9171978e86cbf2): score parity is an equivariant coset read, but injectivity on a chosen nonlinear orbit is a separate condition. The new n=5 packing realizes exactly a two-element translate bank despite the entire cut-space freedom.
- [March S20ge labeled cycle-space tiling bijection](https://github.com/eliottcassidy2000/math/commit/a4440d59e2cfc9d1a1c727dfb6624934a879f267): the fundamental cycles are an XOR basis. The five-cycle is here a forbidden difference, whereas adding two such generators generally breaks the prohibition unless marked restriction keeps one whole local obstruction; n=6 gives the first 3-generator repair.
- Peer [all-field permutation marginal trade minimum](https://github.com/eliottcassidy2000/abstract-structures/commit/69b86bcb809ba65be12c7b4ae1dc2b89234e94dd) identifies named alternating-cycle orientation flats with optimal trade support. Our two-anchor direct-sum condition is another exact marked-cycle constraint for permutations, but concerns disjoint orbit translates, not signed marginal annihilation.

The next challenge is a near-optimal codimension construction respecting the recursive metagraph tiling quotient rather than the entire labeled cube. This is an independent finite graph packing result, not a solution of Chan–Pak, A000568 enumeration or the cryptographic source theorem.
