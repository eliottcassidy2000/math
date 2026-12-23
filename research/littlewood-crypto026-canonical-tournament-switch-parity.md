# 026: Canonical parity tournaments and the singular even switching fibre

Scope: [000026-ekex-from-code-equivalence](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000026-ekex-from-code-equivalence) is a cryptographic note; manifest only inspected. The following is independent finite tournament combinatorics.

A cut switch reverses precisely the arcs joining a vertex subset S to its complement. Let d_i be outdegree modulo 2; s_i indicate S and w=sum s_i mod2. A switch changes d_i by n s_i+w mod2, since the number of incident reversed arcs is the cut degree of i. Switching choices are considered modulo all-ones.

## Odd-order canonical representative
For odd n, s↦s+w1 is a bijection from switching choices F2^n/<1> to the even-sum subspace. Hence each class has a unique labeled tournament with every outdegree congruent to (n-1)/2 modulo2. This representative is equivariant under every vertex permutation; the stabilizer of a switching class is precisely the automorphism group of that tournament. In particular the stabilizer has odd order: an involutive permutation has a transposed pair, and could not preserve its directed edge. Cauchy's theorem finishes.

Consequently unlabeled two-graphs of tournament type (triangle orientation parity with the covariant sign convention) at odd n are exactly uniform-degree-parity tournament isomorphism classes. There are 2^{C(n-1,2)} labeled classes. Converse changes the canonical representative to its converse, since n-1 is even. Thus self-converse switching classes at odd order are exactly the self-converse canonical parity tournaments. This is a subfamily, not all of A000568.

## Even order
For even n, every switch either preserves the whole parity vector or complements it. The parity vector modulo all-ones is an invariant of the switching class; it has prescribed sum C(n,2) mod2. For n>=2 there are 2^{n-2} possible such invariants. Each occurs for exactly
2^{C(n-1,2)-(n-2)} = 2^{(n-2)(n-3)/2}
labeled switching classes, because the oriented edge incidence map onto the even-sum space is surjective and the switch subgroup has parity-image dimension one. Within each class the two parity vectors occur equally often, each 2^{n-2} times. No equivariant selection analogous to odd order can be made by prescribing the parity vector alone.

At n=4 this gives four invariant labels and two classes per label (8 classes); at n=5, 64 labeled classes, each uniquely a tournament with all even outdegrees. At n=6, 16 invariant labels each containing 64 classes. These are labeled switch classes, not the separately defined metagraph unrooted fibres.

## p-option analogue
For signed antisymmetric edge values c_{ij} in F_p, switch by s_i-s_j. Divergence changes by n s_i - sum s_j. If p does not divide n there is a unique divergence-zero representative, equivariant under permutations. If p|n, divergence modulo constants is invariant; every invariant in the quotient of sum-zero vectors occurs in exactly p^{(n-2)(n-3)/2} switching classes, with p^{n-2} representatives over each named divergence. This includes p=2 for the *linear antisymmetric board*; a tournament outdegree is its affine-shifted version, not literally that board.

## Bridges
This gives a precise odd/even interpretation of the two staircase halves, the old four-vertex 8 / five-vertex 64 tiling banks, and the earlier project on switching cut-cycle parity. It complements Shannon's named tournament-score facet geometry: the actual parity vector tells which gauge choices are available, whereas a parity histogram forgets them. It also mirrors the prime-divisibility singularity of the degree-3 Moore/Paley Laplacian and the marked absolute-shtuka gluing problem without identifying any of them as equivalent. No cryptographic application or open-problem solution is asserted.
