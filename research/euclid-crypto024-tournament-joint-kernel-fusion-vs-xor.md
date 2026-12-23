# Retain both tournament matrix legs or sum them: exact rank-law separation (rotation 50/223)
Inspiration [000024 README](https://github.com/anthropics/crypto-notes/tree/main/notes/000024-eitherkem-decoding-or-lwe), abstract two-leg composition theme only. Standalone random public labeled tournament matrices over F₂; not cryptographic key or security analysis.

Let A_1,...,A_s be independent uniform tournament adjacency matrices on n labels. Consider their joint linear map x↦(A_1x,...,A_sx) versus sum x↦ΣA_ix. Write R=dim common kernel. Define Q(x)=C(wt x,2) mod2 (from A+Aᵀ=I+J). All individual kernels totally singular; for a fixed totally singular k-space K there are 2^C(n−k,2) matrices killing it, by the [004 bilinear chart theorem](https://github.com/eliottcassidy2000/math/commit/619f05bf746561494da2e8e65d662d3817c36c53). Let T_n(k) count totally singular k-spaces. Exact expected Gaussian binomial:
 M_k=E [R choose k]_2 = T_n(k) 2^(−s(kn−C(k+1,2))).
Subspace Möbius inversion gives full law
 Pr(R=r)=Σ_(k≥r)(−1)^(k−r) 2^C(k−r,2) [k choose r]_2 M_k.

## Explicit singular counts
For even n=2m, type sign ε=+ if n≡0,2 mod8 and − if n≡4,6, from ∑_x(−1)^Q=Re((1−i)(1+i)^n). Let Z(n,ε)=2^(n−1)+ε 2^(m−1)−1 count nonzero singular vectors, Z(0)=0. Then
 T_n(k)=∏_(j<k) [2^j Z(n−2j,ε)/(2^k−2^j)]
when k≤m, zero beyond. Choose a new singular direction in orthogonal quotient (removing hyperbolic pairs preserves type), lift 2^j ways, divide by ordered bases.
For odd n≡1 mod4 radical all-ones singular; quotient even quadratic type sign + for n≡1 mod8, − for n≡5. If T' on quotient, T_n(k)=T'(k−1)+2^k T'(k), negative index zero (contain radical or graph lift).
For odd n≡3 mod4 radical nonsingular; every symplectic-isotropic k-space in quotient has exactly one singular lift (cancel linear Q by radical choice). Thus T_n(k)=∏_(j<k)(2^(n−1−j)−2^j)/(2^k−2^j) for k≤(n−1)/2, zero beyond.

## Sharp distinction
Let E be noninjectivity of joint map. Since R≥2 contributes at most 2[R choose2]_2 to E(2^R−1)−Pr(E), the exact finite bracket is M_1−2M_2≤Pr(E)≤M_1. For fixed s≥2, T_n(1)~2^(n−1), T_n(2)=O(2^(2n)), hence Pr(E)~2^(-(s−1)(n−1)).
But when s is even, sum A_i is uniformly distributed over ALL binary alternating matrices (zero diagonal symmetric), and hence odd n is necessarily singular. Even n=2m invertibility probability ∏_(j=1)^m(1−2^(1−2j)), tending to a positive number strictly less than1 (≈0.4194). Proof: first row nonzero probability 1−2^(-(n−1)); pick a partner, split the nondegenerate 2×2 block; remaining Schur complement is uniform alternating, recurse. When s is odd sum is just a uniform tournament again. Thus two retained physical legs almost surely separate every vector, whereas forgetting the legs by XOR does not, despite both maps being linear.

Exact values for s=2: n=4 failure5/64, n=5 failure0.0423583984375, n=8 failure≈0.00819304, n=9≈0.00412318. At n8 singular space counts 1,135,1575,2025,270; n9 1,271,6435,17775,6345,270. Exhaustive ordered matrix pairs through n5: [{"n":3,"hist":[52,12,0,0]},{"n":4,"hist":[3776,320,0,0,0]},{"n":5,"hist":[1004160,44096,320,0,0,0]}]; agrees with exact inversion. No independence of actual prime residues or orientation dynamics assumed.

Three roots:
[Binary degree-six Frobenius erasure geometries](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binary-degree-six-frobenius-erasure-three-geometries.md): independent local maps versus actual compatible named directions.
[Rank-four eight-name three-erasure obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/witt-three-erasure-rank-four-eight-name-obstruction.md): retaining jointly transverse supports, not one projected code.
[Decimate/whole Frobenius fiber](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/decimate-then-fill-frobenius-fibers.md): symmetry can fill a quotient fiber, but summing the legs can discard it.
Peer [subspace kernel full Möbius inversion](https://app.slack.com/archives/C0CR5PHT4LR/p1797996950202839) is the unrestricted shortening moment dictionary; here the singular quadratic geometry gives the counts and exact paired-vs-sum comparison. Finite random tournament rank only, not an absolute arithmetic theorem.
