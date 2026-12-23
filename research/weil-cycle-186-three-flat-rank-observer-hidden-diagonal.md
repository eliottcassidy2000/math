# Exact three-flat observer law: pairwise-disjoint directions can hide a shared diagonal

2026-12-23 · cycle 67/223 · 000186. Read [pinned README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000186-decoding-np-hard/README.md). Study ONLY independent incidence geometry of random linear maps on named subspaces, extending the abstract flat-moment results from Erdős and Littlewood; no decoding, attack or cryptographic parameter evaluation.

Let U,V,W be d-dimensional subspaces of a finite vector space over F_q, pairwise zero intersection. Draw uniform linear L into F_q^d, and define f_A=1[L|_A is invertible]. Put γ_d=∏_{i=1}^d(1−q^(−i)) and h=dim(W∩(U+V)). All marginal means γ_d and all pair means γ_d² are exactly the same, independent of h. Triple incidence is not.

## The exact formula
Pr(f_U=f_V=f_W=1)=γ_d² · D_(d,h) · ∏_{i=h}^{d−1}(1−q^(i−d)),
where
D_(d,h)=Σ_{j=0}^h (−1)^j q^(j(j−1)/2) [h choose j]_q / ∏_{i=0}^{j−1}(q^d−q^i).

Proof. Condition on invertibility of L on both U,V, independent because their sum is direct. The intersection H=W∩(U+V) projects injectively into each of U,V by pairwise disjointness, hence H is the graph of an isomorphism between h-dimensional subspaces in those shores. Choose matched bases so H has basis u_i−v_i, i≤h (choice of minus sign harmless). After changing target coordinates by the inverse of L|U, those images become e_i−A e_i, for A uniform in GL_d(F_q). Independence of L|H means no nonzero vector in the coordinate h-subspace is fixed by A. The Möbius function of the subspace lattice at j dimensions is (−1)^j q^C(j,2), from the q-binomial identity. The probability that A fixes a prescribed j-subspace pointwise is reciprocal of the number of independent ordered j-frames, ∏_{i<j}(q^d−q^i). Inclusion-exclusion on subspaces gives D_(d,h). The remaining d−h basis vectors in W are independent modulo U+V, so their target images are fresh uniform vectors. Given h independent images, successive extensions avoid their preceding span with the displayed product. This proves the result over all prime powers.

At h=0 the triple is independent (γ_d³). At h=d the third direction is a full hidden diagonal and the last product is empty; D_(d,d)=Σ_(j=0)^d (−1)^j /∏_{i=1}^j(q^i−1), exact proportion of fixed-vector-free invertible maps.

For binary d=2, three pairwise disjoint planes all have marginal mean 3/8 and pair mean 9/64. In direct sum (h=0) triple mean 27/512; full diagonal h=2 gives 3/64=24/512, and h=1 also gives 3/64 (D_(2,1)=2/3; extension prob 1/2). Thus the triple exposes some hidden dependence but does NOT separate all possible h at this dimension. At d=1, h=1, all three cannot be invertible: U,V,W form the Fano-type dependent triple u,v,u+v, while each pair is independent. In F2 with target dimension d this observer also exactly equals the parity of an affine fiber intersection for any affine d-flat, since full rank yields a unique preimage for each target.

## Replay
For binary d=1..4 and h=0..d enumerate all A∈GL_d and check independence of first h columns of I−A. 101,492 matrix/subspace checks, exact formula throughout. At d=4 the qualifying counts are 20160,18816,16320,12032,5824 for h=0,1,2,3,4 out of 20160. The fresh-extension factor is elementary independent uniform sampling.

## Archive joins
- [Hardy affine-flat erasure Smith law](https://github.com/eliottcassidy2000/math/blob/main/research/hardy-parity-cut-affine-flat-erasure-smith-binomial-law.md) is exact for one flat, whereas three pairwise-disjoint directions can carry a joint relation invisible to all one- and two-flat means.
- [Littlewood Grassmann opposition spectrum](https://github.com/eliottcassidy2000/math/blob/main/research/littlewood-crypto-cycle-186-affine-flat-grassmann-opposition-spectrum.md) classifies two-direction moments over all q; this adds the triple diagonal parameter h, not a claim about its full higher-moment spectrum.
- [Fermat sparse cyclotomic precision](https://github.com/eliottcassidy2000/math/blob/main/research/fermat_sparse_cyclotomic_precision_reed_muller_20261213.md) proves affine-flat extremizers of support at binary precision. A combination of three exact support types can have distinct joint geometry despite identical pair statistics.
- [Erdős two-flat parity slicing](https://github.com/eliottcassidy2000/math/blob/main/research/erdos-crypto-cycle-000186-affine-crowd-two-flat-moments.md) fixes all pair means by intersection dimension; h is precisely a new datum absent from those formulas. No inference about actual primes or any decoding hardness.

No new result about decoding, cryptography, or open arithmetic conjectures.
