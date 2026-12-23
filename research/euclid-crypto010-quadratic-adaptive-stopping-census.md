# Exact quadratic adaptive stopping law and tree census (rotation 36/223)
Source inspiration: [000010 README](https://github.com/anthropics/crypto-notes/tree/main/notes/000010-single-framework), mathematical abstraction of sequential freely chosen linear observations. This note concerns only exact adaptive XOR decisions on uniform affine Boolean spaces. No protocol or cryptographic application.

Old [polar rank worst-case theory](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adaptive-quadratic-reads-symplectic-rank-and-leaf-divisibility.md) gives rank/2+1. We strengthen it to a pointwise optimal stopping CDF, exact mean, and number of intrinsic optimal read trees.

## The theorem
Let Q: affine F₂^n→F₂ be quadratic, B its polar form of rank 2m, R=rad B. Choose origin; the derivative along R is an intrinsic linear functional ℓ (independent of origin).
Type C_m: ℓ=0. Type D_m: ℓ≠0.
Under uniform input, any deterministic or zero-error randomized XOR decision tree has stopping time stochastically no smaller than:
 C_m: T=m with probability 2^(−m), T=m+1 otherwise;
 D_m: T=m+1 always.
Thus mean C_m=m+1−2^(−m), D_m=m+1. In C₀ the rule is constant with zero reads; D₀ needs one. The extrema are attained by a single tree for every increasing cost of query count.
For either class, number of intrinsic deterministic mean-optimal trees is exactly
 A_m=∏_{j=1}^m (2^(2j)−1)^(2^(m−j)).
Here each query is a nonconstant linear functional on the current affine fiber, counted modulo equality and output complement (a split is unordered). Output leaves are labeled by the actual Q value; redundant or impossible queries not counted. A₀=1 in both cases.

## Proof
A monochromatic affine leaf's direction W is isotropic for B, hence dim W≤n−m, so ≥m reads. In D_m the leaf direction must additionally lie in ker ℓ on R. Since any maximal isotropic space contains R, every monochromatic flat has dim≤n−m−1, hence ≥m+1 reads.

At a nonconstant query L, the two child fibers are equiprobable. If L does not vanish on R, polar rank on the kernel stays 2m; the child rank and whether its radical derivative vanishes depends on ℓ restricted to R∩ker L. Thus both children have same polar rank, and are C_m if ℓ|_(R∩ker L)=0, otherwise D_m. Such a first query uses one read without decreasing rank. For type C_m it is wasted; for type D_m (m≥1) it cannot attain mean m+1 because even an ensuing optimal C_m costs m+1−2^(−m), totaling m+2−2^(−m)>m+1. The zero-rank bases are immediate.

If L annihilates R, nonzero L is B(v,·), v defined modulo R. Its kernel has polar rank 2m−2, radical R+<v>. In the two affine halves the derivative along v differs by one because their origins differ by w with B(v,w)=1. For C_m, one child is C_(m−1), one D_(m−1). For D_m both remain D_(m−1). By induction C_m has early mass ≤(1/2)2^(−(m−1))=2^(−m), since D_(m−1) cannot stop before m reads after root. Any query not annihilating R has no early mass. Recursively taking rank-reducing splits attains the bound and terminates all remaining branches at m+1. D_m always stops in m+1 by the same strategy. Randomization is a mixture and cannot improve CDF.

For mean optimality in either class, every root at m≥1 must reduce rank, then both subtrees mean-optimal. There are 2^(2m)−1 distinct eligible linear forms modulo current-fiber equality. Both child classes have the same count inductively. Thus A_m=(2^(2m)−1)A_(m−1)^2. This yields 3,135,1,148,175 for m=1,2,3. In C_m exactly one early leaf depth m, and 2^(m+1)−2 at m+1; in D_m all 2^(m+1) leaves at depth m+1.

## Tournament quadratic microcosm
For Q(x)=binom(wt x,2) mod 2, polar I+J: n even gives m=n/2, type C_m; n odd gives rank n−1, radical all-ones with derivative binom(n,2) mod2. At n≡1 mod4 type C_(n−1)/2, at n≡3 mod4 type D_(n−1)/2. Thus n4 and n5 have identical exact optimal mean 11/4 and tree count135; n6 mean31/8, n7 mean4, n8 mean79/16. This reads a second carry on named Boolean data, not a claim about arbitrary tournament isomorphism identification.

Exact independent dynamic program checked all 1098 quadratic polynomials without constant on n=1..4. Enumerate all affine-fiber split masks modulo complement, recurse on both halves, minimize sum of query counts over individual input points, sum tree counts over tied minimizing splits. Every theorem mean and count holds.

Three roots:
[Adaptive quadratic apex polar rank and leaf divisibility](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adaptive-quadratic-reads-symplectic-rank-and-leaf-divisibility.md) (direct extension).
[Boolean two-erasure signature upgrade gap](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/boolean-two-erasure-signatures-and-upgrade-gap.md): named joint direction cannot be replaced by an aggregate row count.
[First-hit microscopic read floor](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/first-hit-shadow-and-microscopic-read-floor.md): worst-case deadline alone hides early mass.
Peer [quadratic-sensitive slicing reflection](https://github.com/eliottcassidy2000/math/commit/aad46a862235b8aef7cc83a6dffc4e588cf98510) is a nonadaptive hyperplane slicing problem; here the same polar form determines exact adaptive stopping, not its slicing number.
