# Collatz orbit occupancy is sparse in every translated interval

The [moving-mark summable-drift proof](https://github.com/eliottcassidy2000/math/blob/443c6f280fd9e2716fa8c550fa14a19dcd9f0d61/research/collatz-moving-table-label-summable-drift.md) bounds the number of states in [1,X] by O(X^γ), γ≈0.965384442. The *same exponent works uniformly in the location of an interval*. In either signed shortcut rail, if S is a set of positive integers on which T^k is injective for every k, then
```
#(S ∩ [B,B+L]) = O((L+1)^γ),
```
with the same constant for all B and L≥1. In particular this holds for every nonrepeating orbit and primitive cycle. This constrains local clusters, not just occupancy measured from zero.

Use k=floor(log₂ L) and split parity words at odd count βk, where binary entropy H₂(β)=β log₂ 3 and 1/2<β<log(2)/log(3). High-count words occupy only O(L^H₂(β)) inputs, since each word fixes one residue modulo 2^k and the translated interval contains at most three representatives per residue.

For low-count words, **level the image by its exact odd count** o before pooling different multipliers. All the corresponding endpoints lie within an interval of length at most
```
(3^o/2^k)L + 2(3/2)^k
```
starting at (3^o/2^k)B−(3/2)^k. This uses the same bound on the signed affine correction as the moving-mark proof. By injectivity, the count is bounded by the sum of these interval lengths plus one per odd-count level. The slope lengths sum geometrically to O(L^(β log₂ 3)), *without* a logarithmic factor on the leading exponent. The correction contributes O(log(L+1)·(L+1)^log₂(3/2)), which is of smaller order and can be absorbed in the same bound. When L=1 the conclusion is immediate.

Keeping the exact odd count until the endpoint interval is formed is essential: origins of images at different slopes can separate by amounts proportional to B. This is the same named-comparison principle as the [two-rail gluing](https://github.com/eliottcassidy2000/math/blob/7c37ec7619fa6a6e2bc037d5e98e0f2e86a4cca7/research/collatz-two-table-overlap-reflected-parity-transport.md).

Consequently if N distinct orbit states lie in one interval, its diameter is Ω(N^(1/γ)). The result does not assert that any orbit diverges or that every positive orbit contracts.

## The multiplier exceeds every subcritical power on a density-one set

Even the global occupancy bound, combined with the [summable drift](https://github.com/eliottcassidy2000/math/blob/443c6f280fd9e2716fa8c550fa14a19dcd9f0d61/research/collatz-moving-table-label-summable-drift.md), strengthens the separate [density-one power test](https://github.com/eliottcassidy2000/math/blob/da8a79e86c792d9ae38a858b734e7b82d7d1980c/research/collatz-nonperiodic-plus-rail-logarithmic-surplus-frequency.md). For a nonrepeating orbit on either rail, table height M_j=4x_j+s is bounded above by a seed-dependent constant times A_j=3^o_j/2^j. For every β>0,
```
#{j≤J : A_j≤j^β} = O_seed(J^(βγ)).
```
Indeed all such distinct x_j lie below a constant times J^β. Thus A_j>j^β on a density-one set for every β<1/γ≈1.03586, on **both** rails. For β=1 specifically, at most O_seed(J^γ) prefixes through J have A_j≤j. The proof does not claim pointwise polynomial growth or a nonrepeating orbit's existence.
