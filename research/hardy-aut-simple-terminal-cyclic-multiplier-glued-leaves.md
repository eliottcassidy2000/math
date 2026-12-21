# Cyclic Schur multipliers force a cyclic central register in every coupled arrival

Extend [Heraclitus's Rudvalis classification](https://github.com/eliottcassidy2000/math/blob/b50cd141c7278be1977c1216090895d35055de3f/research/heraclitus-aut-all-complete-simple-terminal-basins-marked-central-product.md) using the [complete-simple basin criterion](https://github.com/eliottcassidy2000/math/blob/bec38610eba7ec9014703189bde3d00c3c4edfdc/research/littlewood-aut-all-complete-simple-terminal-basins-decidable.md). Let S be a complete nonabelian finite simple terminal with **cyclic** Schur multiplier. In any directly indecomposable precursor, the hypercentral register U is cyclic. Thus every proper coupled seed is a central product of a perfect cover L of S with this one cyclic register, with the marked subgroup D=Z(L) embedded into U. The next whole Aut splits S off. This does not assert that every multiplier type occurs for such a terminal.

## The local rank obstruction for a cyclic mark

For any precursor, B=Aut(U) fixing D pointwise must reach 1, so [Erdős's trivial-terminal tree](https://github.com/eliottcassidy2000/math/blob/1e6cd62445a0eaa4aa4c7d9fe1c8e3622af48809/research/erdos-aut-trivial-terminal-full-predecessor-tree.md) makes B cyclic. The inner group of U fixes D and lies in B, so U is abelian. A prime-primary summand of U outside the mark separates as a direct factor of the seed; discard it when testing indecomposability. In a remaining p-primary part A of U, take a generator d of the nontrivial cyclic mark.

Put V=A/pA and W=A[p]∩pA. Maps V→W vanishing on d modulo p give a subgroup of the marked automorphism group by f↦1+f: their products as endomorphisms are zero (their images lie in pA), so these automorphisms form an elementary abelian p-group of rank
```
(dim V − dim ⟨d mod pA⟩) · dim W.
```
If this rank is at least two, the marked group is not cyclic. If W=0 then A is elementary abelian; the mark is one line and any complementary summand would split off the original seed. If W≠0 and A is noncyclic, the only case not already eliminated by rank is dim V=2, dim W=1, with d primitive in A. Then A=C_p e⊕C_(p^b) f for b≥2.

If the coefficient of f in d is a unit, a shear of f by e concentrates d in the long factor, and C_p splits off. Otherwise that coefficient is divisible by p; both
```
f ↦ f+e,              f ↦ (1+p^(b−1))f
```
fix d while fixing e. These independent commuting order-p automorphisms again contradict cyclicity. Thus each remaining primary register is cyclic, and their product U is cyclic. The argument uses the named mark, not a scalar count of elements or a choice of basis; it is the same distinction behind the archived [Recamán visited-set and tournament landing comparison](https://github.com/eliottcassidy2000/math/blob/7f3e9b741fd27643fc314184d2d99eff8f5409a7/05-knowledge/results/recaman_852655_landing_gates_20261201/README.md).

## Exact test and depths once U is cyclic

At each marked prime write U_p=C_(p^a), D_p=C_(p^k), 1≤k≤a. The local pointwise group consists of units u≡1 mod p^k. For odd p or k≥2 this is cyclic of order p^(a−k). For p=2 and k=1 it is the whole odd-unit group and is cyclic precisely when a≤2. In the allowed cases multiply these local orders to form m; then the first Aut rung is S×C_m and it reaches S exactly when m is in the explicit trivial-terminal tree. The coupled depth is one plus the depth of C_m (count S itself as depth zero). Conversely when the register is cyclic and every prime in it is marked, no nontrivial direct factor can separate: a decomposition would put the whole perfect residual L in one factor and require a complementary direct summand of U disjoint from D, impossible in such a cyclic U.

In particular a cyclic 2-power multiplier allows depth **at most three** for directly indecomposable arrivals: when k=1 one has a≤2, and when k≥2 the only 2-power orders in the trivial tree are 1,2,4, giving a−k≤2. For a 3-power mark the formula instead permits arbitrarily large *first-hit depths*, conditional on having such a perfect cover of a complete terminal. These are still single coupled initial rungs, never an indecomposable reverse tail. The distinction is between retaining a marked address at the seed and retaining it through ordinary Aut.

## Noncyclic multipliers of order prime to three

In the rank test replace the single vector d by the subspace (D+pA)/pA. Write b_p and p^(k_p) for the generator rank and exponent of the Sylow p-part of the fixed multiplier. If W is nonzero and dim V>b_p+1, independent square-zero maps again contradict cyclicity of the stabilizer. If W is zero any complement of D splits off. Thus the p-rank of an indecomposable register is at most b_p+1, and no prime outside the mark is needed.

For p≥5 odd, a cyclic summand of order p^a with a>k_p admits a scalar 1+p^(k_p) on that summand alone. It fixes the mark and has order p^(a−k_p). Since the trivial-terminal cyclic tree has no p² factor for p≥5, this gives a≤k_p+1. At 2 and k_p≥2 it gives a≤k_p+2. At 2 and k_p=1 an exponent a≥3 would admit the whole noncyclic odd-unit group on that summand, all fixing its marked torsion, so a≤2. Therefore for any multiplier of order prime to 3 there are effectively finitely many directly indecomposable precursors: the registers have bounded rank, prime support and exponent, and the covers and possible embeddings of their centers can be enumerated before applying the exact basin test. At p=3 the same rank bound holds, and at most one summand can have length greater than k_3 (two would furnish a noncyclic subgroup of independent scalings). Its length is not bounded by this argument. The finite bound is on coupled initial rungs, not on decomposable reverse rays.
