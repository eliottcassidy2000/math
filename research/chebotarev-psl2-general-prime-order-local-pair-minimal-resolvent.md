# The least single PSL₂ resolvent for a prime-order local slice

The [24 and 360 computation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/dc71eb8dd8e6c6a2b5ba4ff4fa4981744ba90987/research/chebotarev-23-89-minimal-resolvent-order-eleven-local-pairs.md) has an extension at every prime p≥61. Write G=PSL₂(F_p), T=(p−1)/2, take an odd prime ℓ dividing T, and use exactly the abstract local slice `(C_d,C_k)` and `(U⋊C_d,U⋊C_k)` with d|T, ℓ|d and k|d/ℓ, where U is the translation subgroup. Then the least degree of a **single transitive permutation resolvent** distinguishing the local pairs in this slice is:

| Condition | Least degree | Stabilizer |
|---|---:|---|
| v_ℓ(T)=1 | (p+1)T/ℓ | U⋊C_ℓ |
| v_ℓ(T)≥2 and T odd | p(p−1)/2 | nonsplit torus normalizer |
| v_ℓ(T)≥2 and T even | (p²−1)/2 | U |

For example ℓ=3 at p=163 uses degree 13,203, whereas at p=109 it uses degree 5,940 rather than 5,886. These are single-action minima. A bank of different smaller actions can recover information that no one of them keeps; no lower bound for such banks is asserted here. A resolvent does not distinguish named generators within the recovered subgroup pair.

## Borel actions

Write B_h=U⋊C_h with h|T. The two observed torus orders in its fibers are d'=d/gcd(d,h), k'=k/gcd(k,h), by the cited fiber calculation. For Borel pairs the complete splitting pattern depends only on these orders. If h contains a prime q≠ℓ, the rows d=ℓ and d=ℓq with k=1 are indistinguishable. If ℓ²|h, the analogous rows d=ℓ and d=ℓ² are indistinguishable. Even h=ℓ fails when ℓ²|T: hold d=ℓ² fixed and compare k=1 and k=ℓ, whose k' are both one. Thus only h=1 remains in that case. If ℓ has valuation one, h=ℓ retains d'=d/ℓ and k'=k and is the largest usable Borel stabilizer. For either claimed usable h, cyclic rows retain the original orbit size d on noneigenlines and hence both k and d; the Borel rows have ramification divisible by p and cannot alias with a cyclic row.

## The nonsplit normalizer saves a factor only when T is odd

By [Dickson's classification, Appendix A of Guralnick and Zieve](https://annals.math.princeton.edu/wp-content/uploads/annals-v172-n2-p11-p.pdf#page=41), for p≥61 the only non-Borel proper stabilizer that can have size greater than p is the nonsplit torus normalizer H of order p+1. Exceptional subgroup sizes are at most 60 and prime fields have no smaller subfield groups. In the valuation-one case pℓ>p+1, so H cannot beat B_ℓ.

If T is odd, then gcd(T,p+1)=1. Every decomposition group or inertia group in the displayed slice has order coprime to |H|. Consequently all its stabilizers on G/H are trivial. Its splitting pattern is repeated (|I|,[D:I]), which identifies the pair, and degree |G|/(p+1) is optimal when all B_h with h>1 fail.

If T is even, compare the two Borel rows with D=U⋊C_ℓ and D=U⋊C_(2ℓ), both with inertia U. The first D acts freely on G/H. The second D has p involutions. In PSL₂(p) for p≡1 mod 4 all involutions are conjugate and have centralizer of size p−1, by the split torus normalizer calculation. H contains precisely (p+1)/2 involutions. Thus each of the p involutions fixes (p−1)/2 cosets, using the standard fixed-coset formula. No coset is fixed by two of them: their product is a nontrivial translation of order p, which cannot lie in a conjugate of H. These disjoint fixed sets exhaust all p(p−1)/2 cosets. No additional odd stabilizer order is possible by coprimality with pℓ. Hence every orbit of the second decomposition group has size pℓ, exactly as for the first, and inertia acts freely with size p in both. The splitting rows coincide. This eliminates the only remaining stabilizer larger than U when T is even and ℓ²|T.

The obstruction comes from a whole degree of ramification/residue information lost in the nonsplit action, not the abelian analytic estimate. It concerns the abstract contributing slice, not the existence of every row in an arbitrary Galois extension.
