# The first ordinary Aut of each Recamán normalizer clock rung

The [relative normalizer clock](weil-recaman-tournament-normalizer-halting-variant.md) increases via subgroups inside a fixed ambient group. Replacing that operation by ordinary Aut changes behavior immediately. Here is an exact first-step profile, valid for any odd prime p (the ternary clock uses p=3).

Let n≥1, 0≤k≤n+1, and Hₖ=C_(p^k)⋊C_(p^n), with the complement generator b acting on the translation generator a by the unit 1+p. Then
```
k=0:                    |Aut(H₀)| = (p−1)p^(n−1)
k=1, n=1:                         = |GL₂(F_p)|
k=1, n≥2:                         = (p−1)² p^(n+1)
2≤k≤n:                            = (p−1)p^(n+k+1)
k=n+1:                            = (p−1)p^(n+k)
```
More strongly, **for every k≥1 its first ordinary Aut group is nonnilpotent and no later rung can be abelian**. So this cannot be a nilpotent return mechanism even when only individual clock factors, rather than their full product, are used.

## Count from two generator images

Write elements as pairs (x,u) in Z/p^k by Z/p^n, with multiplication (x,u)(y,v)=(x+(1+p)^u y,u+v). For k≥2 take images a↦(x,u), b↦(y,v). Their defining conjugation relation gives p u=0 in the second coordinate. The condition on the order of the second image requires y to be divisible by p^(max(0,k−n)), using v_p(sum of the first p^n powers of a number in 1+pZ)=n. This geometric-sum law follows by factoring into successive p-term sums, each with valuation one. The order bound on the first image is automatic under p u=0.

Now (1+p)^u=1+t with t≡0 mod p^n. For 2≤k≤n+1 we have t²=0 mod p^k. The translation term of the first image raised to 1+p is x((1+p)+p(p+1)t/2)= (1+p)x modulo p^k. On the other side, conjugation gives (1+p)^v x−t y, with t y=0 modulo p^k by the order condition. The images generate exactly when the determinant of their two coordinate pairs modulo p is nonzero: the maximal subgroups of this finite p-group contain its commutators and p-th powers, and its quotient by them is the two-dimensional coordinate reduction. If k≤n, then n≥2 and u is zero mod p. If k=n+1, then y is zero mod p. Thus generation requires x and v units. The remaining conjugation equation is v≡1 mod p^(k−1). Count x,y,u,v freely under these conditions: for 2≤k≤n their counts are (p−1)p^(k−1), p^k, p, p^(n−k+1); for k=n+1 the y count is p^n and v has one choice.

At k=1,n≥2 the group is abelian, the long coordinate of the first image is again p-torsion, and the unit conditions give the stated (p−1)² count. At k=n=1 this is an elementary abelian plane. At k=0 use the units of Z/p^n. Direct checks of the defining relations over all generator image pairs at p=3 reproduced 48,54 for n=1,k=1,2 and 108,486,486 for n=2,k=1,2,3.

## Why the relative reset and ordinary Aut separate

For k≥2 negating the translation generator and fixing b is an outer involutive symmetry: it inverts the nontrivial inner automorphism induced by a, which has order p^(k−1). Thus Aut(Hₖ) contains a nonnilpotent dihedral group. For k=1, take the downward nonzero shear from the long factor to the short factor and invert the short factor; this gives the same obstruction with rotation order p. The [nonnilpotence persistence lemma](euler-tower-fitting-height-persistence.md) rules out every subsequent nilpotent or abelian return, regardless of whether a marked copy of the relative clock can still be read. This is a restriction on these clock factors, not on all nonabelian carrier proposals.
