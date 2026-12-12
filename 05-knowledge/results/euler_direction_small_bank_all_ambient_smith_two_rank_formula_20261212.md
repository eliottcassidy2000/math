# For at most p directions, two field ranks determine all Smith factors in any dimension

The [integral index theorem for small direction banks](https://github.com/eliottcassidy2000/math/commit/5ba4c951f47550c0ab59948ddd1bbd58dfd47d25) combined index and first-digit rank only in ambient dimension three. There is a uniform reason those two ranks still suffice in every dimension d≥3: all the Smith exponents lie in the three slots d−3,d−2,d−1.

Write L for the integral point augmentation lattice, M for the direct sum of the k single-marginal augmentation lattices, and A:M→L, B:L→M for pullback/sum adjoints, so BA=p^(d−1)I. Put r=k(p−1), a=rank_Fp A, b=rank_Fp AB. Then including trivial invariant factors so that there are r slots, the complete formula is
```
exponent d−1 : b
exponent d−2 : k−1 + 2a − 2b
exponent d−3 : r−k+1 − 2a + b.
```
Here "exponent e" means cyclic factor Z/p^e. Both a,b can be computed from the homogeneous evaluation blocks in the cited note, with no point-board Smith reduction.

**Proof of the three-slot restriction.** Give all lattices their inherited dot products, let U=A(M_Q), K=L∩U and K'=L*∩U, and write P=p^(d−1). The direction separation argument in the index theorem gives A^−1 K' ⊂ p^−1 M for k≤p. Also B(L)^*=A^−1 K' directly by adjointness and rational injectivity. Dualizing implies B(L) ⊃ p M* ⊃ pM. In the marginal coordinates the gluing quotient is
```
B(L) / (P A^−1 K).
```
Its denominator satisfies
```
P B(L) ⊂ P M ⊂ P A^−1 K ⊂ p^(d−2) M ⊂ p^(d−3) B(L).
```
Thus every exponent is between d−3 and d−1. The multiplicity of d−1 is the rank mod p of the projection numerator AB (identify the quotient with its image after reducing AB modulo P). The index theorem says the sum of exponents is (d−3)r+k−1+2a. Those two facts give the stated multiplicities. This also proves directly that the two less obvious rank combinations in the display are nonnegative.

**Beyond k=p: a quantitative depth bound.** Even without the one-digit hypothesis, isolating a marginal by k−1 cyclic differences puts A^−1 K' in p^(−s)M for s=max(1,ceil((k−1)/(p−1))). The same dual argument bounds every gluing exponent below by d−1−2s when this is positive, and above by d−1. The bound by powers of p is only a coarse version of the actual cyclotomic uniformizer budget. It gives a precise reason that small sets of perspectives cannot create an arbitrary variety of integral digits, even as ambient dimension grows.

These are finite congruence and saturation statements, not any global height estimate for absolute shtuka.
