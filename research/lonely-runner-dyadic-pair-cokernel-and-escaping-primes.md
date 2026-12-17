# The pair-read cokernel and the primes that escape up the dyadic tower

The [all-scale exact degree theorem](https://github.com/eliottcassidy2000/math/blob/efbba9e8408449aa898e64e39c61dafcede8ddee/research/lonely-runner-dyadic-exact-continuation-degree-class-number-ratio.md) identified the normalized determinant with a relative cyclotomic class-number jump. It also gives an exact module, not just its order. The prime divisors of these jumps cannot stay in a fixed list; in fact every obstructing prime at grid N is greater than √N/2−1.

## Full pair bank loses only one copy of the quarter-band module

Set n=N/4, m=n/2, and R=Z[X]/(X^m+1). Let F be the quarter-band sign polynomial, and set G=(1−X)F/2 as an element of R, which is integral since (1−X)(1+⋯+X^(m−1))=2 in R. Let L₂⊂Z^n be the row lattice of all available reads involving at most two guards. Then, as an abelian group,

    Z^n / L₂ ≅ R / (G).

Over Z localized at an odd prime p, changing indicators to signs is invertible for the filtered span. The degree-one terms are shifts of the odd sign polynomial and the constant. All degree-two sign products are even under the half-turn, so they add nothing to the odd summand. Those products span the whole even summand: the [short-slice proof](https://github.com/eliottcassidy2000/math/blob/eb9e80bedfd451296088ce2ffe3105d99b1feb2f/research/lonely-runner-dyadic-cubic-continuation-all-scales.md) shows that more than half the odd modes survive, so pairs fill every even mode mod p, and then Nakayama gives equality over Z localized at p. The odd sign shifts span (F) inside R via the negacyclic shift. Here (F)=(G) since 1−X has norm 2. At 2 the [pivot read bank](https://github.com/eliottcassidy2000/math/blob/0295331a78cdacbf1481a920bbc5b74bcb9ccb39/research/lonely-runner-pivot-continuation-tensor-no-dyadic-smith-loss.md) has no defect, and G is a unit in R localized at 2 by its nilpotent formula mod 2. Both quotients are finite and the local modules agree at every prime. This is the full-bank cokernel, not the two copies left by the particular square pivot bank and not an assertion that the cokernel is the cyclotomic class group.

At p odd, the reduction X^m+1 has distinct roots. Its irreducible factors all have degree f=ord_n(p); Hensel lifting splits the p-adic ring into unramified factors of this degree. Hence **each positive p-adic Smith exponent occurs with multiplicity divisible by f**. In a factor where G has local valuation a, the contribution is (Z/p^a)^f. Under the Fourier dictionary these are the valuations of L(0,ψ)/2 on the Frobenius orbits of primitive odd characters, since the remaining multipliers are units at odd primes. A determinant alone retains their sum, not this distribution.

## A quantitative escaping-prime law

Use the [fixed-prime block argument](https://github.com/eliottcassidy2000/math/blob/1f6be202b1992d5ed01ade5a4d0f7b74d23404aa/research/lonely-runner-dyadic-continuation-universal-triple-frobenius-block.md): write N=2^h, take q=p when p≡1 mod 4 and q=p² otherwise, and s=v₂(q−1). When h≥2s, the zeroth Frobenius slice of the actual signs becomes an additive half-interval and none of its primitive Fourier values vanish. Thus a bad p must have h<2s. If p≡1 mod 4, then p−1≥2^s>√N. If p≡3 mod 4, then p+1≥2^(s−1)>√N/2. In particular:

* At least one prime obstructs at each N≥64, by the exact degree theorem, and **all** those primes exceed √N/2−1.
* For any finite list of primes, after any dyadic N with √N/2−1 at least its largest prime, that list cannot contain a pair-read obstruction. There must instead be a new prime outside it.
* This is a Zsigmondy-style escape statement, not a primitive-prime claim for every successive layer: one prime may obstruct several nearby layers before it exits.

This separates the stable integer obstruction from its locally disappearing prime shadows. Triple continuations recover the full ledger even as the obstructing primes escape. It is not a statement about unbounded Lonely Runner times.
