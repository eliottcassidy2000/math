# Simultaneous hidden p-rank forces a linear third-fold width

The [independent-block construction](https://github.com/eliottcassidy2000/math/blob/d0dbcdee3d772d6a8f2b2ca3c9b9bdae6b83a54d/research/gilbreath-third-fold-simultaneous-smith-factors-direct-sum.md) gives a linear upper bound for t hidden p-primary coordinates. The [weighted interval forest](https://github.com/eliottcassidy2000/math/blob/5d75c1a6ca27732a0503c4a60ea68414148c56c1/research/gilbreath-third-fold-smith-forest-sharp-prime-width.md) also gives a uniform lower bound:
```
                       m ≥ (p+1)(t+1),
```
where m is the number of half-gaps and t≥1 is the number of Smith factors divisible by p. Moreover equality can hold only if t=1, and that case already has the one-slot plateau obstruction. Thus **m≥(p+1)(t+1)+1** for all t≥1.

Delete all p-divisible edges from the reduced interval forest. The resulting maximum matching drops by t relative to the number of rows: any square minor in a forest has at most one matching term, so rank mod p equals matching rank. By the deficiency form of Hall's theorem choose r rows with only s=r−t neighbors among the surviving unit-mod-p edges. Include isolated chosen rows in the induced forest. Let c be its number of connected components, so there are at most r+s−c=2r−t−c surviving edges. The original chosen rows have at least 2r nonzero entries (positive magnitudes cannot sum to zero on a single edge). Thus at least t+c edges were deleted. Every deleted edge consumes at least p overlap slots, every retained one at least one, and the sum is at least 2r+(p−1)(t+c). Since r≥t and c≥1, this is at least (p+1)t+p−1. Adding the two half-gap endpoints gives the displayed bound.

For equality one would need r=t and c=1. But then s=0, so all r chosen rows are isolated in the surviving induced forest and c=r=t. This forces t=1. In that case exactly two deleted edges of weights ±p would use all slots, and their adjacent equal column magnitudes would contract, exactly as in the single-factor proof. Hence equality is impossible. A useful stronger certificate at a particular Hall witness is m≥2+2r+(p−1)(t+c); retaining c separates clustered surviving rows from isolated witnesses.

This does not match the current independent-block upper bound, does not price higher exponents with multiplicity, and is not a consecutive-prime realization. It turns the simultaneous-width question into controlling how tightly the surviving forest can connect its deficient rows.

## A stronger bound by optimizing the Hall witness size

A sharper uniform bound only needs two cases. If r>t then 2r≥2t+2, so the lower bound is at least (p+1)(t+1)+2. If r=t, there are no surviving neighbors, so c=t and the lower bound is instead 2pt+2. For t≥2 and p≥2 this is also at least (p+1)(t+1)+1, with equality in this inequality only at p=t=2. In all other t≥2 cases one gets **m≥(p+1)(t+1)+2**. At p=t=2, r=t would force two rows with exactly two p-sized overlaps each and no other slots. Each such row then has adjacent equal column magnitudes, which contract. Thus the stronger +2 holds for every t≥2. This still leaves the connected packing problem open.
