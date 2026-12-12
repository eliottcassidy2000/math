# Three Pascal deletions at prime-power precision

The [prime-field digit criterion](https://github.com/eliottcassidy2000/math/commit/8272690f31e35d922a854c1d641f3179d5863341) changes sharply after one integral carry. In the linear Pascal tape over Z/p^e, start at P_1=1-X, update by multiplying by 1-X, and permit deletion of any nonzero coefficient after an update. Put P_n=(1-X)^n and n=d+1, where d>=1 is the desired first extinction time. For all e>=2:

- Two deletions never suffice.
- With three deletions, n=2 always works.
- The only other possibilities are p=2, e=2, and n a larger power of two.

In the extra mod-4 cases the three deletes are all at the final time. This is a finite-precision *linear* model, not an odd-modulus version of the absolute-value comparison process.

## Reduction to a single earlier deletion

A nonzero pre-deletion row produced by multiplication by 1-X vanishes when evaluated at X=1, so it cannot have weight one, even over the ring. A budget of three therefore consists of all deletions at the final step or one earlier deletion and two final ones.

It is enough first to analyze e=2. If all deletions are at the final step, reduction modulo p requires weight at most three, so n=p^a or n=2p^a (the second alternative for odd p). For n=p^a with a>=1 the exact interior valuations are a-v_p(j) at j=1,...,p^a-1. This follows from binom(p^a,j)=(p^a/j)binom(p^a-1,j-1), with the last factor a unit by digit factorization. Thus P_(p^a) has exactly p+1 nonzero sites modulo p². For n=2p^a with odd p and a>=1 it has three unit sites plus at least one further nonzero site at p^(a-1): the same binomial identity has valuation one there. At n=2 the untreated row has exactly three sites. This gives the claimed final-only list.

## An earlier nonunit deletion cannot help

With one earlier deletion write the final two-term residual as P_n-c X^j P_l, where the deleted coefficient c was taken from P_(n-l), and l>=1. It is a nonzero binomial with opposite coefficients because its value at X=1 is zero. If c is a nonunit, the residual reduces modulo p to P_n and must have exactly its two endpoints, so n=A=p^a. The ring residual is then a unit scalar times 1-X^A. At X=1, the first nonzero Taylor term of this binomial mod p² has order A/p and valuation one. On the left the first nonzero Taylor term has order l and valuation one, forcing l=A/p. At that time the deleted coefficient is from P_((p-1)A/p); every coefficient at an index divisible by A/p is a unit, by Lucas. Therefore j is not divisible by A/p. But the correction c X^j P_l, because c is a multiple of p, has two nonzero coefficients at j and j+l, both outside the original p² support grid. It cannot cancel the extra grid entries. For A=p there is not even a nonunit coefficient at the required early row.

## An earlier unit deletion cannot help

In that case the first nonzero Taylor term of the left side at X=1 has order l and is a unit. The final binomial's scalar is a unit because its reduction is nonzero. A unit binomial with exponent separation divisible by p has first nonzero Taylor coefficient of valuation one modulo p²: more precisely the order is p^(v_p(separation)-1), by the same valuation formula or by factoring off the prime-to-p part. With prime-to-p separation its first term has order one and is a unit. Consequently l=1, and the correction affects just two adjacent unit values.

The prime-field threshold forces n to be a p-power or a sum of two p-powers. If n=A is a p-power, the correction must cancel one of the two unit endpoints modulo p and create one new unit entry next to it, leaving two units. For odd p there are p-1 extra nonzero p-multiples on the full p² grid, and at most one can be promoted to a unit by that correction. At p=2 and A>=4 the extra central entry is not adjacent to either endpoint, so it survives. The n=2 case poses no extra possibility.

If n=A+B with A>B powers of p, the field row has four unit entries at 0,B,A,A+B. Two must be canceled by the adjacent correction, so B=1 (the only other possible adjacency, A-B=1, also has B=1). For A=p odd, the coefficient at index 2 of P_(p+1) has valuation one, from binom(p+1,2). For A>=p², the coefficient at A/p of P_(A+1) has valuation one: in Pascal's addition formula the first summand has valuation one and the neighbor has valuation at least two. Both indices lie off the four field support sites, so the correction that cancels two unit entries cannot remove this extra term. The remaining edge case p=2,A=2 is P_3=(1,1,3,3) mod 4. At the preceding P_2 the only unit deletions use a boundary coefficient 1; each leaves a remaining 2 in addition to the two field sites. Finally if n=2A with odd p and A>=p, the three unit sites 0,A,2A have no adjacent pair: a two-site correction can cancel at most one of them and must create at least one elsewhere. Thus it cannot leave just two. This proves that no earlier deletion can improve the classification modulo p².

## Higher precision and replay

For e>2, reduction of any putative three-delete history modulo p² yields a history with no more deletes, possibly losing an early delete whose coefficient is divisible by p². Such a lost delete only leaves two at the final layer, insufficient for the untreated p² rows in the surviving list. A genuine earlier p² delete has just been ruled out. Thus the only additional cases to test are p=2 and n=2^a>=4 with final-only deletions. At precision 8 the valuation formula gives five nonzero coefficients, excluding them. The n=2 row always has exactly three.

Exact exhaustive checks for 2<=n<=140 and (p,e)=(2,2),(2,3),(2,4),(3,2),(3,3),(5,2),(7,2),(11,2) cover 1,112 parameter pairs. The replay enumerated every potential earlier coefficient followed by the literal final support count, not arbitrary signed correction terms. The carry is decisive precisely because an earlier deletion must use a coefficient the tape actually has: the two-modulus spectra cannot be reconciled by treating the correction as a free monomial.
