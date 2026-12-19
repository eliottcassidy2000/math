# One extra unit of range breaks the Gilbreath single-impulse ceiling

The [minimum-range result](https://github.com/eliottcassidy2000/math/blob/51a5f2d7f73fb1d7c6b7715fe5cc361c96b64acf/research/littlewood-gilbreath-minimum-range-one-prime-impulse.md) bounds a positive q-divisible run at depth 3 by four cells when the original half-gap range is q and 3∤q. Raising the allowed range by exactly one already breaks the ceiling on actual consecutive primes, and it permits arbitrarily long *admissible* runs at the same depth.

## Unconditional prime witness

Start at 244547. The consecutive primes up to 244619 are exactly
```
244547,244553,244561,244567,244583,244589,244597,244603,244619.
```
Trial division through sqrt(244619) verifies both the marked primes and all gaps. The half-gap board is (3,4,3,8,3,4,3,8), of range 5, and the next three rows are
```
1,1,5,5,1,1,5
0,4,0,4,0,4
4,4,4,4,4.
```
Thus q=4 already gives five cells. An exact sieve of primes through ten million found this as the only depth-3 five-cell window with range q+1 and q≥2, 3∤q. This is a finite uniqueness check, not global uniqueness.

## Arbitrary lengths in the wheel and conditional prime realization

Fix any q≥2 with q≡1 mod 3. Repeat the four half-gaps (a,a+1,a,a+q+1). The first two cyclic rows are (1,1,q+1,q+1) and (0,q,0,q); the third is constantly q. Truncation gives arbitrary lengths L in that row. The ordinary period is 2(4a+q+2).

For N marked positions (N=L+4), choose a>0 with a≡0 mod 3 and 4a+q+2≡0 mod p for every prime 5≤p≤N, by CRT. Modulo 3 the period is also zero, and the within-period ordinary positions occupy only two residues: the half-gap steps are 0,1,0,−1. At each p≥5 in the wheel the period is zero, so only four residues can occur. Modulo 2 all positions are even, and at p>N the N marked sites cannot cover all residues. This is full admissibility, not just survival of a prespecified finite wheel.

To make all interlopers composite under [Dickson's prime-tuples conjecture](https://dms.umontreal.ca/~andrew/CEBBrochureFinal.pdf#page=4), choose one distinct guard prime larger than the total span for each unmarked offset t. Force the translated origin to be −t modulo its guard prime. No marked site is zero at a guard prime, since its distance from the unmarked offset is nonzero and smaller than that prime. Take one CRT origin and translate by multiples of the product of the guard primes. The resulting marked linear forms are admissible: the guard primes have been handled, and the other primes see all translations of the original admissible tuple. Dickson would give infinitely many consecutive-prime realizations for each fixed length L. No unconditional arbitrarily-long prime statement is made.

The sharp hypothesis here is the *range*, not an absolute cap on half-gaps. A long periodic example still has a cost: K+1 marked primes at the same phase of K periods form an arithmetic progression. If those primes exceed K+1, every prime p≤K+1 divides the ordinary period. Thus a fixed absolute gap cap bounds K via the primorial, even though a fixed range does not bound it conditionally.
