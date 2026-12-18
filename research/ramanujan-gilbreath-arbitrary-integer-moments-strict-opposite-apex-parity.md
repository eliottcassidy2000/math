# Any fixed number of exact integer moments can miss a strict Gilbreath apex bit

For every r≥1 there are two strictly increasing integral half-offset lists, with the same first and last half-gaps, span, first r exact power sums, and every comparison sign strict and identical, but with **opposite apex parity**. They can agree entry by entry modulo any prescribed finite odd wheel, and their doubled-offset sets can be jointly admissible. The construction uses width less than 12·2^r+2. This is not the ideal integer threshold w−3 at prescribed width w, and it is not a construction of consecutive primes.

The [width-seven strict collision](https://github.com/eliottcassidy2000/math/blob/a458fae534b3b2b32998e796f7b9ef69b1b34f49/research/riemann-gilbreath-width-seven-unit-apex-three-moment-collision.md) and [width-seven modulo-four witness](https://github.com/eliottcassidy2000/math/blob/78f22f3875ac0b13fc267f57108dfebcfbb97962/research/hardy-gilbreath-width-seven-sharp-span-and-mod-four.md) use compact moment pairs, but width seven cannot separate parity. Here a sparse placement solves the sign and parity constraints simultaneously for arbitrarily many moments.

## One guard rule does both jobs

Let P be the smallest power of four at least 3·2^r, and w=P+2. The free site indices are
```
2,5,8,...,3·2^r−1
```
inside 0,...,w. All remaining sites, including 0,1,w−1,w, are common guards. First assign the free sites the skeleton values x_(2+3j)=B+Hj for j=0,...,2^r−1 with H>0. Choose the other sites independently in the open intervals that make the skeleton increasing.

Every potential signed comparison on a window of offset indices [i,i+s] has a linear form whose endpoint coefficients are ±1: after each adjacent subtraction there is just one path from either endpoint. Modulo two, all its coefficients are the row binom(s,l), independent of all signs. Some **guard** has a nonzero coefficient in this linear form. This is immediate if either endpoint is a guard. Otherwise s is divisible by 3 and its least set bit 2^v is a proper submask of s, because a positive power of two is never divisible by three. The interior index i+2^v is not 2 mod 3 and is therefore a guard. Its binomial coefficient is odd by the binary factorization of (1+z)^s. Consequently no possible comparison vanishes identically on the open guard box. Avoid the finitely many hyperplanes, choosing guards with odd denominators. We may now translate both lists by their common first offset; all comparisons stay unchanged.

At the full width the binary mask is instead exactly {0,2,P,P+2}. Of these, only index 2 is free: P=1 mod 3. That is how the same placement lets guards prevent ties without accidentally guarding away the desired apex bit.

## Match all the moments without closing the sign chamber

At free index 2+3j replace the common skeleton value by one of B+Hj and B+Hj+epsilon. In the two lists use opposite choices, dictated by the parity of the number of 1-bits of j. These two sets are the two parity halves of the subset sums of epsilon,H,2H,...,2^(r−1)H, translated by B. Their signed exponential sum factors as
```
exp(Bz) (1−exp(epsilon z)) product_(l=0)^(r−1) (1−exp(2^l H z)).
```
It has a zero of order r+1 at zero, proving equality of all moments through order r. The common guards do not affect the equality. Choose epsilon positive and small with odd numerator and odd denominator, so that both lists stay within the same strict comparison chamber and remain increasing. Clear denominators with an odd integer. Each free offset now differs by an odd integer, so the apex XORs differ exactly because the full mask contains one free position. Pins remain identical. A further common odd scaling realizes every prescribed odd wheel without changing apex parity. Include in this multiplier all odd primes up to 2(w+1) and place the doubled-offset templates at origins separated by a common multiple beyond the span: each small odd prime sees just one residue, 2 sees one residue, and larger primes cannot be covered by the number of marked sites. This proves joint admissibility, not that either template occurs unconditionally in the primes.

An exact BigInt replay checked r=1,...,5 at widths 18,18,66,66,258. It places the skeleton at 2Ki for K=2^64, adds a pseudorandom guard perturbation in [0,K) only at guarded positions, checks its tape is strict, then multiplies the skeleton by 2^(w+1)+1 before adding the 0/1 free perturbations. The last multiplier exceeds the coefficient l1 norm of any signed comparison, at most 2^w. The two tapes, all stated moments, and the opposite parities are then checked directly. Generic existence follows from the guard argument, not the finite pseudorandom replay.

The [modular named-slot theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/e61103e0592987103baff03039d7872dfa436209/abstract-concepts/gilbreath-modular-moments-exact-named-slot-budget.md) identifies which positions the aperture reads, but works with symmetric modular observations. The [Erdős 1033/600 shared-part construction](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/littlewood_erdos1033_600_prouhet_tarry_escott_shared_part_20261212.md) instead uses exact root moments. The new step is to place a finite-difference moment block in a residue class avoiding every two-endpoint sign obstruction while meeting the final Lucas mask exactly once.
