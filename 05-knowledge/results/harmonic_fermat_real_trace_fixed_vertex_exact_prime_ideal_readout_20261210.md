# One real vertex reads every later Fermat level

[Shannon's real quadratic bridge](https://github.com/eliottcassidy2000/math/commit/d862bd4d9ac3244cdc3b39b36dc679d95176c8ea) factors the difference to the trace of an eighth root. The entire real dyadic trace tower works in the same fixed coordinate: **the single rational vertex -4/5 tests every Fermat number from F_2 onward**. The test picks one specific real prime ideal above each rational prime divisor and retains its full multiplicity.

Use R=Z[1/2,1/F_j : F_j prime]. For r>=1 let zeta be a primitive 2^(r+2)-th root of unity, K_r=Q(zeta+zeta^-1), c_r=zeta+zeta^-1, and k_r=2/c_r. In the marked graph over the localized ring of integers R_r, the vertices -4/5 and k_r are always admissible. They are adjacent **if and only if F_(r+1) is prime**. This is an exact graph readout, not a proof of primality or compositeness at any unknown level.

## Exact norm identity at a fixed anchor

More generally put x_T=-2T/(1+T²). Since
```
x_T-k_r = -k_r(1+T²+c_r T)/(1+T²),
```
we have
```
N(x_T-k_r) = N(-k_r) (1+T^(2^(r+1))) / (1+T²)^(2^r).
```
Indeed each quadratic factor on multiplying over the conjugates of c_r splits into two linear factors with roots running through all primitive 2^(r+2)-th roots. The minus sign in that factorization permutes these roots. The product is the cyclotomic polynomial T^(2^(r+1))+1. Degrees in this norm are [K_r:Q]=2^r.

Both c_r and c_r-2 have norms of absolute value 2. For instance the monic polynomial for c_1 is X²-2; the next is obtained by substituting X²-2 in the preceding one. Its evaluations at 2 and at 0 have absolute value 2 at all levels (use evenness for the evaluation at 0). Therefore k_r and 1-k_r=(c_r-2)/c_r are units after inverting 2. At T=2, x_T=-4/5 and 1-x_T=9/5 are fixed units over R, and the denominator in the norm is just a power of 5. In the localized ring of integers an element is a unit exactly when its norm is a rational unit, by the adjugate formula for multiplication. Fermat numbers are pairwise coprime, so all the prime factors of F_(r+1) are inverted precisely if this Fermat number is itself prime.

For T=2^(2^h) the same identity reads F_(h+r+1), but admissibility of the rational anchor then requires both F_h and F_(h+1) to be prime. Taking h=0 removes both unknown prerequisites and gives the one fixed anchor for all levels.

## The marked local factor is unique, with no lost multiplicity

Before localizing at unknown Fermat primes, consider the algebraic integer eta=5+2c_r. Its norm is exactly F_(r+1). For an odd prime p dividing this Fermat number, 2 has order 2^(r+2) modulo p. Thus the whole dyadic cyclotomic field splits completely at p: mod p the roots of the defining cyclotomic polynomial are distinct and already lie in F_p. In the real subfield its primes are indexed by pairs of reciprocal roots {a,a^-1}. The readout eta vanishes at the unique pair
```
{ -2, -1/2 },
```
because eta=0 is equivalent to a+a^-1=-5/2, and multiplying that equation by a yields precisely the quadratic with these two roots. Every other real prime above p sees a unit. The unique selected prime has residue degree one, so the identity N(eta)=F_(r+1) gives its valuation **exactly** v_p(F_(r+1)), with no squarefreeness assumption. The edge difference at T=2 is -k_r eta/5, so it has the same marked local valuation at all these primes.

For the failed F_5, the calculation is already explicit: 2^32+1=641*6700417. At r=4, in the real field of degree 16, the edge obstruction is the product of two selected degree-one primes, each with exponent one. Their trace readings c_r are 318 mod 641 and 3350206 mod 6700417. This example is the real counterpart of the [Gaussian diamond's norm mark](https://github.com/eliottcassidy2000/math/commit/32264ae425f5ab13bee9c0be1d4f2779a92eb373), but it selects a single local prime in a higher-rank family for each rational factor, rather than attaching two conjugate interior vertices.

This gives an exact same-frame test of support and multiplicity. The norm identity does not bound how many factors F_(r+1) must have; the connectivity theorem for the rational graph remains logically separate.
