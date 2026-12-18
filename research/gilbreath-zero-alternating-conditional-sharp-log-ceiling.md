# The zero-alternating Gilbreath ceiling is sharp under Dickson

The [exact next-prime phase law](https://github.com/eliottcassidy2000/math/blob/aa2832bf192eba434ce262700ee924775925106b/research/gilbreath-zero-alternating-plateau-exact-next-prime-phase-law.md) gives the unconditional upper bound (2+o(1)) log H for the zero-alternating rail with cap H. Under Dickson's conjecture for finite admissible families of linear forms, the constant **2 is sharp for actual consecutive-prime gaps**. No uniform prime-tuples conjecture in the tuple size or the height is needed.

## Two independent prime banks, not the product of both in one register

Let p≥5 be prime. Put

    W = product of odd primes less than p,
    Q = 3 · product of primes q with p ≤ q ≤ 2p,
    h = Q,   t = W ceil(3Q/W),   b = t−h.

Then b≥2h, and log W=(1+o(1))p and log Q=(1+o(1))p by the prime number theorem. In particular H=b satisfies log H=(1+o(1))p: the two banks set separate parameters and we pay the maximum of their sizes in the cap, not their product.

Take a window of L=2p−3 half-gaps in the word (h,h,b,b) repeated, positioned as follows. The p-clock has h≡0 mod p. If p divides t, its four offsets are all 0 mod p and any window works at this prime. Otherwise the exact phase law with u=1 gives a rotation and a starting residue avoiding p for L half-gaps. Use that rotation for the whole construction.

Write D for the offsets of the L+1 endpoints in prime units from the first endpoint. We verify admissibility of D:
- At 2 all offsets are even.
- At 3 both h and t are divisible by 3, so all offsets are 0.
- At an odd prime below p, t vanishes and the offsets lie in a translate of {0,2h,4h}. There are at most three classes.
- At every p≤q≤2p, h vanishes. The p case is already handled. If q∤t, the q-law at u=1 gives a surviving window of 2q−3 gaps, but we also need it at a *specified* phase. The longest window starts at some phase; any specified phase is reached within its first three gaps. Hence the specified phase permits at least 2q−6 gaps. For odd q>p, q≥p+2 gives 2q−6≥2p−2>L. If q|t all offsets coincide.
- Every prime greater than 2p sees fewer endpoints than residues.

Thus D is admissible. The four-gap quarter-turn offset and the ordinary count of endpoints both matter: the extra space at q>p absorbs the marked phase, instead of silently choosing a new rotation at each prime.

## Upgrade from prime endpoints to consecutive primes

For each integer d strictly inside the span that is not a required endpoint, choose a fresh distinct prime ℓ_d greater than the entire span and than 2p. Impose n≡−d mod ℓ_d and combine the conditions by CRT into one arithmetic progression n=n₀+Mk. No required endpoint is divisible by any ℓ_d because its offset differs from d by a nonzero integer of smaller absolute value. For primes not dividing M, the forms n₀+Mk+e, e∈D, remain admissible since M is a unit. Dickson now gives arbitrarily large k for which all required endpoints are prime. Every intermediate location is composite, being a multiple of its assigned ℓ_d larger than ℓ_d itself. Hence this really is a consecutive-prime run.

It follows that for caps H=b along this family, actual zero-alternating high plateaux conditionally reach (2−o(1)) log H. This does not show the existence of any corresponding infinite prime tape or establish Gilbreath. Instead it shows that even under Dickson, the unconditional local log-ceiling constant cannot be tightened: a proof of the leading boundary must use more than a shorter bound on this particular plateau.
