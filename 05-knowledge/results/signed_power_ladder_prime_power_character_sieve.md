# The ninth-power ladder has two independent real-character sieves

[The exact minimum ninth-power certificate](https://github.com/eliottcassidy2000/math/commit/27b1b245c40819beda1204e3cafd3387631085de) uses the signed residues modulo 19. There is a uniform prime-power version; for the ninth rung it gives a second effective filter modulo 27, not merely modulo 3.

Let d be the power and suppose d=ℓ^a(ℓ−1)/2 for an odd prime ℓ and integer a≥0. Set M=ℓ^(a+1). For every integer base x,
    x^d ≡ 0 mod M if ℓ|x,
    x^d ≡ (x/ℓ) mod M otherwise.
Indeed d=φ(M)/2. A unit raised to d is an involution modulo the odd prime power, so it is ±1; its reduction modulo ℓ is the Legendre sign by Euler's criterion and the odd exponent ℓ^a. A nonunit vanishes because d≥a+1. In a d-versus-(d−1) equality the integer sum of these signed symbols has absolute value at most 2d−1<M, so its congruence to zero forces exact equality as integers. In particular the number of bases divisible by ℓ is **odd**: all remaining nonzero symbols must pair with the opposite sign, and the total number of bases is odd. Both the sign census and the odd nonunit census are necessary tests, stronger than just demanding one multiple.

For d=9 there are two such primes: ℓ=19,a=0 and ℓ=3,a=2. Thus the same 17 signed bases must satisfy two independent integer balancing laws. The mod-27 observer is especially simple: signs +1,−1,0 correspond to the residue classes 1,2,0 modulo 3. In the width-32 witness the base 19 supplies its first necessary nonunit; five bases are divisible by 3 across the two sides. These constraints apply to **all** solutions, not just the first.

Exact sieve counts for width 32 with all 17 bases distinct (signed sides of sizes 9 and 8):
    before either filter   13,752,719,323,200
    after mod 19 alone     1,414,394,222,670
    after mod 27 alone     1,554,159,150,720
    after both               156,432,065,340
The counts come from the generating product over bases b=1,...,32 of
    1 + u X^s(b) Y^t(b) + v X^(-s(b)) Y^(-t(b)),
where s,t are the signs for 3 and 19, with extraction of u^9 v^8. Sum over both exponents for the unfiltered count, retain just the corresponding exponent zero for one filter, and retain X^0Y^0 for both. An exact recurrence updates these four integer coordinates for each unused/left/right choice; the filters do not by themselves prove equality of the actual ninth-power sums.

For example the same test works at d=5 for ℓ=11 and at d=7 for no ℓ of the displayed shape; it is a reusable character mark, not a universal construction of higher rungs.
