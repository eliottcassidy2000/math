# Almost full five ramps in logarithmically short cap intervals

[Hadamard’s localization](https://github.com/eliottcassidy2000/math/blob/c7281912e216f8d21645a2da641fa863a7b90587/research/gilbreath_five_ramp_dyadic_shifted_gaussian_sieve_20261214.md) makes Kaczynski’s near-full five-ramp caps abundant in each fixed proportional interval. Here the interval can shrink with X. Write
    γ = 1/2 − 1/[e(2−log 2)] = 0.2184997…
from Iwaniec’s quantitative half-dimensional sieve. Fix ε>0 and 0≤A<2γ. For all sufficiently large X, every interval [X,X+X/(log X)^A] contains
    ≫_(ε,A) X/(log X)^(3/2+3A/2)
distinct even caps B supporting at least (5/2−ε)B wheel-admissible cold comparisons and a first hot half-height of 4. In particular A=1/3 gives intervals of length X/(log X)^(1/3) and ≫X/(log X)^2 caps in each. These are admissible shapes, not starts of actual consecutive-prime runs.

## Set up a moving half-sieve threshold

Use the fixed congruence class for the parameter prime P in [Kaczynski’s five-ramp construction](https://github.com/eliottcassidy2000/math/blob/f2d36d5a26f7e22d6855e68299bda0b73f097e45/research/gilbreath_five_ramps_unconditional_full_coefficient_shifted_primes_20261214.md), choosing its fixed peak ratio for ε. The equivalent cap is B=P+3; the target n=(P+6)/5 is odd, is 1 mod 4, and is coprime to the finitely many inert primes in the fixed progression modulus and to 3. Incorporate 5 and the required two-adic class in the fixed prime progression modulo E, using the same admissible Gaussian pair as in [Fuchs–Hsu–Rickards–Schindler–Stange](https://www.math.ucdavis.edu/~efuchs/PrimitiveShiftedPrimes.pdf). Every permissible inert prime outside E and 3 imposes one unit class on P modulo that prime. Hence for d an allowed squarefree inert product, the sequence of n associated with P in the cap interval shifted by −3 has local density 1/φ(d).

Let L=log X, H=X L^(−A), D=√X/L^U for fixed U sufficiently large for Bombieri–Vinogradov, s=1+δ, δ=c L^(−A), and z=D^(1/s). The constant c>0 will be small but fixed. Writing the interval count as the difference of endpoint counts gives a summed absolute distribution error O(X L^(−K)) up to moduli E D for any fixed K, by choosing U sufficiently large. The main mass is ≍H/L; this retains interval length rather than differencing cumulative lower estimates.

Apply [Iwaniec, The Half Dimensional Sieve, Theorem 1](https://matwbn.icm.edu.pl/ksiazki/aa/aa29/aa2914.pdf#page=3). Its dimension condition follows from the fixed mod-four prime number theorem: for inert primes with finitely many excluded, ω(p)=p/(p−1), and the log-weighted sums of ω(p)/p or ω(p)/(p−ω(p)) are one half the interval log-mass plus O(1). The lower factor is a positive constant times √δ to first order and the stated additive error in that factor is O((log z)^−γ), **uniform down to s=1**. Since A/2<γ the error is smaller than √δ. The Mertens factor is ≍L^−1/2 and the distribution error can be absorbed. Thus the count after removing inert factors below z is
    ≫ H L^(−3/2) √δ = √c X L^(−3/2−3A/2).

## Bound the two-inert-factor exception uniformly

Since n is odd and 1 mod 4, its number of inert factors with multiplicity is even. Four survive only if z^4≤O(X), which is false for small c and large X. The bad alternatives are n=m p q, where z≤p≤q are inert and m has only split prime divisors. Bound them on the **entire** range P≤2X, not merely in the short interval.

Put U_0=2X/z². Then m≪U_0, z≤p≤√(2X), and q≤2X/(mp). For each m,p the two linear forms q and 5mpq−6 must both be prime. Uniformly for Y=2X/(mp)≥z, the usual two-form upper sieve gives
    O(Y/(log X)^2 · J(5mp)),   J(a)=∏_(ℓ|a, ℓ≥5) (1+1/(ℓ−2)).
The exceptional prime 3 is a bounded local factor. For clarity this uniform estimate also follows from [the elementary orthogonal Selberg square](https://github.com/eliottcassidy2000/math/blob/80f566328548cbbb8eb53f41d2f049fcee924dd1/research/gilbreath_actual_prime_cold_tail_selberg_projection_20261214.md): sieve only 5≤ℓ≤Y^(1/40) with at most two forbidden residues, at least one. Truncate its divisor support at Y^(1/4); under the normalized divisor mass the mean log d is at most (1/20+o(1))log Y, so Markov retains a positive fraction of mass. The uncentered coefficients are O(polylog Y); the summed CRT error is O(Y^(1/2)polylog Y) because the local counts are at most 2. The product bound is ≪J(5mp)/(log Y)^2. Both prime values being counted exceed the small sieving cut, and log Y≍log X. Thus no upper-sieve constant grows with the coefficient 5mp.

The log-width relation is log U_0=O(δL+log L)=O(δL), since A<1. The prime reciprocal sum over z≤p≤√(2X) is O(δ) by Mertens with O(1/L) error, since the two endpoint logs differ relatively by O(δ). The factor J(p) is bounded. The remaining harmonic sum satisfies
    ∑_(m≤U_0, all prime divisors split) J(5m)/m ≪ √log(2U_0) ≪√(δ L):
bound it by its Euler product over split primes through U_0, whose local factors are 1+1/ℓ+O(1/ℓ²), using Mertens in the split class. Therefore the entire two-inert-prime exception is
    O(X L^−2 · δ · √(δ L)) = O(c^(3/2) X L^(−3/2−3A/2)).
No implicit constant here depends on c once c is fixed and X sufficiently large. Choosing c small in terms of the fixed progression makes the bad count less than half the lower main term. An odd n with only split factors has a primitive Gaussian representation, by putting each rational prime’s full exponent on a single Gaussian conjugate. These surviving P therefore give exactly the parameters required for the admitted caps. The bound makes no claim beyond the A<2γ error range for this proof.

## Three archive draws

- [Primitive Pythagorean fibers of endpoint tournaments](https://github.com/eliottcassidy2000/math/commit/f18780daea94f262eb1b7d6fd174015e2657ea86) suggested retaining the primitive Gaussian certificate instead of a bare norm value.
- [The 3-adic Sierpiński tournament](https://github.com/eliottcassidy2000/math/commit/f961a47a060a6c6081334a64281088f1388e775b) distinguishes the modulus carrying a marked address from the local branching rule. Here the fixed progression and the moving sifting threshold have different jobs.
- [Lucas summands and the Zeckendorf boundary](https://github.com/eliottcassidy2000/math/commit/e992a76d60dac6308eecc55ff4983922f50751b4) suggested isolating exceptional factorizations as a separate family before pricing their weight.
