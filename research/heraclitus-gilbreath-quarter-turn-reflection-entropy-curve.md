# Exact binary entropy in the reflected quarter-turn endpoint wheel

For the all-wheel quarter-turn tape, Cauchy's [reflected endpoint law](https://github.com/eliottcassidy2000/math/blob/01ceb0d912a665d77ddaaa912d270dfb1ff4ba1b/research/gilbreath-all-wheel-eighth-turn-reflection-clock.md) interlaces four named phases as
P_A(k)=A+3990+1995(k+1)(k+2), k≥0. His GRH ceiling is pointwise. The following is instead an **unconditional counting bound** on the actual starting integers, with the exact survival asymptotic for this one truncated wheel.

Let X→∞, K/log X→λ>0, and require all P_A(k), 0≤k<K, to be prime. For A in [X,2X), the number of such starts is at most

    X exp{−[H(min(λ,1/2))+o(1)] log X / log log X},

where H(b)=−b log b−(1−b) log(1−b). The same expression is an **asymptotic on the logarithmic scale** (upper and lower) for starts passing the wheel consisting of good primes up to (1+o(1))log X with product o(X), as constructed below. In complete-block units K=4L, so the wheel curve saturates once L/log X reaches 1/8. This numerical 1/8 is a cutoff for the leading density cost at logarithmic run length, not the GRH pointwise ceiling at squared-log length.

## Exact finite crossing law

Exclude the fixed primes dividing 2·1995. For a remaining odd prime p the number of forbidden start residues is exactly

    ν_p(K) = min(K,(p−1)/2) + 1_{K≥p−1}.

Two nonnegative indices share a forbidden start residue precisely when they are equal or sum to −3 modulo p. The initial (p−1)/2 indices 0,…,(p−3)/2 are distinct orbit representatives, including the fixed point of reflection. The only orbit they miss is {p−2,p−1}; it appears first at index p−2. This accounts for every alias and agrees with the earlier single backward value A+3990. Checked against expanding exact residue sets for all good p<250 and 1≤K≤2p (11,588 checks).

## The CRT count and the entropy integral

Take the largest initial product Q of good primes with log Q≤log X−sqrt(log X), and call its last prime Y. The prime number theorem gives Y∼log X and Q/X≤exp(−sqrt(log X)). In particular the CRT survivor count in [X,2X) is exactly

    X (1+O(Q/X)) ∏_{good p≤Y}(1−ν_p(K)/p).

Each allowed residue class contributes X/Q+O(1), and there are Q times the displayed product many allowed classes. All actual prime-endpoint starts survive: P_A(k)≥X, whereas the wheel primes are O(log X). The relative error formula is on the wheel's count, not the actual-prime subset.

Uniformly in good p the local log cost differs from −log(1−min(K/p,1/2)) by O(1/p), since ν_p differs from min(K,p/2) by at most a constant. Even the elementary harmonic bound over all integers shows total error O(log Y)=o(Y/log Y). Scale p by Y. The bounded function −log(1−min(λ/t,1/2)) extends continuously to t=0 and uniformly approximates the version with K/Y in place of λ. The PNT applied to subintervals of [0,Y], then ordinary Riemann approximation, gives the main log cost

    (Y/log Y) ∫_0^1 −log(1−min(λ/t,1/2)) dt.

For λ≥1/2 this is (Y/log Y)log 2. For 0<λ<1/2, the integral is
2λ log 2 + ∫_{2λ}^1 log(t/(t−λ)) dt = H(λ); use the antiderivative t log t − (t−λ)log(t−λ). Thus the same fixed reflection that improves the earliest-root bound also makes the ensemble cost saturate at one bit per prime to leading order. The entropy identity is a counting result, not independence of actual primality across endpoints.

## Structural comparison

The archived [Prouhet switches](https://github.com/eliottcassidy2000/math/blob/d06400e3848df20d82abd5475d2fcc024c3fa80c/research/heraclitus-prouhet-universal-third-moment-sharp-24-marks.md) hide differences by exact moment cancellations. Here the reflection hides differences by orbit coincidence, and the initial prefix sees one forbidden start residue per new orbit. The count uses these exact residues rather than replacing the four named phases by independent constraints. The remaining gap is to control congruences at primes for which the combined CRT period exceeds X, or obtain a uniform start-specific exclusion. The result neither asserts consecutivity for surviving endpoints nor addresses arbitrary Gilbreath tapes.
