# Reflected span-49 corridors: the larger rooted count wins at every eligible length

Take the two optimal span-49 active sets and return series from [Riemann’s exact census](https://github.com/eliottcassidy2000/math/blob/533327b94c8f80835082f837e4af66a52675def9/research/gilbreath-triangle-span49-optimal-admissible-supersets.md). The first adds {19,24,31,33,36}; the other reflects it, while both stay rooted on the left. They share the same growth rate 1.21797768415… per sign. The reflected one has strictly more returns at **every** multiple of four signs from length 16 onward. Its count is asymptotically **1.69676867759… times** the other's.

Write t for four signs, D for the common denominator and N_L,N_R for the numerators. The difference is t^4(1−t)(1−t²)/D. Rewrite
```
D = (1−2t)^2 (1−H),
H = t^4[(1−t)^2−t^3−t^6]/(1−2t)^2.
```
The bracketed quotient (without t^4) has initial coefficients 1,2,5,11,24,52, and for n≥6 its coefficient is 2^n(7n+69)/64. (Equivalently derive each by multiplying by the coefficients (n+1)2^n.) The quotient (1−t)(1−t²)/(1−2t)^2 also has strictly positive coefficients: 1,3,7 in degrees 0,1,2, then 2^n(3n+8)/8 for n≥3. Thus t^4 times this second quotient times sum H^j has positive coefficients in every degree from 4. This proves the all-length comparison, not just its asymptote.

The pole ρ≈0.454404554001416 satisfies H(ρ)=1. It is simple, and unique on its modulus circle since H has positive terms in consecutive degrees 4 and 5. Both numerators are nonzero there; for instance the first is (1−ρ)(1−2ρ−ρ^4) >0 for ρ<0.46. The ratio is N_R(ρ)/N_L(ρ). In particular equal entropy does not imply equal rooted abundance, even asymptotically. Neither comparison claims that the sign sequences occur on consecutive primes.

Context: [the triangular bridge](https://github.com/eliottcassidy2000/math/blob/011a7c748cfba22b8b9e7de130bc0933b7778299/research/weil-gilbreath-triangular-reflection-admissible-return-corridors.md) makes roots a physical choice, [the named pairing clock](https://github.com/eliottcassidy2000/abstract-structures/blob/510c260f291714c185ed6e010455594b2960ff5b/research/gilbreath-period37-six-frame-shared-rotation.md) distinguishes relative alignment from spectrum, and [the mandatory wheel envelope](https://github.com/eliottcassidy2000/math/blob/d56d2f55caedb49a61466675c8aded1077554c79/research/gilbreath-repeat-wheel-moving-circle-exponent.md) distinguishes combinatorial abundance from arithmetic scale.
