# The Armstrong wheel Euler law has an everywhere positive smooth density

The [random Euler law for the third-shift orientation](https://github.com/eliottcassidy2000/math/blob/568b9cb65602d88d74a83d6aa2a77902ab63487c/research/armstrong-fixed-shift-wheel-random-euler-law.md) is stronger than atomless: its limiting log-ratio has an **everywhere positive C∞ density**. The smoothing does not come from the rare ±2 collisions. It is forced by two common, closely spaced noncollision readings at each inert prime. Their separation in the log ratio is of order p^−4.

## Two common phases give Fourier decay

Use primes p≡3 mod 8, p≥11. Put B=p²−2p and write z=−h mod p. Avoid z in {0,1,2,−2}, so both orientations pay the third-shift constraint without a collision or an exceptional carry row. By the [exact carry counts](https://github.com/eliottcassidy2000/math/blob/2cf44411449af958cff90f788c4e32eb4f07a43b/research/riemann-armstrong-carry-wheel-product-law.md) their surviving counts are B+1+χ(z) and B−1+χ(z), where χ is the quadratic character. For χ=+1 the ratio is (B+2)/B; for χ=−1 it is B/(B−2). Each case has probability at least a fixed positive constant for all large p. Their two log values have separation

    Δ_p = −log(1−4/B²) = (4+o(1))/p⁴.

Let φ_p(t) be the characteristic function of the full local log ratio. In 1−|φ_p(t)|², compare two independent residues and retain just the ordered pairs from these two cases. This gives

    1−|φ_p(t)|² ≥ 2 w_+ w_− [1−cos(t Δ_p)],

where each w is bounded below. On the prime interval [2|t|^(1/4), 3|t|^(1/4)], t Δ_p stays in absolute value in a fixed compact subinterval of (0,π) for all sufficiently large |t|. Thus each selected prime gives |φ_p(t)|≤ρ<1 uniformly. The [prime number theorem in arithmetic progressions](https://academic.csuohio.edu/soprunov-ivan/wp-content/uploads/sites/93/2023/02/primes.pdf), at fixed modulus 8, gives at least c |t|^(1/4)/log |t| selected primes. Independence therefore implies, already for the sum S over primes in class 3 mod 8 alone,

    |φ_S(t)| ≤ exp(−c' |t|^(1/4)/log |t|)

for large |t|. The other Euler factors have modulus at most one. This bound is integrable after multiplication by any power of |t|, so Fourier inversion gives bounded continuous derivatives of every order for the law of S and for the full law.

## Why the density is positive everywhere

Use primes p≡7 mod 8 in the independent remainder. Both collision choices there still have opposite signs ±1/p+O(p^−2), and the sum of reciprocals over this prime class diverges by the same prime number theorem. Thus the finite-steering and small-tail argument of the random Euler law applies to the remainder with these primes alone, even after holding an arbitrary finite initial block fixed. Prescribe the other finitely many initial factors and bound their random tail by its L¹ estimate. The remainder has full support on R.

The smooth density of S is positive on some nonempty open interval (it is nonnegative and integrates to one). Convolving with an independent law that gives every open interval positive mass makes it strictly positive at every real point. The additive mod-3 constant log(4/5) just translates that density. Hence wheel orientation frequencies for a shift divisible by six are controlled by a smooth full-support limit, not a purely discrete set of signed CRT records.

This is a theorem about candidate local-density ratios, not a density theorem for actual Armstrong primes or their twin/triple correlations.
