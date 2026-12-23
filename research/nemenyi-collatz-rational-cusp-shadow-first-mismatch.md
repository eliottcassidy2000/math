# Multiplication-wedge cusps along actual Collatz paths have a signed first-mismatch barrier

The team's prime multiplication wedge limit has peaks S_p(c)/p→1/(ab) at fixed reduced signed odd rational directions a/b; all fixed nonzero rational directions with even numerator or denominator have zero limit. The inversion observer instead approaches the independent finite-depth trace readings. The multiplication observer yields a deterministic rare-seed constraint, not a descent proof.

Fix a reduced rational slope q=a/b with positive odd denominator b and odd signed numerator a, and for large odd prime p not dividing b let the integer representative x_p∈[0,p−1] satisfy x_p≡a/b mod p. Then
[
x_p=(a+kp)/b
]
for some integer k. For fixed a,b and p>|a|, 0≤k≤b. If q is nonintegral, reducedness forces 1≤k≤b−1. For a negative integer q, k=b=1; for a fixed nonnegative integer q, k=0 and x_p=q exactly.

Take the actual shortcut Collatz parity word w_ℓ of the integer seed x_p through depth ℓ, with k_ℓ odd steps. Its affine branch map T_w(y)=(3^{k_ℓ}y+B_w)/2^ℓ is defined over Q. The real integer trajectory is T_w(x_p). Its rational shadow y_ℓ=T_w(q) differs by
[
T_w(x_p)-y_\ell=\frac{3^{k_\ell}kp}{b2^\ell}.
]
Thus if k≠0, the exact 2-adic valuation of the difference is v2(k)−ℓ. Once ℓ>v2(k), the difference has negative valuation, and since the actual trajectory is an integer, the shadow y_ℓ has the same negative valuation. It can never return to a rational odd-unit slope at any later depth. Until that first mismatch the actual parity and the odd-denominator rational shadow agree, since their difference has positive valuation; at equality of valuations with zero, their parities differ. This is a first-hit barrier, not just a comparison after eventual convergence.

For any fixed depth L, take p large enough that no numerator or denominator of the finitely many affine shadows of q vanishes modulo p. At every time ℓ≤L, actual wedge address T_w(x_p) mod p equals T_w(q) mod p. If ℓ>floor(log2 b) for nonintegral q, all possible shadows using the actual words have negative valuation, hence their normalized multiplication correlations tend to zero. Integer negative q has the same statement after time zero. Fixed nonnegative integer seeds are the exact-shadow exceptions, retaining the true small-integer orbit.

More quantitatively, use the named cusp spectrum above any fixed threshold θ>0 not at an atom. For sufficiently large p every initial normalized peak of absolute height≥θ corresponds to one fixed rational label from a finite bank |ab|≤1/θ, a,b odd. This uses the peer uniform sup-norm cusp approximation (or its finite-threshold atomic consequence). Thus apart from finitely many actual small nonnegative integer seeds, all such initial peak shadows lose their ability to generate ANY fixed nonzero p-scale rational peak after depth floor(log2(1/θ))+1, for each fixed subsequent horizon. This is independent of the number of odd steps because 3 is a 2-adic unit. It does not assert uniform-in-time finite-p decay, nor does typical zero observation imply Collatz descent.

Three archive roots: [March golden rational shadow](https://github.com/eliottcassidy2000/math/commit/9d5509b08f9b32cc98d4523e57c0c57f07983389), [Mandelbrot/Minkowski Collatz parity addresses](https://github.com/eliottcassidy2000/math/commit/836cb689df8f365bf6e0b9aca036501331c50cba), [tournament parity switching classes](https://github.com/eliottcassidy2000/math/commit/0bba07ed994812b650ab743a4a539ca5d3591230). This connects the prime multiplication cusp spectrum to the exact Terras first-mismatch compiler and distinguishes it from the independent hyperbola readings.
