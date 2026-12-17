# Retaining the p = 3 mod 4 correction saves half a logarithm

In the [prime-anchor quarter-wheel bound](https://github.com/eliottcassidy2000/math/blob/83493d2628ff259dd797c0ad3efb7990d599cbe3/research/gilbreath-near-minimum-quarter-wheel-prime-anchor-bound.md), keep the exact local count before rounding it to a quarter. Under the same hypotheses and cutoff z, the fraction of starts with a strict opening of N gaps and span at most 5N²/4+CN is
```
O_C(N² sqrt(log(2z)) · 4^(−π(z))).
```
This replaces the previous log(2z) factor by its square root and uses the same prime-rank anchor charging and Brun–Titchmarsh step.

At p≥7 and p not dividing the nonzero discriminant difference δ, the exact count among all residues is (p−3+χ(δ)+χ(−δ))/4. If p≡3 mod 4 the characters cancel, so even after passing to the larger upper bound that ignores the anchor’s exclusion of zero, the fraction among unit classes is at most (p−3)/(4(p−1)). At p≡1 mod 4 keep 1/4 as before. Define θ_p=(p−3)/(p−1) in the first case and 1 otherwise. The local fraction is bounded by θ_p/4 times an extra factor 2/θ_p if p|δ, since those primes have relative fraction at most 1/2. By [Williams’s Mertens theorem for arithmetic progressions](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf), the product of θ_p over 7≤p≤z is O((log(2z))^(−1/2)): the logarithm of each nontrivial factor is −2/p+O(1/p²), and the reciprocal sum in the class 3 mod 4 is half the total up to O(1).

The increased divisor penalty does not give the gain back. Its average over nonzero δ of size at most K is bounded by
```
Σ_(1≤j≤K) ∏_(p|j, 7≤p≤z) (2/θ_p)
 ≤ K ∏_(7≤p≤z) [1+(2/θ_p−1)/p]
 ≪ K log(2z),
```
by expanding the squarefree divisor product. Here 2/θ_p−1=1+O(1/p), so the difference from the original Euler product is bounded by an absolutely convergent product. There are O_C(N) profiles per δ, and |δ|=O_C(N), so the same density argument now gives the claimed refinement. All constants in small z are absorbed. This says nothing about a fixed start at 2 or whether admissible shapes occur as consecutive primes.
