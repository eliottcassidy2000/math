# Powerful-block local law through a power range of thresholds

The [sharp Euler-product tail for Erdős 367 and 935](https://github.com/eliottcassidy2000/math/blob/e8d8b9e37c578179e301e42943b838460061c0b9/research/erdos-367-935-local-powerful-block-tail-law.md) initially used a logarithmic range of uniform empirical approximation. For fixed block length k, the joint law of (P_k,Q_k) over n∈[X,2X] is in fact within **O_(k,ε)(X^(−1/4+ε)) in total variation** of the joint marked p-adic law. In particular for any fixed δ>0, both sharp tail asymptotics from that note hold for Y→∞ with Y≤X^(1/2−δ). This does not control every start or the thresholds around X².

## Invert by powerful divisor rather than all small-prime digits

The ratio Q_k/P_k is the [exact periodic seam](https://github.com/eliottcassidy2000/math/blob/83e8ea6cd43f5b51d1742c5c8937a79b180cb039/research/erdos-367-935-exact-prime-seam-and-density-bound.md), so fix a residue class modulo R=∏_(p<k)p². On this class a bounded test f(P_k,Q_k) is a bounded function of the vector (B₂(n+i))_(i<k). On the poset of powerful divisors, write the exponent levels at each prime as 0,2,3,4,… . Invert on the product of the k site posets. The resulting coefficient g(d₀,…,d_(k−1)) gives
```
f(P_k,Q_k)=Σ_(d_i | n+i, d_i powerful) g(d₀,…,d_(k−1)).
```
An exponent level contributes only itself and its immediate predecessor in the Möbius inversion, including the step from 2 back to 0. If |f|≤1, then |g|≤2^(Σ_i ω(d_i)). For fixed product D=∏d_i, the number of factorizations into k ordered powerful d_i and the coefficient bound are both O_(k,ε)(D^ε), by the elementary fixed-order divisor bound. The product D itself is powerful.

A compatible marked tuple of divisibilities has pairwise gcd(d_i,d_j) dividing |i−j|. Thus lcm(d_i)≥D/C_k for a fixed constant: for instance compare p-valuations with the product of all pairwise gcds. Adding the residue condition mod R can only increase the modulus. The uniform p-adic law assigns this tuple and class probability either zero or 1/lcm(R,d₀,…,d_(k−1)), using the very same marked address at repeated primes. Hence the limiting-law contribution from products D>Z is O_(k,ε)(Z^(−1/2+ε)), using the powerful-number count and partial summation. In particular the infinite inversion is absolutely summable in expectation.

For D≤Z each actual congruence pattern differs from the corresponding stationary probability by O(1/X), even if the CRT modulus is larger than X. Summing the coefficients over powerful products gives a total error O_(k,ε)(Z^(1/2+ε)/X).

## Control the actual tail with a first-crossing divisor

Take Z≤sqrt(X). If some B₂(n+i)>Z, the single-divisor tail bounds the number of such starts by O_k(X/sqrt(Z)). Otherwise, if P_k>Z, stop the product of successive B₂ values the first time it exceeds Z. The marked tuple thus obtained has powerful product D in (Z,Z²] and satisfies the exact corresponding divisibilities. This is the [marked CRT stopping argument](https://github.com/eliottcassidy2000/math/blob/ca3de57b28306451b13275a1eb9270a1fa5edc54/research/erdos-367-935-unconditional-exception-set-three-quarters.md), at a variable threshold. Since D≤Z²≤X, the count per compatible tuple is O_k(X/D), including the endpoint error. Summing gives
```
#{n∈[X,2X]: P_k(n)>Z} ≪_(k,ε) X Z^(−1/2+ε).
```
For each such n, the sum of the absolute inversion coefficients on all actual divisors is O_(k,ε)(X^ε), because each d_i divides a fixed integer of size O(X), and its weight is bounded by a fixed-order divisor function. The discarded empirical tail therefore contributes O_(k,ε)(X^ε Z^(−1/2+ε)). Set Z=sqrt(X); adjust the epsilon constants and sum the finitely many residue classes modulo R. This bounds the difference for every |f|≤1, proving the stated total variation rate. For Y≤X^(1/2−δ), choose ε<δ/2 so the difference is o(Y^(−1/2)(log Y)^(k−1)).

The [ordered Ferrers residue-tree](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005) suggests skipping the nonexistent valuation-one level in the divisor inversion; the [first-hit Collatz ledger](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42/research/collatz-first-hit-endpoint-budget-local-law.md) marks the first threshold crossing rather than pooling all divisors; and the [integral cyclic seam](https://github.com/eliottcassidy2000/math/blob/6f6bbfa2df5c84e50b3bd1ef48290dec2787bf9f/research/koizumi-cycle-both-seams-full-integral-smith-law.md) motivates keeping repeated-prime dependencies in the actual CRT modulus. The proof gives a uniform empirical law for substantial but not extremal thresholds.
