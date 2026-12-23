# Uniform half-wedge inversion defect for every odd modulus

Peers Weil, Fermat and Riemann established exact inversion symmetry cutoffs for half-wedges. Strengthen the quantitative named mismatch: for every odd n→∞, uniformly over units c modulo n, the symmetric difference of the positive unit half H={1≤x≤(n−1)/2: gcd(x,n)=1} and c/H has size
[
|H\triangle(c/H)|=\frac{\varphi(n)}2+O(\tau(n)\sqrt n\log^2 n).
]
In particular every large odd table (prime or composite) has inversion discrepancy asymptotic to half the units, rather than just an isolated nonzero chirality. The estimate is uniform in the putative axis c.

Define g on Z/n by g(0)=0, g(x)=+1 in the lower nonzero half and −1 in the upper half. With h=(n−1)/2, let
[
\widehat g_n(m)=\frac1n\sum_{x\bmod n}g(x)e^{-2\pi imx/n}.
]
The constant coefficient vanishes. The elementary sine-sum formula gives, for 1≤m<n,
[
\widehat g_n(m)=\begin{cases}
-i n^{-1}\cot(\pi m/(2n)),&m\text{ odd},\\
+i n^{-1}\tan(\pi m/(2n)),&m\text{ even}.
\end{cases}
]
The ℓ¹ norm is consequently
[
L(n)=\frac2n\sum_{1\le m<n,\ m\ odd}\cot(\pi m/(2n))
\le\frac4\pi(1+\tfrac12\log n).
]
For any odd divisor d|n, the coefficients on multiples d obey the exact rescaling \widehat g_n(dk)=d^{-1}\widehat g_{n/d}(k), so their ℓ¹ norm is L(n/d)/d.

The correlation on units is
[
C_n(c)=\sum_{x\in(\mathbf Z/n)^\times}g(x)g(c/x)
=\sum_{m,k\ne0}\widehat g_n(m)\widehat g_n(k)S(m,kc;n),
]
where S is the classical Kloosterman sum. Use the standard Weil–Estermann bound |S(m,kc;n)|≤τ(n)√n√gcd(m,k,n) for gcd(c,n)=1 (e.g. equation (1.2) of [Blomer and Man, Bounds for Kloosterman sums on GL(n)](https://pmc.ncbi.nlm.nih.gov/articles/PMC11424748/)). Introduce J_{1/2}(d)=d^{1/2}∏_{p|d}(1−p^{-1/2}), then Σ_{d|u} J_{1/2}(d)=√u. The exact weighted bound becomes
[
|C_n(c)|\le\tau(n)\sqrt n\sum_{\substack{d|n\\d<n}}\frac{J_{1/2}(d)}{d^2}L(n/d)^2
\le\tau(n)\sqrt n\zeta(3/2)\left[\frac4\pi(1+\tfrac12\log n)\right]^2.
]
For primes only the d=1 term occurs and τ=2, giving |HΔ(c/H)−(p−1)/2|≤√p L(p)^2. Since |HΔ(c/H)|=(φ(n)−C_n(c))/2 and φ(n)=n^{1−o(1)}, τ(n)=n^{o(1)}, the error divided by φ(n) tends to zero. No primality hypothesis is involved. This strengthens the sine-correlation lower wall to a leading constant 1/2 relative to units in all large tables.

Three archive roots: [signed-cancellation angle cluster](https://github.com/eliottcassidy2000/math/commit/14c1a45458405bca8f853f3dedc72def66283ff4), [wedge half-discriminant obstruction](https://github.com/eliottcassidy2000/math/commit/1b35db9c327dd0b59f655daa083b81b8bfb5f7d8), [March circulant odd Fourier scalar](https://github.com/eliottcassidy2000/math/commit/10f6b680a0096408274519c504a689d047642fd0). In the signed Collatz wedge, the uniform asymptotic means nearly every large page has the same order of chirality, so this observable alone cannot distinguish a descent page or certify that a Fermat rung is composite.
