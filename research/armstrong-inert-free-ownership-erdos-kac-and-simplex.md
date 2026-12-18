# Gaussian ownership count on the inert-free Armstrong simplex

The [inert-free marked census](https://github.com/eliottcassidy2000/math/blob/37c1239dfd9689979ad3f87cfb81ea69800b079b/research/weil-armstrong-all-inert-primes-erased-weighted-simplex.md) tracks the logarithmic size of the common digit divisor. It also has an Erdős–Kac law for the number of distinct primes **owned** by that divisor: write g=gcd(a,c), R=√X, and select uniformly among marked inert-free incidences n≤X. Then

    (ω(g)−(1/2)log log R)/sqrt((1/2)log log R) → N(0,1).

Jointly this Gaussian is independent of the earlier limiting log-simplex coordinates (log g/log R, log(a/g)/log R) and normalized radius √n/R. This is a statement about the component owning whole prime powers, not about the total number of prime divisors of the represented integer.

## The generating series and tilted harmonic measure

Let S be the integers supported on 2 and primes 1 mod 4. For real z near 1 and s>0, set

    F_z(s)=Σ_(g∈S) z^ω(g) φ(g) g^(−2−s)
          = ∏_(p allowed) [1+z(1−1/p)p^(−1−s)/(1−p^(−1−s))].

Uniformly for z in a compact positive neighborhood of 1, F_z(s)/F_1(s)^z has an absolutely convergent Euler product all the way to s=0: each factor is 1+O(p^−2), and the local linear terms cancel. Its limit at z=1 is 1 by continuity. Write C for the constant F_1(s)~C s^−1/2 in the cited inert-free census.

Let L=(1/2)log log R, take any fixed real t, and set z=exp(t/√L). For any fixed λ>0,

    exp(−t√L) F_z(λ/log R)/(C√log R) → e^(t²/2) λ^(−1/2).

Indeed the only growing exponent after normalization is L(z−1)−t√L→t²/2. Thus, after the Gaussian exponential tilt, the harmonic ownership measure on u=log g/log R still converges on bounded u intervals to u^(−1/2)/√π times e^(t²/2). To justify measure convergence without a differentiated asymptotic, first weight by e^(−u), push to e^(−u) in [0,1], and use the displayed convergence at λ=1,2,… for polynomial approximation; then remove the weight on any bounded interval. This works for either sign of t since all weights stay positive.

## Move from the face to the actual marked census

For g≤R^(1−ε) the [moving-gcd face count](https://github.com/eliottcassidy2000/math/blob/0a5034f8e9ce9f1c8f01443f0d9fa987ede90c86/research/weil-armstrong-moving-gcd-face-fixed-wheel-limit.md) is uniform in g. Multiplying it by z^ω(g) does not change that error comparison, since the weights are positive. Its main factor log(R/g) and the change from log(a/g)/log(R/g) to w=log(a/g)/log R give the same weighted triangle density as for z=1, now multiplied by e^(t²/2).

For the remaining g>R^(1−ε), the elementary per-face upper bound is O(R(1+log(R/g))/g). The weighted harmonic sum Σ_(g≤R,g∈S) z^ω(g)/g is O((log R)^(z/2)) uniformly: compare its Euler product at s=1/log R to F_z(s), using cancellation up to O(p^−2) again, and use e^(-(log g)/log R)≥1/e on the range. After multiplying by exp(−t√L), the omitted face contributes O_t(ε R(log R)^(3/2)+R√log R), since exp(L(z−1)−t√L) stays bounded. Let ε go to zero.

It follows that on each continuity rectangle of the limiting geometric distribution, the tilted count divided by the unweighted total tends to the rectangle's mass times e^(t²/2). The Gaussian moment-generating function identifies the conditional law, yielding the announced independence. In particular conditioning on any fixed limiting radix/radius rectangle of positive mass preserves the same Gaussian limit.

This isolates a distributional improvement for the full marked inert-free census; it is not a squarefree asymptotic, a prime-factor law for n itself, or an estimate of the actual Hardy–Littlewood triangle deficit.
