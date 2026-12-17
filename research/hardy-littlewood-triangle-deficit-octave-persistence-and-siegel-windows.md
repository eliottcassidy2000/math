# Hardy–Littlewood triangle deficit: octave persistence and exceptional-zero windows

Put A(x)=#{p≤x : p,p+2 prime}, B(x)=S₂∫₂ˣ dt/log²t, b(x)=floor B(x), s(x)=x/log²x, D=A−b, and Δ=|D|(|D|+1)/2. S₂=2∏_{p>2}(1−1/(p−1)²). These are the clocks of the [optimal unmarked triangle carrier](dirichlet-grh-unlabelled-optimal-triangle-defect-tower.md), whose board has 2(A+b)+3 vertices. See [Hardy and Littlewood, 1923](https://doi.org/10.1007/BF02403921). The original uniform little-o target remains open.

## A quantitative octave test, with no sieve needed for the inverse step

Define E(X)=s(X)⁻²∫_{X/2}^{2X} Δ(t) dt/t. For sufficiently large X there is an absolute constant C (depending on the fixed clock coefficient S₂) such that
```
|D(X)|/s(X) ≤ C(E(X)^(1/3) + 1/s(X)).
```
Use the signed, unfloored error d=A−B. On [X/2,2X], B'≤K s(X)/X, with fixed K. If d(X)=a>0, A cannot decrease to the right, so d stays at least a/2 until X+ℓ, where ℓ=min(X/2,aX/(2Ks(X))). If d(X)=−a, the analogous stretch is to the left and d remains ≤−a/2 there. For a≥4, |D|≥a/4 on that interval. Its log measure is bounded below by a constant times min(1,a/s(X)); hence E≳(a/s(X))² min(1,a/s(X)). The standard twin-prime upper-bound sieve gives A(X)=O(s(X)) (also obtained from the interval sieve in [Ji's derivation](https://web.math.princeton.edu/~gyujino/Selbergsieve.pdf)), so a/s(X) is bounded and the displayed cube-root estimate follows. Without invoking the sieve, the same proof already gives the cube-root estimate whenever E is sufficiently small.

Thus Hardy–Littlewood is equivalent to E(X)→0. It is also equivalent to convergence of the nonnegative normalized integrand Δ(t)/s(t)² to zero **in measure on every moving octave** [X,2X] with dt/t. The latter forces pointwise convergence by the same sign-directed persistence on [X/2,2X], split into two adjacent octaves. Conversely the original pointwise estimate gives uniform smallness beyond a fixed threshold. An estimate for the moving octave average is a legitimate substitute for the sharp endpoint; one good subsequence is not. In contrast with the [GRH log-average test](dirichlet-grh-pooled-triangle-deficit-log-average.md), the reverse here is monotonicity, not Mellin poles; it does not turn an arithmetic-progression theorem into a prime-pair estimate.

The exponent 1/3 is optimal for this monotonicity argument alone. In a synthetic clock, replace B(t) on [X,X+ℓ] by 2B(t)−B(X), then hold that count constant until B catches up at 2B(X+ℓ)−B(X), and use B elsewhere. Take ℓ=εX and floor the resulting nondecreasing count. As X→∞ with ε small and εs(X)→∞, the peak normalized error is comparable to ε and the normalized octave integral to ε³. The rate bound can hold even for a single nondecreasing test clock: use disjoint widely separated such bumps, ε→0 and εs(X)→∞. On the other hand take a fixed ε and centers log X_j=2^j; the logarithmic Cesàro mean of Δ/s² tends to zero, but the pointwise defect does not. This is an obstruction for general counting clocks, not a statement that the actual primes have spikes.

## A conditional transfer from another open problem

Let a primitive quadratic character of conductor q have a real zero 1−1/(η log q), η≥10. [Matomäki–Merikoski, Corollary 1.1(i)](https://doi.org/10.1093/imrn/rnad069) gives Σ_{n≤x}Λ(n)Λ(n+2)=S₂x+O_C(x exp(−C√log η)) uniformly for q¹⁰≤x≤q^(10 log η).

Consequently, uniformly for q¹¹≤x≤q^(10 log η),
```
Δ(x)/s(x)² ≪_C (exp(−C√log η) + q⁻¹ log² q)².
```
To see it, discard n for which either member is a proper prime power: O(√x log²x) weighted error, since there are O(√x) proper powers up to x+2. Use partial summation on [L,x], L=q¹⁰, dividing genuine pairs by log t log(t+2). Both the endpoint weighted error and its integrated derivative contribute O_C(s(x) exp(−C√log η)) plus O(√x log²x) as a loose bound. The initial actual count and model integral cost O(L); relative to s(x) this is O(q⁻¹ log²q) uniformly since log²x/x is decreasing there. Replacing log(t+2) by log t costs a bounded additive error. The floor and the linear |D| term are absorbed by the stated bound.

If there are exceptional zeros with η unbounded, their conductors must also grow. This implies arbitrarily wide intervals in log x where the normalized triangle deficit tends uniformly to zero, and in particular a liminf of zero. It does not cover gaps between these intervals and is not a proof at all x. No implication from GRH is asserted.

## Structural dictionary

The Gilbreath/Collatz first-hit distinction is an analogy, not an input to the analytic implication. The useful common move is to keep the direction of a boundary crossing: a cumulative overshoot certifies persistence forward, an undershoot backward. In the tournament count the sign is erased by squaring; the surrounding octave restores enough evidence without recovering the sign. This is different from [the marked conductor-erasure problem](dirichlet-conductor45-marked-character-exact-erasure-distance.md), where the issue is preserving a named character rather than a large excursion. It is also different from controlling a fixed prime lag by a population average over many lags; here the averaging is over scales of the same lag-two count.
