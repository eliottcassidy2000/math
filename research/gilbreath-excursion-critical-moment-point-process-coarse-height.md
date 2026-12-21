# Critical moment point process: log-uniform minority primes and coarse height readout

Extends [Euler's Poisson minority count](https://github.com/eliottcassidy2000/math/blob/eda902a3e437aa08fe83493cbe9f6b9a77777e58/research/euler-gilbreath-excursion-height-poisson-moment-window.md) and [the random marked-height law](https://github.com/eliottcassidy2000/math/blob/ea844bbdf6fe17da3b83683694a35a6d0bc7bfe7/research/gilbreath-excursion-random-sign-height-half-normal-and-extreme-moments.md). The full prime-location register has an exact compound-Poisson limit. It shows what the scalar height can and cannot recover at the critical coarse resolution.

Use Q_r, the unforced primes asymptotically filling [(4/3)r,6r]. Tilt marked sign profiles by m^α, with α=1−(log log r−x)/log r, x fixed. Put a=4/3, b=6, c_B=2/5, c_A=1/2, I for the larger bank orientation, K the number of minority primes, and define the point measure
```
Xi_r = Σ_(minority p) δ_(p/r).
```
Then the joint limit of (I,Xi_r) has orientation probabilities (4/9,5/9), independently of a Poisson point process on [a,b] with intensity
```
e^(−x) dy/y.
```

## 1. Location law, not just count

Euler proved total variation equivalence of the true height tilt and the mixture of independent prime tilts. Under either component, a minority appears independently with q_p=(1+p^α)^−1. Uniformly on the bank, q_p=(1+o(1)) e^(−x) log r/p.

For any continuous test f≥0 on [a,b],
```
E exp(−∫f dXi_r)=∏_p[1−q_p(1−exp(−f(p/r)))]
→ exp(−e^(−x)∫_a^b(1−exp(−f(y)))dy/y).
```
The log expansion error is bounded by O(Σ q_p²)=o(1); the linear sum converges by the prime number theorem and partial summation, first on step functions and then on continuous functions. Endpoint roundings of the forced bank are O(1), so they vanish in this scaled sum. This is the Laplace functional of the stated point process, proving the full location law. The two orientations have identical minority point-process limits, hence independence.

Conditional on K=k, the unordered rescaled primes are k independent log-uniform draws on [4/3,6]. In log coordinates they are independent uniform points in [log(4/3),log6]. This is the inverse of the uniform-in-prime-index distribution: the moment tilt selects prime *multiplicative* positions with the logarithmic interval measure, precisely what the divisibility/Ferrers comparison suggests.

## 2. Height retains a compound-Poisson product

Let H_r=m r^K/Q. At typical tilted profiles Euler's boundary estimate gives m=(1+o(1))c_I Q/∏_(minority p)p, uniformly away from the negligible balanced region. Therefore
```
(I,K,H_r) ⇒ (I,K,c_I∏_(j=1)^K Y_j^(−1)),
```
where K~Poisson(λ), λ=e^(−x)log(9/2), and conditional on K the Y_j have the log-uniform law just proved. The empty product is1. Equivalently
```
D_r = log(c_I Q/m)−K log r  ⇒ Σ_(j=1)^K log Y_j.
```
The joint transform has exact closed form, for z≥0 and t real:
```
E[z^K exp(tD)] =
 exp{ e^(−x) [ z (b^t−a^t)/t − log(b/a) ] },
```
with t=0 interpreted by continuity. This is a genuine compound-Poisson multiplicative height correction, not a single scalar Poisson count. The k-th log deficit conditional density is a translated scaled Irwin–Hall spline.

A useful consequence: even without knowing orientation, the coarse quantity log(Q/m)/log r converges to the integer K. Rounding it to the nearest integer recovers K with probability tending to one, because K remains tight and the centered log deficit is O_p(1). The count is thus asymptotically visible in the height scale itself, while the prime positions remain as the finer order-one logarithmic register.

The moment normalization also keeps the entire zero-minority mass:
```
2^n Q^(−α) E[m^α] / (c_A^α+c_B^α) → exp(λ).
```
This follows by the same relative transfer of Euler's mixture normalizer and ∏(1+p^(−α))→exp(λ). Its reciprocal exp(−λ) is exactly the limiting fraction contributed by the two uniform sign profiles.

## 3. The coarse height cannot always identify orientation

This section concerns the **limiting coarse scalar H**, not the full exact integer m (which might encode finer factor congruences).

Condition on K=1, then −log H has uniform law on a log interval of length W=log(9/2), shifted by −log c_I. The two intervals differ by δ=log(5/4). With priorities 5/9 for orientation A and 4/9 for B, the optimal classifier chooses A throughout their overlap and B only on its exclusive tail. Hence the exact limiting success probability is
```
5/9 + (4/9) · log(5/4)/log(9/2) ≈ 0.6215.
```
For K=0 the two atom locations differ, so success is1. For any fixed k≥1 the density is the k-fold uniform convolution; the Bayes error is the overlap integral of the two weighted translated densities, an explicit piecewise polynomial problem. As k→∞ the total variation between the two translated laws tends to zero (the uniform sum distribution is unimodal, its maximum density O(k^−1/2) by the local CLT or elementary Fourier bound). Thus the optimal coarse-height success tends to 5/9, the prior-only success. A fixed marked sign ambiguity survives the scalar limit even when the coarse count is recovered exactly.

The previous marked integral CRT geometry identifies the two opposite orientations; the multiplicative point process identifies which prime atoms move across the Ferrers board; and the older prime-ending tournament currents compare additive positions, whereas the reciprocal prime tilt now gives an exact directed multiplicative location law. This separation of count, locations, and orientation is a finite arithmetic information geometry analogue of keeping the missing mixed coordinate across overlapping lattices. No new assertion about actual prime adjacency or infinite Gilbreath follows.

## 5. The orientation advantage has an exact exponential rate

Let a0=log(4/3), b0=log6, W=b0−a0, δ=log(5/4), d=δ/W. For K=2 the normalized sum of log locations has triangular density on [0,2]. In A-aligned coordinates the B density is shifted right by d. The Bayes threshold lies in the descending segment at 2−4d (here d≈0.14836). The two triangular tail areas give success exactly 5/9+(10/9)d²≈0.580012.

For large fixed minority count k, write Δ_k for the optimal orientation success minus 5/9, the prior-only success. Then
```
lim_(k→∞) k^−1 log Δ_k = −I(z1),
κ(θ)=log((exp(θ b0)−exp(θ a0))/(θW)),
z1=κ'(1), I(z1)=z1−κ(1)≈0.0892305122.
```
This sharper statement follows because the prior likelihood ratio is exactly 5/4=exp(δ), the same exponent as the shift between the two log-height charts. If f_k is the density of the sum of k independent uniforms, choose B iff f_k(t−δ)>exp(δ)f_k(t). The likelihood ratio is nondecreasing in t by log-concavity; convolution preserves log-concavity of interval densities.

For a fixed z strictly in (a0,b0), tilt the uniform law by θ satisfying κ'(θ)=z. The tilted density has nonzero variance and bounded support. The density local CLT, equivalently Fourier inversion using its bounded smooth-on-interval density, gives f_k(kz+s)=(1+o(1)) exp(−kI(z)−θs)/sqrt(2πkκ''(θ)) uniformly for bounded s. In particular the ratio f_k(kz−δ)/f_k(kz)→exp(θδ). For any small η>0 the threshold is therefore bracketed between k(z1−η) and k(z1+η). The advantage integral is ∫(π_B f_k(t−δ)−π_A f_k(t))_+ dt. Its upper bound is the B tail beyond k(z1−η), bounded by exp(−kI(z1−η)+O(1)) with Chernoff. Its lower bound follows by integrating over t∈[k(z1+η),k(z1+η)+1], where the likelihood ratio is strictly above exp(δ), giving a positive constant times exp(−kI(z1+η))/sqrt(k). Let η tend to zero to obtain the rate. Thus the orientation advantage decays exponentially, not merely at the O(k^−1/2) crude variation bound. This is the exact information-decay exponent of the two shifted marked height charts under the critical limiting point process.
