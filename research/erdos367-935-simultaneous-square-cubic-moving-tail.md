# A simultaneous square/cube tail for Erdős #367 and #935

In a fixed k-term window let P=∏ B₂(n+i) and V=∏ B₃(n+i), and take the limiting natural-density distribution over starts. For any fixed 0<λ<1,
```
Pr(P≥T, V≥T^λ) ∼ C_k (λ(1−λ))^(k−1)
                  T^(−1/2−λ/6) (log T)^(2k−2),
C_k = 2H / (6^(k−1)((k−1)!)²),
H = ∏_p (1−1/p)^(2k) E[p^(E₂(p)/2+E₃(p)/6)].
```
Here E_j(p) is the sum of retained valuations over the k offsets, on Haar Z_p. This is a simultaneous moving-threshold statement, beyond [the sequential conditional cubic tail](https://github.com/eliottcassidy2000/math/blob/b9c752081fb49699532171d61a1d1a11c6a97712/research/heraclitus-erdos367-935-cubic-marks-inside-square-powerful-tail.md). For λ≥1 the event is just V≥T^λ, with the ordinary cubic tail. No all-start extremal estimate follows.

## Independent carriers with a shared Euler correction

Set S=P/V; it retains exactly the exponent-two factors. For p>k only one offset can be divisible by p. The local law of (S,V) therefore has leading atoms (p²,1) of mass k(1−1/p)p^−2 and (1,p³) of mass k(1−1/p)p^−3. In the weighted norm |a(s,v)|s^(1/2)v^(2/3), these are both of order 1/p. Remove k square and k cube carriers locally by multiplying by the two finite convolution factors
```
(δ_(1,1)−p^−2 δ_(p²,1))^(*k),
(δ_(1,1)−p^−3 δ_(1,p³))^(*k).
```
The remainder differs from the unit by O_k(p^−4/3) in norm: higher powers in V start at p^4, and mismatches and double leading atoms are O_k(p^−2). Small-prime factors have finite moment because exponents at all but one offset are bounded when the remaining exponent is large. The product of corrections converges absolutely in the weighted norm; its weighted total is H>0. The restored carriers are independent formal measures putting mass d_k(a)/a² at S=a² and d_k(b)/b³ at V=b³. The limiting Haar law itself follows from CRT and the summable square-divisibility tail, as in the preceding notes.

## The coupled window on two carrier variables

Write U=T^λ. The square tail at threshold x is asymptotic to x^−1/2(log x)^(k−1)/[2^(k−1)(k−1)!], by summation by parts of the divisor summatory formula. Given b³ between U and RU, for fixed R>1, apply this with x=T/b³. Uniformly in this band, log x∼(1−λ)log T. The remaining cubic sum is now weighted by b^−3/2, since the square tail contributes b^(3/2). Its tail from b³≥U is asymptotic to 2U^−1/6(log U)^(k−1)/[3^(k−1)(k−1)!]. Restricting to b³≤RU keeps the fraction 1−R^−1/6. Outside that band the same tail bounds give O(R^−1/6) of the normalized scale in the limit. Send R to infinity.

For a fixed correction atom (s,v) use thresholds T/(sv) and U/v; its leading multiplier is s^(1/2)v^(2/3). For domination even when a shifted threshold drops below one, use the bound C x^−a(1+log_+ x)^(k−1) for either carrier tail, also valid for x<1. The log factors are bounded by O((log T)^(2k−2)) since s,v≥1. This gives exactly the weight in the convergent correction norm and proves the constant by dominated convergence.

## Actual counting on a power window

The [marked divisor-inversion total variation argument](https://github.com/eliottcassidy2000/math/blob/main/research/erdos-powerful-block-local-law-power-range.md) applies to any bounded function of the whole vector (B₂(n+i)): B₃ is recovered by deleting its exponent-two primes. Thus its O_(k,ε)(N^−1/4+ε) error over n∈[N,2N] transfers the same asymptotic to T=N^τ when τ<3/[2(3+λ)]. This is a moving cutoff over actual integers in a specified range, still far below the conjectural pointwise exponent-two regime.


## Uniform approach to the crossover

The proof in fact gives the same constant with the log factor
`(log(T/U) log U)^(k−1)` along **every** pair of thresholds with U→∞ and T/U→∞, not only fixed log-ratios. For b³ in [U,RU] the square logarithm is log(T/U)+O(log R); outside use its uniform bound by log(T/U). For an Euler correction atom (s,v), replace T,U by T/(sv),U/v. The square logarithm on every included b remains at most log(T/U), even if a shifted threshold falls below one; the cubic log is at most log U. The same dominating weighted norm therefore works without tying the two growth rates.

There is also a distinct fixed-ratio limit. Write T=cU with c≥1 fixed. Under V≥U, the law of S=P/V converges to the independent-prime tilt ν_3 with local density proportional to p^(2E₃/3). Jointly V/U has a limiting Pareto tail y^−2/3 (y≥1), independent of S. Thus
```
Pr(P≥cU, V≥U) / Pr(V≥U) → E_(ν_3)[min(1,(S/c)^(2/3))].
```
To see the joint convergence, strip only the cubic carriers, retaining exactly the square-only mark. In the norm |h(s,v)|v^(2/3), the local square-only atom is already O(p^−2), and the cubic subtraction leaves O(p^−4/3) exactly as above. For each fixed mark and y, the scalar cubic-tail estimate at yU/v produces y^−2/3 times the tilted mark weight. The norm and tail bound give convergence in ℓ¹ of weighted mark probabilities for each y, which proves the joint assertion. There is no equality-boundary problem because the Pareto coordinate is continuous. At c=1 the ratio is 1, but for c>1 its transition depends on the entire discrete tilted square-only law, not merely the log asymptotic.

Compare the independent derivation of [the fixed-exponent moving thresholds](https://github.com/eliottcassidy2000/math/blob/37ff7c9d1dc186275860e2f46c1be645798bf12b/research/riemann-erdos367-935-square-cube-moving-threshold-law.md).
