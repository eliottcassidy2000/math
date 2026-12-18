# Reduced-denominator tails for the higher sieve-moment surfaces

The [forecast's own squared Fourier tail](https://github.com/eliottcassidy2000/math/blob/c5b6451def362c175398d01e682af7afd9c3f848/research/heraclitus-five-phase-spectral-denominator-tail.md) is not the tail for the [centered third-moment surface in its two lag variables](https://github.com/eliottcassidy2000/math/blob/c1f58a573b9e68e54ee6cd208c87800f15c0895d/research/ramanujan-quadratic-twin-sieve-crt-phase-average-and-positive-polyspectra.md). For that surface, keep all lag frequencies whose **joint** reduced denominator, the lcm of their orders, is at most Y. Then the *sharp uniform* error, up to positive asymptotic constants, is
```
quadratic Armstrong model:   (log Y)^8 / Y²
parallel-twin model:        (log Y)^17 / Y².
```
For the same third surface the squared mean error under Haar averaging over both lags is of order (log Y)^104/Y⁶ and (log Y)^209/Y⁶, respectively, again with an asymptotic constant. These are statements about Fourier truncation of the sieve benchmark, not estimates for the residual in actual prime counts. The high exponents in the mean-square law are fixed-r asymptotics, not a recommendation to use them as small-Y numerical error bars.

## General tail theorem

Let K_r be the r-point centered moment of S−1, with r−1 labeled lag coordinates. Let b_r be its Fourier coefficient, nonnegative in the two models. For each fixed r≥2 and positive integer m, the tail of powers of these coefficients over joint denominators q>Y satisfies
```
Σ_(q>Y) b_r^m  ~  C · (log Y)^(κ−1) / Y^(4m−2),
κ = δ binomial(r,2) binomial(4m,2m),
δ = 1/2 for the quadratic chart, 1 for the parallel twins.
```
The summation counts all frequency tuples with that denominator. For m=1 the quantity is exactly the uniform error of the truncation: the absolute tail attains its sum at zero lags, where all exponents equal 1. For m=2 it is exactly the squared Haar L² error by Parseval. In particular the m=1,r=2 case coincides with the squared tail of S itself, as a two-point moment should.

## Proof: local neutral pairs give the leading Dirichlet pole

Write a_p(0)=1 and a_p(k)=(2+2cos(2πkd/p))/(p−2)^2 for k≠0. First ignore the restriction that each of the r characters be globally nontrivial. For an allowed prime p let A_p be the sum of ∏_(j=1)^r a_p(k_j)^m over local nonzero tuples with k_1+...+k_r=0. Neutrality forces at least two nonzero coordinates. The exactly-two sector is
```
binomial(r,2) Σ_(k mod p, k≠0) a_p(k)^(2m)
= binomial(r,2) [p binomial(4m,2m) − 4^(2m)]/(p−2)^(4m)
```
for p>2m. The constant Fourier term of (1+z)^(2m)(1+z^(-1))^(2m) is binomial(4m,2m), and at those primes the remaining rational-circle terms do not alias. Choosing one variable from neutrality bounds a sector with j≥3 nonzero entries by O_(r,m)(p^(j−1−2mj)), which is O_(r,m)(p^(-4m)). Hence
```
p^(4m−1) A_p = B + O_(r,m)(1/p),   B=binomial(r,2) binomial(4m,2m).
```
Every q is squarefree in this CRT model. By unique prime decomposition, the unrestricted frequency-power sum at denominator q is ∏_(p|q) A_p. Put g(p)=p^(4m−1) A_p on the allowed primes, zero elsewhere, and extend with squarefree support.

For twins the Dirichlet series of g is ζ(s)^κ E(s). For the quadratic model it is ζ(s)^κ L(s,χ_4)^κ E(s). Indeed B is even and the split primes are exactly 1 mod 4. The factors of E are respectively
```
(1+g(p)/p^s)(1−1/p^s)^κ
(1+g(p)/p^s)(1−1/p^s)^κ(1−χ_4(p)/p^s)^κ.
```
Their linear terms differ from zero by O(p^(−Re(s)−1)); all remaining terms are O(p^(−2Re(s))), so the series for E converges absolutely in Re(s)>1/2. E(1)>0, since every local Euler factor there is positive and the product converges. Consequently the only pole on Re(s)≥1 is at 1, of order κ, with leading coefficient C_0=E(1) for twins and C_0=L(1,χ_4)^κ E(1) for the quadratic chart. The [multiple-pole Ikehara–Delange theorem](https://www.numdam.org/item/ASENS_1953_3_70_1_51_0/) applies to this nonnegative series, giving Σ_(q≤Y)g(q) ~ C_0 Y(log Y)^(κ−1)/Γ(κ). Partial summation against q^(−(4m−1)) gives the displayed tail with C=C_0/[(4m−2)Γ(κ)].

Finally, centering S removes frequency tuples in which some coordinate is globally trivial, not tuples where a coordinate is locally trivial at some primes. Set any one coordinate globally trivial. The unrestricted tail for the remaining r−1 coordinates has the same Y-power but strictly smaller κ if r≥3; if r=2, neutrality leaves only the all-trivial tuple with denominator 1. A union bound over the r coordinates shows that the removed tail is lower order. Thus the same positive leading constant holds for the **centered** surface. Simply forbidding local zeros instead would discard the neutral-pair sectors that give the leading constant.

As an exact small check, for m=1 and p=13, the local neutral-pair coefficient uses 6p−16=62. For m=2 it uses 70p−256=654. The old [marked tournament overlap decomposition](https://github.com/eliottcassidy2000/math/commit/0746e3e5c12d852e4a4790a9b3a6df6f16fcf918) motivates separating the overlap sectors, but nothing from that enumeration is needed to count primes. This result calibrates the order-r phase test; the missing step remains a bound on the observed prime residual.

AI-assisted proof.
