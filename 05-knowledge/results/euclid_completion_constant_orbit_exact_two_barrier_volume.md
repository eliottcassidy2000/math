# Exact tolerant volume of the constant twisted orbit

The [constant-orbit two-barrier calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797058846542429) has an exact collapsed expression, not just a moderate-deviation estimate. In the length-m twisted cube let A=m−2r>0, where r is the flip radius. Let S_m be a simple symmetric walk at time m. The uniform fraction of points within radius r of the twisted orbit of the constant word is
```
U(m,r) = A · Pr(S_m ≡ A mod 2A)
       = A · Σ_(k∈Z) Pr(S_m=(2k+1)A).
```
If r≥m/2 the volume is one. The formula at A=1 also gives one for odd m. This treats one explicit nongeneric orbit, not the full near-half coupon law.

## Two absorbing barriers, then a residue collapse

The orbit centers are the prefix flips and their complements. For a uniform word with partial sums S_t, hitting the orbit is equivalent to max_t |2S_t−S_m|≥A. A surviving endpoint s must satisfy |s|<A and have the same parity as A. Given s, avoiding the orbit is the walk staying strictly between (s−A)/2 and (s+A)/2. After translating, the interval is (0,A), with initial x=(A−s)/2 and final y=(A+s)/2. Here y−x=s and y+x=A.

Writing p_m(t)=Pr(S_m=t), the two-wall image kernel inside (0,A) is
```
Σ_(k∈Z) [ p_m(y−x+2kA) − p_m(y+x+2kA) ].
```
One can check it directly: it solves the simple-walk recurrence, vanishes at both endpoints by symmetry and index changes, and starts as the interior Kronecker delta. It gives the unconditioned endpoint-and-survival mass. Summing over s=−A+2,−A+4,...,A−2, the first sum counts all endpoint residue classes of the correct parity except A mod 2A. The second sum counts the missing class exactly A−1 times. Thus the survival mass is 1−A p_m(A mod 2A), proving the formula. Finite Fourier on the cyclic group of order 2A also writes U as one half the sum of (−1)^j cos(πj/A)^m for 0≤j<2A.

## Consequences

- If A/sqrt(m)→∞ with A=o(m), only the ±A atoms contribute to leading order: ratios of successive binomial masses bound the ±3A and farther tail by exp(−Ω(A²/m)) of the ±A pair. So U∼2A p_m(A), and the binomial Mills ratio gives U/Pr(S_m≥A)∼4A²/m, recovering the effective-center count without an undetermined two-barrier error.
- If A/sqrt(m)→a in (0,∞), the same expression and the local Gaussian limit give U→2a Σ_(k∈Z) φ((2k+1)a), with φ the standard normal density. Standard sub-Gaussian binomial local bounds dominate the image sum. This is the central-scale orbit volume; a fixed-size bank of size K misses it with probability (1−U)^K, and a Poisson bank of mean Λ misses it with probability exp(−ΛU).
- Exact walk enumeration on all m=1,...,17 (262,142 binary walks) agrees for all 81 positive parity-matched barriers. For m=16 and A=2,4,8,12 the covered counts are 65,536, 65,024, 29,120, and 2,880.
