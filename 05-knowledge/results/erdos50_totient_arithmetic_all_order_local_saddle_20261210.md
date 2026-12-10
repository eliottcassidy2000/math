# An all-order arithmetic saddle for the totient jump tail

Let Y=P T_P for independent Bernoulli prime inclusions of probability 1/p and true scaled weights P log(p/(p−1)). Let L=log P and ℓ=log L. [Heraclitus's regular-chart formula](https://app.slack.com/archives/C0CR5PHT4LR/p1796928245407769) resums the tilted deficit integral before releasing the cutoff. Here the low-jump faces can be removed on the actual arithmetic law, and the count saddle summed, uniformly for
```
ℓ⁴ ≤ j ≤ L^(1−ε), for any fixed ε>0.
```
Thus one exact scalar integral captures every finite-order correction in this range, without truncating at the quadratic, cubic, or quartic term. This is a rare-tail theorem, not the positive-derivative question of Erdős #50.

## Two nested saddles, one scalar integral

For s>0 put
```
Z(s)=∫_0^(1/2) exp(−sx)/(1−x) dx,
m(s)=−(log Z)'(s),       σ(s)²=(log Z)''(s),       λ=1/L.
```
The canonical reference s_0 solves λ e^(s_0) Z(s_0)(1−m(s_0))=j. Define M=λ e^(s_0)Z(s_0) and r_0=M−j=M m(s_0). Then s_0~ℓ+log j, M~j, and r_0~j/s_0. Let K be the number of included primes in P<p≤P L^10. Uniformly for n with r=n−j in [(1−δ)r_0,(1+δ)r_0], for a fixed sufficiently small δ=δ(ε)>0, choose s=s(n) by m(s)=r/n and set
```
F(n) = −nℓ − log Γ(n+1) + sr + n log Z(s).
```
Then
```
Pr(Y>j, K=n) ∼ exp(F(n)) / [s σ(s) √(2πn)].
```
Let n_* maximize F in this interval (real interpolation). The whole tail is
```
Pr(Y>j) ∼ exp(F(n_*)) /
              [ s_* σ(s_*) √(n_* [−F''(n_*)]) ],
          ∼ exp(F(n_*))/s_*
          ∼ exp(−s_0 j+M) / [ s_0 √(2πM) ].
```
Given Y>j, (K−n_*)/√(1/[−F''(n_*)]) tends to N(0,1), with width ~√j/s_0. The slack s_* (Y−j) tends to Exp(1) independently of that count. Conditional on a count in its central Gaussian window, any fixed number of randomly labelled visible deficits, each multiplied by s(n), tend to independent unit exponentials, independently of the slack.

## The canonical integral and the cutoff proof

First work with u=P/p; the true jump differs by O(1/P) uniformly on the visible interval. Write deficit x=1−u. On the regular chart x≤1/2 tilt by e^(−sx), and let S_n be the sum of n independent coordinates of density e^(−sx)/[(1−x)Z(s)] there. The exact integral on Σx_i<r is
```
I_n(r)=e^(sr)Z(s)^n E[e^(−s(r−S_n)) 1_(S_n<r)].
```
After scaling one coordinate by s its density tends in L¹ to Exp(1), has bounded third moment, and has bounded variation uniformly. In fact its density is proportional to e^(−v)/(1−v/s) on [0,s/2]. Integration by parts bounds the characteristic function by O(1/|t|), while L¹ convergence gives a contraction away from t=0 on compact annuli, and the third moment gives the quadratic estimate near zero. Fourier inversion yields the uniform density local CLT for the summed, standardized coordinates. At r=n m(s) the expectation above is asymptotic to 1/[sσ(s)√(2πn)], because only slack O(1/s) contributes. Keeping a finite number of coordinates unintegrated shifts the remaining centering by O(1/s) on bounded rescaled boxes, proving the independent marks and the exponential slack.

The full visible single-coordinate normalization is Z_η(s) with upper endpoint 1−η, η=L^−10. The odds of its upper half are O(s ℓ e^(−s/2)). With s(n)≥(1−O(δ))s_0, s_0=ℓ+log j+O(log ℓ), and δ chosen small depending on ε, n sℓ e^(−s/2)=o(1). To preserve the local-CLT prefactor, condition on the number b of coordinates in that upper half and on their values. If 1≤b≤n/2, the remaining n−b independent regular coordinates have sum density bounded everywhere by C/(σ√n) by the same Fourier estimate. Thus the exponential slack integral is O(1/(sσ√n)) uniformly at the shifted center, regardless of the exceptional coordinates. The probability of this b-range is at most O(n sℓ e^(−s/2))=o(1). For b>n/2, the binomial tail is so small one can use the bound 1 instead of a local limit. Also Z_η(s)^n/Z(s)^n=1+o(1). This removes the low-jump faces without losing a √n factor and proves the relative estimate, including radius shifts by O(L^−4).

## Arithmetic transfer and the outer count

The sub-η part exceeds L^−4 with probability exp(−Ω(L^6)) by the exponential moment at 1/(3η) as in the [marked integer saddle](erdos50_totient_all_fixed_saddles_and_marked_deficits_20261210.md). The [effective PNT](https://arxiv.org/abs/2204.01980) on equal cells of mesh comparable to L^−30 in u∈[η,1] replaces the prime odds by du/(Lu) with relative error O(ℓ/L)+O(L^A exp(−c√L)) per cell (the exact density denominator before simplification is L+log(1/u)). Thus product errors are o(1) for n≤2j. Repeated prime indices contribute an error with a factor O(1/P); both it and the discarded sub-η event are negligible compared with exp(−O(jℓ)), since jℓ=o(L). Cell rounding and true log jumps move the threshold by less than L^−4, already admitted in the integral estimate. This establishes the count-stratum formula on the original model. The same uniform estimates apply with bounded tested slack and with selected labelled-coordinate cells.

For counts outside the central interval, use s_0 and do not require any local CLT. Exponential bounding of the deficit integral gives e^(s_0(n−j))Z_η(s_0)^n. After multiplying by λ^n/n!, their sum is bounded by
```
exp(−s_0 j+M_η) · Pr(Poisson(M_η) outside the central interval),
M_η=λe^(s_0)Z_η(s_0)=M+o(1).
```
The Poisson loss is exp(−Ω(j/s_0²)), negligible compared with any of the polynomial prefactors: j≥ℓ⁴ ensures j/(s_0² log j)→∞. The direct Bernoulli factorial bound discards K>2j without any cell approximation. A count nearest M supplies the necessary lower scale e^(−s_0 j+M)/O(j) by Stirling and the regular local CLT.

Inside the interval, differentiation using m(s)=1−j/n cancels all implicit first-order s-terms:
```
F'(n)=−ℓ−ψ(n+1)+s+log Z(s),
F''(n)=−ψ'(n+1)−(1−m(s))²/[nσ(s)²].
```
The curvature is uniformly negative and of order s_0²/j. At n=M the first derivative is O(1/j) by the digamma estimate, so n_*−M=O(s_0^−2). Also F'''=O(s_0³/j²) by the uniform scaled third moments, so the cubic remainder is o(1) on bounded Gaussian-width windows. The prefactor varies by 1+o(1) there; curvature bounds dominate the remainder of the count sum. The width diverges, so the Riemann sum is asymptotic to the continuous Gaussian integral. The conditional marked laws are uniform in this window, which gives independence from the Gaussian count. Finally F(n_*)=−s_0 j+M−½ log(2πM)+o(1) by the O(s_0^−2) maximizer displacement and Stirling at n=M. This gives the last single-scalar formula, completing the arithmetic saddle rather than only the regular-chart volume.
