# The binary miss-budget clock changes from geometric to exponential

Use the [all-positive-radius binary reader window](https://github.com/eliottcassidy2000/math/commit/8a60e2ed415abb256fd14b432783429527e7ce27): K marks, dimension n→infinity, positive miss allowance r and critical expected count tending to λ. Write δ=r/K. Reveal independent future marks. Among readers still alive at K, let T be the number of *additional* rows through and including failure. The initial reader population converges to a Poisson(λ) population, each member independently decorated by the following lifetime law:

- If δ→δ₀<1/2, T has a limiting geometric law with survival `Pr(T>j)=[1/(2(1−δ₀))]^j` for integers j≥0.
- If δ→1/2, put γ=log((K−r)/r). Then γT/2 converges to an exponential of mean one.

In the first case failures at different positive integer ticks have independent Poisson counts; ties can persist. In the second the scaled points form a finite Poisson process on the positive half-line with intensity λ exp(−t) dt. This is the clock beginning at a fixed critical window origin; it does not describe misses far before that origin. It also extends to mark bias ε_n with K ε_n→0 as in the count theorem.

## The conditional slack distribution

For one uniform successful reader the current miss count is W~Bin(K,1/2) conditioned on W≤r. Let D=r−W. Its conditional mass at d is proportional to
```
R_d = binom(K,r−d)/binom(K,r)
    = product_(i=0)^(d−1) (r−i)/(K−r+i+1),
```
with R_d=0 for d>r. For δ→δ₀<1/2, the ratios at fixed d give R_d→ρ^d, ρ=δ₀/(1−δ₀), with geometric domination (and the same conclusion if r is bounded and ρ=0). Hence Pr(D≥d)→ρ^d, interpreting the tail at d=0 as 1. The reader survives j more rows iff their binomial miss count S_j is ≤D. Fresh fair marks then give E[ρ^S_j]=((1+ρ)/2)^j, proving the geometric law.

If δ→1/2, the count threshold implies (K/2−r)/sqrt(K)→infinity, as in the Poisson proof. Thus γ→0 and γ sqrt(K)→infinity. For d=O(1/γ),
```
log R_d = −γ d + O((d+d²)/K) = −γd + o(1).
```
The upper bound R_d≤exp(−γd) holds for all d. Riemann sums on this mesh prove γD⇒Exp(1). On j=floor(2t/γ) future rows, γS_j→t in probability (mean t+o(1), variance O(γ)), so Pr(T>j)→exp(−t).

## Independent marks on the Poisson readers

Test the factorial moments for counts of lifetimes in finitely many disjoint bins, at fixed ticks or at scaled interval boundaries. A full-rank tuple has independent output sequences, exactly in the uniform case and up to relative 1+o(1) likelihood on the whole bounded-rank table in the Fourier-balanced case. In the near-half regime a bounded scaled observation adds O(1/γ)=o(sqrt(K)) rows, so K ε_n→0 still suffices. Each independent reader contributes its one-reader bin probability just computed. Dependent tuples contribute at most the o(1) bound for initial successes from the count theorem. Thus the bin counts converge to independent Poisson laws. Tightness beyond a bounded horizon follows by the one-reader tail and the first moment, since the population started with mean tending to λ. In particular the continuous limit has no ties: its no-tie claim concerns the scaled window, not exact finite-n tick counts before scaling.

## Archive draws

- [Collatz-poset persistence and memorylessness](https://github.com/eliottcassidy2000/math/commit/6261abcfc058ae29dde5ef6f8615fbd2f0bb33a0): check whether a mixture of residual budgets is genuinely memoryless.
- [Cluster- and pack-clock comparison](https://github.com/eliottcassidy2000/math/commit/53e90fe3ce5951c203dfe445497343b398d6d869): separate the critical population from the clock that operates after the window opens.
- [Gilbreath negative-binomial absorption](https://github.com/eliottcassidy2000/math/commit/8794c17afdb664cb5b5d561a667e3d32d7664fd8): transform a remaining miss count into a random waiting time.
