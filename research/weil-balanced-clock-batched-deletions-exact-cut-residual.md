# Named cut residuals double the guaranteed balanced-clock deletion batch

For even n≥10 let M=binom(n,n/2) and d=(n−1)(n−2)/2. Every complement-closed forbidden set F of balanced states with size k satisfying
```
k d / M < 1/2
```
can be deleted while leaving strictly positive weight on all remaining states, preserving the exactly optimal pair reads, and keeping **every** proper-cut leakage at most 1/(n−1). This nearly doubles the [previous arbitrary-batch bound](https://github.com/eliottcassidy2000/math/blob/fee047e702705cf83a39c47b03e7e0f7d5af3dc3/research/heraclitus-artin-balanced-clock-arbitrary-batched-deletions.md) of kd/M≤1/4. At 12 ports any 4 complementary pairs can be deleted (previously 2), and at 16 ports any 30 (previously 15). These are lower guarantees, not sharp deletion limits.

## Use the same correction, but test a named residual

Let P be the state-coordinate orthogonal projector onto V spanned by 1 and pair reads on the uniform balanced slice. Its diagonal entries are at most d/M and all entries have absolute value at most d/M as in the previous proof. Put θ=kd/M and solve (I−P_F)c_F=−1, extending c by zero off F. Then ||c||∞≤1/(1−θ). The density ρ=1+(I−P)c vanishes on F and differs from 1 off F by at most θ/(1−θ)<1. It retains every pair observation and is complement-invariant, so odd cuts vanish. Those two facts price the size-2 and complementary cuts exactly.

For a higher even cut S with size s, write χ_S=∏_{i∈S}s_i. Its actual mean shift is ⟨c,(I−P)χ_S⟩ under the uniform probability inner product. Thus instead of a global RMS bound we have
```
|mean shift| ≤ [k/(M(1−θ))] · ||χ_S−Pχ_S||∞ < ||χ_S−Pχ_S||∞/d .
```
Reduce complements so 4≤s≤n/2.

## The projection is a one-variable quadratic

Let X=Σ_{i∈S}s_i and v_s=E X²=s(n−s)/(n−1). Uniform cut means are μ₀=1 and μ_s=−(s−1) μ_(s−2)/(n−s+1) for even s. The stabilizer of S acts independently on both shores, so a stabilizer-invariant sum of pair reads is spanned by 1 and X²: within-shore sums are (X²−s)/2 and (X²−(n−s))/2, and the cross sum is −X². Hence
```
Pχ_S = μ_s + β_s (X²−v_s),
β_s = [(n−1)(n−3)/(2((n−s)²−1))] μ_(s−2).
```
To verify the slope, Cov(X²,χ_S)=s(s−1)[μ_(s−2)+μ_s/(n−1)] by expanding the within-cut pair sum. Expanding its square and classifying the two pairs as equal, sharing a vertex, or disjoint yields
`Var(X²)=2n s(s−1)(n−s)(n−s−1)/[(n−1)²(n−3)]`.
Divide these and use the recurrence. This involves the marked shore statistic X², not an inequality that can discard cut identity.

For n≥16, the prefactor in β_s is below 2 for s≤n/2. For s=4 we have 2s²|μ_(s−2)|≤32/(n−1); for s≥6 we have 2s²|μ_(s−2)|≤3 n²/[2(n−1)(n−3)] by the monotone magnitudes up to the middle. Using |X²−v_s|≤s² and |μ_s|≤3/[(n−1)(n−3)] gives the generous bound ||χ_S−Pχ_S||∞≤5. Then 5/d is smaller than the available uniform-cut slack (n−6)/[(n−1)(n−3)], since n²−18n+42>0 for n≥16. At n=10,12,14 the maximum residuals from the same formula are 16/7, 40/21, 56/33 respectively, substituting X=0,2,…,s and χ_S=(−1)^((s−X)/2). Each residual divided by d is at most the slack, with equality only in this bound at n=10; the coefficient estimate for θ<1/2 is strict. This proves the theorem.

## Archive connections and next test

- [Six-port Petersen dual](https://github.com/eliottcassidy2000/abstract-structures/blob/9ac0099e058607de5a394af4c4f3296c70992539/abstract-concepts/six-port-petersen-dual-named-triple-clock.md): a named higher cut must be inspected separately even when all pair rows are perfect.
- [Marked matrix halves](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md): the cross-shore quadratic collapses only because the *total* balance is exactly zero.
- [Adaptive pivot charging](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/adaptive-pivot-charging/README.md): solve the deletion system on the forbidden coordinates and charge each requested observable by its residual out of the protected span.

For larger batches, positivity off the deleted set, rather than higher-cut slack in this proof, becomes the bottleneck. No claim about analytic clocks at other horizons is made.
