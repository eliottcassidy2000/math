# Two incommensurate Cantor quota ridges give a two-phase Pell cutoff

[The single Cantor ridge](https://github.com/eliottcassidy2000/math/blob/da385f7095791beffaf102e3d00318eef8328f85/research/hardy-erdos367-cantor-quota-log-periodic-gumbel.md) retains one triadic phase in the Gumbel center. Here two different Cantor geometries contribute at the same order. Their centering phases cannot be reduced to a single periodic clock in log log m, and the late-label location law changes with the two phases.

Use the same varying-ratio resolved-label Pell coupling (all named labels in this model have the same Poisson clock scale). For bases b=3,4 let K_b be the Cantor set which retains the leftmost and rightmost interval of length 1/b at each step. Put d_b=1−log_b 2. Put K_3 in local coordinates on the first third of the label line and K_4 in local coordinates on the last third; the middle third has quota one. Fix κ>0 and choose ν_b=d_b/κ, so both ridges present the same tube exponent κ. For labels in either occupied third, give quota 1+max(0,n−floor(L dist_b^ν_b)), where L=log m, n=floor(αL) and dist_b uses the local unit interval coordinate. Let s_m>1 solve n(s_m−1−log s_m)=L, r_m=1/s_m, η_m=1−r_m.

For φ reduced modulo one define
```
 P_b(φ)=b^(d_b φ) [1+(b−2)b^(−φ)],
 θ_b=log_b((b−2)L^(1/ν_b)/2),
 D_b(r,θ)= (2/(b−2))^d_b (1−r)
            Σ_(j≥1) r^(j−1) j^κ P_b({θ−log_b j/ν_b}),
 C_m=(D_3(r_m,θ_3)+D_4(r_m,θ_4))/3.
```
At Poisson-clock time
```
 μ_m(u)= n s_m + [−log(2πn)/2 − κ log L + log(C_m/(1−r_m)) + u]/η_m
```
the cover probability tends to exp(−exp(−u)). Along any subsequence with convergent phases, the labels still behind have a Poisson location measure of total mean exp(−u). Its fractions in the two thirds are the corresponding D_b/(D_3+D_4), and within each third the normalized measure is the Cantor probability measure for that base. The shortfall from quota-minus-one has the same geometric ratio r=lim r_m. All these conclusions concern the *marked varying-ratio* model only.

## Exact tube and transfer

The b-Cantor set has 2^(k−1) gaps of length (b−2)b^(−k) at generation k. Let K=floor(log_b((b−2)/(2ε))). Truncating those gaps by the two ε-ends yields tube length (2/b)^K+2ε(2^K−1) in local unit coordinates. The convention at equality makes no difference because the truncated contribution is then zero. This gives ((2ε)/(b−2))^d_b P_b(φ)−2ε with the phase stated above. Summing by quota depression, as in the single-ridge proof, gives L^(−κ)D_b(r_m,θ_b) in that third, with a relative o(1) error. The grid count has the same main term since the number of components is only polynomial in L. The middle third contributes a negligible clipped-quota term by the geometric Poisson lower-tail ratio. The two arms are disjoint, so their expectations add; the joint total-variation coupling and independent rare-label limit give the asserted Gumbel and location laws. The normalized measure within each arc assigns mass 2^(−h) to each fixed generation-h interval by exact self-similarity, since its phase shifts by the integer h.

## Both phases survive and vary independently in subsequential limits

The k-th Fourier coefficient of P_b is
```
 (b−2)/2 · [1/(d_b log b−2πik) − 1/((d_b−1)log b−2πik)],
```
which never vanishes. The weighted discrete depression sum convolves it with a positive, nonzero pure point measure on the circle. If D_b were constant, all nonzero Fourier coefficients of that measure would vanish, forcing Lebesgue measure and contradicting its atoms. Thus each ridge supplies a genuine nonconstant phase.

As a function of t=log L the frequencies are 1/(ν_3 log 3) and 1/(ν_4 log 4). Their ratio is log 2/log(3/2), irrational by unique factorization. The two phases are dense on their torus for continuous t, and therefore also for a label sequence with log log m→∞ and successive increments tending to zero (for example a sufficiently small fixed positive power of the valuation index, in the resolved range). Each point of the torus is a subsequential phase, and uniform convergence in r gives the limit coefficients at r. The range of the total phase factor is the whole interval from (min D_3+min D_4)/3 to (max D_3+max D_4)/3; the two mixture fractions vary accordingly. A function with these separate nonzero Fourier modes cannot have a single positive period in t. For arbitrarily preselected sparse subsequences, the displayed centering still works, but the dense-phase conclusion need not apply.
