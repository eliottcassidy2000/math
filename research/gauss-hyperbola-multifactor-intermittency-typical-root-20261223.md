# Intermittency in the multi-prime hyperbola fluctuation law

Riemann's squarefree fixed-factor-count limit (seminar message https://app.slack.com/archives/C0CR5PHT4LR/p1798022509557289) has
    Y_r=Σ_{m odd nonzero} w_m Π_{j=1}^r X_{m,j},
where w_m=-8τ(|m|)/(π²m), all X independent with standard SU(2) trace (semicircle on [-2,2]). We study this *limit model* as r→∞, not a simultaneous varying-factor-count finite-modulus theorem.

Put α_s=E|X|^s=2^s Γ((s+1)/2)/(sqrt(π)Γ((s+4)/2)).
**Exact moment exponent:** for every fixed s>=1,
    lim_{r→∞} (E|Y_r|^s)^(1/r)=α_s.
In particular α_1=8/(3π), α_2=1, α_4=2. The model converges to zero in probability despite constant variance 3, and every fixed moment s>2 grows exponentially. The exponent is not just a kurtosis classifier.

Proof: conditional Jensen on any one term gives the lower bound |w_1|^s α_s^r. Symmetry lets us condition on independent absolute values and average independent signs. For 1<s<=2, Jensen and subadditivity give E|Y|^s<=Σ |w_m|^s α_s^r. The sum converges because τ(n)=n^o(1). For s>=2, the Rademacher moment bound is <=C_s(Σ |w_m|²Π|X|²)^(s/2); Minkowski in L^(s/2) gives <=C_s(Σ w_m²)^(s/2) α_s^r. Both yield the exponent. For s=1 split at N=exp(Cr). The head expectation <=α_1^r O(log²N), while the tail L² norm is N^(-1/2+o(1)); choose C>−2log α_1, yielding the same exponent. Limits of infinite sums follow from these uniform bounds.

**Stronger typical-scale law:** |Y_r|^(1/r)→8/(3π) in probability.

Upper bound is immediate by Markov and the s=1 estimate. For the lower bound let L=log|X| and tilt its law by density |X|/α_1. The tilted mean is x=E_tilt L=2log2−4/3, finite variance. If I=x−log α_1>0, LLN under the tilted product law and change of measure imply
    Pr[|r^(-1)Σ L_j−x|<=δ] >= (1-o(1)) exp(−r(I+δ)).
For N=exp((I+2δ)r), look at positive odd m∈[N,2N]. There are asymptotically N/2 independent magnitudes. The number k satisfying the displayed event is >=exp(δr/2) with probability tending to one by the binomial variance bound. As |w_m|>=8/(π²·2N), every one of those terms has magnitude >= const·exp(r(x−δ−I−2δ)) = const·exp(r(log α_1−3δ)).

Condition on all magnitudes and on all signs except these k. The remaining signs are independent fair bits. For any interval shorter than twice the smallest retained amplitude, the sign assignments putting the sum there form an antichain: strict containment of the '+' subsets raises the sum by at least twice that amplitude. Sperner's bound gives probability <=binom(k,floor(k/2))/2^k=O(k^(-1/2)), uniformly over the conditioned shift (including the infinite tail). For any fixed ε>0 choose 3δ<ε. Then Pr(|Y_r|<exp(r(log α_1−ε)))→0. Combining with the upper bound yields the asserted limit. This also quantifies why the variance escapes to rare configurations: typical observations shrink by 8/(3π) per additional independent CRT factor, yet the L² norm does not shrink at all.

**Scope:** first take each fixed-r arithmetic limit as established by Riemann, then study this family of distributions. A finite-Fermat statement with growing r would require uniform arithmetic approximation, especially in the tails. No claim of infinitely many composite Fermat rungs with any fixed r or growing r is made.

Three archive roots: [guarded Sperner budgets](https://github.com/eliottcassidy2000/math/commit/f0a6e3ff51a27837aa66473dbc161d6e94871ced), [Burnside divisor-profile theta](https://github.com/eliottcassidy2000/math/commit/fe2d5a1e10e1477c42a925c27dc4434698038f2b), [four-trace Sato–Tate Fermat probes](https://github.com/eliottcassidy2000/math/commit/eec72714a9dd4e5434890ef4833d36fca48adc13). The small-ball witness uses the physical sign bank, not a Gaussian approximation.
