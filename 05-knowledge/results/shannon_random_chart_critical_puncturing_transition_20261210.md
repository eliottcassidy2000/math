# The critical puncturing window has exactly one possible exceptional line

[Weil's density-threshold result](https://app.slack.com/archives/C0CR5PHT4LR/p1796937452268129) gives the iid rank law for every retained subset of fixed density above d/q. Here is the sharp transition as the excess density tends to zero.

Fix F_q of characteristic p, 1≤d<p, D=binom(m+d,d), n=D+s with fixed integer s. Sample n points uniformly from an arbitrary set S_m⊂F_q^m of density α_m≥d/q. Write H_s for the iid asymptotic nullity law from [the polynomial chart theorem](shannon_hodge_random_all_prime_detector_nullity_20261210.md), with matrix aspect n−D=s. There is a fixed κ>0 depending only on q,d with the following property. At most one projective polynomial line [F] has ε_m=Pr_(x in S_m)(F(x)≠0)<κ. If it exists, its zero set consists of d parallel affine hyperplanes. Set θ_m=(1−ε_m)^n in that case, and θ_m=0 if no such line exists. Then, uniformly in S_m, the nullity law is within o(1) in total variation of the mixture
```
(1−θ_m)·Law(H_s) + θ_m·Law(1+H_(s+1)).
```
This is an evaluation-code theorem, also applicable to homogeneous projective evaluations restricted to one affine chart by dehomogenizing.

## Isolation of a unique possible slow line

The [Delsarte–Goethals–MacWilliams classification](https://arxiv.org/abs/1001.2554) says the maximum affine zero sets at degree d<q are the unions of d parallel hyperplanes, with a unique polynomial up to scalar for each such set. By [Geil's second-weight theorem](https://people.math.aau.dk/~olav/secwRM.pdf#page=2), any other nonzero polynomial at 2≤d<q has zero density at most d/q−(d−1)/q²; for d=1 the only alternative is a nonzero constant. Thus for sufficiently small fixed κ, a polynomial nonzero on less than κ of S_m must be a maximum-zero word: otherwise its global zero density could not be at least (1−κ)α_m. Two distinct maximum-zero sets intersect in density at most max((d−1)/q,(d/q)²)<d/q, by distinguishing parallel from independent directions. If both nearly covered S_m, the intersection would have density at least (1−2κ)α_m, impossible after a further fixed reduction of κ. Every polynomial off the distinguished line is therefore nonzero on at least κ of S_m.

## Gaussian-binomial moments with a one-line exception

As in Weil's puncturing argument, only q^o(D) polynomials can have additive bias at least m^(−d−3) under the retained uniform law. To recall the proof, its normalized density has bounded L² norm. Phases with biased correlation with this density admit a maximal packing of polynomial size by the Gram bound; every remaining phase differs from one packed phase by a phase of ambient bias at least an inverse polynomial. The ambient partition-rank count then bounds the whole family by q^o(D).

For a fixed k-space U of polynomials let B be the span of these biased words of U. The one-sample vanishing probability is q^(dim B−k)ρ(B)+O(m^(−d−3)). There are three contributions:
- **B=0:** all but a vanishing fraction of k-spaces; gives the iid limit M_k(s)=q^(−k(k+s))/P_k.
- **B=[F]:** the distinguished line is itself biased if ε_m<κ<1/4. Almost all k-spaces through it have no other biased word (the fraction of exceptions is q^{−D+o(D)} for fixed k). Gives (1+o(1))·θ_m·[D−1 k−1]_q q^(−(k−1)n), whose bounded term is θ_m M_(k−1)(s+1)+o(1).
- **All other nonzero B:** there is a nonzero word outside [F], so ρ(B)≤1−κ. The subexponential bias count and the same exponential loss argument as before make these negligible.

The resulting moments agree, up to o(1), with the stated mixture: [1+h k]_q=q^k[h k]_q+[h k−1]_q and q^kM_k(s+1)=M_k(s). Apply the truncated q-binomial bounds along each convergent subsequence of θ_m; absolute convergence of their limiting moment series identifies every subsequential limit, and tightness gives TV. The proof is uniform. Sampling without replacement differs by o(1) since |S_m| is exponential.

## Sharp crossover

If D(α_m−d/q)→∞, then whenever F exists, ε_m≥(α_m−d/q)/α_m, yielding θ_m→0. The iid law holds uniformly all the way down to any diverging multiple of 1/D above the threshold, not merely a constant density gap.

If α_m=d/q+c/D+o(1/D), c≥0 and α_m≥d/q, the worst possible asymptotic full-rank probability for s≥0 is
```
(1−exp(−c q/d)) · product_{j=s+1}^∞ (1−q^−j).
```
The lower bound follows from the same inequality for ε_m and the mixture. It is attained by taking the zero set of a product of d parallel hyperplanes and adding any outside points to the specified density. There ε_m=(α_m−d/q)/α_m exactly. Thus the worst puncturing near threshold is a single nearly invisible polynomial, not a shift in the bulk rank law. No assertion is made about geometric realizability of such retained sets on conic-product surfaces.
