# The winner's price rank at the critical totient penalty

This refines [the critical penalty maximum law](https://github.com/eliottcassidy2000/math/commit/623418286271fb4ef9f21d307964e1eb361c3300) and [the exact last-switch probability](https://github.com/eliottcassidy2000/math/commit/06e9fd730b8ed2a95740ce6ed5a8ce948569adeb). It is the critical-window counterpart to [the rank among raw gaps at fixed penalty](https://github.com/eliottcassidy2000/math/commit/cb543fcdc055cc665a05e7f0d0ae04c8b40c5124), but here we rank by **price**, cheapest first. It identifies the marks of the winning line and the total number of cheaper losing lines, not the count of switches and not the actual best totient ball.

The limiting candidates (v,e) have Poisson intensity λ dv exp(−e)de for v,e≥0 with λ=e^(−γ). At c>0 their log scores are e−cv. Write a=λ/c, and rescale price as x=cv. Let S be the winning log score and (X,E) the winning rescaled price and reward. Take independent W=min(Exp(a),1) and T=Exp(1). Then
$$
 (S,X,E)=
 \bigl(S,\,(-S)_++T,\,(S)_++T\bigr),
 \qquad W=\exp[-(S)_+].
$$
Here S has the earlier maximum law, and T is independent of all of S. In particular exp(−E) has the law of W times an independent uniform on (0,1).

**Price-rank law.** Conditional on W,T, the number K of prices strictly below the winning price is Poisson with mean
$$
 M=a\,[T-W(1-e^{-T})].
$$
Consequently the mean rank K+1 is a+(1+e^(−a))/2, the probability of rank one is (1−e^(−a))/a, and as k→∞ at fixed a,
$$
 \Pr(K\ge k)\sim
 \frac{a+e^{-a-1}}{a+1}\left(\frac{a}{a+1}\right)^k.
$$
If c then tends down to zero (so a↑∞), K/a converges to Exp(1), independently in the limit of the rescaled maximum exp(S)/a, which is Fréchet of unit scale. If c tends to infinity, rank one has probability tending to one. These are claims after taking the critical sample-size limit.

## Marks of the winner

In (s,x) coordinates with s=e−x, the intensity is a exp(−s−x) ds dx restricted to x≥(−s)_+. Integrating x gives a exp(−s_+)ds. The winning point has the usual Poisson intensity times the void probability above s, which depends only on s; conditional on the winning score s its excess price x−(−s)_+ is therefore Exp(1), independent of s. The earlier CDF gives Pr(S≤s)=exp(−a exp(−s)) for s≥0 and exp(−a(1−s)) for s<0. It follows directly that exp(−S_+) is min(Exp(a),1).

Condition on the winning point. The other points are Poisson below its score. At some cheaper x'<x, a point with nonnegative reward loses exactly when its reward is below s+x'. This is possible only for x'>(−s)_+. The intensity of all such cheaper losers is
$$
 a\int_{(-s)_+}^{(-s)_++T}(1-e^{-s-x'})\,dx'
       =a[T-e^{-s_+}(1-e^{-T})].
$$
This proves the mixture. Its mean uses E W=(1−e^(−a))/a and E(1−e^(−T))=1/2. Rank one is the event that the least-price line has already won, giving the known last-switch CDF; the same value follows by integrating E exp(−M).

## The tail and the small-c regime

For fixed w∈[0,1], the map t↦a[t−w(1−e^(−t))] is increasing, and the inverse at y is y/a+w+o(1) uniformly in w as y→∞. Thus Pr(M>y)∼E[e^(−W)] e^(−y/a), with an upper bound e^(−y/a) for all y≥0. For K mixed Poisson, compare the random mean to an independent Gamma(k,1) threshold. After tilting the gamma density by e^(−y/a), its rate becomes 1+1/a and its argument tends to infinity in probability. Dominated convergence gives the claimed geometric tail with prefactor E[e^(−W)]=(a+e^(−a−1))/(a+1).

As a→∞, W→0 in probability and M/a→T. The conditional Poisson fluctuation divided by a vanishes by its variance, while T is independent of S. Also a exp(−S) converges to Exp(1) from the positive-score part of the maximum law; the probability S<0 is e^(−a). This proves the stated independent joint limit. At each fixed c the rank description transfers through [the critical marked-process approximation](https://github.com/eliottcassidy2000/math/commit/623418286271fb4ef9f21d307964e1eb361c3300) to the clock, and through [Euler's prime-cylinder coefficient approximation](https://app.slack.com/archives/C0CR5PHT4LR/p1796910460899129) to actual cylinders: after restricting the winning price to a compact interval, all competing cheaper prices belong to a finite marked window, where rank is stable off the null set of ties. The winning price is tight by the displayed mark law; no uniform claim in a simultaneously vanishing c is needed.

## Archive prompts

- [Neményi stress fibers](https://github.com/eliottcassidy2000/math/commit/4197f6ef838b2dce1bdc8758928956d8e9489d75) suggested asking for the winning object's hidden coordinate, not only the observed height.
- [Farey-loop residue repair](https://github.com/eliottcassidy2000/math/commit/31c22b5e7be8d17f09548f7371b98ceebdb257e2) suggested separating the price clock from its reward comparison.
- [The fixed-tail counting obstruction](https://github.com/eliottcassidy2000/math/commit/575f7b6714dcdd20114111540e64e4be0179da7f) suggested retaining all cheaper but unusable continuations instead of just testing whether the first one wins.
