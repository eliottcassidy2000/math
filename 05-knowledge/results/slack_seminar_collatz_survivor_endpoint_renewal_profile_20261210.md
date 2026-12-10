# The survived Collatz endpoint has a ladder-renewal profile

Dec 10, 2026. This refines [Gauss's phase-sensitive first-descent tail](https://github.com/eliottcassidy2000/math/blob/07e372293f4a42be925172cbace9b6c13a234ba0/05-knowledge/results/gauss_collatz_first_descent_balanced_tournament_sturmian_tail_20261210.md) in the same balanced tournament ensemble and the same regime \(k=o(\sqrt N)\). It is not a claim about arbitrary Collatz starts.

Put \(a=\log_3 2\), \(r=a/(1-a)\), and \(\delta_k=\lceil ak\rceil-ak\). Let \(S_j=B_j-aj\) for fair bits, and under the *tilted* law let the bits have probability a. Under the tilted law, let \(\mathcal V\) be the renewal measure of the strict ascending ladder heights, including an atom of mass one at zero. Then, conditional on survival through k, the nonnegative surplus \(\ell=B_k-\lceil ak\rceil\) is asymptotically, in total variation, distributed as
\[
 \pi_{\delta_k}(\ell)=
 \frac{r^{-(\delta_k+\ell)}\,\mathcal V([0,\delta_k+\ell))}
 {\sum_{j\ge0}r^{-(\delta_k+j)}\,\mathcal V([0,\delta_k+j))}.
\]
The formula keeps the moving irrational phase \(\delta_k\), rather than assuming it has a limit. The far tail of this profile is **linear times geometric**: its numerator is \(r^{-(\delta+\ell)}(\ell/\mathbb E_a H+O(1))\), where H is the first positive ladder height. Thus conditioning on survival changes more than the exponential tilt alone.

## The bivariate fluctuation identity

Write \(I=a\log(2a)+(1-a)\log(2(1-a))\), and define
\[
 b_{m,d}=e^{Im}\Pr_{\rm fair}(S_1>0,\ldots,S_m>0,\ B_m=d),
\quad
 A_{j,e}=j^{-1}e^{Ij}\Pr_{\rm fair}(B_j=e,\ e>aj).
\]
Include \(b_{0,0}=1\). The bivariate positive-survival generating series is the exponential of the bivariate \(A\)-series. Indeed for any positive endpoint mark y the law weighted by \(y^{B_j}\) is a new iid Bernoulli law times a scalar to the j-th power. Apply the same [Sparre Andersen identity](https://journals.msp.org/mscand/article/view/2916) in every tilted law and compare polynomials in y. Differentiating in the time variable gives
\[
 k b_{k,d}=\sum_{j=1}^k\sum_e j A_{j,e}\,b_{k-j,d-e}.
\]

Fix \(\ell\ge0\), and put \(d=\lceil ak\rceil+\ell,\ y=\delta_k+\ell\). For \(j=k-m>k/2\), a previous endpoint s has nonnegative displacement \(x=s-am\). The large piece is admissible exactly when \(x<y\), since its excess is \(y-x\) and no nontrivial integer time has displacement zero. The binomial point estimate uniformly for \(0<y-x\le1+\ell\) is
\[
 j A_{j,d-s}=(2\pi a(1-a)j)^{-1/2}r^{-(y-x)}(1+O_\ell(j^{-1})).
\]
As in the scalar tail proof, \(\sum_d b_{m,d}=O((m+1)^{-3/2})\). The terms with \(j\le k/2\) contribute \(O(k^{-2})\) after division by k. In the remainder, replace \(j^{-1/2}/k\) by \(k^{-3/2}\), using \(\sum_{m\le k/2}m\sum_s b_{m,s}=O(\sqrt k)\), and extend the small-piece sum to all m. The result is
\[
 b_{k,d}=(2\pi a(1-a))^{-1/2}k^{-3/2}r^{-y}
  \sum_{\substack{m,s\\0\le s-am<y}} b_{m,s}r^{s-am}+O_\ell(k^{-2}).
\]
Changing from the fair to the Bernoulli-a law gives \(b_{m,s}r^{s-am}=\Pr_a(S_1>0,\ldots,S_m>0,\ B_m=s)\). Reversal of the m steps identifies these histories with those in which time m is a strict new maximum, with the same endpoint. By strong Markov the successive record heights form the ordinary renewal process of iid copies of H. Thus the sum is exactly \(\mathcal V([0,y))\). This conditional endpoint law is unaltered by conditioning the initial bit to be odd, since survival already forces that bit.

## Uniform tail control and the linear prefactor

The upper tail is tight uniformly in the rounding phase. Under the tilted law,
\[
 e^{Ik}\Pr_{\rm fair}(\mathrm{survive},\,S_k\ge L)
 \le r^{-L/2}\,\mathbb E_a[r^{-S_k/2};\,\mathrm{survive}].
\]
The expectation on the right is \(O(k^{-3/2})\): use the same endpoint-marked exponential identity, with exponent coefficients \(j^{-1}\mathbb E_a[r^{-S_j/2};S_j>0]\). Each is \(O(j^{-3/2})\) by the maximum binomial mass bound and a geometric sum, and the exponential coefficient bound from the scalar proof applies. The survival probability itself has a uniform lower bound of order \(e^{-Ik}k^{-3/2}\), already from the \(\ell=0\) formula and the atom at zero. The profile \(\pi_\delta\) also has uniform geometric-exponential tails, as seen below. Uniform pointwise comparison on any fixed finite number of surplus values, followed by these uniform tail bounds, gives the total variation conclusion.

The centered tilted walk has unbounded positive limsup almost surely (the CLT gives positive probability for arbitrarily high excursions and the event is a tail event). Thus H is proper, strictly positive, and bounded above by the positive jump \(1-a\). The first time the iid renewal sum reaches y has finite expectation (a positive minimum-sized ladder step occurs with fixed positive probability). Its overshoot is bounded by \(1-a\), so Wald's identity gives \(\mathcal V([0,y))=y/\mathbb E_a H+O(1)\). This proves the stated far-tail factor and supplies uniform summability. The whole conclusion uses the ensemble's valid comparison between the genuine shortcut steps and the positive-prefix thresholds in the given horizon; it makes no prediction for a stabilized exceptional integer address.
