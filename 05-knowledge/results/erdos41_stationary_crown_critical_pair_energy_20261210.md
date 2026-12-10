# Erdős #41: finite critical 2/3 pair energy in every stationary crown

December 10, 2026. This refines the [signed-output scenery budget](https://app.slack.com/archives/C0CR5PHT4LR/p1796945154770649) by extracting a condition on the **input pairs**. It does not rule out all possible sparse-support sceneries.

Let \(A\subset\mathbb N\) have distinct unordered sums of three, allowing repeated summands, and suppose \(\liminf A(X)/X^{1/3}>c>0\). Let \(\mu\) be any vague subsequential limit of \(X^{-1/3}\sum_{a\in A}\delta_{a/X}\), and let \(S_R\mu(B)=R^{-1/3}\mu(RB)\). Fix a compact crown \(I=[a,b]\), \(0<a<b<\infty\), and \(R>b/a\). For any \(S_R\)-invariant probability law on these limits, the following bound holds:
\[
 \mathbb E \int_0^1 \frac{(\mu|_I)^{\otimes2}\{(x,y):|x-y|\le r\}}{r^{2/3}}\,\frac{dr}{r}
 \ \le\ \frac{6}{c}\log R.
\]
Consequently the restricted measure has finite \(2/3\)-Riesz energy almost surely, simultaneously on all compact crowns away from zero. In particular it gives zero mass to every set with sigma-finite \(2/3\)-dimensional Hausdorff measure. Combined with the earlier singularity argument, the required stationary crowns are purely singular but cannot be supported on a thin critical-dimensional fractal.

## Signed packing

Writing \(m\) for the number of \(A\)-points in an interval of length \(L\), the \(B_3\) condition gives \(\binom{m+2}{3}\le 3L+1\). This gives a local mass bound and atomlessness of every rescaled limit. The lower counting bound yields \(\mu([0,r])\ge cr^{1/3}\) for every \(r>0\).

For a bounded input chart, \(a+b-c\) determines \(c\) and the unordered pair \(\{a,b\}\) whenever \(c\notin\{a,b\}\): an equality of signed sums gives equal unordered sums of three, and comparison of multiplicities forces \(c=c'\). The coincidences excluded in this argument have \(O(X^{2/3})\) triples on that chart, hence vanish after the normalization by \(X\). Each integer output in a bounded interval has at most two ordered regular representations. The limiting signed pushforward is therefore bounded by twice Lebesgue measure, first for compactly restricted inputs and then monotonically for the full input measures.

## Pull the signed packing bound back to pairs

Write \(D_I(\mu,r)=(\mu|_I)^{\otimes2}\{|x-y|\le r\}\). For a fixed \(0<\delta\le1\), let the positive input \(z\) run in \([0,\delta]\), and let a second input and the negative input both run in \(I_j=R^jI\) subject to \(|x-y|\le\delta\). Then \(z+x-y\in[-\delta,2\delta]\). The \(I_j\) are disjoint as \(j\) varies. Hence
\[
 \mu([0,\delta])\sum_{j\ge0}D_{I_j}(\mu,\delta)\ \le\ 6\delta.
\]
Rescaling the two crown inputs, and using the lower bound for the third, gives the following **deterministic** multiscale inequality, before taking any expectation:
\[
 \sum_{j\ge0}
 \frac{D_I(S_R^j\mu,\delta R^{-j})}{(\delta R^{-j})^{2/3}}
 \le \frac6c .
\]
Under stationarity the \(j\)-th expected response is the expected response of the original random \(\mu\) at \(\delta R^{-j}\). Integrating \(\delta\in[R^{-1},1]\) with \(d\delta/\delta\) joins those scaled intervals into \((0,1]\). Tonelli gives the asserted bound.

For \(s=2/3\), the inner integral is \(s^{-1}\iint_{I^2}(|x-y|^{-s}-1)_+\,d\mu(x)d\mu(y)\). The separated-pair contribution is bounded by \(\mu(I)^2\), uniformly on fixed crowns by the packing bound. It suffices to take a countable exhaustion by crowns to get simultaneous finiteness. For a finite-energy measure, finiteness of the potential implies \(\mu(B(x,r))/r^s\to0\) for almost every \(x\). Covering a finite-\(\mathcal H^s\) set by arbitrarily small balls centered on subsets where that ratio is uniformly small then proves zero mass; countable unions give the sigma-finite version.

For a quantitative interpretation, if a positive-mass crown subset can be covered at all small scales by \(C r^{-2/3}\log(1/r)\) intervals of length \(r\), Cauchy–Schwarz gives \(D_I(\mu,r)/r^{2/3}\gtrsim1/\log(1/r)\). That would exhaust the integral budget. This rules out even that mild logarithmic enlargement of a critical covering law; the restriction is not merely a strict positivity test at one distance.

The exponent \(2/3\) is the split of one signed incidence budget between the two repeated inputs after paying the third input's guaranteed \(r^{1/3}\) root mass. Keeping the unaveraged pair statistic is essential: stationarity is used only after the three roles have been separated.
