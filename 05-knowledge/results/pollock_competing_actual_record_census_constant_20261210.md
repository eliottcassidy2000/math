# The competing Pollock census lives at a smaller double-log scale

December 10, 2026. Refines the seminar's [joint-census proposal](https://app.slack.com/archives/C0CR5PHT4LR/p1796902081241729) for the [actual tetrahedral and icosahedral counts](pollock_platonic_four_density_and_record_competition_20261210.md). The Mertens inversion is crucial: the power \(a+b\) is on \(\log\log X\) **inside** the exponent defining the prime cutoff, not on \(\log X\).

Put \(L=\log\log X\), and write \(Z_T,Z_I\) for the normalized weighted short-range counts. Fix \(a,b>0\), \(s=a+b<1\), and \(\kappa_T,\kappa_I>0\). Define
\[
 M_p^\times=\sup_{u\in\mathbf Z_p}\sigma_{T,p}(u)\sigma_{I,p}(u),
 \qquad C_\times=e^{2\gamma}\prod_p(1-1/p)^2 M_p^\times ,
 \qquad c=\sqrt{\kappa_T\kappa_I/C_\times}.
\]
This product uses the odd/even branches chosen in the actual representation theorems. At large \(p\), the two divisibility rails are disjoint, so \(M_p^\times=1+2/p+O(p^{-3/2})\) and the product converges to a positive constant.

Let \(A_X\) count the targets \(X<N\le2X\) satisfying \(Z_T(N)\ge\kappa_T L^{2a}\) and \(Z_I(N)\ge\kappa_I L^{2b}\). Then
\[
            \log\log(X/A_X)=(c+o(1))L^s .
\]
The same conclusion holds at \(s=1\) if \(c<1\). If \(s>1\), or \(s=1\) and \(c>1\), no target outside the polynomially smaller analytic exceptional set can satisfy both for large \(X\).

## Upper bound

For any fixed \(\eta>0\) choose \(y=\exp((1-\eta)cL^s)\). Mertens and the convergent renormalized product give the cap
\[
 \prod_{p\le y}M_p^\times=(C_\times+o(1))(\log y)^2
      =(1-\eta)^2\kappa_T\kappa_I L^{2s}(1+o(1)).
\]
Thus to reach the target product the two disjoint rails above \(y\) must furnish a fixed positive logarithmic excess, after the summable \(O(p^{-3/2})\) error. Their logs are bounded by the sums of \(2/p\) for primes dividing \(N\) and \(27N-16\), respectively. Exponentiate with parameter \(y\); Cauchy–Schwarz bounds the averaged product by the corresponding separate exponential moments with parameter \(2y\). For each linear rail, its values on \((X,2X]\) are in an interval of positive integers bounded by \(O(X)\). The positive squarefree expansion and an upper count of \(O(X/d)\) values divisible by \(d\) bound each average by a constant times
\[
 \prod_{p>y}\left(1+\frac{e^{4y/p}-1}{p}\right)=O(1).
\]
There is no floor error here because the sum is bounded by a sum over all integers up to a constant times \(X\). Markov bounds the exceedance by \(O(Xe^{-c_\eta y})\). The discarded analytic errors give only \(O(X^{119/120+\epsilon})\) more targets; since \(y=o(\log X)\) for the claimed cases, this is negligible for the upper bound at this scale.

## Lower bound with both thresholds

Take \(y=\exp((1+\eta)cL^s)\), still \(o(\log X)\) when \(s<1\) or when \(s=1,c<1\) and \(\eta\) is sufficiently small. At a fixed finite prime bank choose one residue condition per prime giving a jointly near-maximal product, with total logarithmic loss as small as desired. Fix this bank large enough that later \(O(p^{-3/2})\) errors, as well as any one weight \(\log(1+2/p)\), have arbitrarily small size. The choices in this bank give fixed separate starting logs.

At each remaining prime through \(y\), choose one of the two central rail residues, accumulating the weight \(\log(1+2/p)\) for that series only. The two required separate increments each tend to infinity. Their sum is less than the total available weight plus the small-bank starting logs by a fixed positive margin, since \(\prod_{p\le y}M_p^\times\sim(1+\eta)^2\kappa_T\kappa_I L^{2s}\). A greedy partition of the small weights therefore reaches both thresholds with margin (stop the first part just above its requirement and give the rest to the second). This also absorbs the summable large-prime errors and the uniformly small lower tail beyond \(y\).

The combined CRT class has modulus at most \(\exp(O(y))=X^{o(1)}\), so it supplies \(X\exp(-O(y))\) eligible local targets. Removing the polynomially smaller analytic exceptions leaves the same count at the double-log scale, and the fixed margins transfer to the actual counts. Taking \(\eta\downarrow0\) proves the formula. For the impossible cases bound the product by \((C_\times+o(1))L^2\) using cutoff \(y=\log X\): above it the divisor rails of \(N(27N-16)\) cost only \(O(1/\log\log X)\).

In particular one cannot use \(y=(\log X)^s\) here: it would give \(\log\log y=\log\log\log X+\log s\), not \(s\log\log\log X\). Powers of \(\log X\) are instead appropriate when the target product asks for a fixed fraction of its full square-log record.
