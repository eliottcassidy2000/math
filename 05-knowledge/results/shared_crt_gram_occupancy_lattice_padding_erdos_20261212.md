# One padded CRT eigenvalue on the occupancy lattice

**Proved (exact old spectrum).** Let the \(D\ge2\) occupancies belong to \((1/N)\mathbb Z\), sum to one, and have the old divided shared-CRT Gram spectrum given exactly. One top eigenvalue after **one** empty mark separates any two distinct sorted occupancies by at least
\[
 c_D N^{-\max(2,\lfloor D/2\rfloor)}.
\]
In particular, the top read works at quadratic precision for both four and five marks. With **\(2N\)** empty marks one top read instead separates by at least \(1/(2N)\); a linear padding budget is necessary for such a uniform linear-scale guarantee in every dimension admitting an integer ideal Prouhet–Tarry–Escott pair, including \(D=2,\ldots,6\). These are exact-old guarantees, not joint-noise bounds.

This is a finite covariance-chart result, not a solution of [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25). For the density argument the separate obstacle is still uniform control of late harmonic exposure, rather than merely recovering a given finite occupancy.

## Fixed padding and the lattice gain

Let \(P(x)=\prod_{i=1}^D(x-p_i)\) and \(Q(x)=\prod_{i=1}^D(x-q_i)\). In the [divided shared-CRT normalization](shared_crt_gram_empty_mark_sharp_noisy_inverse_erdos_20261212.md), the old characteristic polynomial is \(xP'(x)/D\); the padded block on the original positions has characteristic polynomial
\[
 F_{m,P}(x)=\frac{mP(x)+xP'(x)}{D+m}
\]
after \(m\) empty marks. The old spectrum cannot distinguish these profiles exactly when \(P'=Q'\). If they are distinct, \(C=P-Q\ne 0\) is constant, so they share no root, not even an endpoint. This constant-difference formulation is the classical [ideal Prouhet–Tarry–Escott condition](https://www.cecm.sfu.ca/~pborwein/PAPERS/P163.pdf) after clearing the common denominator. Counts may repeat within either multiset.

Let \(R\) be the larger of the two spans and \(s=\lceil D/2\rceil,\ k=D-s\). Swap \(P,Q\) if necessary so \(p_D-p_1=R>0\), with indices now sorted. At least \(s\) of the \(q_i\) are at distance \(\ge R/2\) from **one** of \(p_1,p_D\): assign every \(q_i\) to a farther endpoint. At that endpoint \(a\), the other distances are at least \(1/N\), even if some \(q_i\) repeat. Therefore
\[
 |C|=|Q(a)|\ge (R/2)^sN^{-k}.
\]
This uses more than the integrality bound \(N^{-D}\) for a nonzero constant.

For \(m=1\), write \(\lambda_P,\lambda_Q\) for the two top padded eigenvalues. Negative rank-one interlacing puts each in its own occupied interval. Since both means are \(1/D\), all roots and both reads lie within distance \(R\) of \(1/D\). On the segment between the reads,
\[
 (D+1)|F'_{1,P}(x)|=|2P'(x)+xP''(x)|\ll_D R^{D-2};
\]
each occupancy factor is at most \(2R\), and \(0\le x\le1\). At \(\lambda_Q\) the padded polynomials differ by \(C/(D+1)\), while \(F_{1,P}(\lambda_P)=0\). The mean value theorem gives the stronger spread-sensitive separation
\[
 |\lambda_P-\lambda_Q|\gg_D N^{-k} R^{2-k}.
\]
If \(k=1\), use \(R\ge 1/N\); if \(k\ge2\), use \(R\le1\). The conclusion follows. Once the old spectrum fixes \(P'\), one exact reconstruction is to enumerate the compatible sorted lattice profiles and select the one whose top read matches within the error bound. No efficiency is claimed for this enumeration. The power is optimal for \(D=2,3,4,5\) by the examples below; we do not claim optimality at \(D\ge6\).

This complements the [all-ranks joint-noise result](https://github.com/eliottcassidy2000/math/commit/b9771ba9d4a56ac6273dc2b9355226a94a52d5d8) and [spread/padding analysis](https://github.com/eliottcassidy2000/math/commit/6bd214d3420ba9b8a6595c541b55b8a74732526e). In particular one cannot infer this claim by rounding the continuous top-read inverse. If the old data are inexact, the no-common-root argument need not apply.

## Linear padding budget

The old exact spectrum fixes a fiber in which distinct profiles have distinct maxima, spaced at least \(1/N\). For \(a=\max p_i\), the padded top eigenvalue lies in
\[
 \left[a-\frac{a}{D+m},\,a\right].
\]
Indeed the padded occupied matrix is \(\operatorname{diag}(p)-vv^\mathsf{T}/(D+m)\), with \(v_i=\sqrt{p_i}\). The upper bound is PSD comparison, and the lower is the Rayleigh quotient of a maximal coordinate. If \(m\ge2N\), the intervals for different maxima are separated by at least \(1/(2N)\). Thus the highest occupancy alone indexes the old fiber, and top-read error strictly below \(1/(4N)\) suffices.

The linear budget is not only sufficient. Take any distinct integer ideal pair \(A,B\) of length \(D\), let \(H=\sum A=\sum B\), and translate both multisets by the same positive integer \(t\). Their occupancy vectors have counts \(t+A,t+B\) and common denominator \(N=Dt+H\). Let \(U(y)=\prod_{a\in A}(y-a)\) and \(V(y)=\prod_{b\in B}(y-b)\); \(U'=V'\) and \(U-V\) is a nonzero constant. Every critical point of \(U\) is simple: a repeated critical point would lie at a repeated root of each real-rooted polynomial, by ordered Rolle interlacing, contradicting disjointness.

In the coordinate \(x=(t+y)/N\), the padded equation for the first profile becomes
\[
 (t/N+y/N)U'(y)+(m/N)U(y)=0,
\]
and analogously for \(V\). For \(1\le m=o(N)\), bounded \(y\) sees a perturbation of \((1/D)U'\) of size \(O_{A,B}(m/N)\). Each simple critical point \(c\) therefore has one root of each equation at distance \(O_{A,B}(m/N)\) from it, by signs on either side and nonvanishing derivative. More precisely, Taylor expansion gives
\[
 y_U-y_V=-\frac{D(U(c)-V(c))}{U''(c)}\frac mN
              +O_{A,B}\!\left((m/N)^2\right).
\]
These are exactly the \(D-1\) nonbottom padded roots. To see that the extra root lies below them, in the original coordinate test the padded quotient on the unit vector \(v\): \(\sum_i p_i^2-1/(D+m)=1/D+O_{A,B}(N^{-2})-1/(D+m)\), below the cluster when \(m=o(N)\). Going back to \(x\), every nonbottom read differs by \(\Theta_{A,B}(m/N^2)=o(1/N)\) while the old spectra coincide. For \(m=1\) this is a matching obstruction in dimensions where the fixed-pad bound above is quadratic.

Integer examples (negative entries are not needed). The last column gives the common power sums of orders \(1,\ldots,D-1\); it is enough to check these by integer arithmetic and apply Newton's identities.

| \(D\) | \(A\) | \(B\) | Common power sums |
|---:|---|---|---|
| 2 | \(0,2\) | \(1,1\) | \(2\) |
| 3 | \(0,3,3\) | \(1,1,4\) | \(6,18\) |
| 4 | \(0,3,4,7\) | \(1,1,6,6\) | \(14,74,434\) |
| 5 | \(0,4,8,16,17\) | \(1,2,10,14,18\) | \(45,625,9585,153409\) |
| 6 | \(0,3,5,11,13,16\) | \(1,1,8,8,15,15\) | \(48,580,7776,109444,1584288\) |

## Archive lenses and the next test

- [March reverse compression](https://github.com/eliottcassidy2000/math/commit/261a9d283f4d5654d9c4fdf380af1684e5abfb7b) keeps the exact residual after stripping a structured summary. Here stripping the common derivative leaves a constant. Price its integer residual via the endpoint product, not via a general continuous root lemma.
- [July spectral insertion-response, THM-1920](https://github.com/eliottcassidy2000/math/commit/b4447fa9b10d2a6aa93b979daf881372f109ad92) separates the insertion pattern from the derivative/deletion term for tournament skew spectra. Here the common derivative is the forgotten spectrum's invariant and empty insertion exposes the residual. The two spectra are different objects; no tournament conjugacy is inferred.
- [November ready-return polarity and phase quotient](https://github.com/eliottcassidy2000/math/commit/6ef21267adf399f85beb758f94eafe98a529037e) gives an explicit collapsed orbit under an attempted chart transfer. Here the hostile control is a translated integer pair with exactly identical old data, on an actual common count grid, rather than the rounding of two near-isospectral real profiles.

Open follow-up: for \(D\ge6\) decide whether large-span integer ideal pairs can approach the endpoint-product bound, or whether the equal lower moments force at least one additional factor of the span. That is an arithmetic question beyond the root-matching estimates.
