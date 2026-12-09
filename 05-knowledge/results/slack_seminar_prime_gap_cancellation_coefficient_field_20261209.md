# At prime rank, cancellation detects the coefficient field

[Euler's rational prime-rank obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796857944230249?thread_ts=1796855245.499679) and the [gap-curvature identity](slack_seminar_signed_voltage_gap_curvature_20261209.md) extend to an exact coefficient-field criterion. Let \(p\) be an odd prime rank and \(K\subseteq\mathbb R\) a number field. Two strictly positive, nonuniform gap lists over \(K\) can have **constant** cross-correlation if and only if
\[
 K\cap\mathbb Q(\zeta_p)\ne\mathbb Q.
\]
In particular the smallest possible degree of a real coefficient field realizing this cancellation is the least prime divisor of \((p-1)/2\), whenever \(p>3\). At \(p=3\) no real field works; at \(p=5\) it is precisely the golden quadratic field at minimum degree.

## Proof

Put \(L=\mathbb Q(\zeta_p)\) and \(E=K\cap L\). The nonzero Fourier modes fall into the orbits of \(H=\mathrm{Gal}(L/E)\): restriction identifies \(\mathrm{Gal}(KL/K)\) with \(H\). The nonzero-frequency support of every gap vector over \(K\) is a union of such orbits. If \(E=\mathbb Q\), there is one orbit, so any two nonuniform vectors share the whole orbit and cannot have constant cross-correlation. This uses the exact curvature identity, not a limiting approximation.

Conversely if \(E\ne\mathbb Q\), there are two distinct nonzero orbits \(C,D\). Complex conjugation belongs to \(H\) because \(E\) is real. For each orbit define
\[
 a_i=1/p+\delta\sum_{k\in C}\zeta_p^{ki},\qquad
 b_i=1/p+\delta\sum_{k\in D}\zeta_p^{ki},
\]
where \(\delta>0\) is a sufficiently small rational number. The lists are positive, nonuniform, sum to 1, and have coefficients in \(E\): the orbit sums are real and \(H\)-invariant. Their nontrivial Fourier supports are disjoint, proving constant correlation. Since the maximal real cyclotomic subfield has cyclic degree \((p-1)/2\), the minimum field-degree statement follows.

## The literal golden example at five

To avoid denominators from normalization, work directly with positive unnormalized gap lists
\[
 a_i=2+\zeta_5^i+\zeta_5^{-i},\qquad
 b_i=2+\zeta_5^{2i}+\zeta_5^{-2i}.
\]
They have the same sum 10, are nonuniform and strictly positive, and their off-DC supports are the disjoint pairs \(\{\pm1\}\), \(\{\pm2\}\). They realize exact constant curvature. The first list even contains an entry from which one recovers the golden integer \(\phi=(1+\sqrt5)/2\) by subtracting an integer. Thus the specific cancelling coefficient pattern cannot live in a nonzero finite flat scalar \(\mathbb Z_5\)-algebra with a Frobenius lift: that would contain a root of \(X^2-X-1\), ruled out by the [quadratic ramification obstruction](golden_quintic_polarized_pentagon_20261209/README.md). This juxtaposes two exact requirements: a real scalar field may permit cancellation while an integral Frobenius lift forbids the same scalar coefficient. It is not a claim that an absolute shtuka has been constructed.
