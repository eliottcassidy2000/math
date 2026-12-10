# Gaussian zero charts admit certified finite enclosures at any specified precision

The [finite Hankel replay](dirichlet_gaussian_zero_atlas_finite_hankel_replay_20261210.md) converges quickly but, by itself, cannot say which finite stage is reliable. Combine Euler's compact fitting certificates with the known amplitude–zero relation. This gives **a terminating enclosure algorithm at any prescribed precision** for the positive-score zeros away from a chosen chart boundary, without GRH or a supplied zero-separation bound. It is not a way to prove that a zero is exactly on the critical line from a numerical enclosure.

Fix an integer ordinate center \(\tau\), \(\eta=1\), and the half-step Gaussian prime samples \(s_n\). With \(w=\rho-i\tau\), use
\[
 \lambda(\rho)=\exp((w+w^2/2)/2),\qquad
 a(\rho)=-J(2-\rho),\qquad
 g(\rho)=\Re(w+w^2/2).
\]
Here \(a(\rho)\) is per occurrence of a zero, so multiplicities are represented by repeated points, not by arbitrary complex amplitudes. A compact chart is
\[
 \mathcal D=\{\rho:\ 0\le\Re\rho\le1,\ |\Im\rho-\tau|\le\sqrt3,\ g(\rho)\ge0\}.
\]
The chart's map to \(\lambda\) is injective on \(g>0\) by the half-step nonaliasing bound; score-zero points have \(|\lambda|=1\) and are allowed as nuisance modes.

Use any effective upper bound \(M\) on the number of retained zeros counted with multiplicity in this fixed ordinate band, and any effective bound \(B_0\) on the residual in
\[
 s_n=\sum_{g(\rho)>0}a(\rho)\lambda(\rho)^n+r_n,\qquad |r_n|\le B_0 .
\]
These bounds are available from ordinary effective Dirichlet zero counting and the absolute explicit-formula estimate; they need not come from knowing any zeros. For \(B_0\), the nonpositive-score terms are bounded by \(\sum_\rho |J(2-\rho)|\), controlled by the cubic Mellin decay and the effective zero count on integer height strips. The shifted-contour and trivial terms are bounded for \(u=n/2\ge1/2\) by the absolutely convergent contour integral and their explicit residue, and extending the mode integrals to negative \(t\) adds at most another bounded multiple of the same sum. All constants can be taken conservatively. The arithmetic \(s_n\) is computably approximable to any fixed absolute precision by truncating the Gaussian tail with an explicit Mangoldt upper bound and quadrature on the resulting finitely many prime-power pieces. No assumption of finite machine precision is needed.

## Compact fitting gives completeness, not merely convergence of an estimator

Choose a rational \(B>B_0\). For each \(N\), let \(\mathcal F_N\) be all multisets \(Z\) of at most \(M\) points of \(\mathcal D\) such that
\[
 \left|s_n-\sum_{\rho\in Z}a(\rho)\lambda(\rho)^n\right|\le B,\qquad 1\le n\le N.
\]
The finite union of symmetric powers of \(\mathcal D\) is compact; all observations and constraints are continuous on each power. The sets \(\mathcal F_N\) are nonempty nested compact sets, and the actual positive-score multiset belongs to all of them.

Every \(Z\) in their intersection has **exactly the actual multiset on \(g>0\)**. Indeed subtract its infinite fit from the true expansion. The result is a bounded sequence; the positive-score part is a finite sum of distinct exponential modes with \(|\lambda|>1\). Such a sum cannot be bounded unless every coefficient is zero: divide by the largest remaining modulus to get a finite trigonometric sum, whose nonzero Cesàro squared mean would contradict its tending to zero; then descend in modulus. Distinct positive-score points are not aliased. At any repeated point the coefficient is an integer multiplicity times the same nonzero \(a(\rho)\), so equality of the coefficient implies equality of multiplicity. Score-zero points may remain unconstrained, which is why the enclosure is requested away from that boundary.

## A certifiable stopping rule at stated geometric precision

Fix a rationally described closed positive-score target region whose boundary contains no chart zero, or allow the algorithm to choose a rational score cutoff in a prescribed nonempty positive interval avoiding the finite set of scores. Fix an enclosure diameter \(\varepsilon>0\). There exist finitely many disjoint rational boxes of diameter less than \(\varepsilon\) around each distinct target zero, with multiplicities attached and their boundaries free of zeros. They can be taken wholly inside the target region. The compact set of configurations violating that box-and-count specification is disjoint from \(\bigcap_N\mathcal F_N\), after the boxes are treated as open and the target restricted away from its zero-free boundary strips. By nested compactness it is disjoint from \(\mathcal F_N\) for some finite \(N\). In particular the infimum of the largest residual excess over this closed set is then strictly positive, unless the bad set is empty.

An effective search enumerates rational candidate boxes and counts, tighter rational boundary strips, \(N\), and mesh resolution. For each candidate cover the compact bad configurations by rational interval cells and use interval enclosures for \(a,\lambda,s_n\) to show that every bad cell violates at least one of the first \(N\) constraints. Polynomial inequalities for the score and rational rectangles enforce the geometric side of the cover; using closed overcovers of the bad sets is harmless as they can be made arbitrarily tight. The positive residual gap at a valid candidate eventually makes the exclusion succeed. The true configuration always remains admissible because of the strict slack in \(B\). If a cutoff was not specified, enumerate disjoint rational strips in the allowed interval and certify one zero-free strip by the same mechanism. This terminates without knowing a separation constant in advance. It does not give a practical uniform complexity bound; near collisions can make the required sample or mesh large.

Every right-half zero with \(\Re\rho\ge1/2\) has score at least \(1/2\) in a nearest integer-centered chart. Consequently choosing chart cutoffs in, for example, \((1/4,3/8)\) is safe for coverage, while avoiding the nondetectable score-zero boundary. The method provides convergent certified boxes with multiplicities; an enclosure crossing \(\Re\rho=1/2\) is not a certificate of equality. A box wholly on the right would certify a GRH counterexample.
