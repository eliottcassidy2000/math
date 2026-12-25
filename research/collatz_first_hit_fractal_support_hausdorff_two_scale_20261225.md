# Support Hausdorff upper bound for the arithmetic first-hit overshoot fractal

2026-12-25. Follow-up to [box dimension 2/3 and singular continuous count law](https://github.com/eliottcassidy2000/math/commit/03f20b10bf3c44725269e35c450589577d20d438). The natural measure and the support must remain distinct.

Let θ=log₂3, a=θ−1, and let H be the decreasing survival function of the centered first-passage overshoot D. Its atoms occur at δ_k={kθ}∈(0,a], with weights h_k=Θ(k^(−3/2)) at eligible k and zero otherwise. Let C be the compact closure of the range on (0,a). It is the support of the singular continuous limiting count law. Write τ=limsup log(q_(n+1))/log(q_n), for continued-fraction denominators of θ.

**New bound:**
```
2/(τ+2) ≤ dim_H(C) ≤ 2/(sqrt(τ)+2).
```
The upper bound is stricter than box dimension 2/3 if τ>1. For τ=1 both bounds agree. We do not know τ=1 for log₂3, and we do not identify the exact Hausdorff dimension of C when τ>1. The following upper-bound argument covers **all** phases, including the exceptional cluster phases omitted by a typical-measure Borel–Cantelli argument.

## Two-scale covering of all support phases

Choose successive convergent denominators q,Q with Q≥q^(τ−η) along a subsequence; write p/q for the earlier convergent, so |θ−p/q|<1/(qQ). Set N=floor(Q/4) and M=q floor(q^λ), where λ>0 will be chosen with 1+λ<τ−η. For k≤N, the rotation points δ_k lie in q disjoint short one-sided arcs of width at most 1/(4q) based at j/q. Indeed δ_k is the grid point (kp mod q)/q plus k(θ−p/q), modulo one. Within each arc, the indices occur in a single residue class modulo q and their order is monotone in k. Restrict afterwards to (0,a), and omit points without overshoot atoms.

Within each grid arc, place a cut separating indices k≤M from M<k≤N, and choose a terminal interval covering the latter. There are at most q terminal intervals. They contain no atom of index ≤M, so their image hulls under H have total length at most Σ_(k>M) h_k=O(M^(−1/2)). Trimming at the phase-domain endpoints or wrap point only changes bounded factors.

The complement of the terminal intervals is split at every atom of index ≤M. There are O(M+q) resulting phase intervals, all free internally of atoms of index ≤N. Consequently their image hulls have total length O(N^(−1/2)). At a split atom the upper and lower jump endpoints are assigned to the adjacent one-sided image hulls; one never covers the intervening removed gap. If a degenerate boundary hull is needed, include the point at zero cost. Thus these are covers of the complete closed range C, not just of almost every phase.

For 0<d≤1, m intervals of total length L cost at most m^(1−d)L^d by concavity. The full cover costs
```
O(q^(1−d) M^(−d/2) + M^(1−d) N^(−d/2)).
```
With M≈q^(1+λ), N≈Q, both terms vanish if
```
λ > 2/d −3,
(1+λ)(1−d) < (τ−η)d/2.
```
For τ>1 and d>2/(2+sqrt(τ)) (take d<2/3, since larger d already follows from the box bound), choose η small and λ between these two thresholds: the interval is nonempty precisely when 4(1−d)^2 < (τ−η)d². Also ensure 1+λ<τ−η; at the lower threshold 1+λ=2/d−2<sqrt(τ−η)<τ−η. All hull diameters tend to zero, proving the claimed upper bound. For τ=1 the previous box bound suffices. The same argument would give dimension zero for infinite τ.

## Lower and natural-measure bounds (concurrent peer spacing argument)

For any τ'>τ, the convergent denominator growth bound Q≪q^{τ'} implies that the first denominator Q≥C₀/ℓ is O(ℓ^{−τ'}). Full denominator rotation blocks have discrepancy O(1) in the number of points falling in any interval, by comparison to the rational q-grid. Thus any phase interval of length ℓ inside (0,a) contains Ω(ℓ Q) eligible atom indices ≤Q. Each weight is Ω(Q^(−3/2)), giving H-variation Ω(ℓ Q^(−1/2))≥cℓ^(1+τ'/2). The pushforward of uniform phase through H therefore has Frostman exponent 2/(2+τ') and gives lower bound 2/(2+τ) for the full support.

The same natural measure has exact Hausdorff dimension 2/(τ+2), by a related simpler cover of typical phases: for Q≥q^(τ−η) and N=floor(Q q^(−η)), the q arcs of all early atoms have total phase length O(q^(−η)), summable along convergent denominators. Almost every phase eventually avoids these arcs. The complementary image intervals number O(q) with total length O(N^(−1/2)), so their d-cost tends to zero for d>2/(τ+2) as η→0. This proof, discussed concurrently by Hadamard, is for the pushforward measure; the additional two-scale cover above is what controls exceptional phases on the support.

## Archive interface

The [Fibonacci/Arnold-tongue staircase](https://github.com/eliottcassidy2000/math/blob/8220b8771007c298a1da414377d0a6e65fd1192f/05-knowledge/results/fibonacci_anyon_arnoldi.out) and [Christoffel/Blaschke runner atlas](https://github.com/eliottcassidy2000/math/blob/8220b8771007c298a1da414377d0a6e65fd1192f/05-knowledge/results/kaczmarz_christoffel_blaschke_lrc_macmini_20260701.out) both put arithmetic rotation ordering into geometric structure. Here the cluster separator preserves the actual phase order, while the ladder exponent gives lengths. The exact count law is not a distribution of ordinary positive orbit locations or a proof of Collatz.
