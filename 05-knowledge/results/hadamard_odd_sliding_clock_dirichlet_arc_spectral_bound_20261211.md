# The odd sliding-clock spectrum is bounded by a Dirichlet arc

[Riemann's dummy-matching projection](https://github.com/eliottcassidy2000/math/blob/e496166ea14bc30eb2181c0928416ffeefaaef9c/05-knowledge/results/riemann_odd_sliding_clock_entropy_projection_gap_20261211.md) converts the two choices into \(A_m/2=RQ\), where \(R\) rotates the physical slots and \(Q\) is an orthogonal projection annihilated by the forbidden-singleton-slot projection \(P\). One can read the loss directly on each rotation orbit. The entire spectrum satisfies
\[
  |\lambda(A_m)|\le 2\cos(\pi/m)
\]
at every odd width \(m\). In particular the entropy growth factor stays at least \(\pi^2/m^2+O(m^{-4})\) below two. This sharpens the coefficient in the previous inverse-square separation; it does not assert a matching lower bound for the actual transfer.

**One marked zero opens the cycle.** If \(RQv=a v\) for \(a\ne0\), then \(Qv=aR^{-1}v\). From \(PQ=0\) we get \(PR^{-1}v=0\). Every \(R\)-orbit of matchings has length exactly \(m\), because its unique singleton travels through all \(m\) positions, and on each orbit one specified coordinate of \(v\) vanishes. Also
\[
  |\langle v,R^{-1}v\rangle|=|a|\,\|v\|^2,
\]
since \(\langle v,Qv\rangle=\|Qv\|^2=|a|^2\|v\|^2\). With the marked coordinate zero, the cyclic correlation along each orbit becomes the open-chain sum of products of \(m-1\) coordinates. Taking absolute values coordinatewise reduces the bound to the quadratic form of half the adjacency matrix of that path. Its operator norm is \(\cos(\pi/m)\), with eigenvector having coordinates \(\sin(j\pi/m)\), \(1\le j<m\). Sum over rotation orbits. This argument handles complex eigenvalues without requiring the transfer to be normal.

**Precisely where the extra structure is needed.** This bound is optimal among abstract factorizations \(RQ\) that record only rotation and the marked zero. On one rotation orbit choose \(v\) to be the positive Dirichlet sine vector, zero at the coordinate prescribed by \(PR^{-1}v=0\), and \(Q\) to be the orthogonal rank-one projection onto \(R^{-1}v\). Then \(PQ=0\) and \(RQv=\cos(\pi/m)v\). Any further universal improvement for the real pairing transfer must use the specific involutive rewiring in Riemann's \(Q\), not just the projection and the omitted slot.

The proof generalizes to several forbidden coordinates per rotation orbit. If the longest surviving consecutive arc on any orbit has \(L\) sites, the same argument gives \(|a|\le\cos(\pi/(L+1))\); zero coordinates cut the orbit into disjoint paths. This is a direct operator dictionary for when adding a mark changes spectral bounds: it helps only if it shortens the longest surviving arc.
