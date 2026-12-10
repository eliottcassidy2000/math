# A neutral simplex vertex turns cycle zeta into the tournament path polynomial

[The magnetic triangle test](stable_multicomponent_cycle_zeta_tournament_triangle_20261210.md) isolates shortest covering cycles. The same operator, with one **neutral marked vertex** and simplex geometry, recovers the exact directed Hamiltonian path count of any tournament. It also recovers a factorially weighted path-cover polynomial, which connects the spectral readout to the repository's earlier [overlap-splice construction](path_splice_rows_continuation_20261116/SPLICE.md).

## Make every covering loop carry the same real weight

For a tournament \(Q\) on \(n\) vertices, take \(n+1\) congruent disjoint balls in \(\mathbb R^n\) centered at the vertices of a regular \(n\)-simplex. One vertex, denoted \(*\), is neutral. Use the killed isotropic stable generators on each ball, and the stable cross kernel \(c_{n,\alpha}|x-y|^{-n-\alpha}\) between every pair with \(0<\alpha<2\). Keep phase zero on edges to \(*\). On a tournament edge give phase \(+\theta\) along its arrow and \(-\theta\) against it.

The relative zeta inclusion–excludes over all component subsets. For \(n\ge2\), the shortest closed walk covering them all has length \(n+1\), and is Hamiltonian. The trace/Dyson proof for separated intervals works unchanged for balls: the cross kernel is smooth on separated closures and Hilbert–Schmidt, and a boundary collar of width \(\epsilon\) has volume \(O(\epsilon)\). Cutting off there gives the same \(O(h^{1/4})\) heat substitution estimate. Compact resolvent and trace-class heat operators follow from positivity and domination of the free kernel on each ball and bounded perturbation. Thus the relative zeta is defined at \(-n-1\) by the leading covering-walk coefficient. For \(n=1\) the unique two-step walk gives the same formula directly. Every ordering of the simplex vertices is induced by an ambient isometry, so *all* Hamiltonian loops have the same positive unphased weight \(W\), exactly, not merely at small ball radius.

Cut each rooted loop at \(*\). The rest is an ordering \(\pi\) of the tournament vertices. Its phase is \(\theta(2f(\pi)-(n-1))\), where \(f(\pi)\) is the number of consecutive comparisons going forward along a tournament arrow. The \(n+1\) rotations give the exact identity
\[
 \frac{(-1)^{n+1} Z_{\rm rel}(-n-1;\theta)}{(n+1)W}
  =\sum_{\pi\in S_n}e^{i\theta(2 f(\pi)-n+1)}.
\]
Reversal pairs the terms, so the left side is a real trigonometric polynomial. Its highest Fourier coefficient is precisely \(H(Q)\), the number of directed Hamiltonian paths; there is no contribution from any lower walk. If absolute normalization is inconvenient, divide instead by the same reading at \(\theta=0\) and multiply by \(n!\). The \(n\) phases \(\theta=\pi j/n\), \(0\le j<n\), determine all coefficients by the discrete Fourier transform (first multiply the readings by \(e^{i(n-1)\theta}\)). This works on one fixed simplex geometry.

At \(n=4\), write the normalized reading as \(F(\theta)\). Highest-frequency and lowest-frequency paired coefficients give
\[
 F(\theta)=2H(Q)\cos(3\theta)+2(12-H(Q))\cos\theta .
\]
Thus already \(\theta=\pi/4\) gives the exact report \(F(\pi/4)=\sqrt2(12-2H(Q))\): one scalar, after normalization, separates the \(1,3,5\) path counts. The extra vertex is only the cut that converts a loop into a path; it does not force or forbid a tournament edge.

## The full polynomial is a path-cover enumerator

Let \(P_Q(u,v)=\sum_{\pi}u^{f(\pi)}v^{n-1-f(\pi)}\). The magnetic readout is its restriction \(u=e^{i\theta}, v=e^{-i\theta}\), and homogeneity recovers \(P_Q\) from that restriction. For every set partition \(\mathcal P\) of the vertices into nonempty blocks let \(H(Q[B])\) be the directed Hamiltonian path count in the induced block (one for a singleton). Then
\[
 P_Q(u,v)=
 \sum_{\mathcal P} |\mathcal P|!\,
    v^{|\mathcal P|-1}(u-v)^{n-|\mathcal P|}
    \prod_{B\in\mathcal P}H(Q[B]).
\]
To prove it, in each ordering write an adjacent factor as \(v+(u-v){\bf1}_{\rm forward}\). A choice of marked factors divides the ordering into runs whose marked adjacencies must form directed paths; joins between runs are unconstrained. Forgetting the order of the blocks gives \(\mathcal P\), and sorting them back into an ordering gives exactly \(|\mathcal P|!\), independently of which directed paths they carry. Consequently the spectral reading sees total cover weights at every number of blocks, not just the spanning coefficient. It does not determine a labelled tournament: in particular it forgets the individual block weights within a given cover sum and is unchanged by reversing every arrow. Nor does the construction prove cofiniteness of the attainable Hamiltonian path counts.
