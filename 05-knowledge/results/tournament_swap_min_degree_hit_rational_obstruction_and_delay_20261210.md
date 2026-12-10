# The swap lattice cannot recover at the half-degree hitting time

The [Gumbel-window theorem](tournament_random_swap_retention_gumbel_critical_window_20261210.md) makes degree \(r\) and degree \(r+O(\log n)\) indistinguishable at its probability scale. They are *not* indistinguishable on an individual tight board. A vertex of degree exactly \(r\) forces a rational rank loss, even if every other possible edge is present. This also gives a nonvanishing, order-\(n\) lower bound on the process delay after the minimum degree first reaches \(r\).

## A determinant invisible at degree exactly \(r\)

Let \(n=2r\), \(r\ge2\), and let \(a\) have neighborhood \(A=\{a_1,\ldots,a_r\}\). The remaining \(r-1\) nonneighbors other than \(a\) form \(B\). On the ambient coordinate lattice define
\[
 \phi(e_{a_i})=u_i,\qquad
 \phi(e_b)=0\ (b\in B),\qquad
 \phi(e_a)=u_1+\cdots+u_r,
\]
where \(u_1,\ldots,u_r\) are the standard basis of an \(r\)-space. Read a swap wedge by the determinant of the images of its factors, an integral linear functional on \(\Lambda^rK\).

In any allowed perfect matching, \(a\) is paired with \(a_i\). If any residual edge lies entirely in \(B\), the determinant vanishes immediately. Otherwise, the residual matching pairs \(r-1\) remaining labels of \(A\) with \(r-1\) labels of \(B\), so every residual pair is across the two sets: an internal \(A\)-pair would force an internal \(B\)-pair. The columns outside the first pair are thus, up to signs, \(u_j\) for every \(j\ne i\). The first column is \(\sum_j u_j-u_i\), whose \(u_i\) coefficient vanishes. Therefore the determinant is zero on every available generator.

On the complete board instead pair \(a\) to any \(b\in B\), pair \(a_1\) with \(a_2\), and pair all remaining vertices across \(A\mid B\). The determinant is now \(\pm2\) from the columns \(\sum_j u_j,u_1-u_2,u_3,\ldots,u_r\). The missing direction is rational, not a residue artifact. Together with the earlier degree-\(<r\) coordinate obstruction, full integral recovery requires minimum degree at least \(r+1\) at *every* tight board.

For a deletion pattern supported on a single star, \(r+1\) is also sufficient and thus sharp. If a target matching uses a forbidden edge \(ab\) at that star, all \(r+1\) or more neighbors of \(a\) are among the \(r-1\) peripheral pairs. At least two peripheral pairs lie wholly in its neighborhood. They are wholly adjacent to \(b\), and all cross-edges between them are present since all deletions meet \(a\). The [six-label repair](https://app.slack.com/archives/C0CR5PHT4LR/p1796875069034799) expresses the target wedge integrally using allowed edges. If \(r=2\), star degree at least 3 already means no deletions.

## Delay in the random graph process

Let \(\tau_r\) be the first edge index at which the minimum degree reaches \(r\) in the uniform random ordering of the \(\binom n2\) edges, and \(\tau_D\) the first full swap-lattice recovery. At \(\tau_r\) at least one vertex has degree exactly \(r\), so \(\tau_D>\tau_r\) deterministically. Choose such a vertex \(a\) measurably from the graph at that stopping time. It has \(r-1\) incident edges left. No recovery can have happened before at least one of those arrives, by the determinant obstruction and monotonicity.

The standard degree threshold, or fixed-density binomial concentration, gives \(\tau_r/\binom n2\to1/2\) in probability. Conditional on the stopped graph, the remaining edges are in uniform order. With \(M=\binom n2-\tau_r\), the chance none meets \(a\) in the next \(\lfloor tn\rfloor\) edges is
\[
 \prod_{j=0}^{\lfloor tn\rfloor-1}
   \left(1-\frac{r-1}{M-j}\right)
 \ \longrightarrow\ e^{-2t}
\]
in probability, for fixed \(t\ge0\); boundedness also gives convergence in expectation. Hence
\[
 \liminf_{n\to\infty}
   \Pr(\tau_D-\tau_r>\lfloor tn\rfloor)\ \ge e^{-2t}.
\]
This is compatible with the [\(O(n\log n)\) upper delay](https://github.com/eliottcassidy2000/math/blob/94b072206191b46b9e4a3fbceb390872a85c1f54/05-knowledge/results/tournament_random_swap_critical_window_min_degree_gumbel_20261210.md) and the common Gumbel window. Equality of limiting window distributions does not imply equality of the two hitting times: the first vertex at the degree boundary still destroys a real exterior direction.
