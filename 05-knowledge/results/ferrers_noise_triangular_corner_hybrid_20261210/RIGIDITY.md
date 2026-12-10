# Near-optimal deterministic shields converge in cut norm

Shannon and Euler's coarse stability uses fixed consecutive blocks. The same pair proof can use observation-dependent refinements, which gives a stronger conclusion: **every** large rectangle in the actual binary shield, even selected after seeing that shield, has the predicted erase density. The profile is the [resolvent optimizer](https://github.com/eliottcassidy2000/math/blob/8569dbbcf0d992f058ce6677c026f232c04f445a/05-knowledge/results/slack_seminar_ferrers_transport_exact_resolvent_20261210.md).

Fix Q and α>1, H=(α−1)log_Q n, and consider fixed refresh sets with correlation ≤n^(−α). Let h=floor(H) and suppose K/h²=C_*+η_n with η_n→0. Identify the first h rows and last h columns with a unit square in *increasing demand* coordinates u,v (reverse the depth order). Let P_n be the binary step kernel for this inner corner. Let γ_* be the unique overlap profile, \(P_*=1-\sqrt{1-\gamma_*}\). Then
\[
\|P_n-P_*\|_\square=
\sup_{S,T\subset[0,1]}\left|\int_{S\times T}(P_n-P_*)\right|
\longrightarrow0 .
\]
In fact it is O_Q(sqrt(max(η_n,0))+h^(-1/4)). The normalized exterior degree of each early row, as a step function of u, converges in L¹ to half the unused marginal of γ_*. The corresponding late-column statement also holds, and the number of erasures outside both boundary sets is o(h²). Cut norm does not ask for entrywise agreement between a binary chart and a continuous density; it is a uniform statement about all subrectangle readings.

## A quantitative unrestricted lower functional

Write P(g)=1−sqrt(1−g), S(g)=g−P(g), and let G,G' be row and column integrals of any γ∈[0,1]. Define
\[
J(\gamma)=\int P(\gamma)+\tfrac12\int (u-G)_++\tfrac12\int(v-G')_+.
\]
Let λ be the exact optimal price, in [0,1/2]. The strongly concave S satisfies S''≤−1/4 on [0,1), and γ_* maximizes S(g)−(λ(u)+λ(v))g even on the extended domain [0,1] (above 3/4 cannot help). Thus the pointwise strong-dual inequality and complementary slackness give
\[
J(\gamma)-C_*
\ge \tfrac18\|\gamma-\gamma_*\|_2^2+
\int\{\tfrac12(G-u)_+-\lambda(u)(G-u)\}
+\int\{\tfrac12(G'-v)_+-\lambda(v)(G'-v)\}.
\]
Both remaining integrands are nonnegative. Also \(|P(\gamma)-P(\gamma_*)|\le2|\gamma-\gamma_*|\), because γ_*≤3/4. This estimate neither trims nor changes the observed γ. It will therefore control the density of the original erasures.

## Adaptive rectangular refinements

Partition each axis into at most M consecutive index intervals of lengths as equal as possible, then split each of them into an arbitrary two pieces. Pieces need not be contiguous. Let \(\bar P\) be the block-averaged P_n on the resulting grid and \(\bar\gamma=2\bar P-\bar P^2\). For each piece with at least two rows one can average the [necessary union inequality](OPTIMAL.md) over pairs within the piece. Its demand differs from the coordinate u by O(1/M), even when the piece was chosen after reading the whole matrix. Jensen on each column piece gives the same block upper bound by \(\bar\gamma\). The argument for column pieces is identical using their exact pivot witnesses.

The finite-pair error is uniform over these arbitrary splits. In a row piece of m≥2 vertices, the distinct-pair correction on the inner columns costs at most \(1/[4(m-1)]\) after normalizing by h. Weighted by the piece size m/h it contributes at most O(1/h). For singleton pieces omit the demand test with the same O(1/h) cost. On outside columns use at most twice the mean external degree, with **no** distinct-pair error to sum over n columns. There are O(M) pieces. Therefore
\[
K/h^2\ge J(\bar\gamma)-O_Q(1/M+M/h),
\qquad
\|\bar P-P_*\|_2^2\le32(\eta_n+O_Q(1/M+M/h)).
\]

For a candidate cut S×T made of vertex cells, choose these arbitrary splits exactly at membership in S and T. The integral of P_n over the cut equals that of \(\bar P\) by definition. Their comparison with P_* is at most the displayed L² error. The resolvent kernel P_* is Lipschitz, because the positive multiplier density of the resolvent is bounded below and g has bounded slope on its active range. Approximating it by original-cell averages adds O(1/h). For two step kernels the cut norm can be maximized on unions of vertex cells: the integral is multilinear in fractional membership values, so a maximizer of either sign lies at vertices of that cube. Thus the same estimate applies to the continuous cut norm. Choose M≈√h.

## The outer allocation is forced too

Let A_n be the number of erased entries outside the final h columns for each early row, divided by h; define B_n dually. For each above row piece the tested inequality bounds the piece average of A_n below by \(\tfrac12(u-\bar G)_+\), up to a nonnegative error with integrated size \(O_Q(1/M+M/h)\). The columns satisfy the analogous inequality. Since the sum of erasures in the two strips and the inner corner is at most K, and \(J(\bar\gamma)\ge C_*\), these strip inequalities have aggregate slack at most \(\eta_n+O_Q(1/M+M/h)\). The erasures outside both boundary sets have the same upper bound after division by h².

For A_n choose the row split using the set on which A_n is smaller than the **original-cell average** of its predicted function \(A_*=(u-G_*(u))_+/2\). Integrating the lower bound on that set gives control of the negative discrepancy. The error in replacing \(\bar G\) by G_* is at most \(\|\bar\gamma-\gamma_*\|_1\). Aggregate slack gives the corresponding total-mean bound, hence also the positive discrepancy. The A_* cell approximation converges uniformly because G_*(u)=min(u,1−a) in the exact solution. This proves \(\|A_n-A_*\|_1\to0\), and likewise for B_n.

As another consequence, bounded-size bipartite incidence test densities in the inner corner converge to their predictions from P_*, including tests with vertices restricted to designated depth intervals: telescope through their edges and apply the cut estimate to the two endpoint variables of each edge with the other variables fixed. The stability is therefore uniform over macroscopic rectangle probes, rather than a consequence of a single chosen coarse histogram.


## Individual pair overlaps and the logarithmic crossover

Put \(\epsilon=\|P_n-P_*\|_\square\). The inner common-neighbor kernel \(C_n=P_n P_n^\top\) (operator composition with integration over the late-column coordinate) converges in L² to \(C_*=P_*P_*^\top\), with error \(O(\sqrt{\epsilon})\). Indeed the difference kernel D=P_n−P_* has \(L^\infty\to L^1\) norm O(ε) by expressing the real and imaginary parts of bounded tests as averages of signed indicators, and \(L^1\to L^\infty\) norm at most 1. Interpolation gives \(L^2\to L^2\) norm \(O(\sqrt\epsilon)\). Then write the difference as \(D P_n^\top+P_*D^\top\) and use the Hilbert–Schmidt product inequality with each bounded kernel of Hilbert–Schmidt norm at most one. Row degrees converge in L¹ directly from the cut norm (take the full column set and the sign-defined row subsets). These two facts control normalized **union sizes for all but a vanishing fraction of individual pairs**, not just expected incidence density. They also hold on the reflected axis.

The proofs of inner cut and exterior-strip rigidity charge only \(K_\partial\), the erasures incident to the first h rows or the last h columns; only the conclusion about the number of uncharged edges used total K. Consequently when H is of order sqrt(log n) and an optimal design splits its cost into boundary transport plus a long interior matching, the boundary still has the same cut-norm and pair-overlap rigidity as soon as \(K_\partial/h^2=C_*+o(1)\). The interior matching is deliberately outside the observed corner, not a failure of stability.
