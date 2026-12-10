# The diffusive Hamilton layer scale is necessary: a block-wrap heat test

2026-12-10. The [many-layer heat-product bound](https://github.com/eliottcassidy2000/math/commit/cf831be4f7f1739109eb7a1b5870a096d6918abe) proves that \(q\,\Pr(RM_B\cdots M_1\text{ is a }q\text{-cycle})\to1\) uniformly over wraps \(R\) on the cycle if \(B/q^2\to\infty\). This note proves the converse for uniform-in-wrap convergence. It also gives an exact finite formula for averaging over any block-preserving family of wraps, before introducing random matching layers.

## Block-wrap formula

Partition \(q\) sites into nonempty indexed blocks \(A_1,\ldots,A_s\) of sizes \(n_i\). Fix a permutation \(\pi\), and let \(R\) be uniform on the subgroup \(\mathcal H=\prod_i S_{A_i}\). Draw a **labeled** arrow for each site \(x\), from the block of \(x\) to the block of \(\pi(x)\). Denote the resulting directed balanced multigraph by \(G_\pi\). Let \(\tau\) be its spanning arborescence count toward any one root block (zero if disconnected, one for the one-block graph). The count is root independent since the in- and outdegrees agree. Then
\[
 \boxed{\Pr_R(R\pi\text{ is one cycle})=\frac{\tau}{\prod_i n_i}}.
\]
In two blocks of sizes \(a,b\), the tree count is simply \(k=\#\{x\in A_1:\pi(x)\in A_2\}\), so the probability is **\(k/(ab)\)**. This holds for every deterministic \(\pi\), regardless of its own cycle spectrum.

One direct proof: \(R\) pairs each incoming labeled arrow to the outgoing labeled arrow at the site \(R\pi(x)\). Every local incoming-to-outgoing bijection is available. For a single circuit, fix one labeled arrow as the starting arrow (root at its source). The last exits at all nonroot blocks form an arborescence toward the root: along each last exit to a nonroot block the time of its own last exit must be later. Conversely, choose a last-exit tree and order each outgoing list, putting the chosen last exit last at nonroots and the fixed starting arrow first at the root. The walk that takes the next unused arrow cannot stop anywhere but the root by balance. If it stops leaving unused arrows, the residual unused graph is balanced; starting at a block with unused exits and following its unused tree edges forces an unused exit at the root, a contradiction. So the single-circuit transition systems are counted by \(\tau\prod_i(n_i-1)!\) (the empty rooted tree works for one block). Divide by \(\prod_i n_i!\). Root independence also follows by choosing the starting arrow in each block.

Equivalently let \(N_{ij}\) count arrows from \(j\) to \(i\), \(D=\operatorname{diag}(n_i)\), \(C=D^{-1/2}ND^{-1/2}\), and \(U_0\) be the orthogonal complement of \((\sqrt{n_i})_i\) in the block coordinate space. Then
\[
 q\,\Pr_R(R\pi\text{ is one cycle})=\det(I-C|_{U_0}).
\]
The [directed matrix-tree theorem](https://epubs.siam.org/doi/abs/10.1137/0603033) makes the principal cofactor in position \(i\) of \(I-C\) equal to \(\tau/\prod_{j\ne i}n_j\); sum the cofactors to get the determinant on \(U_0\). One can also average the exterior cycle test directly. In the permutation module of each block only exterior degrees zero and one have invariant vectors, with the degree-one direction the block constant. For degree at least two, a transposition within any chosen wedge subset reverses its coefficient, so an invariant has all such coefficients zero. Taking the orthogonal complement of the global constant removes one degree-one direction. Thus averaging the exterior action of \(\mathcal H\) gives precisely the exterior projections onto the block-constant contrast space, before testing the compressed permutation. This separates averaging a marked wrap from pretending the full permutation is mixed.

## Exact two-arc obstruction on the circle

Each \(M_j\) is an independent adjacent matching with probability proportional to \(z^{\#\text{swaps}}\), at fixed \(z>0\). Split the sites into two consecutive arcs \(A,A^c\) of lengths \(a=\lfloor q/2\rfloor,\ b=q-a\) and average wraps over \(\mathcal H=S_A\times S_{A^c}\). Let \(p_q\) be the probability that a given edge is present in one Gibbs matching. The one-particle average is exactly
\[
 K_q=I-p_q\,L(C_q)
\]
with \(L\) the ordinary graph Laplacian. A disjoint matching changes a site's position only if an incident edge is present; this is why the averaged one-body evolution is exact even with strong edge correlations. If \(v=({\bf1}_A-a{\bf1}/q)/\sqrt{ab/q}\), independence and the two-block crossing formula yield
\[
 \mathbb E_{R\in\mathcal H}\!\left[q\Pr_M(RM_B\cdots M_1\text{ is one cycle})\right]
   =1-\langle v,K_q^B v\rangle.
\]
For the cyclic hard-core law, \(Z_q(z)=\lambda_+(z)^q+\lambda_-(z)^q\), with \(\lambda_\pm=(1\pm\sqrt{1+4z})/2\), by the two-state occupied-edge transfer. Hence \(p_q=(z/q)\partial_z\log Z_q\to p=(1-1/\sqrt{1+4z})/2\).

For finite \(t\ge0\), if \(B/q^2\to t\), the averaged deficit has exact limit
\[
 \lim_{q\to\infty}\langle v,K_q^B v\rangle
 =\frac8{\pi^2}\sum_{\substack{j\ge1\\j\ {\rm odd}}}
           \frac{e^{-4\pi^2 p t j^2}}{j^2}.
\]
Indeed the \(j\)-th Fourier eigenvalue is \(1-2p_q(1-\cos(2\pi j/q))\). The squared coefficient of \(v\) is
\(\sin^2(\pi ja/q)/(ab\sin^2(\pi j/q))\) for \(j\ne0\); it is bounded by a constant over \(\min(j,q-j)^2\). For each fixed frequency, Fourier weights tend to \(4/(\pi^2 j^2)\) on odd frequencies and zero on even, with a matching contribution from the negative frequency. Since \(|K_q|\) has operator norm at most one, dominated convergence applies even when some high eigenvalues are negative.

The displayed series is positive at every finite time and is one at \(t=0\). There must therefore be at least one fixed block-preserving wrap for each board whose relative Hamilton deficit is at least the average. This proves \(B/q^2\to\infty\) is **necessary and sufficient for the uniform-in-wrap assertion**, the upper implication coming from the cited heat-product bound. At \(B=o(q^2)\) the averaged normalized Hamilton probability tends to zero. This is a worst-wrap test, not a claim that a typical random wrap behaves poorly (uniform among all wraps makes the product uniform at any \(B\)), nor a lower bound for only rotation wraps.

The same deterministic block identity works on any site graph. On a transitive nearest-neighbor torus, the two-slab test in one coordinate gives a diffusive \(\Omega(L^2)\) obstruction for uniform-in-wrap convergence (the horizontal occupation stays bounded above by \(1/2\), and along subsequences has a limit). This matches the planar sufficient scale and still leaves a gap to the volume upper bound in dimension at least three.

## Replay and links

For \(2\le q\le6\), exhaust all set partitions and permutations \(\pi\), form a directed Laplacian cofactor, and compare to the literal one-cycle count of \(R\pi\) over the block family. **152,794** partition-permutation cases, **2,978,676** literal compositions, no discrepancy. Pseudocode: for each restricted-growth partition word, group all permutations preserving every block; for each \(\pi\), tabulate destination–source incidences and check \(\#\text{one-cycle}\prod_i n_i=\tau|\mathcal H|\).

Like the [time-split first-surplus seam](riemann_cayley_layered_domino_first_surplus_20261210.md), the proof retains the labels needed to detect closure: here the one-crossing count suffices only *after* the marked block wrap is averaged. The [two-layer unit-wrap Gaussian spectrum](https://github.com/eliottcassidy2000/math/commit/57cc5d4f) is a different regime with a prescribed wrap and short depth. The [blue metagraph shortcut census](https://github.com/eliottcassidy2000/math/commit/f4c509ea6265e32d6a82083045c17fde8634c615) suggests testing a uniform bound against a structured quotient rather than discarding the chart; its tournament result is not used here. Neither the short deterministic routing threshold nor this diffusive obstruction asserts full permutation mixing.
