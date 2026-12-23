# Full stable Walsh endpoint: exact linear term and macroscopic component condensation

Sharpen the [two-term superexponential growth theorem](nemenyi-full-stable-high-walsh-superexponential-growth.md). For full stable support count H_δ,
\[
\log H_\delta=\tfrac12\delta\log\delta-\delta\log\log\delta+
(\log 2-\tfrac12)\delta+o(\delta).
\]
Moreover, with probability tending to one a uniform stable support has a connected component carrying (1−o(1)) of the positive total defect. This is a giant **defect** core, not the bounded-fringe result of the forest sector.

## Connected upper bound with the sharp saddle

Let G_d count connected sign-compatible types of positive defect d, omitting matching edges. For a connected such graph with v vertices, e=(d+v)/2. A canonical plane spanning-tree labeling, followed by m=e-v+1=(d-v)/2+1 extra edges, gives at most
\[
4^v\binom{\binom v2}{m}
\]
types. Set κ=v log d/d. If κ ranges in a fixed compact subset of (0,∞), Stirling's upper bound gives uniformly
\[
\log(4^v\binom{\binom v2}{m})
\le \tfrac12d\log d-d\log\log d+
d(\log\kappa-\kappa/2+1/2)+o(d).
\]
The tree-shape factor is exp(o(d)). The upper inequality is also valid with binomial bounded by (e_math N/m)^m, where e_math is the exponential constant.

For κ arbitrarily small or large the connected version of the previous coarse estimate (m≤(d-v)/2+1) bounds the logarithm by the first two terms plus d(logκ−κ/2+O(1)), uniformly in v outside the very-small v≤2√d regime (that regime is only O(d)). Hence outside a sufficiently large compact κ-range the bound falls below the displayed saddle. The maximum of logκ−κ/2+1/2 occurs at κ=2 with value log2−1/2. There are only O(d) possible vertex counts. Thus log G_d ≤ f(d)+o(d), with f(d) equal to the claimed three main terms.

A full support is a multiset of positive-defect connected components and one optional isolate. Ignore the odd nonrepetition constraint to upper bound. For a partition of total cost Δ=d or d+1, the count is at most the product of G_j over its parts; the number of cost partitions has log O(√Δ). As f(j)/j is eventually strictly increasing and the o(j)/j error is uniformly small for all sufficiently large j, one has Σ log G_j ≤ f(Δ)+o(Δ) for all partitions (finitely many small j have bounded per-cost rates, negligible relative to f(Δ)/Δ). This gives the same sharp upper bound for H_d.

## Sharp lower bound from moderately regular graphs

Use degree h=1+round((log δ)/2) and choose even v maximal with (h−1)v≤δ−6. Thus v~2δ/logδ, δ_0=(h−1)v and δ−δ_0=O(logδ) is at least six. The McKay–Wormald [regular graph enumeration theorem](https://cs.anu.edu.au/~bdm/papers/nickcount.pdf) for h=o(√v) gives the labeled h-regular graph count
\[
\frac{(vh)!}{(vh/2)!2^{vh/2}(h!)^v}
\exp(- (h^2-1)/4+o(1))
\]
in this logarithmic degree range. The result of [Kim–Sudakov–Vu](https://onlinelibrary.wiley.com/doi/abs/10.1002/rsa.10054) ensures that a fraction 1−o(1) is asymmetric for h≥3 and h≤v−4. These are sign-compatible, have no isolated or matching components, and can be divided by v! to count unlabeled types. Stirling gives logarithm
(vh/2)log(v/h)+vh/2−v log v+v+O(v log h+h²+log(vh)),
which, since v~2δ/logδ, equals f(δ)+o(δ). The O(log δ) difference between δ and δ_0 changes f by only O(log² δ)=o(δ).

Complete the cost to δ with a fixed small-tree/triangle palette: repeat cost-four P6 trees as needed, use cost-three P5 or cost-five seven-vertex coherent tree for residues3 and1 mod4, and cost-six P5+triangle for residue2. Every integer ≥6 is covered; chosen h-regular components (h≥4 eventually) cannot be confused with these fixed low-degree fillers. Each asymmetric regular graph determines a different support. This supplies the lower bound.

## Condensation of macroscopic defect

For fixed η>0 consider supports having no component above cost (1−η)δ. Their connected-part count is bounded by the same cost partition argument, with the maximum allowed j≤(1−η)δ. Relative to f(δ), this decreases the per-cost logarithm by at least −(1/2)log(1−η)+o(1)>0. Consequently the probability of this event among the full H_δ types is at most exp((1/2)δ log(1−η)+o(δ)), which tends to zero. Thus a giant component carries 1−o_P(1) of the positive defect. This does not yet prove a tight fringe, nor an exact conditional giant vertex-order law.

Three archive roots: [Collatz rank–tension asymptotic](https://github.com/eliottcassidy2000/math/commit/60dfaba2c95a5f1ccab5f2d6bcfe25ef9f2313af), [odd-link one-port entropy](https://github.com/eliottcassidy2000/math/commit/968d015aeaddd184bd93df555a28b116d8193c5c), [Rule90 pressure kink](https://github.com/eliottcassidy2000/math/commit/fe0d2b5de55b5227ae7aecade05a2d798959bca8). The condensation is an exact macroscopic effect in the unrestricted stable spectral-support species, not a statement about prime gaps or ordinary tournament counts.
