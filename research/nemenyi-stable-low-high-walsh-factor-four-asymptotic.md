# Exact exponential factor-four separation of the two stable Walsh tails

Complement the [full stable high-end growth theorem](nemenyi-full-stable-walsh-third-term-giant-core.md) and Riemann's low-degree stabilization. Let L_k be the stable low Walsh coefficient: number of ordinary orientation-sign-trivial undirected support graphs with k edges, with isolated vertices omitted. A connected component must itself have trivial orientation sign, and repeated components of any size are permitted. A single edge is forbidden; wedges and three-stars are allowed. Then
\[
\boxed{\log L_k=k\log k-2k\log\log k+(\log2-1)k+o(k).}
\]
If A_k^+ and A_k^- are the stable top-minus-k coefficients on the even and odd tournament-size rails, respectively, the earlier high-end result gives
\[
\lim_{k\to\infty}(A_k^\pm/L_k)^{1/k}=4.
\]
This factor four is not a numerical comparison at the first few degrees: it is the exact exponential ratio after the common superexponential law cancels.

## Connected upper envelope

For a connected k-edge graph of v vertices, let m=k-v+1. Root and order a spanning tree, label its vertices canonically, then choose m additional labeled edges. This counts all types (including orientation-incompatible ones) with at most 4^v binom(v(v−1)/2,m) descriptions. Necessarily v≤k+1. For κ=v log k/k in any fixed compact subinterval of (0,∞), the logarithm of this upper bound is, uniformly,
\[
k\log k-2k\log\log k+
k(2\log\kappa-\kappa+1-\log2)+o(k).
\]
The maximum of the bracket occurs at κ=2 and equals log2−1. Outside compact κ ranges the coarser binomial estimate gives the same first two terms plus k(2logκ−κ+O(1)), tending to a strict deficit as κ→0 or∞; the very-small range v≤2√k gives only O(k). Thus the connected count admits the claimed upper bound uniformly.

All components are positive edge-cost types. Summing over edge-cost partitions (exp(O(√k)) possibilities) and over the component graph types gives the full upper bound by monotonicity of (k log k−2k log log k+(log2−1)k)/k, for large k; any fixed small component costs have bounded per-edge logarithmic rates. Odd/even size of a component has no repeat restriction here because the ordinary support condition concerns ε=+1 rather than ε=sgn vertex.

## Lower envelope

Take an integer h~log k and an even vertex order v~2k/log k with h v/2≤k−2 and gap k−hv/2=O(log k). The [McKay–Wormald regular enumeration](https://cs.anu.edu.au/~bdm/papers/nickcount.pdf) and [Kim–Sudakov–Vu asymmetry theorem](https://onlinelibrary.wiley.com/doi/abs/10.1002/rsa.10054) give almost all h-regular graphs on v labels as asymmetric. They are thus ordinary orientation-sign-trivial supports. Divide their enumeration by v!, whose logarithm by Stirling gives
\[
(hv/2)\log(v/h)+hv/2-v\log v+v+o(k)
=k\log k-2k\log\log k+(\log 2-1)k+o(k).
\]
Pad the remaining O(log k) edge gap by disjoint wedges (two edges) and three-stars (three edges); every integer at least two is attained. For large k, h≥4 so no component of the rigid regular graph can be confused with the low-degree filler. This preserves the count and gives exactly k edges.

## Comparison

The stable high coefficients with top-minus-k correspond to complementary defect δ=2k or2k−1. Inserting this in the sharp high-end formula gives
\[
\log A_k^\pm=k\log k-2k\log\log k+(3\log2-1)k+o(k).
\]
Subtract the low formula and divide by k: 2log2. Exponentiate to get the stated factor four. In both sectors the optimum nonpadding support order is asymptotic to 2k/log k at the saddle, but the orientation sign-twisted high endpoint prices twice the defect and hence has a larger exponential multiplicity after all leading terms are matched.

Three archive roots: [simplex–cuboid doubling duality](https://github.com/eliottcassidy2000/math/commit/4e696c02fc2433095ae27afd9e245d004376d7f5), [GF(2) cut/cycle Bass factorization](https://github.com/eliottcassidy2000/math/commit/f9d3b386daaa9aaa047ff06ab2f6e60a4521417b), [four-tournament staircase compression](https://github.com/eliottcassidy2000/math/commit/834df1effe025ada8468e214b50c1be2386ae2af). The asymptotic proof uses only the stated graph bounds and regular-graph papers. This is a comparison of stable spectral multiplicities, not ordinary A000568 growth in n or a conjecture about prime gaps.
