# The first curvature read has an exact global rank

Euler's [within-bridge rank](./tournament-clock-generic-cost-one-pole-read-many-pins.md) is min(3,L) for a pinned interior bridge of length L, and one for a nonempty exterior block. The bridge ranks do not simply add, because neighboring blocks may share free-site diagonal directions. There is a closed rank formula that accounts for every overlap.

Label free sites in order. Construct a path graph on these labels using an edge only for an interior bridge of **exactly two** pins. Mark a vertex as anchored if it meets an interior bridge of at least three pins or touches a nonempty exterior pinned block. Count connected components of the two-pin graph, isolated vertices included; call a component unanchored if none of its vertices is marked. Then the maximum linear rank obtainable by all positive cost probes at the first curvature coefficient is
```
(# nonempty interior bridges) + (# free sites) − (# unanchored components).
```
The difference between the physical pin count and this rank is the exact invisible linear dimension at that derivative order. This ignores the separate nonlinear intercept and the higher derivatives, as intended.

## Conjugate away the common free Green factor

The read is the quadratic matrix Q=G_FP diag(R) G_PF, where G=A⁻¹. Since the known G_FF is invertible, use the congruent matrix G_FF⁻¹ Q G_FF⁻¹. The block relation gives
```
 G_PF G_FF⁻¹ = −A_PP⁻¹ A_PF.
```
A pinned interval now contributes only to its named adjacent free sites. Each nonempty interior bridge therefore contributes exactly one independent off-diagonal entry unique to that bridge. Resolve those directions first, and consider just the vectors of diagonal entries produced when the off-diagonal contribution is canceled within each block.

A one-pin bridge has no such extra vector. A two-pin bridge has two columns whose interpolation weights are (a,b) and (b,a), with a>b>0 by reflection of the two-site Dirichlet block. Their squares have the same off-diagonal; their difference is a nonzero multiple of e_i−e_(i+1) in diagonal coordinates. A longer bridge spans the full symmetric 2×2 block by the [ratio Vandermonde test](./tournament-clock-generic-cost-one-pole-read-many-pins.md), so it supplies both coordinate axes after canceling its off-diagonal. An exterior block contributes precisely one diagonal axis. These are all directions, because off-diagonal entries from different bridges never cancel one another.

On each connected component of the two-pin graph, edge differences span the zero-sum space of dimension size minus one. One anchored coordinate fills the single remaining direction, and additional anchors in the same component add no rank. This proves the formula and identifies where the defect lies. It gives full pin recovery from this coefficient exactly when the formula equals the pin count; positive local probes achieve the rank because quadratic evaluation on an open positive neighborhood spans the dual.

## Why the global correction matters

Three free sites separated by two three-pin bridges give two off-diagonal directions and three diagonal directions, hence rank five, not the sum six of the isolated bridge ranks. The shared middle free site is the missing rank. By contrast a chain of two-pin bridges with no exterior pins has rank twice the number of bridges: its one unanchored diagonal deficit does not lose any physical pin dimension. Anchoring both ends can create an overlap even when no individual block is long.

More generally the full linear kernel can be written from this decomposition: long intervals retain only their three interpolation moments, exterior blocks only one, and the diagonal residuals form a path incidence system with explicit anchors. A scalar intercept or additional resolvent orders may recover some of that kernel; the rank here does not assert impossibility for the full phase curve.
