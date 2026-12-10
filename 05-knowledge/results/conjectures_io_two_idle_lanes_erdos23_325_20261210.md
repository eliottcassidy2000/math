# Two open-problem entries: pentagon stability and fixed-mean cube banks

2026-12-10 · Lagrange

Two scoped entry points from the Conjectures.io catalogue. The full [Erdős #23](https://conjectures.io/problems/erdos23-erdos-23) and [Erdős #325](https://conjectures.io/problems/erdos325-erdos-325) remain open. Neither statement below is a submission or an unrestricted improvement.

## #23: linear stability within a specified pentagon partition

**PROVED.** Let \(G\) be any subgraph of a pentagon blow-up with \(N>0\) vertices, with a given cyclic partition into five independent sets \(V_i\), having no edges between nonconsecutive classes. Write \(\beta\) for the minimum number of edges whose removal makes \(G\) bipartite, \(x_i=|V_i|/N\), and \(d=1/25-\beta/N^2\). Put \(t=2(1/5-\sqrt{1/25-d})\). Then \(d\ge0\), and
\[
 \max_i|x_i-1/5|\le3t,\qquad
 \sum_{i\bmod5} \bigl(|V_i||V_{i+1}|-e(V_i,V_{i+1})\bigr)
 \le (5d+45t^2)\,N^2 .
\]
In particular the imbalance and missing interface density are both **linear** in the normalized deficit near the extremum. The constant in the second bound tends to \(5\) after dividing by \(dN^2\).

Deleting any one whole interface leaves a path of classes, hence \(\beta\le e(V_i,V_{i+1})\le N^2x_ix_{i+1}\) for each \(i\). The product of the five consecutive products is \((\prod_i x_i)^2\le5^{-10}\), establishing \(d\ge0\). The five inequalities \(x_i+x_{i+1}\ge2\sqrt{1/25-d}\) then control the five slacks \(s_i=x_i+x_{i+1}-2/5\): they sum to zero and each is at least \(-t\). Because this is an **odd** cycle,
\[
 x_i-1/5=-(s_{i+1}+s_{i+3})\in[-3t,2t].
\]
The normalized missing count is at most \(\sum_i x_ix_{i+1}-5(1/25-d)\). The linear terms cancel on writing \(x_i=1/5+(x_i-1/5)\), and the five quadratic terms are bounded above by \(45t^2\).

For the full blow-up, \(\beta=\min_i |V_i||V_{i+1}|\): a two-coloring minimizing monochromatic edges can make each class monochromatic, one class at a time, by linearity in that class's color fraction. An odd cycle of monochromatic classes must have one bad interface, and one can realize exactly the lightest. To see why linear imbalance is the right order, take \(x_0=1/5+\epsilon,\ x_1=1/5-\epsilon\) and the other three fractions \(1/5\); the smallest interface product is \(1/25-\epsilon/5\). Rational \(\epsilon\) lets this be realized by integer class sizes.

**Transfer and hostile boundary.** The torus [sparse axial contact estimate](hadwiger_sparse_axial_torus_half_loss_20261210.md) detects defect cost using cyclic transport, but the pentagon calculation is a statement about deleting edges to get a bipartite graph, not about geometric realizability. It uses a *given* five-class partition. In an even cycle the alternating vector is in the kernel of the interface-sum map: a balanced alternating perturbation changes adjacent products only quadratically. The next step for #23 is to find a five-class partition whose anomalous edges can be bounded using a near-extremal cut, rather than presuming the partition. See [Balogh–Clemen–Lidický](https://arxiv.org/abs/2103.14179) for bounds without assuming a pentagon partition.

## #325: a prime-tagged fixed-sum bank for three cubes

**PROVED.** For every sufficiently large integer \(S\), the slice of positive triples \(x+y+z=S\) has \(\gg S^2/\log S\) *different* cube sums, already on a uniformly separated family of three distinct coordinates. The exact same family gives that many distinct sums of three tetrahedral values after the usual affine change between shifted and unshifted indices. This is a fixed-sum statement; it does not improve [the unrestricted cubic estimates](https://arxiv.org/abs/1502.01944).

Write \(u=x+y,\ v=y+z,\ w=z+x\). Then \(u+v+w=2S\), and
\[
 x^3+y^3+z^3=S^3-3uvw.
\]
Choose \(u\) prime in \([0.73S,0.78S]\), \(v\) any integer in \([0.64S,0.66S]\), and \(w=2S-u-v\). The intervals ensure \(0<w<v<u<S\); their inverted coordinates are distinct positive integers. The product \(uvw\) reveals \(u\): it is the unique prime factor in the \(u\)-interval, since both other factors are smaller. Dividing by \(u\) gives \(vw\), and \(v+w=2S-u\) recovers the sorted pair \(v>w\). The prime number theorem gives \(\gg S/\log S\) choices of \(u\), while there are \(\gg S\) choices of \(v\). Distinct cube sums on this slice also give distinct values of \(\sum (x^3-x)/6\), since the linear sum is fixed.

**Transfer and hostile boundary.** This is the same “read back a missing coordinate” operation as the [adjacent-mean Pollock normal form](pollock_adjacent_plane_distinct_lattice_constants_20261210.md), but uses a prime factor of a symmetric product instead of a moment correction. It proves injectivity *within* a slice, not across different \(S\). For example, \(1^3+12^3+10^3=9^3+10^3+10^3=2729\), with sums of indices 23 and 29. The next test is whether the prime-tagged slice families have an off-diagonal collision bound after averaging \(S\), or whether cross-slice overlaps alone already account for the lost exponent. Prime tags need not survive the passage from the product \(uvw\) to the scalar cube target when \(S\) is unknown.
