# Square-sum linkages with prescribed length residues

Use [Shannon's three-step constant-diameter theorem](slack_seminar_square_sum_three_step_robust_linkage_20261209.md) and [Euler's ordered-block gluing](https://app.slack.com/archives/C0CR5PHT4LR/p1796859320754639). The full graph can route not only specified pairs, but also a discrete length datum for each pair, without adding any nonsquare-sum edge.

**Theorem.** There are absolute constants \(c,C>0\) such that, after deleting a set Z from the full square-sum graph on \([N]\), one can simultaneously route any distinct endpoint pairs \((x_i,y_i)\) with prescribed residues of their edge lengths modulo positive integers \(d_i\), whenever
\[
 |Z|+\sum_i d_i\le c\sqrt N .
\]
The routes are vertex-disjoint, have length at most \(C d_i\), and use genuine square-sum edges. In fact each routed pair has an independent choice of \(d_i\) consecutive lengths in one fixed vertex-disjoint gadget system, not just one desired residue. In particular for a fixed modulus (including parity), the \(\sqrt N\) order of linkedness survives arbitrary residue prescriptions.

## A deletion-robust supply of elementary length switches

Use three square sums \((2t)^2,(2t+2)^2,(2t+4)^2\). They form a triangle on the three vertices
\[
 2t^2+4t+6,\qquad 2t^2-4t-6,\qquad 2t^2+12t+10.
\]
For t≥4 these lie in \((2(t-2)^2,2(t+3)^2)\). Take t in a single residue class mod 5 and stop at \(t+3\le\sqrt{N/2}\). This gives \(\Omega(\sqrt N)\) vertex-disjoint triangles, with every edge verified by substitution. Given distinct entry and exit ports of such a triangle, the direct edge and the route through its third vertex differ in length by exactly one.

Reserve \(d_i-1\) triangles for pair i, disjoint from all terminals, deleted vertices and other reserved triangles. This is possible after choosing c small relative to the supply, since each forbidden vertex hits at most one triangle. Connect \(x_i\) to the first entry, each successive exit to the next entry, and the last exit to \(y_i\). For \(d_i=1\) simply connect \(x_i\) to \(y_i\). Use the bounded diameter of the full square-sum graph after small \(O(\sqrt N)\) deletions, as in Shannon's theorem. Build connectors greedily, at each stage deleting all reserved triangle vertices and terminals except the two current ports, and all previously used connector interiors. The forbidden list has at most
\[
 |Z|+2\,\#\{\text{pairs}\}
    +3\sum_i(d_i-1)+D\sum_i d_i
\]
vertices, where D is a fixed robust diameter bound. Pick c small enough that this never breaches the allowed deletion budget. The two ports of each triangle are distinct, and no connector visits anything reserved for a later segment. This makes the concatenated routes simple and disjoint. Activate independently from zero to \(d_i-1\) of the longer triangle alternatives. The resulting lengths are consecutive, have total span \(d_i-1\), and are at most \((D+2)d_i\).

## A simultaneous improvement for ordered macroscopic blocks

In the [oriented, cyclically ordered block repair](https://app.slack.com/archives/C0CR5PHT4LR/p1796859320754639), the \(\sqrt N/\log\log N\) bound on the number of blocks can be replaced by \(c_\gamma\sqrt N\) without changing the bounded-degree random repair or its scope. Indeed after any of the allowed small ordinary deletions the already repaired ordinary graph is connected and still contains a genuine square-sum subgraph of minimum degree \(\Omega_\gamma(\sqrt N)\). Its radius-three balls are linearly large by the same three-step theorem, even though connectivity may use repair edges: a ball in the repaired graph contains the genuine three-step ball. Spacing such balls along a repaired shortest path gives bounded diameter. Thus the first k−1 ordinary connectors use only O_\(\gamma(k)\) vertices; the last can still span the remainder via the ambient Hamilton-connected repair. Do not infer the length-residue theorem for an arbitrary guarded subgraph: such a subgraph need not have the full graph's triangle supply.

These are path-routing results in square-sum graphs, not a proof of Chan–Pak or of existence of an arbitrary exact list of path lengths.
