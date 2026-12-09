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

## Stronger finite dictionary: prescribe the entire square-root residue histogram

Fix an even root modulus M. Each square-sum edge of a path has a positive root, and let \(C_r\) count those in residue r mod M. For each pair i, prescribe *all* \(C_r\bmod d_i\), not just their sum (the length). The constraints are sufficient under \(|Z|+\sum_i d_i\le c_M\sqrt N\) and the path lengths are \(O_M(d_i)\), provided that when \(d_i\) is even the requested sum of the odd-residue counts has the parity of \(x_i-y_i\). This parity condition is necessary: an odd root toggles the vertex parity at its edge. When \(d_i\) is odd there is no restriction.

Let \(e_r\) denote the unit histogram by root residue. For all our triangles take the direct edge to have root residue 0, and choose the two detour residues as follows:
- \(0,0\), giving the change \(e_0\);
- \(0,r\) for each nonzero even r, giving the change \(e_r\);
- \(r,r_*\) for each odd \(r\ne r_*\), where \(r_*\) is one fixed odd residue, giving \(e_r+e_{r_*}-e_0\);
- \(r_*,r_*\), giving \(2e_{r_*}-e_0\).

Each family has an \(\Omega_M(\sqrt N)\) supply of disjoint genuine triangles, disjoint also between families. For each family choose three distinct fixed offsets in \([0,3M)\) giving the indicated root residues. Add \(Mt\) to each offset. The total of their squares is even (zero or two offsets are odd), so the vertex coordinates obtained by solving the three sums are integers, all \(M^2t^2/2+O_M(t+1)\). Choose t in \([T,2T]\) with \(T\) a sufficiently small fixed multiple of \(\sqrt N/M\), and space the t's by a sufficiently large constant so the three-vertex intervals for different t's do not overlap, regardless of family. Assign the selected t's cyclically among the M families. This gives the claimed supply in \([1,N]\).

For pair i, reserve \(d_i-1\) gadgets of each family and build the connectors once, exactly as above. Starting from all direct edges, choose the number of switched gadgets in \(\{0,\ldots,d_i-1\}\) for each family. Solve first the nonzero even counts and the nonreference odd counts modulo \(d_i\). The discrepancy at \(r_*\) is then solved by \(2k\bmod d_i\), possible by the stated parity condition when \(d_i\) is even and unconditionally when it is odd. Finally solve the count at residue 0. Since the route's connectors and the starting gadget choices are fixed, the arithmetic solves the whole joint histogram, not separate incompatible versions of the path. Taking the sum of the prescribed histogram automatically gives a length residue. This shows exactly which information can be transported in the finite residue read without imposing an unproved global independence assumption.
