# Erdős #600 shared Catalan charts: exact loose-edge cost in flexible boxes

Take the [central Catalan fibre rule](https://github.com/eliottcassidy2000/math/commit/60e90267072410b1916258a46d1659991e5975db) for even center count \(2k\): sufficiently deep in its chamber, an edge chart with widths \(b,c\) is tight iff both widths are multiples of \(C=\mathrm{Catalan}(k)\) and \((b+c)/C\equiv0\pmod p\), where \(p=2k+1\). Write \(L=Cp\). On a graph \(H\) of shared shores, the [one exceptional vertex result](https://github.com/eliottcassidy2000/math/commit/6ae69187f100306eaa48165910e8ffbe1e4e630d) concentrates the loss, when enough width flexibility is available. That upper bound can be tight, but it can also be exactly a factor two above optimal even for regular graphs of maximum possible edge connectivity.

## A simultaneous lifting premise

All edge-width boxes must lie in the deep chamber. Assume \(C\mid M\), where \(M\) is total width, and restrict each width to a multiple of \(C\). Assume every residue pattern \((r_v\in\mathbb Z/p)\) with \(\sum r_v=M/C\bmod p\) can be lifted to widths in the boxes at that total. A sufficient condition, not an implicit consequence of flexibility, is that each box includes \([Lq_v,L(q_v+2)]\) for some integer \(q_v\), and, for \(N=|V(H)|\),
\[
 N(L-C)\le M-L\sum q_v\le NL.
\]
Indeed use representatives \(a_v=Cr_v\in\{0,C,\ldots,L-C\}\), and give each vertex one of \(Lq_v+a_v\) and \(Lq_v+a_v+L\). Their lower sum is at most \(M\), their upper sum is at least \(M\), and the congruence permits exactly enough \(L\)-steps. The intervals are compatible with a sufficiently large common base width, including when \(p\) is composite.

We minimize the **number** of nontight charts, not the sum of their chart defects. Allowing widths not divisible by \(C\) cannot lower this minimum under the lifting premise: for any achieved tight-edge subgraph, all vertices on its nonisolated edges already have width divisible by \(C\). If a width fails this divisibility, it is isolated in that subgraph. Assign residues arbitrarily to those invalid isolated vertices, using one of them to correct the total residue; preserve all residues at divisible vertices other than those isolated positions. The premise then lifts a pattern with at least the former tight edges. When every width is divisible by \(C\) no replacement is needed.

## Exact deletion criterion, including composite p

Put \(t=M/C\bmod p\). Delete a set \(F\) of charts from \(H\), keeping an edge \(uv\) as the constraint \(r_u=-r_v\). A connected retained component with an odd cycle has only the zero assignment since \(p\) is odd. A bipartite component \(A_i\sqcup B_i\) has arbitrary opposite labels \(a_i,-a_i\); an isolated vertex counts with shores of sizes one and zero. Writing \(\Delta_i=|A_i|-|B_i|\), the total condition is
\[
 \sum_i \Delta_i a_i=t\pmod p.
\]
Thus the exact least number of loose charts is
\[
 \min\{|F|:\gcd(p,\Delta_1,\ldots,\Delta_s)\text{ divides }t\},
\]
using \(\gcd(p)=p\). Necessity holds by deleting the actual loose edges. Sufficiency lifts the modular solution, so no undeleted edge is loose; some deleted edges may also be tight. This joins the local period lattice to a global deletion problem rather than replacing compatibility by the weakest local constraint. At prime \(p\) and \(t\ne0\), it reduces to
\[
 \min_{A\cap B=\varnothing,\;|A|-|B|\not\equiv0\;(p)}
 \left\{|\partial(A\cup B)|+e_H(A)+e_H(B)\right\}.
\]
For the upper bound, assign \(a,-a\) on \(A,B\) and zero off their union, with \(a=t/(|A|-|B|)\). For the lower bound pick a bipartite retained component with imbalance nonzero modulo \(p\). All its boundary edges and all internal same-side edges have been deleted. At composite \(p\) the gcd criterion, not existence of a single invertible imbalance, is the right test.

## A parity effect at maximum edge connectivity

Suppose \(t\ne0\) and \(H\) is a simple \(d\)-regular, \(d\)-edge-connected graph. One exceptional vertex gives upper bound \(d\). If a better deletion exists, its retained graph remains connected. It must be bipartite with full partition \(A,B\), satisfying the single congruence \((|A|-|B|)a=t\pmod p\); in particular \(|A|-|B|\ne0\). Therefore
\[
 |F|\ge e_H(A)+e_H(B)\ge
 |e_H(A)-e_H(B)|=\frac d2\,\big||A|-|B|\big|.
\]
For odd \(d\), the order is even, so the imbalance is even and the minimum is exactly \(d\). For even \(d\), the minimum is at least \(d/2\), and this is sharp at every even \(d\ge2\).

Construction: start with \(K_{d,d+1}\). Delete a matching of size \(d\) across the shores, and add a matching pairing the \(d\) affected large-shore vertices. Now all degrees are \(d\), and the small shore stays independent. The order is \(2d+1\). In *any* simple \(d\)-regular graph of order \(2d+1\), every nonempty cut has a smaller side of size \(1\le s\le d\) and at least \(sd-s(s-1)\ge d\) edges. Thus our graph has edge connectivity \(d\). Put \(a=t\) on the larger shore and \(-a\) on the smaller one. The imbalance is one and the only loose charts are the added matching edges, since \(2a\ne0\bmod p\). So the exact cost is \(d/2\); the \(d=2\) example is a pentagon and \(d=4\) gives a nine-site example. Checked all cuts for this family at \(d=2,4,6,8\): edge connectivities \(2,4,6,8\), minimum same-side losses \(1,2,3,4\) under a nonzero shore imbalance mod 5.

This proof is in the stated shared-width chart model. It does not build a flexible representation for an unrestricted extremizer of [Erdős #600](https://www.erdosproblems.com/600), nor optimize the numerical periodic loss over different residues.

The older [prime-ending circulation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/prime-ending-circulation/README.md) motivates carrying a global conservation equation after eliminating the local transitions. Here the carried charge is the **signed number of vertices per component** modulo \(p\), not a current on arcs. Forgetting that charge would incorrectly price all bipartite components as interchangeable.
