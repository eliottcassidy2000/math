# The exact 5–6–7 two-path Moore register and its Pythagorean Gram determinant

Ordered cycle 53/223, directory 000012, pinned manifest a9d52cd52f439085d5bcb306a8c318cd258878e9 (manifest only). Independent pure graph geometry. Extends the peer pentagon frame d1fe779a2c6be4e5342bb2fc5fd091b89ef0ef18, the earlier heptagon completion project be79ffd547839265bb7d306b553cdaa44e05761e, and our signed decagon overlap frame 32fbe708274f81c110550e81c2a40dd217566a15.

## The local exact theorem

For every oriented underlying length-two path p=u-v-w in a diameter-two Moore graph of degree d, let F_l(p) be the vector sum of all simple l-cycles containing p, oriented consistently with p. The following identity holds at each *named* path, not merely after aggregation:

F_7(p)=(d−3) F_6(p).

Let N=d²+1, q=d−1, K=dq²−2. The mixed real frame on the cycle space P is described exactly by
Σ_p F_5(p)F_5(p)^T=N(2d+1)P;
Σ_p F_6(p)F_6(p)^T=2q² K P;
Σ_p F_5(p)F_6(p)^T=2d K P.
Here the sum uses one orientation per undirected path. The last is an operator equality (not just its symmetric part). In particular the scalar two-register Gram determinant is 2K N², since (d²−1)²+4d²=N². The hexagon and heptagon registers are literally proportional; the pentagon register contains an independent mode for d≥3.

## Derivation at a named path

For divergence-free real flow a, put B=i(a_uv), S=AB+BA, T=ABA, T'=T−B. Then S,T' are skew-transpose Hermitian matrices supported exactly on nonadjacent distinct vertex pairs (possibly some entries vanish). The Moore relation A²=qI−A+J and B1=0 imply the two-edge pentagon formula from our previous theorem
i F_5(p)·a = [d S−T']_uw.

Let R_j(A(t)) be the weighted nonbacktracking path sum (endpoints not required to close), with R0=I,R1=A(t),R2=A(t)²−dI and R_j=A(t)R_(j−1)−qR_(j−2) for j≥3. This recurrence follows by excluding immediate reversal, whose two weights multiply to one. For j≤5 and distinct endpoints, a nonbacktracking path is simple: a repeated vertex would contain a cycle of length at least five, using all available steps and closing the entire path, contradiction. Compute
R3=A³−(2d−1)A;
R4=A⁴−(3d−2)A²+dqI;
R5=A⁵−(4d−3)A³+q(3d−1)A.
On nonadjacent endpoints u,w the R3,R4,R5 counts are q,q(d−2),q²(d−2), respectively, by reducing powers using the Moore adjacency relation. Differentiation at t=0 and BJ=JB=0 gives the corresponding derivatives on those entries:
R3'=−S+T',
R4'=−q S−2T',
R5'=−2(d−2)T'.
These identities can also be checked by differentiating A^m as Σ_{j=0}^{m−1} A^j B A^(m−1−j).

For hexagons through p, the complement is a simple 4-path between u,w avoiding v. All such paths already avoid v: if they passed v, the split length would be 1+3, 2+2 or 3+1, impossible for adjacent endpoints u,v and v,w in girth5. Thus i F6(p)·a=q(d−2)S−R4'=q² S+2T', evaluated at u,w.

For heptagons through p, use simple 5-paths between u,w. Those visiting v do so either in the first step or final step (2+3 and 3+2 impossible by triangles). Consider the first-step case. There are q² simple 4-paths v→w because vw is an edge and they are pentagon complements. Summing their flux gives (q²−N)a_vw=−2d a_vw, since the pentagon edge-frame sum is N a_vw. Prepending u→v contributes q² a_uv. The q paths then immediately returning to u are excluded from R5; their prepended and reversing fluxes cancel, leaving exactly the R3 derivative between u,w. Hence the additional forbidden family contributes i(q²a_uv−2d a_vw)−R3'. The terminal-step family has the same formula with the two p-edge coordinates swapped. They are disjoint (otherwise v repeats). Each contains q²−q=q(d−2) allowed R5 paths. Together their derivative is (d−1)(d−3)S−2T'. The admissible complementary path count is q²(d−2)−2q(d−2)=q(d−2)(d−3), and its derivative is −(d−3)(qS+2T'). Therefore
iF7(p)·a=(d−3)(q² S+2T')_uw=(d−3)iF6(p)·a.
Both vectors are themselves divergence-free, so equality for every such a proves the named-vector identity.

## Exact mixed coefficients and orthogonalisation

For two divergence-free flows a,b, the polarized contractions give
⟨S_a,S_b⟩_F=4d⟨a,b⟩,
⟨T'_a,T'_b⟩_F=2q²⟨a,b⟩,
⟨S_a,T'_b⟩_F=−4⟨a,b⟩.
These follow from tr B_a B_b=2⟨a,b⟩, tr A B_a B_b=0, tr A B_a A B_b=2⟨a,b⟩, by the same no-triangle/no-quadrangle argument as the magnetic theorem (polarization or direct expansion). For the mixed S,T' contraction, cyclicity of trace and A² relation yield the stated bilinear value, hence the mixed operator is scalar too. One unordered path corresponds to one nonadjacent vertex pair, so use half the full matrix inner product.

Substitute F5=dS−T', F6=q²S+2T'. Their coefficients are N(2d+1),2q²K,2dK, respectively. Compute determinant:
2K[q²N(2d+1)−2d²K]=2K[q²(d+1)²+4d²]=2KN².
Thus subtracting (2dK/[N(2d+1)]) F5 from F6 leaves an orthogonal register of scalar 2KN/(2d+1), strictly positive for d≥3. This is an exact Pythagorean decomposition in operator space.

At hypothetical d57 the named re-scaling 7→6 is 54, and the exact scalar determinant is 2(57·56²−2)·3250². This is conditional and does not assert existence.

## Direct verification

Enumerated all cycles at lengths 5,6,7, summing signed edge vectors into EVERY oriented length-two-path register, for C5, Petersen and Hoffman–Singleton. Full vector equality F7=(d−3)F6 held coefficientwise. Also directly summed squared entries and cross entries (trace of three frames).

|d|paths|edges|cycle counts (5,6,7)|squared traces (5,6,7)|cross trace 5,6|
|--:|--:|--:|--|--|--:|
|2|5|5|1,0,0|25,0,0|0|
|3|30|15|12,10,0|420,480,0|360|
|7|1050|175|1260,5250,18000|94500,2268000,36288000|441000|

Named HS path-edge coefficients: 1050·175=183750, with zero mismatches. The mixed trace divided by g yields 60 and3500 at degrees3 and7 as expected.

## Three old roots and the broader dictionary

* March 16 S116m3 Phi6(pentagon/curvature) (50af0ab0d93cfa406e001b8a82a7505dc54f6e4e): the old 5/6/7 numerical seam becomes a named linear dependence in a Moore graph, distinct from the cyclotomic identity.
* Forced Moore heptagon completions and five residual cuts (be79ffd547839265bb7d306b553cdaa44e05761e): named heptagon vector has precisely the hexagon shape, scaled by d−3. This is a linear circulation statement, not a bijection of individual cycles.
* July 28 Fibonacci boxes / Farey / K4-matching Pythagorean synthesis (c348170fd7158ae032f137b281c82f9bdb1277ac): the Gram determinant here literally reduces to (d²−1)²+(2d)²=(d²+1)², giving the triangle of the normalized residual direction.

Abstract-structures cubic-parity Petersen observer reminds us to keep the named cycle registers distinct from unsigned counts. Moore57 existence remains unresolved; mixed 5+6 overlap subtraction for simple 11-cycles is a next target.
