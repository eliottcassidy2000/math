# k=q full-hole exclusion via two clean observers, through total deficit 82
Assume n=q²+1, q=57, girth at least five, maximum degree q, exactly k=q low vertices D, total deficit T even. Write W for full vertices incident to full/full holes, Y for that hole adjacency, F for ordinary adjacency on W and C=H[D,R]. This extends our deficit29 k57 proof beyond the K2/P3 case; no classification of Y is needed.

For x in W, every ordinary port meets a low closed star, and each star meets at most one port. Since there are exactly q stars, every port is single and C[:,x]=0. Each full neighbor of x has one low owner. Thus any multi-owner active vertex is ordinary-isolated on W, and the full/full commutator gives FY=YF, so every hole mate of an isolated vertex is isolated too.

**Transfer of the isolated-shore lemma.** The earlier [multi-low exclusion](https://github.com/eliottcassidy2000/math/blob/92c8841355c8a6e8909c71a90c45f2b741a608de/research/shannon-moore57-deficit29-eliminate-multilow-full-hole-shore.md) works verbatim for arbitrary positive deficits at k=q: in its proof the isolated owner sets become invariant under the candidate repair X, and crossing K' entries are at least their owner's deficit. Since these entries are at most one, every owner in such a set has unit deficit, a fact deduced in the proof, not assumed. Its final contradiction is between at least two positive crossing entries and exactly one negative entry. Therefore every active vertex is singleton and none is ordinary-isolated. Also each active owner is low-isolated by the single-port accounting at its active site.

For x in W write i(x) for its low owner. Then d_Y(x)=delta_i(x). For every full inactive v the commutator gives the exact matrix equation
 sum_{y in Y(x)} A[v,y] = H[i(x),v].
In particular the left side is binary, with no need for Y to be a matching.

**Two observers.** There are at least T-q+1 clean full vertices since the low/full incidence count is <= q²-T, while R has size q²+1-q. Take two different clean c,d (T>=q+1 here). Every active y is distance exactly two from each, through unique inactive full connectors v_c(y), v_d(y). For an active x with owner i, the set of connectors {v_c(y):y in Y(x)} is exactly {v in N(c):H[i,v]=1}; it has size delta_i by the binary equation. The set depends only on i, not on x. Define these sets S_i(c), S_i(d) whenever i owns an active vertex.

Every active y has a hole neighbor x and hence a connector pair in S_i(c)×S_i(d). For an unequal connector pair at most one y realizes it, by no squares. An equal connector pair can occur only at the unique possible common neighbor of c,d, and that one vertex serves at most q-2 active y (its other two neighbors are c,d). Consequently
 |W| <= sum_i delta_i² + q-2 <= (T-q+1)²+(q-1)+(q-2).
The last inequality concentrates the excess T-q on one low.

**Direct lower bound without a hole-component classification.** Fix x and any hole mate y, with different low owners i,j (otherwise distance two). Every full inactive neighbor v of x has H[j,v]=1 by the exact equation applied to y. The low j is low-isolated and has q-delta_j full neighbors u. At most delta_i of those are Y-neighbors of x. Every other u is at distance <=2 from x. It cannot be reached via an inactive full neighbor v of x: H[j,v]=1 forbids v touching j or any neighbor of j. The low neighbor i of x can provide at most one path to a full neighbor of j (girth). Each ordinary active full neighbor of x can account for at most one u, whether it is u itself (adjacent to j, then a triangle forbids any further common neighbor) or is the intermediate (no-square). Thus writing a_x for ordinary degree on W,
 q-delta_j <= delta_i+1+a_x,
 so a_x >= q-1-delta_i-delta_j >= 2q-3-T.
Radius-two count in G[W], girth >=5, yields |W| >= 1+(2q-3-T)^2 when that lower degree is positive.

At q=57 these are
 1+(111-T)^2 <= |W| <= (T-56)^2+111.
At T=82 the lower bound is 842 and upper 787, impossible; the difference decreases linearly in T. Thus all even T<=82 (edge deficit<=41) with k57 admit no full/full holes under degree cap. In particular at T60 and T62, k57 is now fully covered by our no-hole repair through T62. Beyond that, this proves full-hole exclusion only until an appropriate integral repair theorem is available. No degree-cap assertion past T62 and no Moore-existence claim.

The material new mechanism is a two-observer Cartesian connector bank indexed by an arbitrary Y-neighborhood; the matching can branch and have cycles and does not need a separate classification. It is compatible with the old isolated-shore proof and preserves the labeled low owner.
