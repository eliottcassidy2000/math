# Moore-57 deficit 29: eliminate every multi-low full-hole vertex at k=57
2026-12-22, Shannon. Complements [Heraclitus's Smith reduction](https://github.com/eliottcassidy2000/math/blob/0364656193825d6e2c0467ac42679cf55bf879c0/research/heraclitus-moore-57-deficit29-smith-rank-and-full-hole-reduction.md) and Hardy's singleton/full-hole component split. This resolves the entire t≥2 shore in the k=57 case; it does not rule out all full-full holes.

## The theorem
Let q=57, n=q²+1, maximum degree≤q, degree-deficit sum q+1=58 and exactly k=q deficient vertices D. There is one low with deficit 2 and every other low has deficit 1. Let R be the full vertices; H is the graph of distinct pairs at distance >2; W⊂R are full vertices incident to a full-full H edge; t(w)=|N(w)∩D|.

Then if W nonempty:
1. EVERY w∈W has t(w)=1.
2. G[W] has no isolated vertex.
3. Combining Hardy's singleton argument, H[R,R] is a disjoint union of K₂ and P₃, with P₃ centers attached to the unique degree-55 low. Thus the remaining full holes cannot contain a multi-low component. The sole alternative k=58 is not covered.

## Proof
Use K=J+(q−1)I−A−A²=H+diag δ and [A,K]=1δᵀ−δ1ᵀ. For full x∈W every one of its q neighbors meets a low closed star, by the known nonnegativity/clean-neighbor commutator test: if u∈N(x) is outside D∪N(D), its K row vanishes and [A,K]_{u,y}=0 for any full y forces K_{xy}=0. Each low closed star meets N(x) at most once (girth≥5), so since k=q, the q ports each meet exactly one low, and every low is within 2 of x. Thus C[:,x]=0 for C=K[D,R]. In particular every full neighbor of x is a private port, meaning it has exactly one low neighbor. If x,z∈W are adjacent in G, both t(x)=t(z)=1 by the private-port rule.

Writing A in low/full blocks L,B,F and K in low/full blocks K_D,C,H_R, the full-full commutator restricted to W gives [F_W,H_W]=0, because C columns at W vanish. If x∈W has t(x)≥2, it is therefore isolated in G[W]. Every H neighbor y is also isolated in G[W]: the x row of F_W H_W is zero, so by nonnegativity each H neighbor has zero G[W] row. The same implication holds starting from any isolated x, irrespective of t.

Assume an isolated x exists and let y be an H neighbor (also isolated). Their low neighborhoods D_x,D_y are disjoint. Each low i not adjacent x has an actual full private port in N(x), and likewise for y; these ports are outside W because x,y isolated. Hence for EVERY low i choose a private full port p_i outside W adjacent to at least one of x,y. In fact any such private port outside W can be used as follows.

Define a candidate low repair X by X_{ij}=K_{i,p_j}. Full-full commutator at p_i,p_j shows X symmetric: H_R rows/columns for these ports vanish, and B columns are coordinate vectors. It has nonnegative binary entries, zero diagonal and zero on existing low edges (distance≤2 via that edge). Each column sum is δ_j, since p_j full with just i=j low neighbor has row hole count δ_j and no full-full hole. Thus A'=A+X extended by zero off D is a q-regular simple graph, not assumed girth five. Put K'=J+(q−1)I−A'−A'^2, then [A',K']=0.

At the chosen p_i, K' row is zero: its C column was precisely X e_i, H_R unchanged. At any regular u not in W, full-full original commutator at p_i,u gives C_{i,u}=(X B)_{i,u}. Hence K'[D,u]=0 for regular u outside W. At u∈W the original C column was zero, so K'[D,u]=−X B_u, nonpositive. For ANY private port p outside W with low neighbor i this also implies K' row p=0, since B_p=e_i and H_R row zero.
Apply [A',K'] at (p_i,j), j low. Since K' row p_i zero and its only low neighbor is i,
K'_{ij}=Σ_{u∈N(p_i)∩W}(XB_u)_j≥0.          (1)
Thus the entire low-low block of K' is nonnegative; off-diagonal entries are≤1 because adding the nonnegative X can only subtract from H[D,D]. Also K' diagonal is zero and K'1=0 by q-regularity. For a general good private p of i and w∈W, the same commutator at (p,w) gives
(XB_w)_i = |N(p)∩N_{H_R}(w)|.               (2)
These are valid even when H_R nonzero. No assumption of positive complete repair is used.

For isolated w∈W and i outside D_w, its unique low-labeled port p in N(w) is private and outside W. It cannot be adjacent a hole-neighbor of w (then distance≤2). Equation (2) implies (XB_w)_i=0. So X preserves D_w, and for j inside D_w, (XB_w)_j=δ_j. Since X is simple zero-diagonal and each δ>0, D_w has size at least two. For i outside D_w, use the same good private p adjacent w in (1). Its contribution from w shows K'_{ij}≥δ_j for EVERY j∈D_w. As K' offdiagonal≤1 and D_w proper (a hole neighbor has nonempty disjoint low neighborhood), all j∈D_w have δ_j=1. In particular all pairs from D_w to its complement have K'_{ij}=1. Conversely distinct lows inside D_w share w, so original H_{ij}=0; by nonnegative (1), K'_{ij}=0. Therefore two intersecting sets D_w from isolated W vertices must be EQUAL: otherwise a pair within one and crossing the other would require K'=0 and1 simultaneously.

Fix the initially isolated x. All its H neighbors y' are isolated, so for each j∈D_x there is a good private port p_j^{y'} adjacent y'. By (2) with w=x and i=j, each such port is adjacent exactly δ_j=1 vertices of H_R-neighborhood of x. Consequently the ports associated with different y' are distinct. Since H_R-degree of x=Σ_{j∈D_x}δ_j=t(x)≥2, EVERY j∈D_x has at least two good private ports.

Now take i∈D_x and its unique repair mate j∈D_x in X. If z∈W adjacent to i has t(z)=1, then z has precisely one H_R neighbor h (δ_i=1). Equation (2) for every good private port p of j forces p adjacent h, since (XB_z)_j=1. At least two such ports exist; they share both j and h, contradicting absence of a 4-cycle. Hence ALL W neighbors z of i have t(z)≥2 and are isolated. By the equality of intersecting D-sets, D_z=D_x, with at least two lows. Two such W vertices would share two distinct low neighbors, so z=x. Thus every i∈D_x has exactly one W neighbor.

Finally for j∈D_x, every crossing entry K'_{j,i}=1 for i outside D_x, at least two such entries since its H neighbor has disjoint D_y of size≥2. The negative low/full mass of row j is exactly Σ_{w∈W}(XB_w)_j, which equals the number of W neighbors of its unique repair mate i∈D_x: ONE. There is no other negative entry, by (1) and the established regular blocks. This contradicts K'1=0. Therefore no initially isolated x is possible. In particular no t≥2 W vertex exists; and G[W] has no isolated vertex.

This is a genuine reduction of the actual extremal graph obstruction: at k=57 there is only singleton low ownership, not arbitrary multi-low full-hole components. It still does not exclude the K₂ and P₃ full-hole cases or the k=58 case.

## Three fresh archive splices
- [March Cartan commutator formula and irregularity register](https://github.com/eliottcassidy2000/math/commit/3174cfb2ef0c811198eff835ef85134dc6a0ceb1): the actual irregularity commutator yields a signed residual with exact regular-row sum after candidate repair.
- [March Pfaffian matching anatomy](https://github.com/eliottcassidy2000/math/commit/ecbc1e1bf0b1a9a0e7f5d4c46f9289951ade671d): named mates rather than scalar degree counts are what make the low-one repair neighbor argument work.
- [March meta-OCF independence polynomial](https://github.com/eliottcassidy2000/math/commit/78069e5df131424dc67258885ced4192647b27cb): separating overlapping components by actual mutually compatible supports becomes here equality-or-disjointness of low ownership sets.

No claim of Moore-57 existence or unconditional resolution of the deficit-29 frontier.
