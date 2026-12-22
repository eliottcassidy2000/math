# At exactly q low vertices: weighted-leaf obstruction and degree-57 completion through deficit 46

2026-12-22. This extends [Shannon's one-excess isolated-shore argument](https://github.com/eliottcassidy2000/math/blob/92c8841355c8a6e8909c71a90c45f2b741a608de/research/shannon-moore57-deficit29-eliminate-multilow-full-hole-shore.md) and Riemann's k57 full-hole exclusion through r32 (seminar 1797957329.723449). It applies to actual near-Moore graphs, not merely to a formal comparison lattice.

**Theorem A.** In a girth-at-least-five simple graph on q²+1 vertices, maximum degree q≥10, suppose exactly q vertices have positive deficit and T is the sum of deficits. If 1≤E=T−q≤floor((2q−9)/3), there are no full–full distance>2 holes.

**Theorem B.** At q57, exactly57 deficient vertices, maximum degree57, and edge deficit r≤46 (so T=2r), the graph has a unique Moore completion by adding r edges. For r30 and31 maximum degree57 is already unconditional by [the degree-cap theorem](https://github.com/eliottcassidy2000/math/blob/8cae951d/research/kaczynski-moore57-degree-cap-through31-outside-low-commutator.md); hence these next-frontier inventories close. For r32–46 the degree cap is an explicit hypothesis. This does not determine degree-57 existence or settle the remaining k≥58 inventories.

## 1. The exact-q high-owner exclusion is independent of T

Write D for the q lows, R for full vertices, H for the distance>2 indicator, A for adjacency, K=H+diag δ=J+(q−1)I−A−A². Then [A,K]=1δᵀ−δ1ᵀ and H1=qδ+Aδ. Let W be the full vertices with full holes, F=A[W,W], Y=H[W,W]. By the clean-neighbor commutator veto, every ordinary neighbor of a member of W lies in a low closed star. Each of q stars hits its q-element neighborhood at most once (no triangle/square), so each port has exactly one label, C=H[D,W]=0, and FY=YF. Every full neighbor of a W vertex is private (one low neighbor); the low neighbors themselves have no low edges. In particular two ordinary-adjacent W vertices each have one low owner. Any W vertex with more than one low owner is isolated in F, and every Y-mate of an F-isolated vertex is also F-isolated, by nonnegative commutation.

Here is why the isolated shore is impossible without restricting the deficit partition. Suppose x is F-isolated and y is a Y-mate. Their low neighborhoods are disjoint. Every low has a private full port p_i outside W adjacent to x or y (choose the endpoint it does not own, using full q-port coverage). The binary matrix X_{ij}=K_{i,p_j} is symmetric by full–full commutation, has zero diagonal and support disjoint from A[D,D], and has row sums δ. Adding X on D×D gives a q-regular simple A' (not assumed Moore). Its signed residual K'=J+(q−1)I−A'−A'² commutes with A' and has zero row sum. The commutator at p_i and each full non-W vertex forces C[:,u]=XB[:,u] for B=A[D,R]. Hence all non-W full residual rows are zero, whereas K'[D,W]=−XB[:,W]. Applying the new commutator at a private port p of i outside W gives exactly
```
K'_{ij}=Σ_{u∈N(p)∩W}(XB_u)_j≥0,
(XB_w)_i=|N(p)∩N_Y(w)|.                      (1)
```
The off-diagonal low residuals are at most one (adding X cannot increase the original K offdiagonal).

For any F-isolated w let D_w be its low owners. For i outside D_w, its private port at w misses all Y-mates of w, so (1) implies (XB_w)_i=0. Thus X preserves D_w and its entries on D_w give row sums δ_j. For crossing pairs i outside, j inside, (1) gives K'_{ij}≥δ_j, hence equals one and δ_j=1. Inside D_w residuals are zero since those lows share w. The simple nonzero X forces |D_w|≥2. Intersecting isolated ownership sets must coincide, or the same residual pair would have value zero and one.

Every j∈D_x has at least two distinct private ports outside W, one from each of the ≥2 isolated Y-mates of x. Distinctness follows from (1), since (XB_x)_j=1. Its repair mate i cannot neighbor a singleton-owner W vertex z: that vertex's unique Y-mate would need to touch both private ports of j, making a square. Therefore every W neighbor of i is isolated and has ownership D_x. Two distinct such vertices would share at least two lows, so x is the only one. Row j of K' then has negative mass one (its repair mate has only this W neighbor), but at least two positive crossing entries, by the disjoint owner set of a hole mate of x. Contradiction to K'1=0. This is precisely the signed residual proof; nothing here used T=q+1.

Thus all W vertices have one owner, all have F neighbors, and their Y degrees are exactly their owner deficit δ_i.

## 2. The weighted leaf inequality

For a Y edge xy with owners i,j, every inactive full port z of x misses j: the full/full commutator at y,z gives H_{j,z}=Σ_{u∈N_Y(y)}A_{u,z}≥1. Low j is isolated among lows and has q−δ_j full neighbors. Of these, at most δ_i are holes of x, so at least q−δ_j−δ_i are reached through actual distance-one-or-two ports. Each reachable j-neighbor needs a distinct port of x by girth. No inactive full port can serve it (it misses j). There is one low port and d_F(x) active ports, so
```
d_F(x) ≥ q−δ_i−δ_j−1.                       (2)
```
Also d_F(x)≤q−1 and the actual F neighbors of x have distinct owner labels, different from its own.

Split Y components into K2 and the connected non-K2 components. Since FY=YF and F is nonnegative, there are no F edges across this split. Indeed for an intertwining rectangular block from a K2 to a non-K2 component, multiply by the latter's positive Perron vector (Perron root >1), then sum the two K2 coordinates; the block must vanish.

Put s=#exceptional low labels δ>1; their excess weights δ−1 sum to E. If the non-K2 shore has no Y leaf, every vertex there has exceptional owner, hence d_F≤s. For a Y edge between distinct owners in this shore, δ_i+δ_j≤E−s+4. By (2), d_F≥q−E+s−5>s whenever E<q−5. Thus this shore cannot exist without a leaf in the stated range.

Now take a leaf x of a non-K2 component, with unique Y mate y (exceptional owner). Its F degree a is at least
```
a ≥ q−E+s−4
```
because δ_x=1 and δ_y≤E−s+2. Let h be the number of F-neighbors of x with exceptional owners. Then h≤s. Each of its ordinary leaf neighbors z charges its unique Y mate w, which is exceptional and ordinary-adjacent to y: by commutation (FY)_{x,w}=F_{y,w}≤1, so these charges are distinct. Since y cannot have an ordinary neighbor of its own low label, there are at most s−1 such charges. Hence
```
a≤2s−1,       h≥a−s+1.
```
The whole weighted row identity is even more informative:
```
d_F(y)=(YF1)_x=(FY1)_x
      =a+Σ_{z∈N_F(x)}(δ_owner(z)−1)
      ≥a+h≥2a−s+1.
```
Since d_F(y)≤q−1, the two bounds give E+s≥q−3 and 2E≥q−6+s. Thus 3E≥2q−9. If equality occurs, then a=2s−1 and h=s, so x sees all exceptional labels exactly once. The weighted row identity would read d_F(y)=a+E=2q−7−E>q−1 for q>9. Therefore equality too is impossible. This proves there is no non-K2 component for E≤floor((2q−9)/3), with no inventory enumeration.

## 3. Pure matching excluded by two clean connectors

All remaining W would be singleton owners of δ=1 and Y a matching; (2) forces F minimum degree q−3. The total low/full incidence is at most q²−T=q²−q−E. There are q²−q+1 full vertices, so at least E+1≥2 clean full vertices. A clean vertex has zero H row and no ordinary W neighbor.

For any owner i and its group of W sites, the full/full commutator at a site and an inactive full vertex p says A[p,mate(site)]=H[i,p]. Thus every clean vertex reaches every mate through a common inactive connector for that owner group (take the unique two-step path; it cannot use a low or W connector). For a repeated owner group, the connector is unique since two distinct mates share at most one ordinary neighbor. Two clean vertices must therefore share the same connector for every repeated group, or make a square. All these mates lie in one q-neighborhood; groups occurring only once contribute at most q further sites. So |W|≤2q, contradicting the girth bound |W|≥1+(q−3)² for q≥10. This proves Theorem A.

## 4. For q57, exact-q incidence and repair through T92

For completeness the following is an independent extension of the no-hole integral repair on this particular inventory. All low rows of B=A[D,R] are nonzero: if i had no full neighbors, there are exactly δ_i−1 other lows not adjacent i. Any missed full vertex has a low neighbor (its H row is nonzero), and it can only be owned by these δ_i−1 lows. Thus |H(i)|≤q(δ_i−1) contrary to qδ_i.

Consider a real left relation on B or a fractional relation rᵀB integral, with support S of nonzero coefficients (respectively noninteger residues). Any full neighbor of a support low must have at least two support owners; distinct partners pay at most once between full ports and low adjacencies. Hence each support row has at least z−(δ_i−1) low neighbors outside S, z=q−|S|. Two rows then give δ_i−1+δ_j−1≥z−1. If S had at most one ordinary δ1 label, summing the actual deficits of the other |S|−2 support members gives E≥q−|S|−1+max(0,|S|−3)≥q−4 (singletons excluded by the nonzero rows). But E≤35<53. Thus at least two ordinary support rows, both adjacent ALL z outside lows, so z≤1. There are at least q−E−1≥21 ordinary support labels.

Each ordinary support row saturates every partner charge exactly: any nonadjacent other support label shares a full port with exactly those two support labels. Among the ≥21 ordinary support labels the graph of such pairs is the complement of their induced low graph. It has a connected component of size all but at most one (two separate shores each ≥2 would be a square of low edges; three separate components would give a low triangle). That component is nonbipartite by R(3,3)=6 because the low graph is triangle-free. Along every such pair residues negate, so an odd cycle forces all residues in the component to be halves (or real coefficient zero, contradicting a real relation). Every other support label not adjacent to every vertex of this component has a clean two-owner port to an ordinary member and is a half. At most one leftover label can be adjacent to every member (no squares). Its nonzero row also forces a half since all other fractional residues are halves. This proves full real row rank and that every nontrivial fractional residue has order2, support ≥56. Two different binary kernel vectors would XOR to weight ≤2, so the column lattice cokernel is trivial or a single factor2.

With no full–full holes, full/full commutation gives C=XB for a unique symmetric rational X (B full row rank). Column sums give X1=δ. Add X on D×D to obtain a symmetric regular A'; its Moore residual is supported on D×D. Commutation with A' says the residual annihilates B, hence it vanishes. Write U for the repaired low block; its row and diagonal identities give ΣU²+tr U=Σd_D+T≤57√56+92<519. If any fractional row exists, symmetry and the support bound force at least 56² half-integral entries. Off-diagonal squares and the diagonal inequality t²+t≥−1/4 give energy ≥(56²−2·57)/4=755.5, contradiction. So U integral; the difference of row and diagonal identities is U_ii²+Σ_{j≠i}U_ij(U_ij−1)=0, proving a binary zero-diagonal adjacency.

Finally, a deleted old low-low edge ij would be a nonedge in the repaired Moore graph. Its q internally disjoint paths of length two or three are obtained by the unique common neighbor and the matching between the other neighbors of i,j (Moore property). Each path must use an inserted low-low edge, or with old ij it forms a triangle/square. At least q distinct interior low vertices are then required besides i,j, impossible with k=q lows. Thus repair adds edges only. Uniqueness comes from full row rank and C=XB. This proves Theorem B. The same energy/row-support strategy may extend conditional completion for other q, but the displayed numeric energy bound is specifically q57.

## Archive splices
- [Selective aliquot-20 quarter-turn tomography](https://github.com/eliottcassidy2000/math/blob/0364656193825d6e2c0467ac42679cf55bf879c0/05-knowledge/results/aliquot20_phase_tomography_20261209/SELECTIVE-REPAIR.md): restrict positive residual flow to live components, then charge only active directions. Here nonnegative intertwiners separate K2 and larger components before counting actual leaf charges.
- [Pythagorean dual-solid switch gap](https://github.com/eliottcassidy2000/math/blob/0364656193825d6e2c0467ac42679cf55bf879c0/research/riemann-pollock-dual-solid-pythagorean-switch-gap-spectrum.md): identical parity sheets leave a height correction; here the unweighted hole leaf bound leaves the weighted excess Σ(δ−1), exactly what rules out equality at E35.
- [Exact source observers and class generation](https://github.com/eliottcassidy2000/math/blob/0364656193825d6e2c0467ac42679cf55bf879c0/05-knowledge/results/rank_geometry_metagraph_20261026/README.md): keep the actual clone/port ownership in a marked presentation. Here ordinary support rows saturate the named partner budget, so two-owner columns transport actual residues and the one exceptional residue cannot be dropped.

At q57, r30/31 concentrated k≤57 now closes without any exceptional degree patterns. The remaining next-deficit work is k≥58 and full/full holes, in particular k58's one-spare but unequal-weight case, not k57.
