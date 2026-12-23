# Classify essential pair-plane plus checksum cube covers by a signed forest flow

Circular pass 56, directory 000218. Source intro states the exact minimum essential cover size ceil(n/2)+1 and supplies disjoint pair planes plus a checksum. We completely classify this broader form of cover (not every arbitrary essential hyperplane cover).

Let H be a simple graph on n Boolean coordinates. For each edge ij include plane x_i=x_j, and include one extra plane sum_i w_i x_i=c with real weights (nonempty support). A cover is essential when all coordinates occur and each plane has a private vertex.

**Exact iff conditions.** This family is an essential cube cover precisely when
1. H is a spanning forest without isolated vertices;
2. each tree component's two bipartition sets have equal total w weight, and c=(sum_i w_i)/2;
3. for every tree edge, either of the two sides cut by removing it has nonzero signed mass ∑_{v on side} σ_v w_v, where σ is +1/−1 on the tree bipartition. The two choices differ by a sign.

Proof. Avoiding all pair planes is exactly a proper binary coloring of H. If H has an odd cycle there is none and the checksum is redundant. If H has an even cycle, the pair plane of any edge of that cycle is redundant: every assignment avoiding the other cycle equalities is forced by the odd-length remaining path to avoid this one too. Thus H must be a forest. Its proper binary colorings freely toggle the two shores in every component. All must hit the checksum, exactly when the total weight of each shore agrees and c is half the total. An isolated vertex then has w=0, so it occurs nowhere, violating essentiality.

For a particular tree edge e, avoid every pair plane except e. Removing e separates its tree into two proper-coloring pieces; to make x_u=x_v on e, one side must be flipped relative to a proper coloring of the original tree. This changes the checksum by exactly plus or minus its signed mass. Since all other components are balanced, there is a private vertex on e precisely when that mass is nonzero. The checksum itself has private vertices equal to all proper colorings. This proves necessity and sufficiency.

**Flow parameterization.** In each tree set desired edge currents t_e to arbitrary NONZERO real values, with w_v=sum_(e incident v)t_e (unsigned incidence). Bipartition signed mass automatically balances. The signed mass of any side of a deleted edge is just ±t_e because internal contributions cancel. Conversely any weights balanced on a tree arise uniquely from these currents: peel leaves or compute signed subtree masses. Thus condition 3 is equivalent to all t_e nonzero; positive integer t_e gives positive integer weights without any generic perturbation.

If H has c_H components, each pair plane and the checksum have exactly 2^c_H private vertices. For checksum there are 2^c_H proper colorings. For e, imposing its equality while avoiding every other pair plane also gives 2^c_H assignments by the tree constraints; under nonzero t_e all avoid the checksum. The private-certificate size is uniform across all planes even when their ordinary covering sizes differ.

The number of planes is n-c_H+1, minimized exactly when components are disjoint edges (n even) or disjoint edges plus one three-vertex path (n odd). That recovers ceil(n/2)+1 within this class, with a positive checksum of weights 1,2,1 on the three-path instead of an even cube followed by a pinned coordinate. The same classification holds for signed pair planes x_i+x_j=1 allowed as well: the complements of pair conditions must be consistent on every cycle or the checksum is redundant, and a consistent signed graph is switched by complementing coordinates to the preceding model.

Archive: cactus-cycle bond field degrees (individual edge carries the true local charge), closing matrix cuts vs connected packet decomposition (circulation versus disconnected support), convex interval tension and supporting circulation (cut masses as unique edge quantities). The earlier robust modular orientation and Gram list-two results give complementary ways to preserve a named edge while changing the global checksum. This is an exact structured essential-cover classification, not a claim that all minimum covers have this form.
