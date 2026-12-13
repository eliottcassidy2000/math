# Most optimal odd-link blowups come from one host matching

**PROVED, fixed-host scope.** Let H be a finite closed simplicial triangulation whose vertex links all have odd length. Count only facial triangles. Suppose there exists a host orientation with f−v/2 cyclic faces, where f is the number of faces and v the number of vertices. Let B be the number of such host orientations and A(t) the number of optimal orientations of its balanced t-clone blowup, with labeled clones. Then
$$
 A(t)=2^{vt^2/2}\left(B/2^{v/2}+O_H(t^2 2^{-2t})\right).
$$
In particular the leading constant is an integer and the exceptional proportion is exponentially small at the stated rate. No undirected book extremum or limit in Erdős #600 is asserted.

## Inherited inputs and scope

The [one-port atlas card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/farey-odd-link-blowup-one-port-entropy.md) and its [proof](https://github.com/eliottcassidy2000/math/blob/968d015aeaddd184bd93df555a28b116d8193c5c/research/erdos600_odd_link_blowup_one_port_entropy_20261213.md) show that an optimal blowup has one equal adjacent pair in every clone's incident cyclic row for every choice of neighboring clones. At each clone at most one slot can vary. They also show that in an optimal host orientation the extreme-to-extreme edges of the transitive faces form a perfect matching M, and independently reversing its edges preserves equality and switches which face at each such edge is transitive. The neighboring [edit-stability card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/odd-link-blowup-edit-stability-from-port-types.md) clusters local types and discards small conflicting classes. Here the relevant conflicts instead charge a loss of free orientation bits. The underlying graph and all of its undirected books are unchanged.

## Main contribution

A chart consists of a host optimum, with arbitrary bits on the complete bipartite blocks over M and all other blocks fixed to the host. It has 2^(vt²/2) labeled orientations. Every transversal has the same M: the matched-edge flips preserve the matching. Fixing a transversal recovers M and all nonmatching blocks, so distinct charts are disjoint. Host optima in the same chart form a class of size 2^(v/2). There are exactly B/2^(v/2) charts.

For an arbitrary optimum choose each clone's canonical type: the actual variable slot if there is one, otherwise a fixed row; record the bits of all fixed slots. Let a_uv be the number of clones at u whose variable slot is v, and a_u0 the number with no variable slot. For given types at most F=Σ_{uv∈E}a_uv a_vu edge bits are free, because both endpoints must permit variation. Define D=vt²/2−F. Then
$$
 2D=\sum_{u}\left(ta_{u0}+\sum_{w\sim u} a_{uw}(t-a_{wu})\right).
$$
If 2D<t²/4, every u has a unique reciprocal-majority partner w with both a_uw,a_wu>t/2. Indeed, a_wu>t/2 forces a_uw>t/2 by the displayed term a_wu(t−a_uw); if there is no such w the entire u-row charges at least t²/2. The partners form a perfect matching M. Let m_u=t−a_u,M(u) and m=Σm_u. Every exceptional clone contributes at least t/2 to 2D (a nonmatching neighbor has its majority elsewhere), so D≥tm/4. More precisely the matching contributes (t−m_u)(t−m_w) per matched pair, and each nonmatching pair contributes at most m_um_w. Each unordered pair is used at most once. Subtracting from vt²/2 gives D≥tm−m²/2.

Every majority class has uniform fixed bits: on a nonmatching edge between majority classes the two endpoint types fix complementary directions, so the whole corresponding block between those classes is uniform. Every fixed slot of a majority type is such a nonmatching slot. Thus, once the exceptional clones are specified, the majority types cost only a constant depending on H to encode. If m≤1, every nonmatching edge has a majority endpoint, so the entire orientation belongs to a chart (choose a majority transversal). The exceptional clone cannot produce a novel bit in a nonmatching block by itself.

There are at most K_H binom(vt,m) L_H^m type assignments for m exceptional clones in the reciprocal-majority range, with host-dependent constants K_H,L_H. For m=2 their contribution relative to 2^(vt²/2) is O_H(t²2^(-2t)) by D≥2t−2. For 3≤m≤t/2 use D≥3tm/4 and sum the geometric majorant with ratio vt L_H 2^(-3t/4), starting at m=3. For m>t/2 use D≥tm/4≥t²/8 and bound the number of type assignments by exp(O_H(t)). Finally 2D≥t²/4 is directly dominated by the same all-type bound times 2^(-t²/8). This proves the formula.

## Small control and obstruction

For the tetrahedral sphere H=K₄, the optimum is two cyclic faces, with 24 host orientations and six charts. At t=2 the six charts account for 1,536 of the 4,632 optima. Thus an exact classification by charts at finite t would be false. To reproduce the count, enumerate the six 2-by-2 binary edge blocks in lexicographic edge order. At each clone, use a 6-bit incident row made of three two-bit slots. Reject if any one-bit choice from each slot is 000 or 111. Each such choice is a concrete link row; on a three-link only these two rows have more than one defect. Prune as soon as all blocks at a host vertex are assigned.

[Problem context](https://www.erdosproblems.com/600). The next actual book test is whether a comparable reciprocal-majority certificate exists for undirected same-order cap repair. Here the two-endpoint permissions come from orientation equality and do not supply that certificate.
