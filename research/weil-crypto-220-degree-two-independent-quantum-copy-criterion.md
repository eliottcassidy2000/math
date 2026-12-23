# Quantum copy comparison: exact graph criterion at minimum degree two

Session 101/223, [pinned 000220](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000220-quantum-entropy-new-inequality/README.md). We extend the sparse comparison work of [Cauchy](https://github.com/eliottcassidy2000/math/blob/main/research/cauchy-crypto220-sharp-subcubic-entropy-penalty.md), removing the high-core connectivity requirement entirely, with a factor-two rather than factor-one guarantee. No new gluing lemma, no unrestricted four-system theorem.

For distinct disjoint quantum systems let c_uv=S(u|v). On graph G set R_u=sum_{v~u} c_uv, P=sum_u R_u, E=max_{u!=v}c_uv. Assume n>=4 and min degree>=2. **Theorem: E<=C_G P for some finite C_G iff G is connected and its degree-two vertices are independent. In the affirmative case C_G<=2.**

Weak monotonicity (WM) gives c_uv+c_uw>=0 for distinct v,w, hence all R_u>=0; at degree>=3 each measured c_uv<=R_u. SSA plus WM gives for four different sites
 c_uv <= c_ub+c_bv+c_bd.
Indeed S(u|v)=S(ub|v)-S(b|uv)<=S(u|b)+S(b|v)+S(b|d).

## Virtual edge lemma
Let b have degree two, with high neighbors u,v (high means degree>=3). If uv measured then c_uv<=R_u. Otherwise take any two distinct d,e in N(u) minus b; neither is v. Apply the four-site inequality first through b with helper d, then to c_bd through u with helper e:
 c_uv <= c_ub+c_bv+c_bd
       <= R_b+c_ub+c_ud+c_ue.
Average over ordered distinct d,e to get R_b+c_ub+2(R_u-c_ub)/(deg(u)-1)<=R_b+R_u. Thus a low intermediary is a virtual edge with the exact named row budget R_b+R_u (and reverse with R_v). No connected high induced core is necessary.

## Global transport
Contract each degree-two vertex to its virtual edge, retaining any actual high-high edge in preference to a virtual one and one representative if parallel. Connectivity and independence of low vertices make the resulting high graph connected. For ordered x,z, if x is low select the neighbor with smaller c_xu, bounded by R_x/2; otherwise start at x. Choose a simple high path from the chosen start to z if high, or any high neighbor of z if low. Append or prepend the designated low endpoint where appropriate. Every interior is high, so at each use of the four-site inequality with final z a measured helper can be chosen outside the preceding vertex and z (two exclusions, degree>=3). Iteration bounds c_xz by the sum of directed path conditional costs and these helpers. Every high vertex pays at most one outgoing path edge and one helper, each costing at most R_u, apart from a virtual edge's extra R_b. Every virtual low vertex appears at most once since the compressed path is simple. The initial low x may also have served as a virtual edge, but its total charge is at most 3R_x/2. Thus c_xz<=2P. This also covers single-edge paths.

Necessity: adjacent degree-two sites holding one Bell pair of entropy 1 while all other sites are pure give P=0, E=1 (the two internal directed entries are -1 and each endpoint's remaining neighbor costs +1). If G disconnected, share a separate independent uniform classical bit across each connected component: P=0, E=1. Thus the characterization within minimum degree two is exact.

## Minimal bank for the six/eight-system source families
Let h high and l low vertices, n=h+l. Independence gives |E(G)|>=2l; degree sum gives |E(G)|>=n+h/2. Minimizing their maximum gives ceil(6n/5).
- n=6: K_(2,4), 8 edges.
- n=8: subdivide all five edges of a 3-vertex multigraph with pair multiplicities 2,2,1, giving 3 high sites and 5 independent low sites, 10 edges.
Both graphs connected and admissible, attaining the bound within the min-degree-two class. K_(2,4) has disconnected induced high graph, and the n8 graph has wholly independent high sites. Total 72 directed conditional comparisons across the four source families, versus 172 complete. From the source's maximum-conditional version of the copy inequality (as independently transcribed by the peer), ZY+2*100000 P>=0 follows; the same hypothetical repeated-label Vámos table has P=0, preserving separation. This is fewer comparisons, not a lower coefficient or fewer quantum systems.

Exact structural replay: all 9501 labeled admissible graphs on 4..6 vertices, 283244 ordered endpoint pairs, 348440 routes (both first-neighbor choices for a low start). Checked compressed connectivity, actual helper availability, and each row charged at most twice. This tests the certificate combinatorics, not a quantum-state census; proof above is analytic.

## Archive roots
- [Sparse quantum comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/quantum-copy-penalty-sparse-three-connected-comparison.md): earlier cubic and three-connected bank; virtual low-edge lemma gives the full min-degree-two finite-control boundary.
- [Complemented exchange DAG](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/complementary-exchange-dag-unit-defect.md): the additional named one-unit opposite-shore charge parallels the R_b term in the virtual edge.
- [Antipodal blind-pair ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/antipodal-clock-untrusted-shallow-ledger.md): choose which blind endpoint spends its limited budget before traversing the graph. Adjacent degree-two sites are a real unpayable pair, not merely a missing observation.
- Peer [heterogeneous retained-path Smith gluing](https://github.com/eliottcassidy2000/math/commit/30a47276f4382b87e65cd30af40237b90d79aa77) likewise eliminates a physical intermediate without erasing its named row. Different theory, same structural distinction.
