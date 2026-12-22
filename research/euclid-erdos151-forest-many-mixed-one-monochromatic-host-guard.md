# Erdős 151 forest seed: arbitrarily many mixed demands and one monochromatic demand

The [three-demand safe-chord theorem](https://github.com/eliottcassidy2000/math/commit/e5844da4b53c15395daa8a97d521ee303ab6d4da) has a useful stronger branch not bounded by number of demands.

**Theorem.** Let S be a spanning forest of G, and fix any bipartition X,Y of S. Let D be any family of original maximal nontrivial cliques unhit by S. If at most one member C of D is monochromatic in this bipartition, there is a simultaneous triangle-free extension hitting every member of D, by at most one chosen chord per demand. This allows arbitrarily many internal demands in one Hall-core block.

Proof. If there is no monochromatic demand, choose any cross edge of each clique and remain bipartite. Otherwise choose a safe chord uv of the monochromatic C, say in X; it exists by the common-neighbor/maximality argument in the previous theorem. Discard all mixed demands already containing uv. For any other mixed clique D:
* if D_X contains x∉{u,v}, choose any cross chord xy in D. It cannot participate in a triangle containing uv because x is neither endpoint;
* otherwise D_X is exactly {u} or {v}, since both would make D already hit. In the first case, there is y∈D_Y with vy NOT an edge of the host G, for otherwise v joins all of D using uv and the cross host edges and contradicts maximality. Choose uy. Symmetrically if D_X={v}, choose vy with uy absent from G.

Every new edge except uv crosses X,Y. Any triangle in the enlarged seed would have to contain uv (since the remaining graph is bipartite) and use an outside vertex y adjacent to both u and v. No selected cross chord at u or v supplies such a vertex, even as a possible host edge, by the second rule. Nor could the two cross edges both be old S-edges, since uv was safe. Thus all demands are hit and no triangle is formed. QED.

This proof uses host nonadjacency, not merely seed nonadjacency; the stronger guard makes arbitrarily many independent choices safe, without the joint three-demand analysis. In particular a terminal Hall-deficiency block with many demands can now be repaired whenever the forest coloring has at most one monochromatic internal demand. We do not assert that every block can be made to have this form.

Three archival routes: [coherence vs cost signed seam budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/tight-junction-skeleton-and-seam-prices.md) makes independent edits compatible through a common marked constraint; [Hensel square-sum matching contacts](https://github.com/eliottcassidy2000/math/commit/87af38f73e427a6d8a5e22ba3bd4386330e681d4) distinguishes strict noncontact from a pooled fiber; [reverse live-slot matching ledger](https://github.com/eliottcassidy2000/math/blob/e0fd6b907640a40f69a58554ed16b7ccc2c5a016/research/erdos600_reverse_packet_matching_and_cut_separation_20261214.md) chooses actual partners to preserve every required interface. Here maximality creates a host-nonedge guard, not merely a seed-safe chord.

