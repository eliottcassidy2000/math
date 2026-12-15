# Sharp moving-hole certificates are regular undirected cut graphs

Use the [many-hole bound](https://github.com/eliottcassidy2000/each-problem/blob/5e025db9d09954a8e725e8d75fa95b519900e71d/gilbreath/moving-hole-many-hole-mincut-certificates.md): two endpoints have H holes each, c common and h=H−c exclusive on each side; k≥3 coordinates change; every proper mixture must show t>H holes. Put r=t−H. At the sharp bank size c+2h+kr, all endpoints are kept, exclusive holes have a single owner on the other side, and the remaining kr sites are directed old-owner to new-owner transfers.

**One undirected global min-cut decides a proposed sharp bank.** Let a_i count exclusive new holes released by i and b_i exclusive old holes acquired by i, and δ_i=b_i−a_i. Check first that the transfer graph has out_i=r+δ_i and in_i=r−δ_i, as forced by singleton and co-singleton mixtures. Erase the orientations, keeping multiplicities. A sharp bank works exactly when this undirected 2r-regular multigraph is **2r-edge-connected**.

**Prescribed owner budget is sufficient as well as necessary.** Fix the single owners of the two groups of exclusive holes in advance. A bank attaining the sharp size exists in the unrestricted owner model exactly when |δ_i|≤r at every coordinate. In particular, the sharpness construction can accommodate imbalanced owner placements, not just matched losses and gains at each vertex.

## Undirected cut identity

For a switch set S, write out(S),in(S) for the crossing arrows. The observed number of holes is H+out(S)−δ(S). The checked degrees give out(S)−in(S)=2δ(S), so this count is identically
```
H + (out(S)+in(S))/2.
```
Thus all proper mixtures work iff the undirected global min-cut has value at least 2r. Regularity makes that value exactly 2r when it works. No additional endpoint-pinned max flows are necessary once degrees are checked. The formula also says which mixtures are tight: precisely the minimum cuts of the transfer graph.

## Construction for any feasible owner imbalance

Necessity is the nonnegativity of r±δ_i. For sufficiency, pair each positive unit of δ with one negative unit to make a bipartite multigraph on the positive and negative coordinates. The two unit counts agree. Its largest degree is at most r, so decompose its edges into r matchings by bipartite edge coloring. (Equivalently pad it to an r-regular bipartite multigraph and repeatedly remove perfect matchings.) Each matching assigns ±1 to equally many source and sink vertices, and zero to the others.

For each matching make an undirected Hamiltonian cycle on the k coordinates arranged so its sources and sinks alternate cyclically, with the neutral vertices placed anywhere. Orient each consecutive source-to-sink segment from source to sink on its path along the cycle; the arcs incident to a source both leave it, those incident to a sink both enter it, and the other vertices have one of each. An empty matching uses an ordinary directed Hamiltonian cycle. The union of the r cycles has the required out/in degrees, and every proper cut crosses each Hamiltonian cycle at least twice. Assign one transfer site to each oriented edge. This produces the sharp number of sites and realizes the prescribed endpoint owners. For example r=1 allows any disjoint equal-sized source and sink sets, not just one of each; a vertex with imbalance 2 is impossible at the sharp size.

This is an exact owner-model result. Prescribed residue blockers need not permit the constructed graph, and none of this proves a prime-tuple occurrence.
