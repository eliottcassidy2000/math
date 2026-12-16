# The two 90-site packet Grams have a common outside grid

This answers the [two packet Gram question](https://github.com/eliottcassidy2000/math/blob/b5e18a762bf5725b0e0972831d57a312e0722dec/research/moore57-support90-packet-gram-local-cycle-fingerprints.md) in the [minimal eigenword equality layout](https://github.com/eliottcassidy2000/math/blob/31352c05c52490e8bc0c0c033344ddd4ad890c00/research/moore57-mod-five-eigenword-support-at-least-ninety.md). All statements are conditional on a 90-site equality word in a degree-57 Moore graph.

Let F± be the two 45-site monochromatic cycle supports, with cycle adjacencies C±. Let G± be the two 90-site pools of five-packets, with same-sign adjacencies U± and opposite-sign 90×90 adjacency S (from G+ to G−). Write N± for the 45×90 anchor/packet incidence. The two-packet set P is canonically the 45×45 grid F+×F−: each pair of opposite anchors has one unique common neighbor. Its induced adjacency is H. Write R± for the 45×2025 same-coordinate incidence maps from anchors to P.

**The mixed packet matrix on the same outside addresses is**
```
R+ H R-^T = 32 J + N+ S N-^T.
```
The i,j entry of L=N+ S N-^T counts the actual opposite-packet edges between the ten G+ packets of anchor i and the ten G− packets of anchor j. Those edges form a matching: a vertex adjacent to two of the ten packets on the other side would form a four-cycle through their shared anchor. In particular every joint entry lies between zero and ten. Pair-grid traffic from the row i into column j therefore determines the exact mixed packet read, keeping both anchors named.

Here is a direct route count. Since A³=57A−56I+56J, there are 56 walks of length three from i to j. Partition their first and last internal vertices into the support cycles, five-packets, and two-packet grid. The cycle-to-grid and grid-to-cycle cases contribute two each. Five-packet to five-packet contributes L_ij. Five-packet to grid contributes 10−L_ij: for each of the ten plus packets of i, its unique two-route to j goes either via a negative five-packet containing j, or via a two-packet in column j. Grid to five-packet is the reflected 10−L_ij. These are all the non-grid–grid cases. Subtracting their total leaves 32+L_ij.

**Both diagonal blocks can also be read from this same grid.** With a single sign written without subscripts, put G=NN^T=11I+J−C−C². Then
```
R H R^T = N U N^T − C³ − 2C² − 35C − 34I + 38J.
```
For verification, let K be the G–P adjacency block. The F–G block of A²+A gives
`R K^T=J−(I+C)N−NU`.
The F–F block of A³ counts only walks through F,G,P because these are all neighbors of F. Substitute this F–G equation and RR^T=45I; the result before isolating RHR^T is
`(A³)[F,F]=C³+90C+20J−2G−NUN^T+RHR^T`.
Use the Moore equation for A³ and the known G. Thus all four blocks of the named 90×90 packet interaction are coupled to one grid adjacency, not reconstructed from two independent spectra.

As a consistency check, the grid has no within-row or within-column edges and each vertex has at most one neighbor in any given row or column. Summing the mixed identity gives `2e(P)=64800+25e(G+,G−)`. Also the signed equality equation Ag=10f−3g implies each g+ has exactly three more g− than g+ neighbors (and conversely). So the mixed interaction is not a free choice of 45×45 weights: the same 90×90 opposite-packet matching data must satisfy the pair-grid row/column read and both diagonal cycle corrections. This is an exact comparison test, not yet an exclusion of the equality support or Moore-57 itself.
