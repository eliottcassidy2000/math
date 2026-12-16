# A small grid cross repairs simultaneous erasures on both named packet banks

In the 90-site Moore-57 equality model, suppose a≤9 positive packets and b≤9 negative packets lose their entire named cross-coverage masks. The [two named margins decoder](https://github.com/eliottcassidy2000/math/blob/381cdd5113d9e5b2263ea058cc75dfc84a0fdaef/research/moore57-support90-grid-margins-linear-program-unique.md) can still be run after just **a·b scalar reads** of the mixed 45×45 grid compression. The reads lie in one explicitly selected a×b submatrix. If either side has no erasures, no extra grid reads are needed, in agreement with the [one-shore result](https://github.com/eliottcassidy2000/math/blob/7923db5424b832e0ef4f8fbb82daed7de76d0379/research/moore57-named-cross-packet-margins-nine-erased-packets.md). This is conditional reconstruction, not existence of the equality word.

Let X be the cross adjacency, N₊ and N₋ the incidence arrays, L=N₊X, R=XN₋ᵀ, and K=L N₋ᵀ=N₊ R. The [named two-packet grid theorem](https://github.com/eliottcassidy2000/math/blob/d30883fce6a95cd924e81210dd31d4e77a91cbee/research/moore57-support90-cross-packet-and-grid-compression.md) reads K_{ij} by counting grid edges from row i to column j and subtracting 32. Let I and J be the missing positive and negative packet sets. A=N₊[:,I] and B=N₋[:,J] have full column rank by the nine-column property. The missing data are the I rows of R and the J columns of L.

The difference between any two completions of the *partial linear margins* can give a difference ΔK only if its column space lies in col(A) and its row space in col(B)ᵀ. Conversely every
```
ΔK = A T Bᵀ   for some real a×b matrix T
```
is realized by changing X only on the I×J rectangle, by T, in the unrestricted linear model. In particular this is exactly the space of possible changes, not just an upper bound. Since both A and B have full column rank, T is unique.

Choose a positive-anchor row set U making A_U square invertible and a negative-anchor row set V making B_V square invertible. The extra grid reads give K[U,V]. For example, find any solution of the linear equations for the two partial margins without yet imposing the observed cross. Then compare its K[U,V] with the supplied one and solve
```
T = A_U^(-1) ΔK[U,V] (B_Vᵀ)^(-1).
```
Update ΔL on columns J by A T and ΔR on rows I by T Bᵀ. That yields both true margins and the cited decoder applies. All arithmetic can be over the rationals.

Fewer than ab scalar linear grid reads cannot guarantee recovery of both margins in the unrestricted real model, even adaptively: on a fixed transcript their common kernel in the ab-dimensional T-space is nonzero. This is not a lower bound for the binary equality-graph decoder, whose other conditions may resolve some missing information. It shows exactly how much mixed grid information the linear repair needs before any such conditions are used.
